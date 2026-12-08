export optimize_for_selection, SelectionReconstruction, SelectedResult

# Output-selection optimization: when only some quantities are observed, remove
# what cannot influence them (exact), simplify the rest exactly, and optionally
# replace unobserved linear subnetworks by validated PRIMA port blocks.
#
# Influence cone. MNA systems pair every unknown with one equation row (node
# voltage ↔ KCL row, branch current ↔ branch row, device state ↔ state row).
# Let row i depend on column j when the union Jacobian pattern of q and f (E, K
# and every device footprint) has an entry (i, j). For a set S of indices that
# contains every column its rows depend on, A[S, ~S] = 0: the system is block
# triangular, A[S, S] is nonsingular whenever A is, and x_S solves A[S, S] x_S =
# b_S by itself in DC, AC, HB and every implicit transient step. S is the
# smallest such set containing the kept quantities: the union of the strongly
# connected components that can reach them. Elements stamping only rows outside
# S are removed; the compiled pruned netlist reproduces A[S, S] and b_S entry by
# entry.

"""
    SelectionReconstruction

Second result of [`optimize_for_selection`](@ref). `reconstruct(rec, result)`
(or `rec(result)`) wraps a result of the optimized circuit as a
[`SelectedResult`](@ref) answering the requested quantities under their
original names. `report` lists the pruned nodes/elements/instances, the exact
simplification counts and, for `level = :reduced`, every PRIMA block with its
order and sampled validation error.
"""
struct SelectionReconstruction
    level::Symbol
    keep_nodes::Vector{String}
    keep_elements::Vector{String}
    pruned_nodes::Set{String}
    pruned_elements::Set{String}
    reduced_nodes::Set{String}
    report::NamedTuple
end

(rec::SelectionReconstruction)(result) = reconstruct(rec, result)

function Base.show(io::IO, r::SelectionReconstruction)
    print(io, "SelectionReconstruction(", r.level, ": ", r.report.original_unknowns, " → ",
        r.report.optimized_unknowns, " unknowns, ", length(r.pruned_elements), " elements pruned")
    r.level == :reduced && print(io, ", ", length(r.report.blocks), " PRIMA blocks")
    print(io, ")")
end

"""
Result of the optimized circuit answering selected quantities by their original
names: `node_voltage(r, p, n="0")`, `branch_current(r, name)`. Other fields are
forwarded to the wrapped `result` (e.g. `r.time`, `r.frequency`). Quantities
removed by the optimization raise `ArgumentError`.
"""
struct SelectedResult{R}
    result::R
    reconstruction::SelectionReconstruction
end

Base.getproperty(r::SelectedResult, s::Symbol) =
    s in (:result, :reconstruction) ? getfield(r, s) : getproperty(getfield(r, :result), s)

function _selection_missing(r::SelectedResult, kind, name)
    rec = getfield(r, :reconstruction)
    reason = name in rec.pruned_nodes || name in rec.pruned_elements ?
        "it cannot influence the selected outputs and was pruned" :
        name in rec.reduced_nodes ? "it is internal to a PRIMA-reduced subnetwork" :
        "it was removed by exact simplification (not in the selection)"
    throw(ArgumentError("$kind '$name' is not available: $reason; add it to the selection"))
end

function node_voltage(r::SelectedResult, positive, negative="0")
    p, n = _node_name(positive), _node_name(negative)
    rec = getfield(r, :reconstruction)
    for node in (p, n)
        node == "0" && continue
        (node in rec.pruned_nodes || node in rec.reduced_nodes) && _selection_missing(r, "node", node)
    end
    try
        return node_voltage(getfield(r, :result), p, n)
    catch e
        e isa ArgumentError || rethrow()
        node = p != "0" && !(p in rec.keep_nodes) ? p : n
        _selection_missing(r, "node", node)
    end
end

function branch_current(r::SelectedResult, name)
    key = lowercase(string(name))
    rec = getfield(r, :reconstruction)
    key in rec.pruned_elements && _selection_missing(r, "element", key)
    try
        return branch_current(getfield(r, :result), key)
    catch e
        e isa ArgumentError || rethrow()
        _selection_missing(r, "element", key)
    end
end

"""
    reconstruct(rec::SelectionReconstruction, result) -> SelectedResult

Map a result of the optimized circuit back to the requested quantities
(original names; values are those of the optimized circuit, unchanged).
"""
reconstruct(rec::SelectionReconstruction, result) = SelectedResult(result, rec)

# ------------------------------------------------------------ structural view

"""Structural view of a compiled circuit: union pattern and index ownership."""
struct _SelectionSystem
    n::Int
    pattern::SparseMatrixCSC{Bool,Int}
    node_index::Dict{String,Int}
    branch_index::Dict{String,Int}
    elements::Vector{NetlistElement{Float64}}
    instances::Vector{ModelInstance}
    instance_rows::Vector{Vector{Int}}
    instance_indices::Vector{Vector{Int}}
    instance_nodes::Vector{Vector{String}}
end

# Conservative mutual coupling of all unknowns of an element whose interaction
# is not fully expressed by E/K (ideal delay lines).
function _mutual_entries!(I, J, indices)
    for i in indices, j in indices
        push!(I, i); push!(J, j)
    end
end

function _tline_indices(e, node_index, branch_index)
    idx = Int[]
    for node in (e.positive, e.negative, e.control_positive, e.control_negative)
        node == "0" || push!(idx, node_index[node])
    end
    for b in (e.name, _tline_port2(e.name))
        push!(idx, branch_index[b])
    end
    return idx
end

function _selection_pattern(A, B, n, elements, node_index, branch_index, extra=())
    I, J, _ = findnz(A)
    I2, J2, _ = findnz(B)
    I, J = vcat(I, I2), vcat(J, J2)
    for e in elements
        e.kind == :T && _mutual_entries!(I, J, _tline_indices(e, node_index, branch_index))
    end
    for (ri, ci) in extra
        append!(I, ri); append!(J, ci)
    end
    append!(I, 1:n); append!(J, 1:n)
    return sparse(I, J, trues(length(I)), n, n, |)
end

function _selection_system(c::LinearCircuit)
    nn = length(c.nodes)
    node_index = Dict(node => k for (k, node) in enumerate(c.nodes))
    branch_index = Dict(b => nn + k for (k, b) in enumerate(c.branches))
    n = size(c.K, 1)
    elements = copy(c.netlist.elements)
    pattern = _selection_pattern(c.K, c.E, n, elements, node_index, branch_index)
    return _SelectionSystem(n, pattern, node_index, branch_index, elements, ModelInstance[],
        Vector{Int}[], Vector{Int}[], Vector{String}[])
end

"""Local rows/columns of a terminal device's actual stamps (exact for folded linear devices)."""
function _device_stamp_entries(b)
    m = b.instance.implementation
    L = length(b.rows)
    rows, cols = Int[], Int[]
    if m isa TerminalDevice && device_linearity(m) == :linear && !event_device(m)
        v = device_values(m, zeros(L))
        for a in 1:L, k in 1:L
            (iszero(v.dq[a, k]) && iszero(v.df[a, k])) && continue
            b.rows[a] == 0 || b.cols[k] == 0 || (push!(rows, b.rows[a]); push!(cols, b.cols[k]))
        end
    else
        for a in 1:L, k in 1:L
            b.rows[a] == 0 || b.cols[k] == 0 || (push!(rows, b.rows[a]); push!(cols, b.cols[k]))
        end
    end
    return rows, cols
end

function _selection_system(c::CompiledNonlinearCircuit)
    isempty(c.linear_blocks) ||
        throw(ArgumentError("output selection does not support frequency-domain LinearBlocks"))
    n = length(c.unknown_names)
    node_index = Dict(node => k for (k, node) in enumerate(c.nodes))
    nn = length(c.nodes)
    branch_index = Dict(b => nn + k for (k, b) in enumerate(c.branches))
    elements = copy(c.netlist.elements)
    instances, rows, indices, nodes = ModelInstance[], Vector{Int}[], Vector{Int}[], Vector{String}[]
    extra = Tuple{Vector{Int},Vector{Int}}[]
    for b in c.devices
        r, k = _device_stamp_entries(b)
        push!(extra, (r, k))
        push!(instances, b.instance)
        push!(rows, unique(r))
        push!(indices, unique(filter(!=(0), vcat(b.rows, b.cols, b.states))))
        push!(nodes, [t for t in b.instance.terminals if t != "0" && !_is_branch_sense(t)])
    end
    for b in c.blocks
        mapcols = unique(rowvals(parent(b.map)))
        terminals = Int[]
        for port in b.instance.ports, node in (port.positive, port.negative)
            node == "0" || push!(terminals, node_index[node])
        end
        # Terminal KCL rows (current column) and device rows (map columns).
        push!(extra, (vcat(terminals, repeat(b.rows, inner=length(mapcols))),
                      vcat(fill(b.current, length(terminals)), repeat(mapcols, outer=length(b.rows)))))
        push!(instances, b.instance)
        push!(rows, unique(vcat(terminals, b.rows)))
        push!(indices, unique(vcat(terminals, b.rows, mapcols)))
        push!(nodes, unique([node for port in b.instance.ports for node in (port.positive, port.negative) if node != "0"]))
    end
    # The evaluator pattern is the union of E, K and every non-folded device footprint.
    pi, pj, _ = findnz(jacobian_prototype(NonlinearEvaluator(c)))
    push!(extra, (pi, pj))
    pattern = _selection_pattern(c.K, c.E, n, elements, node_index, branch_index, extra)
    return _SelectionSystem(n, pattern, node_index, branch_index, elements, instances, rows, indices, nodes)
end

"""Rows an element stamps into and all indices it refers to."""
function _element_rows_indices(e, sys)
    node(x) = x == "0" ? Int[] : [sys.node_index[x]]
    terminals = vcat(node(e.positive), node(e.negative))
    branch = haskey(sys.branch_index, e.name) && e.kind != :T ? [sys.branch_index[e.name]] : Int[]
    if e.kind in (:R, :C, :I)
        return terminals, terminals
    elseif e.kind in (:L, :V)
        return vcat(terminals, branch), vcat(terminals, branch)
    elseif e.kind == :E
        controls = vcat(node(e.control_positive), node(e.control_negative))
        return vcat(terminals, branch), vcat(terminals, branch, controls)
    elseif e.kind == :H
        return vcat(terminals, branch), vcat(terminals, branch, [sys.branch_index[e.control_source]])
    elseif e.kind == :G
        controls = vcat(node(e.control_positive), node(e.control_negative))
        return terminals, vcat(terminals, controls)
    elseif e.kind == :F
        return terminals, vcat(terminals, [sys.branch_index[e.control_source]])
    elseif e.kind == :K
        b = [sys.branch_index[l] for l in e.coupled]
        return b, b
    else # :T
        idx = _tline_indices(e, sys.node_index, sys.branch_index)
        return idx, idx
    end
end

# Output-only terminals of current injections may be grounded when outside S.
_groundable(e) = e.kind in (:I, :G, :F)

function _selection_seeds(sys, keep_nodes, keep_elements)
    seeds = Int[]
    names = Dict(e.name => e for e in sys.elements)
    instance_names = Dict(m.name => k for (k, m) in enumerate(sys.instances))
    for node in keep_nodes
        key = _node_name(node)
        key == "0" && continue
        haskey(sys.node_index, key) || throw(ArgumentError("selected node '$node' is not a node of the circuit"))
        push!(seeds, sys.node_index[key])
    end
    for name in keep_elements
        key = lowercase(string(name))
        if haskey(names, key)
            append!(seeds, last(_element_rows_indices(names[key], sys)))
        elseif haskey(instance_names, key)
            append!(seeds, sys.instance_indices[instance_names[key]])
        else
            throw(ArgumentError("selected element '$name' is not an element or model instance of the circuit"))
        end
    end
    return seeds
end

"""Ancestor closure: every column the rows of S depend on, transitively."""
function _selection_closure!(inS::BitVector, sys::_SelectionSystem, seeds)
    P = sys.pattern
    # Row-wise adjacency of the pattern (row → columns), shared with the BTF tools.
    rptr, rcol = _part_csr(sys.n, P.colptr, rowvals(P), trues(nnz(P)))
    stack = [s for s in seeds if !inS[s]]
    foreach(s -> inS[s] = true, stack)
    while !isempty(stack)
        i = pop!(stack)
        for k in rptr[i]:rptr[i+1]-1
            j = rcol[k]
            inS[j] && continue
            inS[j] = true
            push!(stack, j)
        end
    end
    return inS
end

"""
Influence cone with netlist closure: elements/instances that stamp a kept row
must be fully contained (their remaining terminals become seeds), except
output terminals of current injections (I/G/F), which are grounded.
"""
function _selection_cone(sys::_SelectionSystem, seeds)
    inS = falses(sys.n)
    pending = seeds
    while true
        _selection_closure!(inS, sys, pending)
        pending = Int[]
        for e in sys.elements
            rows, indices = _element_rows_indices(e, sys)
            any(i -> inS[i], rows) || continue
            outputs = _groundable(e) ? [sys.node_index[x] for x in (e.positive, e.negative) if x != "0"] : Int[]
            for i in indices
                inS[i] || i in outputs || push!(pending, i)
            end
        end
        for (k, rows) in enumerate(sys.instance_rows)
            any(i -> inS[i], rows) || continue
            append!(pending, filter(i -> !inS[i], sys.instance_indices[k]))
        end
        isempty(pending) && return inS
    end
end

# ---------------------------------------------------------------- pruning

struct _PruneResult
    elements::Vector{NetlistElement{Float64}}
    instances::Vector{ModelInstance}
    pruned_nodes::Set{String}
    pruned_elements::Set{String}
    kept_unknowns::Int
    total_unknowns::Int
    components::Int
end

function _prune(sys::_SelectionSystem, keep_nodes, keep_elements)
    seeds = _selection_seeds(sys, keep_nodes, keep_elements)
    inS = _selection_cone(sys, seeds)
    kept, removed = NetlistElement[], Set{String}()
    for e in sys.elements
        rows, _ = _element_rows_indices(e, sys)
        if !any(i -> inS[i], rows)
            push!(removed, e.name)
            continue
        end
        p, n = e.positive, e.negative
        if _groundable(e)
            p != "0" && !inS[sys.node_index[p]] && (p = "0")
            n != "0" && !inS[sys.node_index[n]] && (n = "0")
        end
        if (p, n) == (e.positive, e.negative)
            push!(kept, e)
        else
            push!(kept, NetlistElement(e.name, e.kind, p, n; value=e.value, dc=e.dc, ac=e.ac,
                waveform=e.waveform, reducible=e.reducible,
                control_positive=e.kind == :G ? e.control_positive : nothing,
                control_negative=e.kind == :G ? e.control_negative : nothing,
                control_source=e.kind == :F ? e.control_source : nothing))
        end
    end
    instances = ModelInstance[]
    for (k, m) in enumerate(sys.instances)
        if any(i -> inS[i], sys.instance_rows[k])
            push!(instances, m)
        else
            push!(removed, m.name)
        end
    end
    pruned_nodes = Set(node for (node, i) in sys.node_index if !inS[i])
    # SCC count of the kept system (BTF tools on the identity pairing), for the report.
    P = sys.pattern
    rptr, rcol = _part_csr(sys.n, P.colptr, rowvals(P), trues(nnz(P)))
    comp, _ = _part_scc(sys.n, rptr, rcol, collect(1:sys.n))
    components = length(unique(comp[inS]))
    return _PruneResult(kept, instances, pruned_nodes, removed, count(inS), sys.n, components)
end

# ------------------------------------------------------ PRIMA port blocks

const _SELECTION_PRIMA_MIN_INTERNAL = 16

"""Linear R/L/C subnetworks whose internal nodes are unobserved and unpinned."""
function _prima_components(netlist::Netlist, pinned::Set{String})
    coupled = Set{String}()
    for e in netlist.elements
        e.kind == :K && union!(coupled, e.coupled)
    end
    linear(e) = e.kind in (:R, :L, :C) && e.reducible && !(e.name in coupled)
    blocked = copy(pinned)
    push!(blocked, "0")
    for e in netlist.elements
        linear(e) || union!(blocked, _element_nodes(e))
    end
    parent = Dict{String,String}()
    root(x) = (while parent[x] != x; x = parent[x]; end; x)
    for e in netlist.elements, node in (e.positive, e.negative)
        node in blocked || (parent[node] = node)
    end
    for e in netlist.elements
        linear(e) || continue
        a, b = e.positive, e.negative
        haskey(parent, a) && haskey(parent, b) || continue
        ra, rb = root(a), root(b)
        ra == rb || (parent[rb] = ra)
    end
    groups = Dict{String,Vector{Int}}()
    for (k, e) in enumerate(netlist.elements)
        linear(e) || continue
        node = haskey(parent, e.positive) ? e.positive : haskey(parent, e.negative) ? e.negative : nothing
        node === nothing && continue
        push!(get!(Vector{Int}, groups, root(node)), k)
    end
    components = NamedTuple[]
    for key in sort!(collect(keys(groups)))
        members = groups[key]
        internal = Set{String}()
        boundary = String[]
        for k in members, node in (netlist.elements[k].positive, netlist.elements[k].negative)
            if haskey(parent, node)
                push!(internal, node)
            elseif node != "0" && !(node in boundary)
                push!(boundary, node)
            end
        end
        push!(components, (; members, internal, boundary=sort!(boundary)))
    end
    return components
end

function _reduce_component(netlist, component, index, options)
    elements = netlist.elements[component.members]
    ports = NetlistElement[]
    probes = Tuple{String,String}[]
    for (k, node) in enumerate(component.boundary)
        name = "vport#$k"
        push!(ports, NetlistElement(name, :V, node, "0"))
        push!(probes, ("current", name))
    end
    sub = Netlist(vcat(ports, elements); title="selection PRIMA block $index")
    reduced = reduce_linear(sub; probes, options)
    block = port_block(reduced; name="prima$index")
    instance = state_space_instance("xprima#$index", block; ports=[(node, "0") for node in component.boundary])
    return reduced, instance
end

function _selection_options(tolerance, bandwidth)
    tolerance isa ReductionOptions && return tolerance
    bandwidth === nothing && throw(ArgumentError("optimize=:reduced needs a validation band: pass bandwidth (Hz) " *
        "or tolerance=ReductionOptions(rtol=..., bandwidth=...)"))
    if tolerance isa NamedTuple
        return ReductionOptions(; bandwidth, tolerance...)
    end
    rtol = tolerance === nothing ? 1e-3 : _check_real(tolerance, "reduction tolerance"; minimum=0, strict=true)
    return ReductionOptions(; rtol, atol=1e-9, bandwidth, max_order=96, validation_points=16)
end

# ------------------------------------------------------------ input adapters

_selection_netlist(x::Netlist) = x
_selection_netlist(x::HierarchicalNetlist) = flatten_netlist(x)

function _assembly_from_compiled(c::CompiledNonlinearCircuit)
    instances = [m for m in c.instances if !(m.implementation isa MetaComponent)]
    base = isempty(c.netlist.elements) ? nothing : Netlist(c.netlist.elements; ports=c.netlist.ports)
    return ModelAssembly(ModelRegistry(), base; instances)
end

"""Nodes and element names that exact simplification and PRIMA must keep."""
function _selection_pins(elements, instances, keep_nodes, keep_elements)
    pins = Set{String}(_node_name(n) for n in keep_nodes)
    names = Set(lowercase(string(e)) for e in keep_elements)
    for e in elements
        e.name in names && union!(pins, _element_nodes(e))
    end
    for m in instances
        union!(pins, _instance_nodes(m))
        for t in m.terminals
            _is_branch_sense(t) && push!(names, t[length(_BRANCH_SENSE)+1:end])
        end
    end
    filter!(!=("0"), pins)
    filter!(!_is_branch_sense, pins)
    return pins, names
end

_unknown_count(x::Netlist) = size(compile_netlist(x).K, 1)
_unknown_count(x::LinearCircuit) = size(x.K, 1)
_unknown_count(x::CompiledNonlinearCircuit) = length(x.unknown_names)
_unknown_count(x::ModelAssembly) = length(compile_nonlinear(x).unknown_names)

"""
    optimize_for_selection(input, keep_nodes, keep_elements; level=:exact,
                           tolerance=nothing, bandwidth=nothing,
                           condense=true, fill_budget=0.5, max_degree=8,
                           min_internal=16) -> (optimized_input, reconstruction)

Optimize a circuit for a selection of observed quantities: node voltages
`keep_nodes` and the currents of `keep_elements` (netlist elements or model
instances). `input` is a `Netlist`/`HierarchicalNetlist`, `LinearCircuit`,
`ModelAssembly` or `CompiledNonlinearCircuit`; the optimized input has the same
type, except that `level=:reduced` returns a `ModelAssembly` (or a compiled
nonlinear circuit for compiled inputs) because PRIMA blocks are model instances.

Levels:

- `:none`: no change (the input itself is returned).
- `:exact` (default): (1) influence-cone pruning: everything that cannot
  influence a selected quantity through the union Jacobian pattern of `q` and
  `f` (E, K, controlled sources E/G/F/H, K couplings, device footprints, state-
  space blocks; T lines and non-folded/event devices conservatively coupled in
  all directions) is removed; (2) exact keep-set simplification
  ([`simplify_netlist`](@ref) with the selection, device terminals and ports
  pinned) and, with `condense=true`, Schur condensation of unobserved
  resistor-only nodes within `fill_budget`. Selected quantities solve the same
  equations: DC/AC/HB and fixed-step TD agree to round-off. Adaptive TD keeps
  local error control on every retained state; removed states no longer limit
  the step size, so results differ within the integration tolerance.
- `:reduced`: additionally replaces every linear R/L/C subnetwork with at least
  `min_internal` unobserved internal nodes (bounded by selected nodes, device
  and source terminals) by a PRIMA port block (`reduce_linear` +
  `port_block`) validated to `tolerance` (relative, or `ReductionOptions`) over
  `bandwidth` Hz with the passivity check. Each block's order and sampled
  validation error are in `reconstruction.report.blocks`; a subnetwork whose
  reduction fails validation is kept exact and listed under `report.unreduced`.

Unknown selected names raise `ArgumentError`. Nothing pruned means the input is
returned unchanged (bitwise identical results). `pin_nodes`/`pin_elements` are
protected from simplification and PRIMA (e.g. nodes and storage elements named
by initial conditions) without seeding the influence cone, so pins that cannot
influence the selection are still pruned.
"""
function optimize_for_selection(input, keep_nodes, keep_elements; level::Symbol=:exact,
                                tolerance=nothing, bandwidth=nothing, condense::Bool=true,
                                fill_budget::Real=0.5, max_degree::Integer=8,
                                min_internal::Integer=_SELECTION_PRIMA_MIN_INTERNAL,
                                pin_nodes=String[], pin_elements=String[])
    level in (:none, :exact, :reduced) || throw(ArgumentError("optimize level must be :none, :exact or :reduced"))
    keep_nodes = String[_node_name(n) for n in keep_nodes]
    keep_elements = String[lowercase(string(e)) for e in keep_elements]
    isempty(keep_nodes) && isempty(keep_elements) &&
        throw(ArgumentError("an output selection needs at least one node or element"))
    options = level == :reduced ? _selection_options(tolerance, bandwidth) : nothing
    # Structural view, pruning and netlist-level rebuild.
    if input isa Union{Netlist,HierarchicalNetlist}
        netlist = _selection_netlist(input)
        circuit = compile_netlist(netlist)
        sys = _selection_system(circuit)
        registry, compiled_input = nothing, false
    elseif input isa LinearCircuit
        netlist, circuit = input.netlist, input
        sys = _selection_system(circuit)
        registry, compiled_input = nothing, true
    elseif input isa ModelAssembly
        any(m -> m.implementation isa RealMultiport, input.instances) &&
            throw(ArgumentError("optimize_for_selection needs RF multiports as state-space blocks (state_space_instance)"))
        circuit = compile_nonlinear(input)
        sys = _selection_system(circuit)
        netlist, registry, compiled_input = nothing, input.registry, false
    elseif input isa CompiledNonlinearCircuit
        circuit = input
        sys = _selection_system(circuit)
        netlist, registry, compiled_input = nothing, ModelRegistry(), true
    else
        throw(ArgumentError("optimize_for_selection needs a Netlist, LinearCircuit, ModelAssembly or CompiledNonlinearCircuit"))
    end
    original_unknowns = sys.n
    if level == :none
        _selection_seeds(sys, keep_nodes, keep_elements)
        rec = SelectionReconstruction(:none, keep_nodes, keep_elements, Set{String}(), Set{String}(),
            Set{String}(), (; level=:none, original_unknowns, optimized_unknowns=original_unknowns,
            pruned_unknowns=0, blocks=NamedTuple[], unreduced=NamedTuple[], simplification=nothing))
        return input, rec
    end
    pruned = _prune(sys, keep_nodes, keep_elements)
    elements, instances = pruned.elements, pruned.instances
    isempty(elements) && isempty(instances) && throw(ArgumentError("the selection keeps no element"))
    ports = netlist === nothing ? circuit.netlist.ports : netlist.ports
    kept_nodes = Set{String}()
    for e in elements
        union!(kept_nodes, _element_nodes(e))
    end
    ports = [p for p in ports if p.positive in kept_nodes ∪ Set(["0"]) && p.negative in kept_nodes ∪ Set(["0"])]
    title = netlist === nothing ? circuit.netlist.title : netlist.title
    changed = !isempty(pruned.pruned_elements)
    base = isempty(elements) ? nothing : Netlist(elements; ports, title)
    # Exact keep-set simplification (+ condensation of unobserved resistor-only nodes).
    simplification = nothing
    if base !== nothing
        pins, names = _selection_pins(elements, instances, vcat(keep_nodes, pin_nodes),
            vcat(keep_elements, pin_elements))
        simplified, map = simplify_netlist(base; keep=vcat(collect(pins), collect(names)),
            condense, max_degree, fill_budget, strict_keep=false)
        if map.report.simplified_elements != map.report.original_elements ||
                map.report.simplified_nodes != map.report.original_nodes
            base, simplification, changed = simplified, map, true
        end
    end
    # Optional PRIMA port blocks on unobserved linear subnetworks.
    blocks, unreduced, reduced_nodes = NamedTuple[], NamedTuple[], Set{String}()
    if level == :reduced && base !== nothing
        pins, _ = _selection_pins(base.elements, instances, vcat(keep_nodes, pin_nodes),
            vcat(keep_elements, pin_elements))
        for port in base.ports
            push!(pins, port.positive, port.negative)
        end
        components = _prima_components(base, pins)
        removed = Set{Int}()
        for component in components
            length(component.internal) >= min_internal && !isempty(component.boundary) || continue
            index = length(blocks) + 1
            try
                reduced, instance = _reduce_component(base, component, index, options)
                push!(instances, instance)
                union!(removed, component.members)
                union!(reduced_nodes, component.internal)
                m = reduced.metadata
                push!(blocks, (; name=instance.name, ports=copy(component.boundary),
                    internal_nodes=length(component.internal), elements=length(component.members),
                    order=m.order, validation_ratio=m.validation_ratio, validation_error=m.validation_error,
                    passivity=m.passivity_status, bandwidth=options.bandwidth, rtol=options.rtol, atol=options.atol))
            catch e
                e isa Union{ReductionToleranceError,PassivityError,CircuitSolveError} || rethrow()
                push!(unreduced, (; ports=copy(component.boundary), internal_nodes=length(component.internal),
                    reason=sprint(showerror, e)))
            end
        end
        if !isempty(removed)
            rest = [e for (k, e) in enumerate(base.elements) if !(k in removed)]
            base = isempty(rest) ? nothing : Netlist(rest; ports=base.ports, title=base.title)
            changed = true
        end
    end
    # Rebuild the optimized input in the caller's representation.
    optimized = if !changed
        input
    elseif !isempty(instances) || level == :reduced && !isempty(blocks) || netlist === nothing
        reg = registry === nothing ? ModelRegistry() : registry
        assembly = ModelAssembly(reg, base; instances)
        compiled_input ? compile_nonlinear(assembly) : assembly
    else
        compiled_input ? compile_netlist(base) : base
    end
    optimized_unknowns = optimized === input ? original_unknowns : _unknown_count(optimized)
    report = (; level, original_unknowns, optimized_unknowns,
        pruned_unknowns=pruned.total_unknowns - pruned.kept_unknowns,
        pruned_nodes=sort!(collect(pruned.pruned_nodes)), pruned_elements=sort!(collect(pruned.pruned_elements)),
        kept_components=pruned.components,
        simplification=simplification === nothing ? nothing : simplification.report,
        blocks, unreduced)
    rec = SelectionReconstruction(level, keep_nodes, keep_elements, pruned.pruned_nodes,
        pruned.pruned_elements, reduced_nodes, report)
    return optimized, rec
end
