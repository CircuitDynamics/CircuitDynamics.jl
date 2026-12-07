export SimplificationMap, ReconstructedResult, simplify_netlist, reconstruct

# Exact, lossless topology preprocessing of primitive netlists.
#
# Every pass is an exact algebraic identity of the MNA equations; removed node
# voltages and element currents are recorded as linear recipes so `reconstruct`
# recovers every original observable from a result of the simplified circuit.
# Elements of kinds other than R/L/C/V/I are opaque: their terminals and
# control nodes are pinned and the elements are copied unchanged.

const _PRIMITIVE_KINDS = (:R, :L, :C, :V, :I)

"""Removed node `node` has voltage `sum(weights .* V(sources))` (ground is `"0"`)."""
struct _NodeStep
    node::String
    sources::Vector{String}
    weights::Vector{Float64}
end

"""
Current recipe of one original element:
- `:resistor`: `(V(p)-V(n))/R` from reconstructed voltages;
- `:alias`: `factor * I(target)` of an element of the simplified netlist;
- `:kcl`: `factor * sum(sign * I(term))` over original elements (merged 0 V sources);
- `:zero`: provably zero current (dangling or shorted C/L);
- `:undetermined`: removed with a source-free floating subgraph.
"""
struct _CurrentRecipe
    kind::Symbol
    target::String
    factor::Float64
    terms::Vector{Tuple{String,Float64}}
end
_CurrentRecipe(kind::Symbol, target::AbstractString="", factor::Real=1.0) =
    _CurrentRecipe(kind, String(target), Float64(factor), Tuple{String,Float64}[])

"""
    SimplificationMap

Returned by [`simplify_netlist`](@ref): the original and simplified netlists,
node-recovery steps (replayed in reverse by [`reconstruct`](@ref)), per-element
current recipes, nodes whose voltage is undetermined (removed floating
subgraphs), and a `report` NamedTuple counting every applied transformation
(`merged_shorts`, `series_resistors`, `parallel`, `dangling`, `floating`,
`floating_elements`, `condensed_nodes`, `schur_resistors`).
"""
struct SimplificationMap{N<:Netlist,S<:Netlist}
    original::N
    simplified::S
    steps::Vector{_NodeStep}
    currents::Dict{String,_CurrentRecipe}
    undetermined::Set{String}
    kept::Vector{String}
    report::NamedTuple
end

function Base.show(io::IO, m::SimplificationMap)
    r = m.report
    print(io, "SimplificationMap(", r.original_elements, " → ", r.simplified_elements,
        " elements, ", r.original_nodes, " → ", r.simplified_nodes, " nodes)")
end

_is_primitive(e) = e.kind in _PRIMITIVE_KINDS

function _optional_string(e, field::Symbol)
    hasproperty(e, field) || return nothing
    value = getproperty(e, field)
    return value isa AbstractString && !isempty(value) ? String(value) : nothing
end

"""All node names an element refers to, including controlled-source control nodes."""
function _element_nodes(e)
    nodes = String[e.positive, e.negative]
    for field in (:control_positive, :control_negative)
        node = _optional_string(e, field)
        node === nothing || push!(nodes, _node_name(node))
    end
    return nodes
end

"""V elements referenced by F/H controls and inductors referenced by K couplings."""
function _referenced_names(elements)
    controls, coupled = Set{String}(), Set{String}()
    for e in elements
        name = _optional_string(e, :control_source)
        name === nothing || push!(controls, lowercase(name))
        hasproperty(e, :coupled) || continue
        value = getproperty(e, :coupled)
        if value isa AbstractString
            isempty(value) || push!(coupled, lowercase(value))
        elseif value !== nothing
            for v in value
                v isa AbstractString && push!(coupled, lowercase(v))
            end
        end
    end
    return controls, coupled
end

_is_short(e) = e.kind == :V && !_netlist_has_excitation(e)

mutable struct _TopologyState
    elements::Vector{NetlistElement{Float64}}
    alive::BitVector
    adjacency::Dict{String,Set{Int}}
    pinned::Set{String}
    keep_elements::Set{String}
    coupled::Set{String}
    controls::Set{String}
    names::Set{String}
    steps::Vector{_NodeStep}
    alias::Dict{String,Tuple{String,Float64}}
    holders::Dict{String,Vector{String}}
    recipes::Dict{String,_CurrentRecipe}
    undetermined::Set{String}
    counts::Dict{Symbol,Int}
    floating::Vector{Vector{String}}
    serial::Int
end

function _topology_state(elements, pinned, keep_elements, coupled, controls)
    adjacency = Dict{String,Set{Int}}()
    for (k, e) in enumerate(elements), node in _element_nodes(e)
        push!(get!(Set{Int}, adjacency, node), k)
    end
    alias = Dict{String,Tuple{String,Float64}}()
    holders = Dict{String,Vector{String}}()
    for e in elements
        e.kind == :R && continue
        alias[e.name] = (e.name, 1.0)
        holders[e.name] = [e.name]
    end
    counts = Dict(k => 0 for k in (:merged_shorts, :series_resistors, :parallel,
        :dangling, :floating_elements, :condensed_nodes, :schur_resistors))
    return _TopologyState(copy(elements), trues(length(elements)), adjacency, pinned,
        keep_elements, coupled, controls, Set(e.name for e in elements), _NodeStep[],
        alias, holders, Dict{String,_CurrentRecipe}(), Set{String}(), counts,
        Vector{String}[], 0)
end

"""Element may be merged or removed by an exact pass."""
function _mergeable(s::_TopologyState, k::Int)
    e = s.elements[k]
    return e.kind in (:R, :C, :L) && e.reducible && !(e.name in s.keep_elements) &&
        !(e.kind == :L && e.name in s.coupled)
end

function _remove_element!(s::_TopologyState, k::Int)
    s.alive[k] = false
    for node in _element_nodes(s.elements[k])
        delete!(s.adjacency[node], k)
    end
end

function _add_element!(s::_TopologyState, k::Int, e::NetlistElement)
    if k > length(s.elements)
        push!(s.elements, e)
        push!(s.alive, true)
        k = length(s.elements)
    else
        s.elements[k] = e
        s.alive[k] = true
    end
    for node in _element_nodes(e)
        push!(get!(Set{Int}, s.adjacency, node), k)
    end
    return k
end

"""Redirect every original current aliased to `from` onto `to`, scaled by `factor`."""
function _redirect!(s::_TopologyState, from::String, to::String, factor::Float64)
    list = pop!(s.holders, from, String[])
    target = get!(Vector{String}, s.holders, to)
    for name in list
        _, f = s.alias[name]
        s.alias[name] = (to, f * factor)
        push!(target, name)
    end
end

"""Original currents aliased to `name` become `recipe` (zero/undetermined)."""
function _settle!(s::_TopologyState, name::String, kind::Symbol)
    for original in pop!(s.holders, name, String[])
        s.recipes[original] = _CurrentRecipe(kind)
    end
end

function _fresh_name(s::_TopologyState, base::String)
    name = base
    while name in s.names
        s.serial += 1
        name = "$base$(s.serial)"
    end
    push!(s.names, name)
    return name
end

_other_node(e, node) = e.positive == node ? e.negative : e.positive
_orientation(e, p) = e.positive == p ? 1.0 : -1.0
_merged_name(s::_TopologyState, first::NetlistElement) =
    endswith(first.name, "#m") ? first.name : _fresh_name(s, first.name * "#m")

# ---------------------------------------------------------------- 0 V shorts

function _uf_root(parent::Dict{String,String}, x::String)
    root = x
    while parent[root] != root
        root = parent[root]
    end
    while parent[x] != root
        parent[x], x = root, parent[x]
    end
    return root
end

function _merge_shorts!(s::_TopologyState, order::Dict{String,Int})
    candidates = [k for (k, e) in enumerate(s.elements) if _is_short(e) && e.reducible &&
        !(e.name in s.keep_elements) && !(e.name in s.controls)]
    isempty(candidates) && return
    parent = Dict{String,String}(node => node for node in keys(s.adjacency))
    pinned_root = Dict{String,Bool}(node => node in s.pinned for node in keys(s.adjacency))
    # Elements other than removable R/C touching each supernode: a merge that
    # puts two terminals of one of them into the same supernode would turn it
    # into a self-loop (inductor/source loop) and is refused.
    touching = Dict{String,Set{Int}}(node => Set{Int}() for node in keys(s.adjacency))
    for (k, e) in enumerate(s.elements)
        e.kind in (:R, :C) && _mergeable(s, k) && continue
        for node in _element_nodes(e)
            push!(touching[node], k)
        end
    end
    tree = Int[]
    for k in candidates
        e = s.elements[k]
        a, b = _uf_root(parent, e.positive), _uf_root(parent, e.negative)
        a == b && continue
        pinned_root[a] && pinned_root[b] && continue
        small, large = length(touching[a]) <= length(touching[b]) ? (a, b) : (b, a)
        any(j -> j != k && j in touching[large], touching[small]) && continue
        parent[small] = large
        pinned_root[large] |= pinned_root[small]
        union!(touching[large], touching[small])
        delete!(touching[large], k)
        push!(tree, k)
    end
    _apply_short_trees!(s, tree, parent, order)
end

function _apply_short_trees!(s::_TopologyState, tree, parent, order)
    isempty(tree) && return
    groups = Dict{String,Vector{Int}}()
    for k in tree
        push!(get!(Vector{Int}, groups, _uf_root(parent, s.elements[k].positive)), k)
    end
    rename = Dict{String,String}()
    for root in sort!(collect(keys(groups)))
        shorts = groups[root]
        inshorts = Set(shorts)
        nodes = unique(vcat([s.elements[k].positive for k in shorts], [s.elements[k].negative for k in shorts]))
        pins = filter(in(s.pinned), nodes)
        representative = isempty(pins) ? nodes[argmin([order[n] for n in nodes])] : only(pins)
        adjacency = Dict{String,Vector{Int}}(n => Int[] for n in nodes)
        for k in shorts
            push!(adjacency[s.elements[k].positive], k)
            push!(adjacency[s.elements[k].negative], k)
        end
        parent_edge = Dict{String,Int}(representative => 0)
        visit, sequence = [representative], String[]
        while !isempty(visit)
            node = pop!(visit)
            push!(sequence, node)
            for k in adjacency[node]
                child = _other_node(s.elements[k], node)
                haskey(parent_edge, child) && continue
                parent_edge[child] = k
                push!(visit, child)
            end
        end
        # Cutting a tree short splits the supernode; KCL over the side away from
        # the representative gives the short's current.
        subtree = Dict{String,Vector{String}}(n => [n] for n in nodes)
        for node in Iterators.reverse(sequence)
            node == representative && continue
            k = parent_edge[node]
            members = Set(subtree[node])
            terms = Tuple{String,Float64}[]
            for member in subtree[node], j in sort!(collect(s.adjacency[member]))
                j in inshorts && continue
                e = s.elements[j]
                inside = (e.positive in members, e.negative in members)
                inside[1] && inside[2] && continue
                push!(terms, (e.name, inside[1] ? 1.0 : -1.0))
            end
            short = s.elements[k]
            s.recipes[short.name] = _CurrentRecipe(:kcl, "", short.positive in members ? -1.0 : 1.0, terms)
            append!(subtree[_other_node(short, node)], subtree[node])
            push!(s.steps, _NodeStep(node, [representative], [1.0]))
            rename[node] = representative
        end
        for k in shorts
            _remove_element!(s, k)
            pop!(s.holders, s.elements[k].name, nothing)
            s.counts[:merged_shorts] += 1
        end
    end
    for old in sort!(collect(keys(rename)))
        for k in sort!(collect(s.adjacency[old]))
            e = s.elements[k]
            p, n = get(rename, e.positive, e.positive), get(rename, e.negative, e.negative)
            _remove_element!(s, k)
            if p == n
                # R/C across merged shorts: zero voltage, zero current.
                e.kind == :C && _settle!(s, e.name, :zero)
                continue
            end
            _add_element!(s, k, NetlistElement(e.name, e.kind, p, n; value=e.value,
                dc=e.dc, ac=e.ac, waveform=e.waveform, reducible=e.reducible))
        end
        delete!(s.adjacency, old)
    end
end

# ------------------------------------------------------- series/parallel/dangling

function _merge_parallel!(s::_TopologyState, node::String, pending)
    groups = Dict{Tuple{Symbol,String},Vector{Int}}()
    for k in s.adjacency[node]
        _mergeable(s, k) || continue
        e = s.elements[k]
        push!(get!(Vector{Int}, groups, (e.kind, _other_node(e, node))), k)
    end
    for key in sort!(collect(keys(groups)))
        kind, other = key
        members = sort!(groups[key])
        length(members) < 2 && continue
        old = [s.elements[k] for k in members]
        first = old[1]
        p, n = first.positive, first.negative
        value = kind == :C ? sum(e.value for e in old) : inv(sum(inv(e.value) for e in old))
        isfinite(value) && value > 0 || continue
        name = _merged_name(s, first)
        foreach(k -> _remove_element!(s, k), members)
        _add_element!(s, members[1], NetlistElement(name, kind, p, n; value))
        if kind != :R
            for e in old
                share = kind == :C ? e.value / value : value / e.value
                _redirect!(s, e.name, name, share * _orientation(e, p))
            end
        end
        s.counts[:parallel] += length(members) - 1
        push!(pending, other)
    end
end

function _merge_series_or_dangling!(s::_TopologyState, node::String, pending)
    node in s.pinned && return
    incident = sort!(collect(s.adjacency[node]))
    if length(incident) == 1
        k = only(incident)
        _mergeable(s, k) || return
        e = s.elements[k]
        other = _other_node(e, node)
        _remove_element!(s, k)
        delete!(s.adjacency, node)
        e.kind == :R || _settle!(s, e.name, :zero)
        push!(s.steps, _NodeStep(node, [other], [1.0]))
        s.counts[:dangling] += 1
        push!(pending, other)
    elseif length(incident) == 2
        k1, k2 = incident
        all(k -> _mergeable(s, k) && s.elements[k].kind == :R, incident) || return
        e1, e2 = s.elements[k1], s.elements[k2]
        a, b = _other_node(e1, node), _other_node(e2, node)
        a == b && return
        total = e1.value + e2.value
        isfinite(total) || return
        _remove_element!(s, k1)
        _remove_element!(s, k2)
        delete!(s.adjacency, node)
        _add_element!(s, k1, NetlistElement(_merged_name(s, e1), :R, a, b; value=total))
        push!(s.steps, _NodeStep(node, [a, b], [e2.value / total, e1.value / total]))
        s.counts[:series_resistors] += 1
        push!(pending, a, b)
    end
end

function _local_passes!(s::_TopologyState)
    work = sort!(collect(keys(s.adjacency)); rev=true)
    queued = Set(work)
    pending = String[]
    while !isempty(work)
        node = pop!(work)
        delete!(queued, node)
        haskey(s.adjacency, node) || continue
        empty!(pending)
        _merge_parallel!(s, node, pending)
        haskey(s.adjacency, node) && _merge_series_or_dangling!(s, node, pending)
        for other in pending
            haskey(s.adjacency, other) && !(other in queued) && (push!(work, other); push!(queued, other))
        end
    end
end

"""Remove connected components without ground, sources, pinned nodes or retained elements."""
function _remove_floating!(s::_TopologyState)
    seen = Set{String}()
    for start in sort!(collect(keys(s.adjacency)))
        start in seen && continue
        component, elements = String[], Set{Int}()
        stack = [start]
        push!(seen, start)
        while !isempty(stack)
            node = pop!(stack)
            push!(component, node)
            for k in s.adjacency[node]
                push!(elements, k)
                for other in _element_nodes(s.elements[k])
                    other in seen || (push!(seen, other); push!(stack, other))
                end
            end
        end
        any(in(s.pinned), component) && continue
        all(k -> _mergeable(s, k), elements) || continue
        for k in sort!(collect(elements))
            e = s.elements[k]
            _remove_element!(s, k)
            _settle!(s, e.name, :undetermined)
            s.counts[:floating_elements] += 1
        end
        for node in component
            delete!(s.adjacency, node)
            push!(s.undetermined, node)
        end
        push!(s.floating, sort!(component))
    end
end

# -------------------------------------------------- resistive static condensation

function _heap_push!(heap::Vector{Tuple{Int,Int,String}}, item)
    push!(heap, item)
    i = length(heap)
    while i > 1
        p = i >> 1
        heap[p] <= heap[i] && break
        heap[p], heap[i] = heap[i], heap[p]
        i = p
    end
end

function _heap_pop!(heap::Vector{Tuple{Int,Int,String}})
    top = heap[1]
    last = pop!(heap)
    if !isempty(heap)
        heap[1] = last
        i, n = 1, length(heap)
        while true
            l, r, m = 2i, 2i + 1, i
            l <= n && heap[l] < heap[m] && (m = l)
            r <= n && heap[r] < heap[m] && (m = r)
            m == i && break
            heap[m], heap[i] = heap[i], heap[m]
            i = m
        end
    end
    return top
end

"""Unpinned node with only mergeable resistors attached (no C/L/source/device/probe)."""
function _resistive_internal(s::_TopologyState, node::String)
    node in s.pinned && return false
    incident = s.adjacency[node]
    isempty(incident) && return false
    return all(k -> s.elements[k].kind == :R && _mergeable(s, k), incident)
end

function _neighbor_conductances(s::_TopologyState, node::String)
    g = Dict{String,Float64}()
    for k in s.adjacency[node]
        e = s.elements[k]
        other = _other_node(e, node)
        g[other] = get(g, other, 0.0) + inv(e.value)
    end
    return g
end

"""
Exact Gaussian elimination (star-mesh transform) of internal resistive nodes in
minimum-degree order. Eliminating a node with neighbor conductances `g_i`
(`G = Σg_i`) adds `g_i*g_j/G > 0` between every neighbor pair, so the Schur
complement stays a resistor network computed only from positive products
(no cancellation). A node is skipped when its degree exceeds `max_degree` or
the resistor count would exceed `(1 + fill_budget)` times the count before
condensation.
"""
function _condense!(s::_TopologyState, max_degree::Int, fill_budget::Float64)
    resistors = count(k -> s.alive[k] && s.elements[k].kind == :R, eachindex(s.elements))
    limit = floor(Int, (1 + fill_budget) * resistors)
    heap = Tuple{Int,Int,String}[]
    serial = 0
    for node in sort!(collect(keys(s.adjacency)))
        _resistive_internal(s, node) || continue
        _heap_push!(heap, (length(_neighbor_conductances(s, node)), serial += 1, node))
    end
    synthetic = Dict{Tuple{String,String},Int}()
    while !isempty(heap)
        degree, _, node = _heap_pop!(heap)
        haskey(s.adjacency, node) && _resistive_internal(s, node) || continue
        g = _neighbor_conductances(s, node)
        if length(g) != degree
            _heap_push!(heap, (length(g), serial += 1, node))
            continue
        end
        degree <= max_degree || continue
        neighbors = sort!(collect(keys(g)))
        pairs = [(neighbors[i], neighbors[j]) for i in eachindex(neighbors) for j in i+1:length(neighbors)]
        incident = collect(s.adjacency[node])
        fresh = count(p -> !(haskey(synthetic, p) && s.alive[synthetic[p]]), pairs)
        resistors - length(incident) + fresh <= limit || continue
        total = sum(g[n] for n in neighbors)
        foreach(k -> _remove_element!(s, k), incident)
        resistors -= length(incident)
        delete!(s.adjacency, node)
        push!(s.steps, _NodeStep(node, neighbors, [g[n] / total for n in neighbors]))
        for (a, b) in pairs
            conductance = g[a] * g[b] / total
            value = inv(conductance)
            conductance > 0 && isfinite(value) || continue
            if haskey(synthetic, (a, b)) && s.alive[synthetic[(a, b)]]
                k = synthetic[(a, b)]
                old = s.elements[k]
                _remove_element!(s, k)
                _add_element!(s, k, NetlistElement(old.name, :R, a, b;
                    value=inv(inv(old.value) + conductance)))
            else
                synthetic[(a, b)] = _add_element!(s, length(s.elements) + 1,
                    NetlistElement(_fresh_name(s, "rschur"), :R, a, b; value))
                resistors += 1
                s.counts[:schur_resistors] += 1
            end
        end
        s.counts[:condensed_nodes] += 1
        for n in neighbors
            n != "0" && haskey(s.adjacency, n) && _resistive_internal(s, n) &&
                _heap_push!(heap, (length(_neighbor_conductances(s, n)), serial += 1, n))
        end
    end
end

# ------------------------------------------------------------------ public API

"""
    simplify_netlist(netlist; keep=String[], condense=false, max_degree=8,
                     fill_budget=0.5) -> (netlist′, map::SimplificationMap)

Exact, lossless topology preprocessing. Every pass is an algebraic identity of
the MNA equations (floating-point rounding is the only difference):

1. Merge the two nodes of each unexcited V source (`dc = ac = 0`, no nonzero
   waveform) used as an ideal short/ammeter, unless the merge would join two
   pinned nodes, close a loop of shorts, turn an inductor/source/opaque or kept
   element into a self-loop, or the source is a control of an F/H element.
   R/C elements left across a merged short carry zero current and are removed.
2. Collapse series resistors through unpinned internal nodes with exactly two
   resistor connections; merge parallel R/C/L of the same kind (inductors named
   by a K coupling are never merged); remove dangling R/C/L branches.
3. Remove source-free floating subgraphs (no ground, source, pinned node or
   retained element). They make the original MNA singular; they are reported in
   `map.report.floating` and their observables are undetermined.
4. With `condense=true`: exact static condensation of internal nodes touched
   only by resistors (Schur complement by star-mesh elimination, minimum-degree
   order, fill budget). The Schur complement of a resistive Laplacian is a
   Laplacian with nonpositive off-diagonals, emitted as positive resistors
   `rschur*` (exact zeros dropped), so the result is an ordinary `Netlist`.

Pinned nodes are never removed: ground, `keep` entries naming nodes, netlist
port nodes, terminals and control nodes of elements of other kinds, and nodes
of `reducible=false` elements. `keep` entries naming elements are never merged.
Elements of unknown kind are copied unchanged. Merged elements are named
`<first>#m`. Waveform overrides and initial-storage dictionaries refer to the
simplified netlist; removed names are rejected there.

[`reconstruct`](@ref)`(map, result)` recovers every original node voltage and
element current from a result of the simplified netlist.

Merging parallel inductors is exact for AC (f > 0) and for transients without
an initial circulating loop current; such a loop makes the original DC
operating point singular (indeterminate) while the merged circuit has one.
"""
function simplify_netlist(netlist::Netlist; keep=String[], condense::Bool=false,
                          max_degree::Integer=8, fill_budget::Real=0.5,
                          strict_keep::Bool=true)
    max_degree >= 1 || throw(ArgumentError("max_degree must be positive"))
    budget = Float64(fill_budget)
    isfinite(budget) && budget >= 0 || throw(ArgumentError("fill_budget must be finite and nonnegative"))
    elements = copy(netlist.elements)
    nodes = String[]
    order = Dict{String,Int}()
    for e in elements, node in _element_nodes(e)
        haskey(order, node) || (push!(nodes, node); order[node] = length(nodes))
    end
    names = Set(e.name for e in elements)
    keep_nodes, keep_elements = Set{String}(), Set{String}()
    for entry in keep
        token = lowercase(string(entry))
        node = _node_name(token)
        found = false
        haskey(order, node) && (push!(keep_nodes, node); found = true)
        token in names && (push!(keep_elements, token); found = true)
        found || !strict_keep ||
            throw(ArgumentError("keep entry '$entry' is neither a node nor an element of the netlist"))
    end
    pinned = union(Set(["0"]), keep_nodes)
    for port in netlist.ports
        push!(pinned, port.positive, port.negative)
    end
    for e in elements
        _is_primitive(e) && e.reducible || union!(pinned, _element_nodes(e))
    end
    controls, coupled = _referenced_names(elements)
    s = _topology_state(elements, pinned, keep_elements, coupled, controls)
    _merge_shorts!(s, order)
    _remove_floating!(s)
    _local_passes!(s)
    if condense
        _condense!(s, Int(max_degree), budget)
        _local_passes!(s)
    end
    survivors = [s.elements[k] for k in eachindex(s.elements) if s.alive[k]]
    isempty(survivors) &&
        throw(ArgumentError("simplification removed every element: the netlist has no source-driven or pinned connected part"))
    simplified = Netlist(survivors; ports=netlist.ports, title=netlist.title)
    # Voltages of nodes recovered from undetermined nodes are undetermined too.
    undetermined = copy(s.undetermined)
    for step in Iterators.reverse(s.steps)
        any(in(undetermined), step.sources) && push!(undetermined, step.node)
    end
    recipes = s.recipes
    for e in netlist.elements
        haskey(recipes, e.name) && continue
        if e.kind == :R
            recipes[e.name] = any(in(undetermined), (e.positive, e.negative)) ?
                _CurrentRecipe(:undetermined) : _CurrentRecipe(:resistor)
        else
            target, factor = s.alias[e.name]
            recipes[e.name] = _CurrentRecipe(:alias, target, factor)
        end
    end
    remaining = Set{String}()
    for e in survivors, node in _element_nodes(e)
        node == "0" || push!(remaining, node)
    end
    report = (; original_elements=length(netlist.elements), simplified_elements=length(survivors),
        original_nodes=count(!=("0"), nodes), simplified_nodes=length(remaining),
        merged_shorts=s.counts[:merged_shorts], series_resistors=s.counts[:series_resistors],
        parallel=s.counts[:parallel], dangling=s.counts[:dangling],
        floating=copy(s.floating), floating_elements=s.counts[:floating_elements],
        condensed_nodes=s.counts[:condensed_nodes], schur_resistors=s.counts[:schur_resistors],
        exact=true)
    map = SimplificationMap(netlist, simplified, s.steps, recipes, undetermined,
        sort!(collect(keep_nodes)), report)
    return simplified, map
end

# ---------------------------------------------------------------- reconstruct

"""
Original-netlist observables recovered by [`reconstruct`](@ref).
`node_voltage(r, p, n="0")` and `branch_current(r, name)` accept every original
node and element; `r.result` is the simplified-circuit result and samples
follow its axis (frequencies or times).
"""
struct ReconstructedResult{T,R}
    map::SimplificationMap
    result::R
    voltages::Dict{String,Vector{T}}
    currents::Dict{String,Vector{T}}
end

_result_voltages(result, nodes) = Dict(node => node_voltage(result, node) for node in nodes)

function _rows_voltages(circuit_nodes, state, nodes)
    lookup = _node_lookup(circuit_nodes)
    return Dict(node => Vector(state[lookup[node], :]) for node in nodes if haskey(lookup, node))
end
_result_voltages(r::CircuitResult, nodes) = _rows_voltages(r.circuit.nodes, r.state, nodes)
_result_voltages(r::TransientResult, nodes) = _rows_voltages(r.circuit.nodes, r.state, nodes)

_result_rows(r::Union{CircuitResult,TransientResult}) =
    Dict(name => length(r.circuit.nodes) + k for (k, name) in enumerate(r.circuit.branches))
_result_rows(r) = Dict{String,Int}()

# Same formulas as `branch_current(::CircuitResult, name)` without its O(n) lookup.
function _result_current(r::CircuitResult, element::NetlistElement, rows, voltage)
    kind = element.kind
    kind in (:L, :V) && return Vector(r.state[rows[element.name], :])
    kind == :R && return voltage(element) ./ element.value
    kind == :C && return (2pi * im .* r.frequency.hz .* element.value) .* voltage(element)
    kind == :I && return copy(r.sources[element.name])
    return branch_current(r, element.name)
end
_result_current(r::TransientResult, element::NetlistElement, rows, voltage) =
    haskey(r.currents, element.name) ? copy(r.currents[element.name]) : branch_current(r, element.name)
_result_current(r, element::NetlistElement, rows, voltage) = branch_current(r, element.name)

"""
    reconstruct(map::SimplificationMap, result) -> ReconstructedResult

Recover every original node voltage and element current from `result`, an
analysis result of `map.simplified` supporting `node_voltage(result, node)` and
`branch_current(result, name)` (DC/AC `CircuitResult`, `TransientResult`,
nonlinear results). Removed voltages are exact linear combinations of retained
ones (shorts, divider weights, star-mesh weights); merged C/L currents are exact
shares; merged 0 V source currents follow from KCL. Observables of removed
floating subgraphs are undetermined in the original circuit and raise
`ArgumentError` when requested.
"""
function reconstruct(map::SimplificationMap, result)
    nodes = Set{String}()
    for e in map.simplified.elements, node in _element_nodes(e)
        node == "0" || push!(nodes, node)
    end
    voltages = _result_voltages(result, nodes)
    length(voltages) == length(nodes) && !isempty(voltages) ||
        throw(ArgumentError("result does not provide every node voltage of the simplified netlist"))
    template = first(values(voltages))
    T, count = eltype(template), length(template)
    zero_vector = zeros(T, count)
    get_voltage(node) = node == "0" ? zero_vector : voltages[node]
    for step in Iterators.reverse(map.steps)
        step.node in map.undetermined && continue
        v = zeros(T, count)
        for (node, w) in zip(step.sources, step.weights)
            v .+= w .* get_voltage(node)
        end
        voltages[step.node] = v
    end
    branch_voltage(e) = get_voltage(e.positive) .- get_voltage(e.negative)
    rows = _result_rows(result)
    final = Dict(e.name => e for e in map.simplified.elements)
    direct = Dict{String,Vector{T}}()
    final_current(name) = get!(() -> Vector{T}(_result_current(result, final[name], rows, branch_voltage)),
        direct, name)
    original = Dict(e.name => e for e in map.original.elements)
    currents = Dict{String,Vector{T}}()
    function current(name)
        haskey(currents, name) && return currents[name]
        recipe = map.currents[name]
        e = original[name]
        value = if recipe.kind == :resistor
            branch_voltage(e) ./ e.value
        elseif recipe.kind == :alias
            recipe.factor == 0 ? zeros(T, count) : recipe.factor .* final_current(recipe.target)
        elseif recipe.kind == :kcl
            total = zeros(T, count)
            for (term, sign) in recipe.terms
                total .+= sign .* current(term)
            end
            recipe.factor .* total
        else
            zeros(T, count)
        end
        currents[name] = value
        return value
    end
    for e in map.original.elements
        map.currents[e.name].kind == :undetermined || current(e.name)
    end
    return ReconstructedResult{T,typeof(result)}(map, result, voltages, currents)
end

function _reconstructed_voltage(r::ReconstructedResult, node)
    node == "0" && return nothing
    node in r.map.undetermined &&
        throw(ArgumentError("node '$node' belongs to a removed source-free floating subgraph; its voltage is undetermined in the original circuit"))
    haskey(r.voltages, node) || throw(ArgumentError("unknown circuit node '$node'"))
    return r.voltages[node]
end

function node_voltage(r::ReconstructedResult{T}, positive, negative="0") where T
    a = _reconstructed_voltage(r, _node_name(positive))
    b = _reconstructed_voltage(r, _node_name(negative))
    a === nothing && b === nothing && return zeros(T, length(first(values(r.voltages))))
    a === nothing && return -b
    b === nothing && return copy(a)
    return a .- b
end

function branch_current(r::ReconstructedResult, name)
    key = lowercase(string(name))
    haskey(r.map.currents, key) || throw(ArgumentError("unknown circuit element '$name'"))
    r.map.currents[key].kind == :undetermined &&
        throw(ArgumentError("element '$key' belongs to a removed source-free floating subgraph; its current is undetermined in the original circuit"))
    return copy(r.currents[key])
end

"""Every node an instance binds (ports and, when present, N-terminal bindings)."""
function _instance_nodes(m)
    nodes = String[]
    for port in m.ports
        push!(nodes, port.positive, port.negative)
    end
    if hasproperty(m, :terminals)
        for node in getproperty(m, :terminals)
            node isa AbstractString && push!(nodes, _node_name(node))
        end
    end
    return nodes
end

"""`ModelAssembly` whose base netlist is simplified exactly, pinning instance terminals."""
function _simplified_assembly(assembly::ModelAssembly, keep)
    assembly.base === nothing && return assembly
    terminals = reduce(vcat, (_instance_nodes(m) for m in assembly.instances); init=String[])
    for b in assembly.linear_blocks, pair in b.terminals
        append!(terminals, pair)
    end
    known = Set(terminals)
    for e in assembly.base.elements
        push!(known, e.name)
        union!(known, _element_nodes(e))
    end
    requested = [lowercase(string(k)) for k in keep]
    unknown = [k for k in requested if !(k in known || _node_name(k) in known)]
    isempty(unknown) || throw(ArgumentError("keep entries $unknown are not nodes or elements of the assembly"))
    base, _ = simplify_netlist(assembly.base; keep=unique(vcat(requested, terminals)), strict_keep=false)
    return ModelAssembly(assembly.registry, base; instances=vcat(assembly.instances, assembly.linear_blocks))
end
