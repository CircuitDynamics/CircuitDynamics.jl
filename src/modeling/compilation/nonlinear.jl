export compile_nonlinear

_nl_scale(unit) = unit == :volt ? 1e-3 : unit == :ampere ? 1e-6 : 1.0

struct _NLTriplets
    I::Vector{Int}
    J::Vector{Int}
    V::Vector{Float64}
end
_NLTriplets() = _NLTriplets(Int[], Int[], Float64[])
function _nl_push!(t::_NLTriplets, i::Int, j::Int, v::Float64)
    push!(t.I, i); push!(t.J, j); push!(t.V, v)
    return t
end
_nl_sparse(t::_NLTriplets, m, n) = sparse(t.I, t.J, t.V, m, n)

function _nl_node_index(index::Dict{String,Int}, node::AbstractString)
    node == "0" && return 0
    i = get(index, node, 0)
    i == 0 && throw(ArgumentError("unknown circuit node '$node'"))
    return i
end

# Signed incidence entries (index, ±1) of a two-terminal branch; ground omitted.
function _nl_incidence_entries(index, positive, negative)
    p, m = _nl_node_index(index, positive), _nl_node_index(index, negative)
    return ((p, 1.0), (m, -1.0))
end

"""
O(elements) sparse R/L/C/V/I stamps with exactly the node/branch ordering and
stamps of `compile_netlist`. Netlists with other element kinds fall back to
`compile_netlist` (converted to sparse), so new primitives stay consistent.
"""
function _nl_primitive(netlist::Netlist)
    elements = netlist.elements
    any(e -> e.value isa ForwardDiff.Dual || e.dc isa ForwardDiff.Dual, elements) &&
        throw(ArgumentError("nonlinear compilation of differentiable primitive parameters is unsupported; " *
            "use TerminalDevice parameters or evaluate dual states on a fixed compiled circuit"))
    if !all(e -> e.kind in (:R, :L, :C, :V, :I), elements)
        primitive = compile_netlist(netlist)
        return (; nodes=copy(primitive.nodes), branches=copy(primitive.branches),
            K=sparse(primitive.K), E=sparse(primitive.E), sources=primitive.source_stamps)
    end
    nodes = String[]
    index = Dict{String,Int}()
    for e in elements, node in (e.positive, e.negative)
        node == "0" || haskey(index, node) || (push!(nodes, node); index[node] = length(nodes))
    end
    branches = [e.name for e in elements if e.kind in (:L, :V)]
    nn = length(nodes)
    m = nn+length(branches)
    K, E = _NLTriplets(), _NLTriplets()
    sources = Dict{String,Vector{Float64}}()
    branch = 0
    for e in elements
        a = _nl_incidence_entries(index, e.positive, e.negative)
        if e.kind in (:R, :C)
            target = e.kind == :R ? K : E
            for (i, si) in a, (j, sj) in a
                i == 0 || j == 0 || _nl_push!(target, i, j, e.kind == :R ? (si*sj)/e.value : e.value*(si*sj))
            end
        elseif e.kind in (:L, :V)
            branch += 1
            row = nn+branch
            for (i, si) in a
                i == 0 && continue
                _nl_push!(K, i, row, si); _nl_push!(K, row, i, si)
            end
            if e.kind == :L
                _nl_push!(E, row, row, -e.value)
            else
                stamp = zeros(m); stamp[row] = 1
                sources[e.name] = stamp
            end
        else
            stamp = zeros(m)
            for (i, si) in a
                i == 0 || (stamp[i] -= si)
            end
            sources[e.name] = stamp
        end
    end
    Ks, Es = _nl_sparse(K, m, m), _nl_sparse(E, m, m)
    all(isfinite, nonzeros(Ks)) && all(isfinite, nonzeros(Es)) ||
        throw(ArgumentError("circuit stamps exceed Float64 range"))
    return (; nodes, branches, K=Ks, E=Es, sources)
end

# Local-coordinate map of one device as `transpose(n×ncoord CSC)`: O(entries)
# storage and construction, independent of the global dimension `n`.
function _nl_block_map(t::_NLTriplets, ncoord::Int, n::Int)
    order = sortperm(collect(zip(t.I, t.J)))
    colptr, rowval, nzval = ones(Int, ncoord+1), Int[], Float64[]
    for k in order
        j, i, v = t.I[k], t.J[k], t.V[k]
        if !isempty(rowval) && colptr[j] <= length(rowval) && last(rowval) == i
            nzval[end] += v
        else
            push!(rowval, i); push!(nzval, v)
        end
        colptr[j+1:end] .= length(rowval)+1
    end
    return transpose(SparseMatrixCSC(n, ncoord, colptr, rowval, nzval))
end

function _nl_nzindex(A::SparseMatrixCSC, i::Int, j::Int)
    rv = rowvals(A)
    lo, hi = A.colptr[j], A.colptr[j+1]-1
    k = searchsortedfirst(view(rv, lo:hi), i)+lo-1
    k <= hi && rv[k] == i || throw(ArgumentError("entry ($i,$j) is outside the Jacobian pattern"))
    return k
end

function _nl_scatter(pattern::SparseMatrixCSC, A::SparseMatrixCSC)
    values = zeros(nnz(pattern))
    rv, nz = rowvals(A), nonzeros(A)
    for j in 1:size(A, 2), k in nzrange(A, j)
        values[_nl_nzindex(pattern, rv[k], j)] += nz[k]
    end
    return values
end


"""
Compile the fixed union Jacobian pattern (E, K, every non-affine device
footprint and the full diagonal), scatter E/K onto it, and group devices by
concrete model type for specialized, allocation-free evaluation.
"""
function _nl_terminal_group(models::Vector{M}, ::Val{L}, ids, devices, pattern) where {M,L}
    rows, cols, stamp, charged = Int[], Int[], Int[], Bool[]
    for id in ids
        b = devices[id]
        append!(rows, b.rows); append!(cols, b.cols)
        for j in 1:L, i in 1:L
            r, c = b.rows[i], b.cols[j]
            push!(stamp, r == 0 || c == 0 ? 0 : _nl_nzindex(pattern, r, c))
        end
        push!(charged, _nl_evaluated_charges(b.instance.implementation))
    end
    sptr, sk, ss, rptr, rk, rr = [1], Int[], Int[], [1], Int[], Int[]
    for d in eachindex(ids)
        for k in 1:L*L
            s = stamp[(d-1)*L*L+k]
            s == 0 || (push!(sk, k); push!(ss, s))
        end
        push!(sptr, length(sk)+1)
        for i in 1:L
            r = rows[(d-1)*L+i]
            r == 0 || (push!(rk, i); push!(rr, r))
        end
        push!(rptr, length(rk)+1)
    end
    return _TerminalGroup{M,L}(models, collect(Int, ids), rows, cols, stamp, charged, sptr, sk, ss, rptr, rk, rr)
end

function _nl_assembly(K, E, n, index_check, devices=_TerminalBlock[])
    PI, PJ = Int[], Int[]
    for A in (E, K), j in 1:n, k in nzrange(A, j)
        push!(PI, rowvals(A)[k]); push!(PJ, j)
    end
    append!(PI, 1:n); append!(PJ, 1:n)
    torder = Any[]
    tmembers = Dict{Any,Vector{Int}}()
    for (id, b) in enumerate(devices)
        # Linear devices live in the constant E/K (already in the pattern).
        _is_linear_device(b.instance.implementation) && continue
        for r in b.rows, c in b.cols
            r == 0 || c == 0 || (push!(PI, r); push!(PJ, c))
        end
        key = typeof(b.instance.implementation)
        haskey(tmembers, key) || (push!(torder, key); tmembers[key] = Int[])
        push!(tmembers[key], id)
    end
    pattern = sparse(PI, PJ, zeros(length(PI)), n, n)
    # The groups are stored type-erased: collecting them into `Any` and querying
    # each behind its own method compiles no generic collection code per
    # combination of device types.
    tgroups = Any[]
    limiting, scalar = false, Float64
    for M in torder
        ids = tmembers[M]
        g = _nl_terminal_group(_nl_group_models(M, ids, devices), Val(length(devices[first(ids)].cols)), ids,
            devices, pattern)
        push!(tgroups, g)
        limiting |= _nl_group_limiting(g)
        scalar = _nl_group_scalar(g, scalar)
    end
    return _NonlinearAssembly(pattern, _nl_scatter(pattern, E), _nl_scatter(pattern, K),
        tgroups, limiting, index_check, scalar)
end

function _nl_group_models(::Type{M}, ids, devices) where {M}
    models = Vector{M}(undef, length(ids))
    for (k, id) in enumerate(ids)
        models[k] = devices[id].instance.implementation
    end
    return models
end
function _nl_group_limiting(g)
    for m in g.models
        m.limiter === nothing || return true
    end
    return false
end
function _nl_group_scalar(g, scalar)
    for m in g.models
        scalar = _terminal_scalar_type(m, scalar)
    end
    return scalar
end

# Whether a device's charges are evaluated per iteration (stored and not folded).
_nl_evaluated_charges(m::TerminalDevice) = size(m.storage, 1) > 0 && !_fold_charges(_linear_device_stamps(m))
_nl_evaluated_charges(m) = false

"""
Algebraic rows whose index-1 property is state dependent. A left-null vector of
`dq(0)` that has no support on rows of non-affine storage devices annihilates
`dq(x)` for every state, because only those rows change with `x`; it is proven
here once. The remaining rows (and any row failing the check numerically at the
compile point) are re-checked by `nonlinear_values`.
"""
function _nl_index_rows(algebraic, dq0, blocks, n, devices=_TerminalBlock[])
    flagged = falses(size(algebraic, 1))
    devicerow = falses(n)
    for b in blocks
        model = b.instance.implementation
        _is_affine_current_charge(model) || isempty(model.storage_indices) || (devicerow[b.rows] .= true)
    end
    for b in devices
        _nl_evaluated_charges(b.instance.implementation) || continue
        for r in b.rows
            r == 0 || (devicerow[r] = true)
        end
    end
    rv = rowvals(algebraic)
    for i in 1:n
        devicerow[i] || continue
        for k in nzrange(algebraic, i)
            flagged[rv[k]] = true
        end
    end
    if size(algebraic, 1) > 0
        P, C = algebraic*dq0, abs.(algebraic)*abs.(dq0)
        tolerance = 256eps()*max(n, 1)
        for j in 1:n, k in nzrange(P, j)
            r = rowvals(P)[k]
            flagged[r] && continue
            abs(nonzeros(P)[k]) <= tolerance*C[r, j] || (flagged[r] = true)
        end
    end
    return algebraic[findall(flagged), :]
end

"""
Insert the reserved exact-time source `v#time` (node `#time`, waveform `t -> t`,
DC value 0) when a device binds `#time`; elements may not otherwise use the
reserved node.
"""
function _nl_time_source!(elements, terminal)
    canonical(e) = e.name == _TIME_SOURCE && e.kind == :V && e.positive == _TIME_NODE &&
        e.negative == "0" && e.waveform isa _TimeWaveform && iszero(e.dc) && iszero(e.ac)
    present = false
    for e in elements
        uses = _TIME_NODE in (e.positive, e.negative, e.control_positive, e.control_negative) ||
            e.name == _TIME_SOURCE
        uses || continue
        canonical(e) || throw(ArgumentError("node $(_TIME_NODE) and element $(_TIME_SOURCE) are reserved " *
            "for the exact simulation time (element $(e.name))"))
        present = true
    end
    if !present && any(m -> _TIME_NODE in m.terminals, terminal)
        push!(elements, NetlistElement(_TIME_SOURCE, :V, _TIME_NODE, "0"; dc=0, waveform=_TimeWaveform()))
    end
    return elements
end

function _nl_sensed_branch(names::Dict{String,Int}, binding::AbstractString, instance)
    element = binding[length(_BRANCH_SENSE)+1:end]
    k = get(names, "i:$element", 0)
    k == 0 && throw(ArgumentError("device $instance senses I($element), but no branch-current unknown " *
        "i:$element exists (I(...) supports V, L, E and H elements and constitutive branches)"))
    return k
end

"""
Compile catalog constitutive branches, flattened passive meta models and an
actual R/L/C/V/I netlist. Linear RF wave blocks, events and input-storage mixing
are rejected; no artificial grounding or replacement sources are inserted.
Assembly is sparse throughout (`O(nnz log nnz)` plus the storage split).
"""
compile_nonlinear(assembly::ModelAssembly) = _compile_nonlinear(assembly, false)

# Owned copies of the assembly instances (definition/realization snapshots shared
# through one memo); primitive-only meta instances are lowered into `elements`
# while their data is at hand. `fast` is false when some meta instance needs the
# general flattening path.
function _nl_owned_instances!(elements, sources, native_multiports::Bool)
    memo = _SnapshotMemo()
    flattener = _MetaFlattener()
    fast = true
    instances = Vector{ModelInstance}(undef, length(sources))
    for (k, m) in enumerate(sources)
        # RF catalog multiports (power-wave state space) are lowered through their
        # exact admittance-form LinearStateSpaceBlock.
        instance = m.implementation isa RealMultiport && !native_multiports ? state_space_instance(m) :
            _copy_model_instance(m, memo)
        instances[k] = instance
        fast && instance.implementation isa MetaComponent &&
            (fast = _flatten_meta_fast!(elements, flattener, instance))
    end
    return instances, fast
end

function _nl_instances_of(instances::Vector{ModelInstance}, ::Type{T}) where {T}
    selected = Vector{ModelInstance}(undef, count(m -> m.implementation isa T, instances))
    k = 0
    for m in instances
        m.implementation isa T && (selected[k += 1] = m)
    end
    return selected
end

# Primitive R/L/C/V/I stamps placed in the assembled unknown ordering (behind a
# function barrier: `primitive` is not inferred where it is built).
function _nl_stamp_primitive!(K, E, sources, primitive, nn, nb, n)
    np = length(primitive.nodes)
    ix = vcat(1:np, nn .+ (1:nb))
    for (A, T) in ((primitive.K, K), (primitive.E, E)), j in axes(A, 2), k in nzrange(A, j)
        _nl_push!(T, ix[rowvals(A)[k]], ix[j], nonzeros(A)[k])
    end
    for (key,stamp) in primitive.sources
        sources[key] = zeros(n)
        sources[key][ix] .= stamp
    end
    return nothing
end

# `native_multiports=true` (linear model assemblies, `compile_models`) lowers
# RealMultiport instances directly in their own power-wave coordinates (port
# currents `i:<instance>.<port>`, states `<instance>.<state>`); otherwise they
# become admittance-form LinearStateSpaceBlocks (device evaluation path).
function _compile_nonlinear(assembly::ModelAssembly, native_multiports::Bool)
    base = assembly.base
    nmeta = count(m -> m.implementation isa MetaComponent, assembly.instances)
    # Exact-size selections and one element buffer (instances and elements are
    # stored inline, so `filter` and append growth copy them in full).
    elements = base === nothing ? NetlistElement[] : sizehint!(similar(base.elements, 0), length(base.elements) + nmeta)
    base === nothing || append!(elements, base.elements)
    ports = base === nothing ? NetlistPort[] : copy(base.ports)
    start = length(elements)
    instances, fast = _nl_owned_instances!(elements, assembly.instances, native_multiports)
    if !fast
        resize!(elements, start)
        append!(elements, flatten_netlist(HierarchicalNetlist(
            _meta_model_instance.(_nl_instances_of(instances, MetaComponent));
            components=assembly.registry.components)).elements)
    end
    allunique([e.name for e in elements]) || throw(ArgumentError("duplicate assembled element names"))
    models = _nl_instances_of(instances, BranchConstitutive)
    terminal = _nl_instances_of(instances, TerminalDevice)
    rf = _nl_instances_of(instances, RealMultiport)
    _nl_time_source!(elements, terminal)
    primitive = isempty(elements) ? nothing : _nl_primitive(Netlist(elements;ports))
    nodes = primitive === nothing ? String[] : copy(primitive.nodes)
    branches = primitive === nothing ? String[] : copy(primitive.branches)
    index = Dict{String,Int}(node => k for (k, node) in enumerate(nodes))
    for m in models, p in m.ports, node in (p.positive,p.negative)
        node == "0" || haskey(index, node) || (push!(nodes,node); index[node] = length(nodes))
    end
    for m in terminal, node in m.terminals
        node == "0" || _is_branch_sense(node) || haskey(index, node) ||
            (push!(nodes,node); index[node] = length(nodes))
    end
    for m in rf, p in m.ports, node in (p.positive,p.negative)
        node == "0" || haskey(index, node) || (push!(nodes,node); index[node] = length(nodes))
    end
    linear_blocks = Any[_linear_blocks(assembly.linear_blocks)...]
    for b in linear_blocks, pair in b.terminals, node in pair
        node == "0" || haskey(index, node) || (push!(nodes,node); index[node] = length(nodes))
    end
    nn,nb = length(nodes),length(branches)
    branch_index = Dict{String,Int}(b => k for (k, b) in enumerate(branches))
    n = nn+nb+sum((length(m.implementation.coordinates)-1)::Int for m in models;init=0)+
        sum(_nl_state_count(m.implementation)::Int for m in terminal;init=0)+
        sum((length(m.ports)+size(m.implementation.A, 1))::Int for m in rf;init=0)
    n>0 || throw(ArgumentError("empty nonlinear assembly"))
    K, E = _NLTriplets(), _NLTriplets()
    sources = Dict{String,Vector{Float64}}()
    primitive === nothing || _nl_stamp_primitive!(K, E, sources, primitive, nn, nb, n)
    names = vcat(["v:$node" for node in nodes],["i:$b" for b in branches])
    quantities = vcat(fill(:voltage,nn),fill(:current,nb))
    units = vcat(fill(:volt,nn),fill(:ampere,nb))
    rownames = vcat(["kcl:$node" for node in nodes],["voltage:$b" for b in branches])
    rowquantities = vcat(fill(:current,nn),fill(:voltage,nb))
    rowunits = vcat(fill(:ampere,nn),fill(:volt,nb))
    qnames = vcat(["charge:$node" for node in nodes],["flux:$b" for b in branches])
    qunits = vcat(fill(:coulomb,nn),fill(:weber,nb))
    blocks = _ConstitutiveBlock[]
    S = _NLTriplets()
    storage_names,storage_units = String[],Symbol[]
    for e in elements
        if e.kind == :C
            row = length(storage_names)+1
            for (i, s) in _nl_incidence_entries(index, e.positive, e.negative)
                i == 0 || _nl_push!(S, row, i, s)
            end
            push!(storage_names,e.name); push!(storage_units,:volt)
        elseif e.kind == :L
            row = length(storage_names)+1
            _nl_push!(S, row, nn+branch_index[e.name], 1.0)
            push!(storage_names,e.name); push!(storage_units,:ampere)
        end
    end
    DQ = _NLTriplets()
    adapted = _TerminalBlock[]
    next = nn+nb
    for instance in models
        m,p = instance.implementation,only(instance.ports)
        ncoord = length(m.coordinates)
        rows = collect(next .+ (1:length(m.rows)))
        current = first(rows)
        M = _NLTriplets()
        for (i, s) in _nl_incidence_entries(index, p.positive, p.negative)
            i == 0 && continue
            _nl_push!(M, 1, i, s)
            _nl_push!(K, i, current, s)
        end
        _nl_push!(M, 2, current, 1.0)
        for j in 3:ncoord
            _nl_push!(M, j, rows[j-1], 1.0)
        end
        map = _nl_block_map(M, ncoord, n)
        push!(blocks,_ConstitutiveBlock(instance,map,rows,current))
        # Evaluated by the shared terminal-device groups: coordinates
        # [v(p), v(n), i, z...], only the branch rows (the KCL coupling ±i is
        # the constant K stamp above).
        if !_is_affine_current_charge(m)
            adapter = ModelInstance(instance.name, instance.definition, instance.parameters,
                instance.ports, _constitutive_device(m), instance.reservoir, instance.reduce, String[])
            push!(adapted, _TerminalBlock(adapter, vcat([0, 0], rows),
                vcat([_nl_node_index(index, p.positive), _nl_node_index(index, p.negative)], rows), rows))
        end
        local_dq, local_df = if _is_affine_current_charge(m)
            _current_charge_affine_matrices(m)
        else
            v = constitutive_values(m, zeros(ncoord))
            Float64.(_dvalue.(v.dq)), nothing
        end
        for (c, j, s) in zip(M.I, M.J, M.V), (a, row) in enumerate(rows)
            dqv = local_dq[a, c]*s
            iszero(dqv) || _nl_push!(local_df === nothing ? DQ : E, row, j, dqv)
            local_df === nothing && continue
            dfv = local_df[a, c]*s
            iszero(dfv) || _nl_push!(K, row, j, dfv)
        end
        append!(names,vcat(["i:$(instance.name)"],["$(instance.name).$(c.name)" for c in m.coordinates[3:end]]))
        append!(quantities,getfield.(m.coordinates[2:end],:quantity))
        append!(units,getfield.(m.coordinates[2:end],:unit))
        append!(rownames,["$(instance.name).$(c.name)" for c in m.rows])
        append!(rowquantities,getfield.(m.rows,:quantity)); append!(rowunits,getfield.(m.rows,:unit))
        append!(qnames,["$(instance.name).$(c.name)" for c in m.storage_rows])
        append!(qunits,getfield.(m.storage_rows,:unit))
        for idx in m.storage_indices
            row = length(storage_names)+1
            for (c, j, s) in zip(M.I, M.J, M.V)
                c == idx && _nl_push!(S, row, j, s)
            end
            push!(storage_names,"$(instance.name).$(m.coordinates[idx].name)")
            push!(storage_units,m.coordinates[idx].unit)
        end
        next += length(rows)
    end
    multiports, next = _nl_lower_multiports!(rf, index, n, next, K, E, S, names, quantities, units,
        rownames, rowquantities, rowunits, qnames, qunits, storage_names, storage_units)
    devices = _TerminalBlock[]
    U = _NLTriplets()
    ucol = 0
    sensed = nothing
    sizehint!(devices, length(terminal))
    acc = (; names, quantities, units, rownames, rowquantities, rowunits, qnames, qunits,
        K, E, S, DQ, U, storage_names, storage_units)
    # Devices are lowered in instance order, one run-time dispatch per run of
    # consecutive instances of the same device type.
    run_start = 1
    while run_start <= length(terminal)
        T = typeof(terminal[run_start].implementation)
        run_stop = run_start
        while run_stop < length(terminal) && typeof(terminal[run_stop+1].implementation) === T
            run_stop += 1
        end
        ucol, next, sensed = _nl_lower_terminal_run!(devices, terminal, run_start, run_stop, T, next, index, sensed,
            acc, ucol)::Tuple{Int,Int,Union{Nothing,Dict{String,Int}}}
        run_start = run_stop+1
    end
    Ks, Es = _nl_sparse(K, n, n), _nl_sparse(E, n, n)
    all(isfinite,nonzeros(Ks)) && all(isfinite,nonzeros(Es)) ||
        throw(ArgumentError("assembled current/charge coefficients overflowed"))
    Ss = dropzeros!(_nl_sparse(S, length(storage_names), n))
    append!(DQ.I, Es.rowval); append!(DQ.V, Es.nzval)
    for j in 1:n
        append!(DQ.J, fill(j, length(nzrange(Es, j))))
    end
    dq0 = dropzeros!(_nl_sparse(DQ, n, n))
    # Terminal devices contribute the range of their charge Jacobian over sampled
    # states, so the dynamic/algebraic split does not depend on the compile point.
    dqspace = ucol == 0 ? dq0 : hcat(dq0, dropzeros!(_nl_sparse(U, n, ucol)))
    Q,D,A = _nl_spaces(Ss,dqspace; row_groups=rowunits)
    index_check = _nl_index_rows(A, dq0, blocks, n, devices)
    return CompiledNonlinearCircuit(_ModelPrimitiveData(elements,ports,"nonlinear model assembly"),
        nodes,branches,Ks,Es,sources,instances,blocks,names,quantities,units,
        rownames,rowquantities,rowunits,qnames,qunits,Ss,storage_names,storage_units,
        _nl_scale.(rowunits),_nl_scale.(units),Q,D,A,
        _nl_assembly(Ks,Es,n,index_check,vcat(adapted,devices)),devices,
        _nl_capabilities(instances; frequency_blocks=!isempty(linear_blocks)),multiports,linear_blocks)
end

# Linear power-wave multiports (`RealMultiport`, `E ż = A z + B a`, `b = C z + D a`,
# `a = (v + R i)/2√R`, `b = (v - R i)/2√R`) stamped as constant MNA rows: port
# currents (into the block) and states become unknowns; wave constraints are kept
# even when `I ± D` is singular (exact thrus).
function _nl_lower_multiports!(rf, index, n, next, K, E, S, names, quantities, units,
                               rownames, rowquantities, rowunits, qnames, qunits,
                               storage_names, storage_units)
    blocks = _ModelBlock[]
    first_port = next
    first_state = next + sum(length(m.ports) for m in rf; init=0)
    nextport, nextstate = first_port, first_state
    for instance in rf
        model = instance.implementation
        p, ns = length(instance.ports), size(model.A, 1)
        currents, states = collect(nextport .+ (1:p)), collect(nextstate .+ (1:ns))
        nextport += p; nextstate += ns
        incidence = zeros(p, n)
        for (k, port) in enumerate(instance.ports)
            for (i, s) in _nl_incidence_entries(index, port.positive, port.negative)
                i == 0 && continue
                incidence[k, i] += s
                _nl_push!(K, i, currents[k], s)
            end
        end
        scale = 1 ./ (2 .* sqrt.(model.references))
        incoming = scale .* incidence
        outgoing = copy(incoming)
        for k in 1:p
            incoming[k, currents[k]] += sqrt(model.references[k])/2
            outgoing[k, currents[k]] -= sqrt(model.references[k])/2
        end
        W = outgoing - model.D*incoming
        V = model.B*incoming
        for j in 1:n, k in 1:p
            iszero(W[k, j]) || _nl_push!(K, currents[k], j, W[k, j])
        end
        for j in 1:ns, k in 1:p
            iszero(model.C[k, j]) || _nl_push!(K, currents[k], states[j], -model.C[k, j])
        end
        for j in 1:n, i in 1:ns
            iszero(V[i, j]) || _nl_push!(K, states[i], j, -V[i, j])
        end
        for j in 1:ns, i in 1:ns
            iszero(model.A[i, j]) || _nl_push!(K, states[i], states[j], -model.A[i, j])
            iszero(model.E[i, j]) || _nl_push!(E, states[i], states[j], model.E[i, j])
        end
        push!(blocks, _ModelBlock(instance, currents, states, incoming, outgoing))
    end
    for b in blocks, port in b.instance.ports
        label = "$(b.instance.name).$(port.name)"
        push!(names, "i:" * label); push!(quantities, :current); push!(units, :ampere)
        push!(rownames, label); push!(rowquantities, :wave); push!(rowunits, :sqrt_watt)
        push!(qnames, label); push!(qunits, :sqrt_watt)
    end
    for b in blocks
        m = b.instance.implementation
        for (j, state) in enumerate(m.state_names)
            label = "$(b.instance.name).$state"
            push!(names, label); push!(quantities, :wave); push!(units, m.state_units[j])
            push!(rownames, label); push!(rowquantities, :wave); push!(rowunits, m.state_units[j])
            push!(qnames, label); push!(qunits, m.state_units[j])
            _nl_push!(S, length(storage_names)+1, b.states[j], 1.0)
            push!(storage_names, label); push!(storage_units, m.state_units[j])
        end
    end
    return blocks, nextstate
end
# Number of internal states of a terminal device (one dispatch per instance).
_nl_state_count(m::TerminalDevice) = length(m.states)

function _nl_lower_terminal_run!(devices, terminal, run_start, run_stop, ::Type{M}, next::Int, index, sensed, acc,
        ucol::Int) where {M}
    for k in run_start:run_stop
        instance = terminal[k]
        if sensed === nothing && any(_is_branch_sense, instance.terminals)
            sensed = Dict{String,Int}(name => j for (j, name) in enumerate(acc.names))
        end
        ucol, next = _nl_lower_terminal!(devices, instance, instance.implementation::M, next, index, sensed, acc, ucol)
    end
    return ucol, next, sensed
end

# One N-terminal device instance lowered into the assembled MNA (function
# barrier: specialized on the concrete device type).
function _nl_lower_terminal!(devices, instance, m::TerminalDevice, next::Int, index, sensed, acc, ucol::Int)
    (; names, quantities, units, rownames, rowquantities, rowunits, qnames, qunits,
        K, E, S, DQ, U, storage_names, storage_units) = acc
    NT, NS = length(m.terminals), length(m.states)
    L = NT+NS
    cols = Vector{Int}(undef, L)
    rows = Vector{Int}(undef, L)
    for (k, node) in enumerate(instance.terminals)
        if _is_branch_sense(node)
            cols[k] = _nl_sensed_branch(sensed, node, instance.name)
            rows[k] = 0        # sensed branch currents are read-only coordinates (no KCL row)
        else
            cols[k] = rows[k] = _nl_node_index(index, node)
        end
    end
    for k in 1:NS
        cols[NT+k] = rows[NT+k] = next+k
    end
    push!(devices, _TerminalBlock(instance, rows, cols, NS == 0 ? Int[] : collect(next .+ (1:NS))))
    linear = _linear_device_stamps(m)
    for st in m.states
        push!(names, string(instance.name, ".", st.name))
        push!(quantities, st.quantity); push!(units, st.unit)
        push!(rownames, string(instance.name, ".", st.name))
        rq = _device_state_row(m, st)
        push!(rowquantities, rq); push!(rowunits, rq == :current ? :ampere : :volt)
        push!(qnames, string(instance.name, ".", st.name))
        push!(qunits, rq == :current ? :coulomb : :weber)
    end
    fold_q = linear === nothing ? false : _nl_fold_stamps!(E, K, linear, rows, cols)::Bool
    # Declared storage coordinates mapped onto the global unknowns (rows that
    # vanish because their terminals share a node or ground are omitted).
    for k in axes(m.storage, 1)
        row = length(storage_names)+1
        pushed = false
        for j in 1:L
            c = cols[j]
            c == 0 && continue
            # A global column bound to several local coordinates (shared node)
            # is accumulated once, at its first occurrence.
            any(i -> cols[i] == c, 1:j-1) && continue
            total = 0.0
            for i in j:L
                cols[i] == c && (total += m.storage[k, i])
            end
            iszero(total) && continue
            _nl_push!(S, row, c, total); pushed = true
        end
        pushed || continue
        push!(storage_names, string(instance.name, ".", m.storage_labels[k]))
        push!(storage_units, m.storage_units[k])
    end
    if !fold_q && size(m.storage, 1) > 0
        y0 = zero(SVector{L,_terminal_scalar_type(m, Float64)})
        dq = Float64.(_dvalue.(_terminal_jacobian(m, y0)[3]))
        all(isfinite, dq) || throw(DomainError(y0, "device $(instance.name) has a nonfinite charge Jacobian at zero"))
        for j in 1:L, i in 1:L
            r, c = rows[i], cols[j]
            r == 0 || c == 0 || iszero(dq[i, j]) || _nl_push!(DQ, r, c, dq[i, j])
        end
        # Sampled charge-Jacobian range (for the dynamic/algebraic split).
        for k in axes(m.charge_range, 2)
            ucol += 1
            for i in 1:L
                v = m.charge_range[i, k]
                rows[i] == 0 || iszero(v) || _nl_push!(U, rows[i], ucol, v)
            end
        end
    end
    return ucol, next+NS
end

# Folded (constant) charges/currents of a linear device, stamped into E/K like
# primitives.
function _nl_fold_stamps!(E, K, linear, rows, cols)
    for (A, T, fold) in ((linear.dq, E, _fold_charges(linear)), (linear.df, K, _fold_currents(linear)))
        fold || continue
        rv, nz = rowvals(A), nonzeros(A)
        for j in axes(A, 2), k in nzrange(A, j)
            r, c, v = rows[rv[k]], cols[j], nz[k]
            r == 0 || c == 0 || iszero(v) || _nl_push!(T, r, c, v)
        end
    end
    return _fold_charges(linear)
end

# Sparse dynamic/algebraic splitting of the assembled nonlinear MNA.
#
# Both the storage matrix S and the charge Jacobian dq(0) are block diagonal
# after permutation: storage rows only couple the unknowns of one capacitor
# cluster, inductor or device, and dq(0) rows only couple through shared
# columns. Every connected component is decomposed independently (closed-form
# for single rows/columns, structural peeling plus a dense core with certified
# ranks or a dense SVD for small blocks, rank-revealing sparse QR for large
# ones) with the global rank tolerances of the former dense SVD.

const _NL_DENSE_SPACE_LIMIT = 256

function _uf_find!(parent::Vector{Int}, i::Int)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end

function _uf_union!(parent::Vector{Int}, a::Int, b::Int)
    ra, rb = _uf_find!(parent, a), _uf_find!(parent, b)
    ra == rb || (parent[max(ra, rb)] = min(ra, rb))
    return nothing
end

"""
Connected components of the bipartite row/column graph of `A`. Returns
`(rows, cols)` per component that contains at least one row, plus the local
position of every row and column within its component.
"""
function _nl_components(A::SparseMatrixCSC)
    m, n = size(A)
    parent = collect(1:m+n)
    rv = rowvals(A)
    for j in 1:n, k in nzrange(A, j)
        _uf_union!(parent, rv[k], m+j)
    end
    slot = zeros(Int, m+n)
    rows, cols = Vector{Int}[], Vector{Int}[]
    rowpos, colpos = zeros(Int, m), zeros(Int, n)
    for i in 1:m
        r = _uf_find!(parent, i)
        if slot[r] == 0
            push!(rows, Int[]); push!(cols, Int[])
            slot[r] = length(rows)
        end
        push!(rows[slot[r]], i)
        rowpos[i] = length(rows[slot[r]])
    end
    for j in 1:n
        r = _uf_find!(parent, m+j)
        slot[r] == 0 && continue
        push!(cols[slot[r]], j)
        colpos[j] = length(cols[slot[r]])
    end
    component = [slot[_uf_find!(parent, i)] for i in 1:m]
    return rows, cols, rowpos, colpos, component
end

_nl_large_block(kr, kc, dense_limit=_NL_DENSE_SPACE_LIMIT) = max(kr, kc) > dense_limit && min(kr, kc) > 1

# Dense blocks for small components, sparse blocks for large ones (a large
# component, e.g. a chain of gate-coupled MOS devices, must not be densified).
function _nl_component_blocks(A::SparseMatrixCSC, rows, cols, rowpos, colpos, component)
    large = [_nl_large_block(length(r), length(c)) for (r, c) in zip(rows, cols)]
    blocks = Any[large[b] ? nothing : zeros(length(r), length(c)) for (b, (r, c)) in enumerate(zip(rows, cols))]
    triplets = [large[b] ? _NLTriplets() : nothing for b in eachindex(rows)]
    rv, nz = rowvals(A), nonzeros(A)
    for j in 1:size(A, 2), k in nzrange(A, j)
        i = rv[k]
        b = component[i]
        if large[b]
            _nl_push!(triplets[b], rowpos[i], colpos[j], nz[k])
        else
            blocks[b][rowpos[i], colpos[j]] += nz[k]
        end
    end
    for b in eachindex(blocks)
        large[b] && (blocks[b] = _nl_sparse(triplets[b], length(rows[b]), length(cols[b])))
    end
    return blocks
end

# Orthonormal complement of a nonzero column b: a Householder reflector whose
# first column is ±b/norm(b).
function _nl_householder(b::AbstractVector{Float64})
    k = length(b)
    nb = norm(b)
    iszero(nb) && return Matrix{Float64}(I, k, k)
    v = copy(b)
    v[1] += (b[1] >= 0 ? nb : -nb)
    c = 2/dot(v, v)
    H = Matrix{Float64}(undef, k, k)
    for j in 1:k, i in 1:k
        H[i, j] = (i == j) - c*(v[i]*v[j])
    end
    return H
end

"""
Full left singular basis (`kr×kr`), singular values, and the leading right
singular vectors (`kc×min(kr,kc)`) of one dense component block.
`large=true` selects the rank-revealing sparse QR path (see `_nl_spaces`).
"""
function _nl_block_decomposition(B::AbstractMatrix{Float64}; left::Bool, tol::Float64=0.0,
                                 dense_limit::Int=_NL_DENSE_SPACE_LIMIT)
    kr, kc = size(B)
    if kc == 0
        return (; U=Matrix{Float64}(I, kr, kr), S=Float64[], V=zeros(0, 0), qr=false)
    elseif kr == 1
        s = norm(B)
        V = iszero(s) ? reshape([1.0; zeros(kc-1)], kc, 1) : reshape(vec(B) ./ s, kc, 1)
        return (; U=ones(1, 1), S=[s], V, qr=false)
    elseif kc == 1
        b = vec(B)
        s = norm(b)
        U = left ? _nl_householder(b) : zeros(kr, 0)
        # The reflector maps e1 to -sign(b1)*b/|b|; orient V accordingly.
        sign1 = iszero(s) ? 1.0 : (b[1] >= 0 ? -1.0 : 1.0)
        return (; U, S=[s], V=fill(sign1, 1, 1), qr=false)
    elseif max(kr, kc) <= dense_limit
        F = svd(B; full=left)
        return (; U=left ? F.U : zeros(kr, 0), S=F.S, V=F.V, qr=false)
    end
    # Large component: rank-revealing sparse QR with the global tolerance. A
    # full-rank block has the identity as orthonormal basis (no dense Q).
    if left
        F = qr(sparse(B); tol)
        r = rank(F)
        r == kr && return (; U=sparse(1.0I, kr, kr), S=fill(Inf, r), V=zeros(kc, 0), qr=true)
        Q = F.Q * Matrix{Float64}(I, kr, kr)
        U = zeros(kr, kr)
        U[F.prow, :] .= Q
        return (; U, S=fill(Inf, r), V=zeros(kc, 0), qr=true)
    end
    F = qr(sparse(transpose(B)); tol)
    r = rank(F)
    r == kc && return (; U=zeros(kr, 0), S=fill(Inf, r), V=sparse(1.0I, kc, kc), qr=true)
    Q = F.Q * Matrix{Float64}(I, kc, r)
    V = zeros(kc, r)
    V[F.prow, :] .= Q
    return (; U=zeros(kr, 0), S=fill(Inf, r), V, qr=true)
end

_nl_colnorm_max(B) = isempty(B) ? 0.0 : maximum(norm(view(B, :, j)) for j in axes(B, 2))
function _nl_colnorm_max(B::SparseMatrixCSC)
    m = 0.0
    for j in axes(B, 2)
        m = max(m, norm(view(nonzeros(B), nzrange(B, j))))
    end
    return m
end

# Block decompositions are named tuples of several types (dense SVD, QR,
# trivial blocks); these small methods specialize on each instead of
# dispatching every field access at run time.
_nl_dec_smax(d, smax) = isempty(d.S) ? smax : max(smax, maximum(d.S))
_nl_dec_rank(d, tol) = d.qr ? length(d.S) : count(>(tol), d.S)

function _nl_decompose_blocks(blocks; left::Bool, tolerance, dense_limit::Int)
    small = [!_nl_large_block(size(B)..., dense_limit) for B in blocks]
    dec = Vector{Any}(undef, length(blocks))
    smax = 0.0
    for (k, B) in enumerate(blocks)
        small[k] || continue
        dec[k] = _nl_block_decomposition(B; left, dense_limit)
        smax = _nl_dec_smax(dec[k], smax)
    end
    if !all(small)
        estimate = max(smax, maximum(_nl_colnorm_max(B) for (B, s) in zip(blocks, small) if !s))
        for (k, B) in enumerate(blocks)
            small[k] && continue
            dec[k] = _nl_block_decomposition(B; left, tol=tolerance(estimate), dense_limit)
        end
        smax = estimate
    end
    return dec, tolerance(smax)
end

# Structure-exploiting decomposition of one component.
#
# Every block is handled in "left" orientation: the charge block B itself, or
# the transpose of a storage block (whose column space is the storage row
# space). Peeling repeatedly removes a column with a single nonzero among the
# remaining rows together with that row. In peel order the removed rows P and
# columns J form an upper-triangular T and the remaining rows have no entries in
# J, so after permutation
#
#     B = [T X; 0 B'],   null(Bᵀ) = {y : y_P = 0, y_R ∈ null(B'ᵀ)}.
#
# The left range is therefore span(e_P) ⊕ range(B') and the left null space
# that of the core B' (exact, orthogonal splitting). The numerical rank is
# certified against the tolerance of the full block: with e = σ_{r'+1}(B'),
# σ_{p+r'+1}(B) ≤ e, and σ_{p+r'}(B) ≥ 1/(‖T⁻¹‖ + (1+‖T⁻¹X‖)/σ_{r'}(B')) - e,
# where the norms are bounded by sparse triangular solves. Decisions that are
# not certified with a margin (`_NL_RANK_MARGIN`) fall back to the dense SVD of
# the whole block, so rank decisions agree with the dense reference.

# Margin between certified singular-value bounds and the rank tolerance.
const _NL_RANK_MARGIN = 16.0

struct _NLFastBlock
    pivots::Vector{Int}   # local rows spanned by unit vectors (left range)
    core::Vector{Int}     # local rows of the core basis
    U::Matrix{Float64}    # core left singular basis (complete when the null space is needed)
    S::Vector{Float64}    # core singular values (or a common lower bound, see `_nl_core_svd`)
    tau::Float64          # bound on ‖T⁻¹‖₂
    xi::Float64           # bound on ‖T⁻¹X‖₂
    lo::Float64           # lower bound on σmax of the block
    hi::Float64           # upper bound on σmax of the block
end

const _NL_NO_INDEX = Int[]   # shared empty index list (never mutated)

"""
One decomposed component in left orientation: unit vectors `e_pivots` and the
first `rank` columns of `U` (rows `core`, or the local rows when `core` is
empty) span the range; the remaining columns of `U` span the left null space.
"""
struct _NLBlockSpace
    pivots::Vector{Int}
    core::Vector{Int}
    U::Matrix{Float64}
    rank::Int
end

"""
Dense (or sparse-QR) decomposition of one component with exact singular
values: `U` is the left basis (charge) or the right basis `V` (storage);
`pivots` lists the unit basis vectors of a full-rank QR block.
"""
struct _NLDenseDec
    pivots::Vector{Int}
    U::Matrix{Float64}
    S::Vector{Float64}
    qr::Bool
end

function _nl_dense_dec(d, left::Bool)
    B = left ? d.U : d.V
    if B isa SparseMatrixCSC   # identity basis of a full-rank sparse QR block
        return _NLDenseDec(collect(1:size(B, 1)), zeros(0, 0), d.S, d.qr)
    end
    return _NLDenseDec(_NL_NO_INDEX, Matrix{Float64}(B), d.S, d.qr)
end

# `_nl_block_decomposition` of single-row/column blocks without run-time dispatch.
function _nl_trivial_dec(B::Matrix{Float64}, left::Bool)
    kr, kc = size(B)
    if kc == 0
        return _NLDenseDec(_NL_NO_INDEX, left ? Matrix{Float64}(I, kr, kr) : zeros(0, 0), Float64[], false)
    elseif kr == 1
        s = norm(B)
        left && return _NLDenseDec(_NL_NO_INDEX, ones(1, 1), [s], false)
        V = iszero(s) ? reshape([1.0; zeros(kc-1)], kc, 1) : reshape(vec(B) ./ s, kc, 1)
        return _NLDenseDec(_NL_NO_INDEX, V, [s], false)
    end
    b = vec(B)
    s = norm(b)
    left && return _NLDenseDec(_NL_NO_INDEX, _nl_householder(b), [s], false)
    return _NLDenseDec(_NL_NO_INDEX, fill(iszero(s) ? 1.0 : (b[1] >= 0 ? -1.0 : 1.0), 1, 1), [s], false)
end

function _nl_space(d::_NLDenseDec, tol)
    return _NLBlockSpace(d.pivots, _NL_NO_INDEX, d.U, _nl_dec_rank(d, tol) - length(d.pivots))
end

# Rows/columns removed by singleton-column peeling of `B` (`Bt = Bᵀ` gives row
# access); returns pivots in peel order, remaining rows and nonzero remaining
# columns. Columns that are singletons in `B` itself are peeled first (the
# largest per row), so their part of T is diagonal; cascaded singletons follow.
function _nl_peel(B::SparseMatrixCSC{Float64,Int}, Bt::SparseMatrixCSC{Float64,Int})
    kr, kc = size(B)
    rv, rvt, nz = rowvals(B), rowvals(Bt), nonzeros(B)
    cnt = [length(nzrange(B, j)) for j in 1:kc]
    rowdone, coldone = falses(kr), falses(kc)
    prow, pcol = Int[], Int[]
    function peel!(i, j)
        push!(prow, i); push!(pcol, j)
        rowdone[i] = true; coldone[j] = true
        for k in nzrange(Bt, i)
            c = rvt[k]
            coldone[c] || (cnt[c] -= 1)
        end
        return nothing
    end
    best, bestv = zeros(Int, kr), zeros(kr)
    for j in 1:kc
        cnt[j] == 1 || continue
        k = first(nzrange(B, j))
        abs(nz[k]) > bestv[rv[k]] && (best[rv[k]] = j; bestv[rv[k]] = abs(nz[k]))
    end
    for i in 1:kr
        best[i] == 0 || peel!(i, best[i])
    end
    stack = [j for j in 1:kc if !coldone[j] && cnt[j] == 1]
    while !isempty(stack)
        j = pop!(stack)
        (coldone[j] || cnt[j] != 1) && continue
        i = 0
        for k in nzrange(B, j)
            rowdone[rv[k]] || (i = rv[k]; break)
        end
        peel!(i, j)
        for k in nzrange(Bt, i)
            c = rvt[k]
            !coldone[c] && cnt[c] == 1 && push!(stack, c)
        end
    end
    core = [i for i in 1:kr if !rowdone[i]]
    ccols = [j for j in 1:kc if !coldone[j] && cnt[j] > 0]
    return prow, pcol, core, ccols
end

# Upper bounds on ‖T⁻¹‖₂ and ‖T⁻¹X‖₂ (X = B[P, non-pivot columns]): the smaller
# of √(‖·‖₁‖·‖∞) with |T⁻¹| ≤ M(T)⁻¹ (one triangular solve each way) and the
# Frobenius norms from sparse solves with every column of [I X].
function _nl_peel_bounds(B::SparseMatrixCSC{Float64,Int}, Bt::SparseMatrixCSC{Float64,Int}, prow, pcol)
    p = length(prow)
    p == 0 && return 0.0, 0.0
    kr, kc = size(B)
    rv, nz, rvt, nzt = rowvals(B), nonzeros(B), rowvals(Bt), nonzeros(Bt)
    rpos, cpos = zeros(Int, kr), zeros(Int, kc)
    for l in 1:p
        rpos[prow[l]] = l; cpos[pcol[l]] = l
    end
    d = zeros(p)
    for l in 1:p, k in nzrange(B, pcol[l])
        rv[k] == prow[l] && (d[l] = nz[k])
    end
    # Row l of T has entries only in pivot columns m ≥ l (back substitution);
    # column l only in pivot rows m ≤ l (forward substitution).
    w, y = zeros(p), zeros(p)
    for l in p:-1:1
        sw, sy = 1.0, 0.0
        for k in nzrange(Bt, prow[l])
            v = abs(nzt[k])
            m = cpos[rvt[k]]
            if m > l
                sw += v*w[m]; sy += v*y[m]
            elseif m == 0
                sy += v
            end
        end
        w[l], y[l] = sw/abs(d[l]), sy/abs(d[l])
    end
    z = zeros(p)
    for l in 1:p
        s = 1.0
        for k in nzrange(B, pcol[l])
            m = rpos[rv[k]]
            0 < m < l && (s += abs(nz[k])*z[m])
        end
        z[l] = s/abs(d[l])
    end
    x1 = 0.0
    for c in 1:kc
        cpos[c] == 0 || continue
        s = 0.0
        for k in nzrange(B, c)
            m = rpos[rv[k]]
            m == 0 || (s += z[m]*abs(nz[k]))
        end
        x1 = max(x1, s)
    end
    tau, xi = sqrt(maximum(w)*maximum(z)), sqrt(maximum(y)*x1)
    # Column-oriented back substitution T x = b, b a column of [I X].
    x = zeros(p)
    function solve_norm2!(top)
        s2 = 0.0
        for m in top:-1:1
            xm = x[m]/d[m]
            x[m] = 0.0
            iszero(xm) && continue
            s2 += xm^2
            for k in nzrange(B, pcol[m])
                l = rpos[rv[k]]
                0 < l < m && (x[l] -= nz[k]*xm)
            end
        end
        return s2
    end
    fro_t = 0.0
    for j in 1:p
        x[j] = 1.0
        fro_t += solve_norm2!(j)
    end
    fro_x = 0.0
    for c in 1:kc
        cpos[c] == 0 || continue
        top = 0
        for k in nzrange(B, c)
            l = rpos[rv[k]]
            l == 0 && continue
            x[l] += nz[k]; top = max(top, l)
        end
        fro_x += solve_norm2!(top)
    end
    return min(tau, sqrt(fro_t)), min(xi, sqrt(fro_x))
end

# Bounds lo ≤ σmax(B) ≤ hi from column/row norms, ‖B‖_F and √(‖B‖₁‖B‖∞).
function _nl_norm_bounds(B::SparseMatrixCSC{Float64,Int}, Bt::SparseMatrixCSC{Float64,Int})
    colmax, n1, ninf = 0.0, 0.0, 0.0
    for j in axes(B, 2)
        v = view(nonzeros(B), nzrange(B, j))
        colmax = max(colmax, norm(v)); n1 = max(n1, sum(abs, v; init=0.0))
    end
    rowmax = 0.0
    for i in axes(Bt, 2)
        v = view(nonzeros(Bt), nzrange(Bt, i))
        rowmax = max(rowmax, norm(v)); ninf = max(ninf, sum(abs, v; init=0.0))
    end
    return max(colmax, rowmax), min(norm(nonzeros(B)), sqrt(n1*ninf))
end

# Left singular basis and singular values of a dense core; complete (kr×kr)
# when `null`. Tall cores are reduced by Householder QR first: the singular
# values of R are those of the core, and U = Q·diag(U_R, I). When R is well
# conditioned (1/‖R⁻¹‖_F ≥ √eps·‖C‖_F) its SVD is skipped: U = Q and the
# returned "singular values" all equal that lower bound on σmin, which is all
# the rank certificate uses.
function _nl_core_svd(C::Matrix{Float64}, null::Bool)
    kr, kc = size(C)
    if kc == 0
        return null ? Matrix{Float64}(I, kr, kr) : zeros(kr, 0), Float64[]
    elseif null && kr > kc
        F = qr(C)
        R = Matrix(F.R)
        smin = any(iszero, diag(R)) ? 0.0 : 1/norm(inv(UpperTriangular(R)))
        W = zeros(kr, kr)
        if isfinite(smin) && smin >= sqrt(eps())*norm(C)
            S = fill(smin, kc)
            for i in 1:kr
                W[i, i] = 1.0
            end
        else
            G = svd(R)
            S = G.S
            W[1:kc, 1:kc] .= G.U
            for i in kc+1:kr
                W[i, i] = 1.0
            end
        end
        lmul!(F.Q, W)
        return W, S
    end
    G = svd(C)
    return G.U, G.S
end

"""
Structure-exploiting decomposition of a component block (charge block when
`left`, storage block otherwise); `nothing` when it offers no saving over the
dense SVD of the whole block.
"""
function _nl_fast_block(B::SparseMatrixCSC{Float64,Int}; left::Bool, force::Bool=false)
    M = left ? dropzeros(B) : dropzeros!(sparse(transpose(B)))
    Mt = sparse(transpose(M))
    prow, pcol, core, ccols = _nl_peel(M, Mt)
    if isempty(prow) && !force
        # Nothing peeled: only the complete left basis of a non-square charge
        # block is cheaper (QR for tall blocks, thin SVD for wide ones) than
        # the full SVD.
        (left && length(core) != length(ccols)) || return nothing
    end
    U, S = _nl_core_svd(Matrix(M[core, ccols]), left)
    tau, xi = _nl_peel_bounds(M, Mt, prow, pcol)
    lo, hi = _nl_norm_bounds(M, Mt)
    isempty(S) || (lo = max(lo, S[1]))
    return _NLFastBlock(prow, core, U, S, tau, xi, lo, max(lo, hi))
end

"""
Core rank of a peeled block that is certified for every tolerance in
`[tlo, thi]`, or `-1` when the decision is marginal.
"""
function _nl_fast_rank(f::_NLFastBlock, tlo::Float64, thi::Float64)
    S = f.S
    r = count(>(thi), S)
    e = r < length(S) ? S[r+1] : 0.0
    e <= tlo/_NL_RANK_MARGIN || return -1
    isempty(f.pivots) && r == 0 && return r
    L = 1/(f.tau + (r > 0 ? (1 + f.xi)/S[r] : 0.0))
    (isfinite(L) && L - e >= _NL_RANK_MARGIN*thi) || return -1
    return r
end

# Whether an exact singular-value rank decision is the same for every tolerance in [tlo, thi].
_nl_dec_stable(d::_NLDenseDec, tlo, thi) = d.qr || !any(s -> tlo < s <= thi, d.S)

"""
Structure-exploiting counterpart of `_nl_decompose_blocks`: peeled blocks with
certified rank decisions, dense SVD otherwise. Rank tolerances are those of
`_nl_decompose_blocks`; when the σmax bounds of peeled blocks leave the global
tolerance (or any exact decision) ambiguous, those blocks are decomposed densely.
"""
function _nl_decompose_structured(blocks; left::Bool, tolerance, dense_limit::Int)
    nb = length(blocks)
    old = Vector{Union{Nothing,_NLDenseDec}}(nothing, nb)
    fast = Vector{Union{Nothing,_NLFastBlock}}(nothing, nb)
    large = falses(nb)
    smax = Ref(0.0)   # exact σmax over densely decomposed small blocks
    for (k, B) in enumerate(blocks)
        kr, kc = size(B)
        if _nl_large_block(kr, kc, dense_limit)
            large[k] = true
            continue
        elseif B isa SparseMatrixCSC
            fast[k] = _nl_fast_block(B; left)
            fast[k] === nothing || continue
            old[k] = _nl_dense_dec(_nl_block_decomposition(Matrix(B); left, dense_limit), left)
        else
            old[k] = _nl_trivial_dec(B, left)
        end
        smax[] = _nl_dec_smax(old[k]::_NLDenseDec, smax[])
    end
    function densify!(k)
        old[k] = _nl_dense_dec(_nl_block_decomposition(Matrix(blocks[k]); left, dense_limit), left)
        fast[k] = nothing
        smax[] = _nl_dec_smax(old[k], smax[])
        return nothing
    end
    fast_bound(field) = maximum((getfield(f, field) for f in fast if f !== nothing); init=0.0)
    if any(large)
        # Same σmax estimate as `_nl_decompose_blocks`; it must not depend on
        # the unknown exact σmax of a peeled block.
        cn = maximum(_nl_colnorm_max(blocks[k]) for k in 1:nb if large[k])
        est = max(smax[], cn, fast_bound(:lo))
        for k in 1:nb
            fast[k] !== nothing && fast[k].hi > est && densify!(k)
        end
        tol = tolerance(max(smax[], cn, fast_bound(:lo)))
        for k in 1:nb
            large[k] && (old[k] = _nl_dense_dec(_nl_block_decomposition(blocks[k]; left, tol, dense_limit), left))
        end
        tlo = thi = tol
    else
        tlo, thi = tolerance(max(smax[], fast_bound(:lo))), tolerance(max(smax[], fast_bound(:hi)))
    end
    ranks = zeros(Int, nb)
    for k in 1:nb
        f = fast[k]
        f === nothing && continue
        ranks[k] = _nl_fast_rank(f, tlo, thi)
        ranks[k] < 0 && densify!(k)
    end
    if !any(large) && tlo != thi
        tlo, thi = tolerance(max(smax[], fast_bound(:lo))), tolerance(max(smax[], fast_bound(:hi)))
        if !all(d -> d === nothing || _nl_dec_stable(d, tlo, thi), old)
            for k in 1:nb
                fast[k] === nothing || densify!(k)
            end
            tlo = thi = tolerance(smax[])
        end
    end
    spaces = Vector{_NLBlockSpace}(undef, nb)
    for k in 1:nb
        f = fast[k]
        if f === nothing
            spaces[k] = _nl_space(old[k]::_NLDenseDec, tlo)
        else
            spaces[k] = _NLBlockSpace(f.pivots, f.core, f.U, ranks[k])
        end
    end
    return spaces, old
end

# Component blocks for the structured path: sparse for blocks that can be
# peeled or are large, dense for single rows/columns.
function _nl_component_blocks_structured(A::SparseMatrixCSC, rows, cols, rowpos, colpos, component, dense_limit)
    sparse_block = [min(length(r), length(c)) > 1 || _nl_large_block(length(r), length(c), dense_limit)
                    for (r, c) in zip(rows, cols)]
    blocks = Any[sparse_block[b] ? nothing : zeros(length(r), length(c)) for (b, (r, c)) in enumerate(zip(rows, cols))]
    triplets = [sparse_block[b] ? _NLTriplets() : nothing for b in eachindex(rows)]
    rv, nz = rowvals(A), nonzeros(A)
    for j in 1:size(A, 2), k in nzrange(A, j)
        i = rv[k]
        b = component[i]
        if sparse_block[b]
            _nl_push!(triplets[b], rowpos[i], colpos[j], nz[k])
        else
            blocks[b][rowpos[i], colpos[j]] += nz[k]
        end
    end
    for b in eachindex(blocks)
        sparse_block[b] && (blocks[b] = _nl_sparse(triplets[b], length(rows[b]), length(cols[b])))
    end
    return blocks
end

_nl_core_row(core::Vector{Int}, a::Int) = isempty(core) ? a : core[a]

# Storage row-space basis entries (column `idx[...]`, basis vector `offset+k`).
function _nl_emit_range!(T::_NLTriplets, s::_NLBlockSpace, idx, offset::Int)
    for (l, a) in enumerate(s.pivots)
        _nl_push!(T, idx[a], offset+l, 1.0)
    end
    p = length(s.pivots)
    U = s.U
    for k in 1:s.rank, a in axes(U, 1)
        v = U[a, k]
        iszero(v) || _nl_push!(T, idx[_nl_core_row(s.core, a)], offset+p+k, v)
    end
    return offset + p + s.rank
end

# Left range (`X`) and null (`A`) entries of one charge component; `scale` is
# indexed by local row. Returns the updated counts.
function _nl_emit_left!(X::_NLTriplets, A::_NLTriplets, s::_NLBlockSpace, rows, scale, rankq::Int, nalg::Int)
    for (l, a) in enumerate(s.pivots)
        v = 1/scale[a]
        iszero(v) || _nl_push!(X, rankq+l, rows[a], v)
    end
    p = length(s.pivots)
    U = s.U
    ncol = size(U, 2)
    rc = min(s.rank, ncol)
    for k in 1:ncol, a in axes(U, 1)
        u = U[a, k]
        # Round-off entries of (unit-norm, scaled) left null vectors would put
        # spurious support on uncancelled charge rows and fail the index check.
        k > rc && abs(u) <= 64eps() && continue
        b = _nl_core_row(s.core, a)
        v = u/scale[b]
        iszero(v) && continue
        if k <= rc
            _nl_push!(X, rankq+p+k, rows[b], v)
        else
            _nl_push!(A, nalg+k-rc, rows[b], v)
        end
    end
    return rankq + p + rc, nalg + ncol - rc
end

"""
    _nl_spaces(storage, dq0; dense_limit, structured) -> (dynamic, differential, algebraic)

`dynamic` (`n×r`) is an orthonormal basis of the row space of the physical
storage matrix; `differential` (`r×n`) and `algebraic` (`(n-r)×n`) are left
bases of the range and left null space of the row/column-scaled `dq0`, divided
by the row scales. Rank tolerances equal those of a global dense SVD;
mismatched ranks raise `CircuitSolveError`. `structured=false` decomposes every
small component with a dense SVD (reference path).
"""
function _nl_spaces(storage::SparseMatrixCSC{Float64,Int}, dq::SparseMatrixCSC{Float64,Int};
                    dense_limit::Int=_NL_DENSE_SPACE_LIMIT, row_groups=nothing, structured::Bool=true)
    n = size(dq, 1)
    if size(storage, 1) == 0
        return spzeros(n, 0), spzeros(0, n), sparse(1.0I, n, n)
    end
    # Row space of the storage matrix.
    srows, scols, srowpos, scolpos, scomp = _nl_components(storage)
    stolerance = s -> maximum(size(storage))*eps()*s
    sspaces = if structured
        first(_nl_decompose_structured(
            _nl_component_blocks_structured(storage, srows, scols, srowpos, scolpos, scomp, dense_limit);
            left=false, dense_limit, tolerance=stolerance))
    else
        sdec, stol = _nl_decompose_blocks(_nl_component_blocks(storage, srows, scols, srowpos, scolpos, scomp);
            left=false, dense_limit, tolerance=stolerance)
        [_nl_space(_nl_dense_dec(d, false), stol) for d in sdec]
    end
    D = _NLTriplets()
    r = 0
    for (s, cols) in zip(sspaces, scols)
        r = _nl_emit_range!(D, s, cols, r)
    end
    dynamic = sparse(D.I, D.J, D.V, n, r)
    # Left range / null space of the row/column-scaled charge Jacobian.
    rv = rowvals(dq)
    rowscale = zeros(n)
    for (k, v) in enumerate(nonzeros(dq))
        rowscale[rv[k]] = max(rowscale[rv[k]], abs(v))
    end
    rowscale[rowscale .== 0] .= 1
    scaled = copy(dq)
    snz = nonzeros(scaled)
    for k in eachindex(snz)
        snz[k] /= rowscale[rv[k]]
    end
    for j in 1:size(dq, 2)
        cmax = 0.0
        for k in nzrange(scaled, j)
            cmax = max(cmax, abs(snz[k]))
        end
        cmax == 0 && (cmax = 1.0)
        for k in nzrange(scaled, j)
            snz[k] /= cmax
        end
    end
    qrows, qcols, qrowpos, qcolpos, qcomp = _nl_components(scaled)
    qtolerance = s -> 64eps()*n*s
    qspaces, qdec = if structured
        _nl_decompose_structured(
            _nl_component_blocks_structured(scaled, qrows, qcols, qrowpos, qcolpos, qcomp, dense_limit);
            left=true, dense_limit, tolerance=qtolerance)
    else
        dec, qtol = _nl_decompose_blocks(_nl_component_blocks(scaled, qrows, qcols, qrowpos, qcolpos, qcomp);
            left=true, dense_limit, tolerance=qtolerance)
        ddec = Union{Nothing,_NLDenseDec}[_nl_dense_dec(d, true) for d in dec]
        [_nl_space(d, qtol) for d in ddec], ddec
    end
    X, A = _NLTriplets(), _NLTriplets()
    rankq, nalg = 0, 0
    for (c, (s, rows)) in enumerate(zip(qspaces, qrows))
        scale = view(rowscale, rows)
        ncol = length(s.pivots) + size(s.U, 2)
        rank_c = length(s.pivots) + s.rank
        isqr = qdec[c] !== nothing && qdec[c].qr
        if row_groups !== nothing && !isqr && ncol > rank_c && length(rows) > 1
            alt = _nl_group_left_basis(dq, rows, qcols[c], qrowpos, qcomp, c, rowscale, row_groups, rank_c;
                                       structured)
            if alt !== nothing
                rankq, nalg = _nl_emit_left!(X, A, alt[1], rows, alt[2], rankq, nalg)
                continue
            end
        end
        rankq, nalg = _nl_emit_left!(X, A, s, rows, scale, rankq, nalg)
    end
    rankq == r || throw(CircuitSolveError("declared physical storage and q derivative ranks disagree"))
    return dynamic, sparse(X.I, X.J, X.V, rankq, n), sparse(A.I, A.J, A.V, nalg, n)
end

"""
Left basis of one small component with rows of the same physical unit sharing
one scale (the component maximum of the per-row scales). Left null vectors are
combinations of KCL (or branch-voltage) rows whose weights are of equal size, so
this metric computes them to round-off even when the per-row scaled block is
ill conditioned (e.g. microfarad and picofarad charges sharing a cutset).
Returns `nothing` unless the rank equals `rank_c` from the per-row metric;
otherwise the block space and the local row scales. With `structured`, a peeled
decomposition with a certified rank is used when available.
"""
function _nl_group_left_basis(dq, rows, cols, rowpos, component, c, rowscale, groups, rank_c; structured::Bool=false)
    kr = length(rows)
    scale = rowscale[rows]
    for a in 1:kr, b in 1:kr
        groups[rows[a]] == groups[rows[b]] && (scale[a] = max(scale[a], rowscale[rows[b]]))
    end
    B = zeros(kr, length(cols))
    rv, nz = rowvals(dq), nonzeros(dq)
    for (b, j) in enumerate(cols), k in nzrange(dq, j)
        i = rv[k]
        component[i] == c && (B[rowpos[i], b] += nz[k]/scale[rowpos[i]])
    end
    for b in axes(B, 2)
        cmax = maximum(abs, view(B, :, b); init=0.0)
        cmax > 0 && (B[:, b] ./= cmax)
    end
    tolerance = s -> 64eps()*size(dq, 1)*s
    if structured && min(size(B)...) <= 1
        d = _nl_trivial_dec(B, true)
        tol = tolerance(maximum(d.S; init=0.0))
        if _nl_dec_stable(d, tol/_NL_RANK_MARGIN, tol*_NL_RANK_MARGIN)
            rk = _nl_dec_rank(d, tol)
            rk == rank_c || return nothing
            return _NLBlockSpace(_NL_NO_INDEX, _NL_NO_INDEX, d.U, rk), scale
        end
    elseif structured
        f = _nl_fast_block(sparse(B); left=true, force=true)
        rk = _nl_fast_rank(f, tolerance(f.lo), tolerance(f.hi))
        if rk >= 0
            length(f.pivots) + rk == rank_c || return nothing
            return _NLBlockSpace(f.pivots, f.core, f.U, rk), scale
        end
    end
    F = svd(B; full=true)
    smax = maximum(F.S; init=0.0)
    rk = count(>(tolerance(smax)), F.S)
    rk == rank_c || return nothing
    return _NLBlockSpace(_NL_NO_INDEX, _NL_NO_INDEX, F.U, rk), scale
end
