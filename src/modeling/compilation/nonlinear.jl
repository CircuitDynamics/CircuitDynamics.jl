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

function _nl_device_group(models::Vector{M}, ::Val{N}, ::Val{R}, ids, blocks,
                          pattern) where {M,N,R}
    rows, mapptr, mapcol, mapval = Int[], Int[1], Int[], Float64[]
    stampptr, stamp, storage = Int[], Int[], Bool[]
    for id in ids
        b = blocks[id]
        model = b.instance.implementation
        append!(rows, b.rows)
        first_entry = length(mapcol)+1
        mt = parent(b.map)
        for j in 1:N
            for k in nzrange(mt, j)
                push!(mapcol, rowvals(mt)[k]); push!(mapval, nonzeros(mt)[k])
            end
            push!(mapptr, length(mapcol)+1)
            push!(storage, j in model.storage_indices)
        end
        push!(stampptr, length(stamp)+1)
        for row in b.rows, e in first_entry:length(mapcol)
            push!(stamp, _nl_nzindex(pattern, row, mapcol[e]))
        end
    end
    return _DeviceGroup{M,N,R}(models, collect(Int, ids), rows, mapptr, mapcol, mapval,
        stampptr, stamp, storage)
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
        push!(charged, size(b.instance.implementation.storage, 1) > 0)
    end
    return _TerminalGroup{M,L}(models, collect(Int, ids), rows, cols, stamp, charged)
end

function _nl_assembly(K, E, blocks, n, index_check, devices=_TerminalBlock[])
    PI, PJ = Int[], Int[]
    for A in (E, K), j in 1:n, k in nzrange(A, j)
        push!(PI, rowvals(A)[k]); push!(PJ, j)
    end
    append!(PI, 1:n); append!(PJ, 1:n)
    torder = Any[]
    tmembers = Dict{Any,Vector{Int}}()
    for (id, b) in enumerate(devices)
        # Linear blocks live in the constant E/K (already in the pattern).
        _is_linear_device(b.instance.implementation) && continue
        for r in b.rows, c in b.cols
            r == 0 || c == 0 || (push!(PI, r); push!(PJ, c))
        end
        key = typeof(b.instance.implementation)
        haskey(tmembers, key) || (push!(torder, key); tmembers[key] = Int[])
        push!(tmembers[key], id)
    end
    order = Any[]
    members = Dict{Any,Vector{Int}}()
    for (id, b) in enumerate(blocks)
        model = b.instance.implementation
        _is_affine_current_charge(model) && continue
        cols = unique(rowvals(parent(b.map)))
        for row in b.rows, col in cols
            push!(PI, row); push!(PJ, col)
        end
        key = (typeof(model), length(model.coordinates), length(model.rows))
        haskey(members, key) || (push!(order, key); members[key] = Int[])
        push!(members[key], id)
    end
    pattern = sparse(PI, PJ, zeros(length(PI)), n, n)
    groups = map(order) do key
        ids = members[key]
        M = key[1]
        models = M[blocks[id].instance.implementation for id in ids]
        _nl_device_group(models, Val(key[2]), Val(key[3]), ids, blocks, pattern)
    end
    tgroups = map(torder) do M
        ids = tmembers[M]
        models = M[devices[id].instance.implementation for id in ids]
        _nl_terminal_group(models, Val(length(devices[first(ids)].cols)), ids, devices, pattern)
    end
    limiting = any(g -> any(m -> m.limit_kernel !== nothing, g.models), groups) ||
        any(g -> any(m -> m.limiter !== nothing, g.models), tgroups)
    return _NonlinearAssembly(pattern, _nl_scatter(pattern, E), _nl_scatter(pattern, K),
        (groups..., tgroups...), limiting, index_check)
end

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
        size(b.instance.implementation.storage, 1) > 0 || continue
        _is_linear_device(b.instance.implementation) && continue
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
function compile_nonlinear(assembly::ModelAssembly)
    instances = [_copy_model_instance(m) for m in assembly.instances]
    any(m->m.implementation isa RealMultiport,instances) &&
        throw(ArgumentError("nonlinear/linear RF wave mixing is unsupported; use explicit RLC constraints"))
    base = assembly.base
    elements = base === nothing ? NetlistElement[] : copy(base.elements)
    ports = base === nothing ? NetlistPort[] : copy(base.ports)
    meta = filter(m->m.implementation isa MetaComponent,instances)
    if !isempty(meta)
        append!(elements,flatten_netlist(HierarchicalNetlist(_meta_model_instance.(meta);
            components=assembly.registry.components)).elements)
    end
    allunique(getfield.(elements,:name)) || throw(ArgumentError("duplicate assembled element names"))
    models = filter(m->m.implementation isa BranchConstitutive,instances)
    terminal = filter(m->m.implementation isa TerminalDevice,instances)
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
    nn,nb = length(nodes),length(branches)
    branch_index = Dict{String,Int}(b => k for (k, b) in enumerate(branches))
    n = nn+nb+sum(length(m.implementation.coordinates)-1 for m in models;init=0)+
        sum(length(m.implementation.states) for m in terminal;init=0)
    n>0 || throw(ArgumentError("empty nonlinear assembly"))
    K, E = _NLTriplets(), _NLTriplets()
    sources = Dict{String,Vector{Float64}}()
    if primitive !== nothing
        np = length(primitive.nodes)
        ix = vcat(1:np, nn .+ (1:nb))
        for (A, T) in ((primitive.K, K), (primitive.E, E)), j in axes(A, 2), k in nzrange(A, j)
            _nl_push!(T, ix[rowvals(A)[k]], ix[j], nonzeros(A)[k])
        end
        for (key,stamp) in primitive.sources
            sources[key] = zeros(n)
            sources[key][ix] .= stamp
        end
    end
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
        local_dq, local_df = if _is_affine_current_charge(m)
            _current_charge_affine_matrices(m)
        else
            v = constitutive_values(m, zeros(ncoord))
            v.dq, nothing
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
    devices = _TerminalBlock[]
    U = _NLTriplets()
    ucol = 0
    sensed = nothing
    for instance in terminal
        m = instance.implementation
        NT, NS = length(m.terminals), length(m.states)
        states = collect(next .+ (1:NS))
        any(_is_branch_sense, instance.terminals) && sensed === nothing &&
            (sensed = Dict{String,Int}(name => k for (k, name) in enumerate(names)))
        terminal_cols = [_is_branch_sense(node) ? _nl_sensed_branch(sensed, node, instance.name) :
            _nl_node_index(index, node) for node in instance.terminals]
        cols = vcat(terminal_cols, states)
        # Sensed branch currents are read-only coordinates (no KCL row).
        rows = vcat([_is_branch_sense(node) ? 0 : c for (node, c) in zip(instance.terminals, terminal_cols)], states)
        push!(devices, _TerminalBlock(instance, rows, cols, states))
        linear = _linear_device_stamps(m)
        for (k, st) in enumerate(m.states)
            push!(names, "$(instance.name).$(st.name)")
            push!(quantities, st.quantity); push!(units, st.unit)
            push!(rownames, "$(instance.name).$(st.name)")
            # State rows of linear blocks are normalized like their (volt-scaled) states.
            rq = linear !== nothing ? :voltage : st.quantity == :voltage ? :current : :voltage
            push!(rowquantities, rq); push!(rowunits, rq == :current ? :ampere : :volt)
            push!(qnames, "$(instance.name).$(st.name)")
            push!(qunits, rq == :current ? :coulomb : :weber)
        end
        if linear !== nothing
            for (A, T) in ((linear.dq, E), (linear.df, K)), j in axes(A, 2), k in nzrange(A, j)
                r, c = rows[rowvals(A)[k]], cols[j]
                v = nonzeros(A)[k]
                r == 0 || c == 0 || iszero(v) || _nl_push!(T, r, c, v)
            end
        end
        # Declared storage coordinates mapped onto the global unknowns (rows that
        # vanish because their terminals share a node or ground are omitted).
        for k in axes(m.storage, 1)
            entries = Dict{Int,Float64}()
            for j in eachindex(cols)
                c, v = cols[j], m.storage[k, j]
                c == 0 || iszero(v) || (entries[c] = get(entries, c, 0.0)+v)
            end
            filter!(e -> !iszero(e.second), entries)
            isempty(entries) && continue
            row = length(storage_names)+1
            for (c, v) in entries
                _nl_push!(S, row, c, v)
            end
            push!(storage_names, "$(instance.name).$(m.storage_labels[k])")
            push!(storage_units, m.storage_units[k])
        end
        if linear === nothing && size(m.storage, 1) > 0
            L = NT+NS
            y0 = SVector{L,Float64}(ntuple(_ -> 0.0, L))
            dq = _terminal_jacobian(m, y0)[3]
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
        next += NS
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
        _nl_assembly(Ks,Es,blocks,n,index_check,devices),devices)
end
# Sparse dynamic/algebraic splitting of the assembled nonlinear MNA.
#
# Both the storage matrix S and the charge Jacobian dq(0) are block diagonal
# after permutation: storage rows only couple the unknowns of one capacitor
# cluster, inductor or device, and dq(0) rows only couple through shared
# columns. Every connected component is decomposed independently (closed-form
# for single rows/columns, dense SVD for small blocks, rank-revealing sparse QR
# for large ones) with the global rank tolerances of the former dense SVD.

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

# Nonzero entries (a, k, v) of a decomposition basis restricted to columns `ks`.
function _nl_basis_entries(B, ks)
    if B isa SparseMatrixCSC
        return ((rowvals(B)[p], k, nonzeros(B)[p]) for k in ks for p in nzrange(B, k))
    end
    return ((a, k, B[a, k]) for k in ks for a in axes(B, 1))
end

# Orthonormal complement of a nonzero column b: a Householder reflector whose
# first column is ±b/norm(b).
function _nl_householder(b::AbstractVector{Float64})
    k = length(b)
    nb = norm(b)
    iszero(nb) && return Matrix{Float64}(I, k, k)
    v = copy(b)
    v[1] += (b[1] >= 0 ? nb : -nb)
    H = Matrix{Float64}(I, k, k) .- (2/dot(v, v)) .* (v*v')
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

function _nl_decompose_blocks(blocks; left::Bool, tolerance, dense_limit::Int)
    small = [!_nl_large_block(size(B)..., dense_limit) for B in blocks]
    dec = Vector{Any}(undef, length(blocks))
    smax = 0.0
    for (k, B) in enumerate(blocks)
        small[k] || continue
        dec[k] = _nl_block_decomposition(B; left, dense_limit)
        isempty(dec[k].S) || (smax = max(smax, maximum(dec[k].S)))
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

"""
    _nl_spaces(storage, dq0; dense_limit) -> (dynamic, differential, algebraic)

`dynamic` (`n×r`) is an orthonormal basis of the row space of the physical
storage matrix; `differential` (`r×n`) and `algebraic` (`(n-r)×n`) are left
bases of the range and left null space of the row/column-scaled `dq0`, divided
by the row scales. Rank tolerances equal those of the former global dense SVD;
mismatched ranks raise `CircuitSolveError`.
"""
function _nl_spaces(storage::SparseMatrixCSC{Float64,Int}, dq::SparseMatrixCSC{Float64,Int};
                    dense_limit::Int=_NL_DENSE_SPACE_LIMIT, row_groups=nothing)
    n = size(dq, 1)
    if size(storage, 1) == 0
        return spzeros(n, 0), spzeros(0, n), sparse(1.0I, n, n)
    end
    # Row space of the storage matrix.
    srows, scols, srowpos, scolpos, scomp = _nl_components(storage)
    sblocks = _nl_component_blocks(storage, srows, scols, srowpos, scolpos, scomp)
    sdec, stol = _nl_decompose_blocks(sblocks; left=false, dense_limit,
        tolerance=s -> maximum(size(storage))*eps()*s)
    DI, DJ, DV = Int[], Int[], Float64[]
    r = 0
    for (d, cols) in zip(sdec, scols)
        rank_c = d.qr ? length(d.S) : count(>(stol), d.S)
        for (a, k, v) in _nl_basis_entries(d.V, 1:rank_c)
            iszero(v) || (push!(DI, cols[a]); push!(DJ, r+k); push!(DV, v))
        end
        r += rank_c
    end
    dynamic = sparse(DI, DJ, DV, n, r)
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
    qblocks = _nl_component_blocks(scaled, qrows, qcols, qrowpos, qcolpos, qcomp)
    qdec, qtol = _nl_decompose_blocks(qblocks; left=true, dense_limit,
        tolerance=s -> 64eps()*n*s)
    XI, XJ, XV = Int[], Int[], Float64[]
    AI, AJ, AV = Int[], Int[], Float64[]
    rankq, nalg = 0, 0
    for (c, (d, rows)) in enumerate(zip(qdec, qrows))
        rank_c = d.qr ? length(d.S) : count(>(qtol), d.S)
        ncol = size(d.U, 2)
        scale = rowscale
        if row_groups !== nothing && !d.qr && ncol > rank_c && length(rows) > 1
            alt = _nl_group_left_basis(dq, rows, qcols[c], rowscale, row_groups, rank_c)
            alt === nothing || ((d, scale) = alt)
        end
        for (a, k, u) in _nl_basis_entries(d.U, 1:ncol)
            i = rows[a]
            # Round-off entries of (unit-norm, scaled) left null vectors would put
            # spurious support on uncancelled charge rows and fail the index check.
            k > rank_c && abs(u) <= 64eps() && continue
            v = u/scale[i]
            iszero(v) && continue
            if k <= rank_c
                push!(XI, rankq+k); push!(XJ, i); push!(XV, v)
            else
                push!(AI, nalg+k-rank_c); push!(AJ, i); push!(AV, v)
            end
        end
        rankq += min(rank_c, ncol)
        nalg += ncol-min(rank_c, ncol)
    end
    rankq == r || throw(CircuitSolveError("declared physical storage and q derivative ranks disagree"))
    return dynamic, sparse(XI, XJ, XV, rankq, n), sparse(AI, AJ, AV, nalg, n)
end

"""
Left basis of one small component with rows of the same physical unit sharing
one scale (the component maximum of the per-row scales). Left null vectors are
combinations of KCL (or branch-voltage) rows whose weights are of equal size, so
this metric computes them to round-off even when the per-row scaled block is
ill conditioned (e.g. microfarad and picofarad charges sharing a cutset).
Returns `nothing` unless the rank equals `rank_c` from the per-row metric.
"""
function _nl_group_left_basis(dq, rows, cols, rowscale, groups, rank_c)
    local_row = Dict(i => a for (a, i) in enumerate(rows))
    scale = copy(rowscale)
    for g in unique(groups[rows])
        members = [i for i in rows if groups[i] == g]
        m = maximum(rowscale[members])
        scale[members] .= m
    end
    B = zeros(length(rows), length(cols))
    for (b, j) in enumerate(cols), k in nzrange(dq, j)
        a = get(local_row, rowvals(dq)[k], 0)
        a == 0 || (B[a, b] += nonzeros(dq)[k]/scale[rows[a]])
    end
    for b in axes(B, 2)
        cmax = maximum(abs, view(B, :, b); init=0.0)
        cmax > 0 && (B[:, b] ./= cmax)
    end
    F = svd(B; full=true)
    smax = maximum(F.S; init=0.0)
    count(>(64eps()*size(dq, 1)*smax), F.S) == rank_c || return nothing
    return (; U=F.U, S=F.S, V=F.V, qr=false), scale
end
