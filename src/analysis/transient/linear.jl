export TransientResult, solve_transient

# ---------------------------------------------------------------------------
# Demand-driven TD outputs (both engines). Results store states and sources;
# branch/device currents (`_LazyVectors`, src/core/lazy_vectors.jl), output
# rates and energies are computed from them on first access
# (`result.currents[name]`, `result.derivative`,
# `result.stored_energy`/`energy_balance`) with the same arithmetic as an
# eager pass, and cached (rates/energies under a lock; currents one task at a
# time).

# Cached value or thunk.
mutable struct _TDLazy
    lock::ReentrantLock
    derivative::Any         # Matrix{Float64} or thunk
    energy::Any             # (stored, balance) or thunk
    terms::Any              # itemized energy terms (`_TDEnergyTerms`) or nothing
end
_TDLazy(derivative, energy, terms=nothing) = _TDLazy(ReentrantLock(), derivative, energy, terms)
function _td_lazy_get!(l::_TDLazy, field::Symbol)
    lock(l.lock) do
        v = getfield(l, field)
        v isa Function || return v
        r = v()
        setfield!(l, field, r)
        return r
    end
end


"""
Owned transient samples, with `state[unknown, time]` in the compiled MNA
order. Currents are positive-to-negative; energies are in joules. `energy_balance`
is stored-energy change minus integrated source power less resistive loss.
Currents and energies of the linear engine are computed from the stored states
on first access (`currents[name]`, `stored_energy`, `energy_balance`).
"""
struct TransientResult{C<:LinearCircuit}
    circuit::C
    time::Vector{Float64}
    state::Matrix{Float64}
    currents::AbstractDict{String,Vector{Float64}}
    sources::Dict{String,Vector{Float64}}
    stored_energy::Vector{Float64}
    energy_balance::Vector{Float64}
    method::Symbol
    steps::Int
    hotspot_resistances::Dict{String,Vector{Float64}}
    hotspot_normal::Dict{String,Vector{Bool}}
    events::Vector{HotspotEvent}
    lazy::Union{Nothing,_TDLazy}
end
TransientResult(circuit::LinearCircuit, time, state, currents, sources, stored, balance, method, steps,
    resistances, normal, events, lazy=nothing) = TransientResult{typeof(circuit)}(circuit, time, state, currents,
    sources, stored, balance, method, steps, resistances, normal, events, lazy)
function Base.getproperty(r::TransientResult, s::Symbol)
    if s === :stored_energy || s === :energy_balance
        l = getfield(r, :lazy)
        l === nothing && return getfield(r, s)
        return _td_lazy_get!(l, :energy)[s === :stored_energy ? 1 : 2]::Vector{Float64}
    end
    return getfield(r, s)
end

function _transient_overrides(overrides, names, description)
    overrides isa AbstractDict || throw(ArgumentError("$description must be a name-to-value dictionary"))
    normalized = Dict(lowercase(string(name)) => value for (name, value) in overrides)
    length(normalized) == length(overrides) || throw(ArgumentError("duplicate $description names"))
    for name in keys(normalized)
        name in names || throw(ArgumentError("unknown $description name '$name'"))
    end
    return normalized
end

"""
Matrices up to this size use the dense reference factorization (with an SVD
rank check when requested) and the dense SVD descriptor split; larger ones use
`LinearSolveCache` (pivot-ratio rank test, sparse when the input is sparse) and
the structural descriptor split.
"""
const _DENSE_DESCRIPTOR_LIMIT = 64

_dense(A::AbstractSparseMatrix) = Matrix(A)
_dense(A) = A

function _transient_factor(matrix, context; check_rank=false)
    n = size(matrix, 1)
    if n > _DENSE_DESCRIPTOR_LIMIT
        # Equilibrated LU with the pivot-ratio rank test; no SVD for large n.
        return factorize!(LinearSolveCache(; context=String(context)), matrix)
    end
    # Dense reference path, bounded by _DENSE_DESCRIPTOR_LIMIT unknowns.
    matrix = _dense(matrix)
    all(isfinite, matrix) || throw(CircuitSolveError("$context contains nonfinite coefficients"))
    rows = vec(maximum(abs.(matrix); dims=2))
    all(>(0), rows) || throw(CircuitSolveError("$context is singular"))
    scaled = matrix ./ rows
    columns = vec(maximum(abs.(scaled); dims=1))
    all(>(0), columns) || throw(CircuitSolveError("$context is singular"))
    scaled ./= transpose(columns)
    if check_rank
        singular = svdvals(scaled)
        minimum(singular) > 64eps(Float64) * n * maximum(singular) ||
            throw(CircuitSolveError("$context is singular or numerically rank deficient"))
    end
    factor = lu(scaled; check=false)
    issuccess(factor) || throw(CircuitSolveError("$context is singular"))
    return (; factor, rows, columns)
end

function _transient_solve(factor, rhs)
    value = (factor.factor \ (rhs ./ factor.rows)) ./ factor.columns
    all(isfinite, value) || throw(CircuitSolveError("transient linear solve produced nonfinite values"))
    return value
end
_transient_solve(cache::LinearSolveCache, rhs::AbstractVector) = solve!(cache, rhs)
function _transient_solve(cache::LinearSolveCache, rhs::AbstractMatrix)
    value = similar(rhs, promote_type(eltype(rhs), cache.eltype))
    for j in axes(rhs, 2)
        solve!(view(value, :, j), cache, rhs[:, j])
    end
    return value
end

"""
Per-element branch data. `incidence` is a `SparseVector`; `positive`/`negative`
are unknown indices (0 for ground) for O(1) branch voltages.
"""
function _transient_branches(circuit)
    dimension = size(circuit.K, 1)
    lookup = _node_lookup(circuit.nodes)
    rows = Dict{String,Int}(name => length(circuit.nodes) + k for (k, name) in enumerate(circuit.branches))
    inductance = Dict{String,Float64}(e.name => e.value for e in circuit.netlist.elements if e.kind == :L)
    # A `Ref` counter: a reassigned variable captured by the closure below
    # would be boxed and leave the branch records' type uninferred.
    source = Ref(0)
    index(node) = node == "0" ? 0 : lookup[node]
    return map(circuit.netlist.elements) do element
        kind = element.kind
        a = _sparse_incidence(lookup, element.positive, element.negative, dimension)
        positive = index(element.positive)
        negative = index(element.negative)
        row = kind in (:L, :V, :E, :H, :T) ? rows[element.name] : 0
        kind in (:V, :I) && (source[] += 1)
        # Controlled sources: control nodes (E/G) or control branch row (F/H);
        # K: `row`/`crow` are the coupled inductor rows and `mutual` is M.
        # T: port-2 nodes and port-2 current row.
        cpositive = kind in (:E, :G, :T) ? index(element.control_positive) : 0
        cnegative = kind in (:E, :G, :T) ? index(element.control_negative) : 0
        crow = kind in (:F, :H) ? rows[element.control_source] : kind == :K ? rows[element.coupled[2]] :
            kind == :T ? rows[_tline_port2(element.name)] : 0
        kind == :K && (row = rows[element.coupled[1]])
        mutual = kind == :K ? element.value * sqrt(inductance[element.coupled[1]] * inductance[element.coupled[2]]) : 0.0
        (; element, incidence=a, row, source=kind in (:V, :I) ? source[] : 0, positive, negative,
            cpositive, cnegative, crow, mutual)
    end
end

@inline _node_value(state, i) = i == 0 ? zero(eltype(state)) : state[i]

"""
Current of a branch from positive to negative terminal for kinds whose current is
an algebraic function of the state: L/V/E/H branch unknowns, R, G and F. Returns
`nothing` for C (needs the rate), I (needs the source value) and K (no current).
"""
@inline function _algebraic_branch_current(kind, value, positive, negative, row, cpositive, cnegative, crow, state)
    if kind === :L || kind === :V || kind === :E || kind === :H || kind === :T
        return state[row]
    elseif kind === :R
        return (_node_value(state, positive) - _node_value(state, negative)) / value
    elseif kind === :G
        return value * (_node_value(state, cpositive) - _node_value(state, cnegative))
    elseif kind === :F
        return value * state[crow]
    end
    return nothing
end
_algebraic_branch_current(b, state) = _algebraic_branch_current(b.element.kind, b.element.value,
    b.positive, b.negative, b.row, b.cpositive, b.cnegative, b.crow, state)

"""Element kinds reported in transient `currents` (K couplings carry no current)."""
_reports_current(element) = element.kind != :K

"""
Current series of one branch over the columns of `state`, with the same values as
the per-sample recorders: C from the storage `derivative`, I from source values.
"""
function _branch_current_series(b, state, derivative, source_values)
    e = b.element
    e.kind == :I && return copy(source_values[e.name])
    e.kind == :C && return e.value .* vec(b.incidence' * derivative)
    e.kind == :R && return vec(b.incidence' * state) ./ e.value
    e.kind in (:L, :V, :E, :H, :T) && return vec(copy(state[b.row, :]))
    return [_algebraic_branch_current(b, view(state, :, k)) for k in axes(state, 2)]
end

@inline function _branch_voltage(branch, state)
    p, q = branch.positive, branch.negative
    return (p == 0 ? 0.0 : state[p]) - (q == 0 ? 0.0 : state[q])
end

function _transient_descriptor(circuit, branches)
    m = size(circuit.K, 1)
    circuit isa LinearCircuit && m > _DENSE_DESCRIPTOR_LIMIT &&
        return _structural_descriptor(circuit, branches)
    storage_rows = Vector{Float64}[]
    for branch in branches
        if branch.element.kind == :C
            push!(storage_rows, Vector(branch.incidence))
        elseif branch.element.kind == :L
            a = zeros(m)
            a[branch.row] = 1
            push!(storage_rows, a)
        end
    end
    storage = isempty(storage_rows) ? zeros(0, m) : reduce(vcat, transpose.(storage_rows))
    return _descriptor_split(circuit, storage)
end

function _descriptor_split(circuit, storage)
    m = size(circuit.K, 1)
    size(storage, 2) == m || throw(DimensionMismatch("storage map must match descriptor unknowns"))
    # Dense SVD split: used for assembled model circuits and LinearCircuits with
    # at most _DENSE_DESCRIPTOR_LIMIT unknowns.
    K, E = _dense(circuit.K), _dense(circuit.E)
    if size(storage, 1) == 0
        dynamic, algebraic, initialize = zeros(m, 0), Matrix{Float64}(I, m, m), zeros(0, 0)
    else
        # Rank depends on storage topology, not the magnitudes of farads/henries.
        decomposition = svd(storage; full=true)
        threshold = maximum(size(storage)) * eps(Float64) * maximum(decomposition.S)
        r = count(>(threshold), decomposition.S)
        dynamic, algebraic = decomposition.V[:, 1:r], decomposition.V[:, r+1:end]
        initialize = Diagonal(inv.(decomposition.S[1:r])) * decomposition.U[:, 1:r]'
    end
    differential_factor = isempty(dynamic) ? nothing :
        _transient_factor(dynamic' * E * dynamic, "transient storage block"; check_rank=true)
    algebraic_factor = nothing
    if !isempty(algebraic)
        block = algebraic' * K * algebraic
        cancellation = abs.(algebraic)' * abs.(K) * abs.(algebraic)
        screen = copy(block)
        screen[abs.(screen) .<= 64eps(Float64) * m .* cancellation] .= 0
        context = "transient algebraic block (floating/redundant constraints or unsupported higher-index topology)"
        _transient_factor(screen, context; check_rank=true)
        algebraic_factor = _transient_factor(block, context; check_rank=true)
    end
    return (; storage, dynamic, algebraic, initialize, differential_factor, algebraic_factor)
end

"""Least-squares storage-to-coordinate map `c = argmin ||storage*dynamic*c - s||`."""
struct _StorageCoordinates
    factor::Any
    count::Int
end
Base.:*(map::_StorageCoordinates, values::AbstractVector) =
    map.count == 0 ? zeros(0) : map.factor \ Vector{Float64}(values)

function _union_find(parent, i)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end

"""
Structural descriptor split for large `LinearCircuit`s. Storage rows are
capacitor incidences and inductor branch unit vectors, so the orthonormal
row-space basis (`dynamic`) and its orthogonal complement (`algebraic`) follow
from the capacitor graph: grounded capacitor components contribute node unit
vectors, floating components with `k` nodes a Helmert basis of the zero-sum
subspace (dynamic) and the normalized constant vector (algebraic). Branch
currents of inductors are dynamic, of voltage sources algebraic. This is the
same split as the dense SVD path, up to an orthogonal change of basis, with
sparse `dynamic`, `algebraic` and block factors.
"""
function _structural_descriptor(circuit, branches)
    m, nn = size(circuit.K, 1), length(circuit.nodes)
    parent = collect(1:nn+1)          # entry i+1 is node i; entry 1 is ground.
    storage_i, storage_j, storage_v = Int[], Int[], Float64[]
    srow = 0
    for branch in branches
        kind = branch.element.kind
        if kind == :C
            srow += 1
            p, q = branch.positive, branch.negative
            p == 0 || (push!(storage_i, srow); push!(storage_j, p); push!(storage_v, 1.0))
            q == 0 || (push!(storage_i, srow); push!(storage_j, q); push!(storage_v, -1.0))
            a, b = _union_find(parent, p + 1), _union_find(parent, q + 1)
            a == b || (parent[max(a, b)] = min(a, b))   # ground (index 1) stays a root
        elseif kind == :L
            srow += 1
            push!(storage_i, srow); push!(storage_j, branch.row); push!(storage_v, 1.0)
        end
    end
    storage = sparse(storage_i, storage_j, storage_v, srow, m)
    components = Dict{Int,Vector{Int}}()
    for node in 1:nn
        push!(get!(components, _union_find(parent, node + 1), Int[]), node)
    end
    di, dj, dv = Int[], Int[], Float64[]
    ai, aj, av = Int[], Int[], Float64[]
    r, z = 0, 0
    for root in sort!(collect(keys(components)))
        members = components[root]
        if root == 1
            for node in members
                r += 1
                push!(di, node); push!(dj, r); push!(dv, 1.0)
            end
        else
            k = length(members)
            z += 1
            for node in members
                push!(ai, node); push!(aj, z); push!(av, 1 / sqrt(k))
            end
            for j in 1:k-1
                r += 1
                scale = 1 / sqrt(j * (j + 1))
                for l in 1:j
                    push!(di, members[l]); push!(dj, r); push!(dv, scale)
                end
                push!(di, members[j+1]); push!(dj, r); push!(dv, -j * scale)
            end
        end
    end
    for branch in branches
        if branch.element.kind == :L
            r += 1
            push!(di, branch.row); push!(dj, r); push!(dv, 1.0)
        elseif branch.element.kind in (:V, :E, :H)
            z += 1
            push!(ai, branch.row); push!(aj, z); push!(av, 1.0)
        end
    end
    r + z == m || throw(CircuitSolveError("structural descriptor split lost unknowns"))
    dynamic = sparse(di, dj, dv, m, r)
    algebraic = sparse(ai, aj, av, m, z)
    initialize = _StorageCoordinates(r == 0 ? nothing : qr(storage * dynamic), r)
    differential_factor = r == 0 ? nothing :
        _transient_factor(dynamic' * circuit.E * dynamic, "transient storage block"; check_rank=true)
    algebraic_factor = nothing
    if z > 0
        block = algebraic' * circuit.K * algebraic
        cancellation = abs.(algebraic)' * abs.(circuit.K) * abs.(algebraic)
        screen = dropzeros!(block .* (abs.(block) .> 64eps(Float64) * m .* cancellation))
        context = "transient algebraic block (floating/redundant constraints or unsupported higher-index topology)"
        _transient_factor(screen, context; check_rank=true)
        algebraic_factor = _transient_factor(block, context; check_rank=true)
    end
    return (; storage, dynamic, algebraic, initialize, differential_factor, algebraic_factor)
end

function _transient_state(circuit, descriptor, coordinates, rhs)
    x = descriptor.dynamic * coordinates
    if descriptor.algebraic_factor !== nothing
        x .+= descriptor.algebraic * _transient_solve(descriptor.algebraic_factor,
            descriptor.algebraic' * (rhs - circuit.K * x))
    end
    return x
end

function _descriptor_dynamics(circuit, descriptor)
    Q = descriptor.dynamic
    r, m = size(Q, 2), size(circuit.K, 1)
    reconstruction = Matrix{Float64}(Q)
    for j in 1:r
        coordinate = zeros(r)
        coordinate[j] = 1
        reconstruction[:, j] .= _transient_state(circuit, descriptor, coordinate, zeros(m))
    end
    A = r == 0 ? zeros(0, 0) : _transient_solve(descriptor.differential_factor,
        -Matrix(transpose(Q) * circuit.K * reconstruction))
    return (; A, reconstruction)
end

function _transient_initial(circuit, descriptor, branches, initial, rhs, atol, rtol)
    storage_branches = filter(b -> b.element.kind in (:C, :L), branches)
    return _descriptor_initial(circuit, descriptor, [b.element.name for b in storage_branches],
        initial, rhs, atol, rtol)
end

function _descriptor_initial(circuit, descriptor, names, initial, rhs, atol, rtol)
    if initial === nothing
        factor = _transient_factor(circuit.K,
            "transient DC equilibrium initialization (supply initial C voltages/L currents if DC is underdetermined)")
        return _transient_solve(factor, rhs)
    end
    values = _transient_overrides(initial, names, "initial storage")
    storage = Float64[_check_real(get(values, name, 0.0), "initial $name") for name in names]
    coordinates = descriptor.initialize * storage
    dynamic_state = descriptor.dynamic * coordinates
    actual = descriptor.storage * dynamic_state
    scale = abs.(descriptor.storage) * abs.(dynamic_state)
    for (k, name) in enumerate(names)
        abs(actual[k] - storage[k]) <= atol + rtol * max(abs(storage[k]), scale[k]) ||
            throw(CircuitSolveError("inconsistent initial storage value for $name; capacitor voltage loops must agree"))
    end
    return _transient_state(circuit, descriptor, coordinates, rhs)
end

function _transient_inputs(laws, dimension, time)
    values = Vector{Float64}(undef, length(laws))
    rhs = zeros(dimension)
    for (k, source) in enumerate(laws)
        value = source.law isa Real ? source.law : source.law(time)
        values[k] = _check_real(value, "source $(source.name) at t=$time s")
        rhs .+= source.stamp .* values[k]
    end
    all(isfinite, rhs) || throw(CircuitSolveError("transient sources overflowed at t=$time s"))
    return values, rhs
end

"""In-place `_transient_inputs` (same arithmetic); messages are built only on failure."""
function _transient_inputs!(values, rhs, laws, time)
    fill!(rhs, 0.0)
    for (k, source) in enumerate(laws)
        value = source.law isa Real ? source.law : source.law(time)
        values[k] = value isa Real && !(value isa Bool) && isfinite(value) ? Float64(value) :
            _check_real(value, "source $(source.name) at t=$time s")
        if hasproperty(source, :indices)
            # Only stamp nonzeros; zero entries would add exact zeros.
            @inbounds for i in source.indices
                rhs[i] += source.stamp[i] * values[k]
            end
        else
            rhs .+= source.stamp .* values[k]
        end
    end
    all(isfinite, rhs) || throw(CircuitSolveError("transient sources overflowed at t=$time s"))
    return nothing
end

function _transient_energy(branches, state)
    energy = 0.0
    for branch in branches
        element = branch.element
        if element.kind == :C
            energy += element.value * abs2(_branch_voltage(branch, state)) / 2
        elseif element.kind == :L
            energy += element.value * abs2(state[branch.row]) / 2
        elseif element.kind == :K
            energy += branch.mutual * state[branch.row] * state[branch.crow]
        end
    end
    isfinite(energy) || throw(CircuitSolveError("transient stored energy overflowed"))
    return energy
end

function _transient_power(branches, state, sources)
    power = 0.0
    for branch in branches
        v = _branch_voltage(branch, state)
        kind = branch.element.kind
        if kind == :R
            power -= abs2(v) / branch.element.value
        elseif kind in (:V, :I)
            current = kind == :V ? state[branch.row] : sources[branch.source]
            power -= v * current
        elseif kind in (:E, :G, :F, :H)
            # Controlled sources deliver -v*i like independent sources.
            power -= v * _algebraic_branch_current(branch, state)
        end

    end
    isfinite(power) || throw(CircuitSolveError("transient power overflowed"))
    return power
end

"""
Typed, element-ordered branch data for the per-step power and per-sample energy
sums (same terms and summation order as the branch-tuple versions).
"""
struct _BranchTerms
    kind::Vector{Symbol}
    positive::Vector{Int}
    negative::Vector{Int}
    value::Vector{Float64}
    row::Vector{Int}
    source::Vector{Int}
    cpositive::Vector{Int}
    cnegative::Vector{Int}
    crow::Vector{Int}
end
# For K terms `value` holds the mutual inductance M (energy M*i1*i2).
_branch_terms(branches) = _BranchTerms([b.element.kind for b in branches],
    [b.positive for b in branches], [b.negative for b in branches],
    [b.element.kind == :K ? b.mutual : b.element.value for b in branches],
    [b.row for b in branches], [b.source for b in branches],
    [b.cpositive for b in branches], [b.cnegative for b in branches], [b.crow for b in branches])

@inline _term_current(t, k, state) = _algebraic_branch_current(t.kind[k], t.value[k],
    t.positive[k], t.negative[k], t.row[k], t.cpositive[k], t.cnegative[k], t.crow[k], state)

@inline _term_voltage(t::_BranchTerms, k, state) =
    (t.positive[k] == 0 ? 0.0 : state[t.positive[k]]) - (t.negative[k] == 0 ? 0.0 : state[t.negative[k]])

function _transient_energy(t::_BranchTerms, state)
    energy = 0.0
    @inbounds for k in eachindex(t.kind)
        if t.kind[k] === :C
            energy += t.value[k] * abs2(_term_voltage(t, k, state)) / 2
        elseif t.kind[k] === :L
            energy += t.value[k] * abs2(state[t.row[k]]) / 2
        elseif t.kind[k] === :K
            energy += t.value[k] * state[t.row[k]] * state[t.crow[k]]
        end
    end
    isfinite(energy) || throw(CircuitSolveError("transient stored energy overflowed"))
    return energy
end

function _transient_power(t::_BranchTerms, state, sources)
    power = 0.0
    @inbounds for k in eachindex(t.kind)
        kind = t.kind[k]
        if kind === :R
            power -= abs2(_term_voltage(t, k, state)) / t.value[k]
        elseif kind === :V
            power -= _term_voltage(t, k, state) * state[t.row[k]]
        elseif kind === :I
            power -= _term_voltage(t, k, state) * sources[t.source[k]]
        elseif kind === :E || kind === :G || kind === :F || kind === :H
            power -= _term_voltage(t, k, state) * _term_current(t, k, state)
        end
    end
    isfinite(power) || throw(CircuitSolveError("transient power overflowed"))
    return power
end

_circuit_energy(circuit, branches, state) = _transient_energy(branches, state)
_circuit_power(circuit, branches, state, sources) = _transient_power(branches, state, sources)

function _record_currents!(columns, column, t::_BranchTerms, branches, state, rate, values)
    @inbounds for k in eachindex(t.kind)
        kind = t.kind[k]
        (kind === :K || isempty(columns[k])) && continue   # empty: not recorded
        current = if kind === :L || kind === :V
            state[t.row[k]]
        elseif kind === :R
            _term_voltage(t, k, state) / t.value[k]
        elseif kind === :C
            t.value[k] * _term_voltage(t, k, rate)
        elseif kind === :I
            values[t.source[k]]
        else
            _term_current(t, k, state)
        end
        isfinite(current) ||
            throw(CircuitSolveError("transient current overflowed for $(branches[k].element.name)"))
        columns[k][column] = current
    end
    return nothing
end


"""
Linear one-step operator `(E/h + θK) x⁺ = (E/h - (1-θ)K) x + rhs`. Sparse
descriptors keep one fixed pattern for both matrices; above
`_DENSE_DESCRIPTOR_LIMIT` unknowns a single `LinearSolveCache` is reused, so a
step-size change costs one numeric refactorization.
"""
mutable struct _LinearStepper{M,P}
    K::M
    E::M
    theta::Float64
    step::Float64
    pattern::P
    A::Any
    B::Any
    factor::Any
    cache::Union{Nothing,LinearSolveCache}
end

function _linear_stepper(K, E, theta)
    if K isa SparseMatrixCSC && E isa SparseMatrixCSC
        pattern = _frequency_pattern(K, E, Float64)
        cache = size(K, 1) > _DENSE_DESCRIPTOR_LIMIT ? LinearSolveCache() : nothing
        return _LinearStepper(K, E, Float64(theta), 0.0, pattern, copy(pattern.matrix),
            copy(pattern.matrix), nothing, cache)
    end
    return _LinearStepper(K, E, Float64(theta), 0.0, nothing, nothing, nothing, nothing, nothing)
end

# Entry-wise identical to the dense `E/step + θK` and `E/step - (1-θ)K`.
function _fill_step!(a, b, kv, ev, kmap, emap, theta, step)
    fill!(a, 0.0); fill!(b, 0.0)
    @inbounds for p in eachindex(kv)
        a[kmap[p]] += theta * kv[p]
    end
    @inbounds for p in eachindex(ev)
        a[emap[p]] += ev[p] / step
        b[emap[p]] += ev[p] / step
    end
    @inbounds for p in eachindex(kv)
        b[kmap[p]] -= (1 - theta) * kv[p]
    end
    return nothing
end

"""
Relative step tolerance of the linear engine. The factorization is reused
when a step matches the factored step to this tolerance, which absorbs the
floating-point jitter of output grids (`range(0, T; length=N)`, decimal
SPICE times: steps late in a run differ by ulp(t)/h ≈ 1e-10 relative); the
factored step is then used consistently in both the implicit matrix and the
explicit right-hand side (a time-step perturbation far below the method's
truncation error). Output intervals are split into `ceil(ratio)` equal
pieces with `ratio = interval/maxstep` rounded down when it exceeds an
integer by at most this tolerance (a piece may exceed `maxstep` by 1e-9
relative), so the piece count does not flip between neighbouring intervals.
"""
const _LINEAR_STEP_RTOL = 1e-9

_step_solve!(x, cache::LinearSolveCache, b) = solve!(x, cache, b)
_step_solve!(x, factor, b) = copyto!(x, _transient_solve(factor, b))

_step_reusable(s, step) = step == s.step ||
    (s.step > 0 && abs(step - s.step) <= _LINEAR_STEP_RTOL * step)

_linear_pieces(ratio) = max(1, ceil(Int, ratio * (1 - _LINEAR_STEP_RTOL)))

function _linear_step!(s::_LinearStepper, step, time)
    context = "transient step at t=$time s"
    theta = s.theta
    if s.pattern === nothing
        s.factor = _transient_factor(s.E / step + theta * s.K, context)
        s.B = s.E / step - (1 - theta) * s.K
    else
        _fill_step!(nonzeros(s.A), nonzeros(s.B), nonzeros(s.K), nonzeros(s.E),
            s.pattern.kmap, s.pattern.emap, theta, step)
        s.factor = s.cache === nothing ? _transient_factor(s.A, context) :
            factorize!(s.cache, s.A; context)
    end
    s.step = step
    return s
end

"""
    solve_transient(circuit, times; waveforms=Dict(), initial=nothing,
                    method=:trapezoidal, maxstep=nothing, breakpoints=[],
                    maxsteps=1_000_000, initial_atol=0, initial_rtol=1e-10,
                    nanowires=Dict(), rtol=1e-5, atol=1e-10,
                    resistance_atol=1e-4, minstep=1e-18, maxiters=20, save=:all, optimize=:none)

Integrate the same linear `E*dx/dt + K*x = source(t)` used by AC/HB, without
inverting E. Supports regular index-1 RLC descriptors and algebraic circuits.
Sources use netlist waveforms when present, otherwise DC values; overrides are real constants or
deterministic callables `law(time_seconds)` in volts/amperes. AC cards do not
implicitly create waveforms.

`initial=nothing` solves equilibrium for the actual sources at the first time.
An initial dictionary sets capacitor voltages and inductor currents; omitted
storage values are zero. Incompatible capacitor-loop values are rejected.
Algebraic unknowns are solved, not supplied or silently regularized.

Steps end at every output time and explicit breakpoint, and are bounded by
`maxstep` when supplied. There is no adaptive error estimator: refine maxstep
to establish accuracy. At breakpoints sources are evaluated just to the left,
then exactly at the breakpoint; stored states remain continuous. Saved samples
are right-sided. `:backward_euler` is also supported for dissipative startup.
Descriptors above 64 unknowns use sparse factorizations and a structural
storage split. Consecutive steps equal to 1e-9 relative (output-grid
rounding) reuse one factorization with that factored step, and an output
interval within 1e-9 relative of a multiple of `maxstep` is split into that
many pieces.

Outputs are demand-driven: states, source values and the integrated power
are recorded at the output times; `currents[name]` (capacitors: from the
consistent rates, one storage-block solve per sample on first need),
`stored_energy` and `energy_balance` are computed from them on first access
and cached (`run_netlist` only touches the vectors that `.save`/`.meas` use).
`save` ([`OutputSelection`](@ref): `:all` or selectors such as `"V(out)"`,
`"I(R1)"`, `:currents`) limits `currents` to the selected elements unless
`:currents` is selected; states are always complete. `optimize` (`:none`
default, `:exact`, `:reduced`) integrates the circuit optimized for `save`
([`optimize_for_selection`](@ref)) and returns a `SelectedResult` with the
original names: `:exact` is exact (same equations, same step grid);
`:reduced` also inserts PRIMA blocks validated to `tolerance` over `bandwidth`
Hz (required) and integrates with the general engine on the same fixed grid.

The preceding integration description applies when `nanowires` is empty.
Linear accuracy is controlled by output spacing and `maxstep` refinement,
not `rtol` or `atol`. `initial_atol` and `initial_rtol` check storage
initialization compatibility; they are not integration error tolerances.
The hotspot-only options `rtol`, `atol`, `resistance_atol`, `minstep` and
`maxiters` are accepted but unused by the linear branch.

With nonempty `nanowires`, each host inductor gets an in-series hotspot event
device integrated by the adaptive nonlinear TD engine with located
switching/retrapping/bound events (see [Superconducting nanowires](https://www.itstorque.com/CircuitDynamics.jl/stable/nanowires/#Hotspots-in-netlists)). Its `rtol`
(local-error `reltol`, `trtol = 1`) and `atol` control storage-coordinate
error, `resistance_atol` controls resistance error, `minstep` bounds adaptive
steps, and `maxiters` bounds Newton iterations. `maxstep` and `maxsteps` apply
to both branches; initialization compatibility still uses
`initial_atol`/`initial_rtol`.
"""
function _solve_linear_transient(circuit, times; waveforms=Dict(), initial=nothing,
                         method=:trapezoidal, maxstep=nothing, breakpoints=[],
                         maxsteps=1_000_000, initial_atol=0, initial_rtol=1e-10,
                         nanowires=Dict(), rtol=1e-5, atol=1e-10,
                         resistance_atol=1e-4, minstep=1e-18, maxiters=20, save=:all, optimize::Symbol=:none,
                         tolerance=nothing, bandwidth=nothing)
    @nospecialize save
    nanowires isa AbstractDict || throw(ArgumentError("nanowires must be a branch-to-attachment dictionary"))
    # Output-driven optimization: solve the circuit optimized for `save` and
    # return its result under the original names (`SelectedResult`).
    if optimize !== :none
        r = _optimized_transient(circuit, times, save, optimize, tolerance, bandwidth; waveforms, initial,
            method, maxstep, breakpoints, maxsteps, initial_atol, initial_rtol, nanowires, rtol, atol,
            resistance_atol, minstep, maxiters)
        r === nothing || return r
    end
    selected = _linear_save_selection(circuit, save)
    isempty(nanowires) || return _solve_hotspot(circuit, times; waveforms, initial, method, maxstep, breakpoints, maxsteps, initial_atol,
        initial_rtol, nanowires, rtol, atol, resistance_atol, minstep, maxiters)
    samples = collect(times)
    samples isa AbstractVector || throw(ArgumentError("times must be one-dimensional"))
    time = [_check_real(t, "output time"; minimum=0) for t in samples]
    length(time) >= 2 && all(>(0), diff(time)) ||
        throw(ArgumentError("times must contain at least two strictly increasing samples"))
    method in (:trapezoidal, :backward_euler) ||
        throw(ArgumentError("method must be :trapezoidal or :backward_euler"))
    limit = maxstep === nothing ? nothing : _check_real(maxstep, "maxstep"; minimum=0, strict=true)
    count_limit = _hb_integer(maxsteps, "maxsteps"; minimum=1)
    atol = _check_real(initial_atol, "initial_atol"; minimum=0)
    rtol = _check_real(initial_rtol, "initial_rtol"; minimum=0)
    points = collect(breakpoints)
    points isa AbstractVector || throw(ArgumentError("breakpoints must be one-dimensional"))
    breaks = [_check_real(t, "breakpoint"; minimum=first(time)) for t in points]
    all(<=(last(time)), breaks) || throw(ArgumentError("breakpoints must lie within the output interval"))
    source_elements = filter(e -> e.kind in (:V, :I), circuit.netlist.elements)
    overrides = _transient_overrides(waveforms, [e.name for e in source_elements], "waveform")
    laws = [(name=e.name, stamp=circuit.source_stamps[e.name],
             law=get(overrides, e.name, e.waveform === nothing ? e.dc : e.waveform),
             indices=findall(!iszero, circuit.source_stamps[e.name]))
            for e in source_elements]
    for source in laws
        append!(breaks, source_breakpoints(source.law, first(time), last(time)))
    end
    breaks = sort!(unique(breaks))
    events = sort!(unique(vcat(time, breaks)))
    for source in laws
        source.law isa Real || applicable(source.law, first(time)) ||
            throw(ArgumentError("waveform $(source.name) must be a real constant or callable"))
    end
    m, nt = size(circuit.K, 1), length(time)
    size(circuit.K) == size(circuit.E) == (m, m) ||
        throw(DimensionMismatch("transient descriptor matrices must be square and equally sized"))
    _all_finite(circuit.K) && _all_finite(circuit.E) ||
        throw(ArgumentError("transient descriptor matrices must be finite"))
    branches = _transient_branches(circuit)
    descriptor = _transient_descriptor(circuit, branches)
    values, rhs = _transient_inputs(laws, m, first(time))
    state = _transient_initial(circuit, descriptor, branches, initial, rhs, atol, rtol)
    initial_energy = _circuit_energy(circuit, branches, state)
    # Recorded per output: states, source values and the integrated power;
    # currents, rates and energies follow lazily (`_linear_lazy_outputs`).
    buffers = (; state=zeros(m, nt), sources=Dict{String,Vector{Float64}}(law.name => zeros(nt) for law in laws),
        source_matrix=zeros(length(laws), nt), work=zeros(nt), terms=_branch_terms(branches))
    work, steps, output = 0.0, 0, 2
    _transient_record!(buffers, 1, laws, state, values, work)
    theta = method == :trapezoidal ? 0.5 : 1.0
    stepper = _linear_stepper(circuit.K, circuit.E, theta)
    work_rhs, new_state, midpoint = zeros(m), zeros(m), zeros(m)
    new_values, new_rhs, mid_values = similar(values), zeros(m), similar(values)
    for event in 2:length(events)
        start, stop = events[event-1], events[event]
        ratio = limit === nothing ? 1.0 : (stop - start) / limit
        isfinite(ratio) && ratio <= count_limit - steps ||
            throw(CircuitSolveError("transient maxsteps exceeded before t=$stop s"))
        pieces = _linear_pieces(ratio)
        pieces <= count_limit - steps || throw(CircuitSolveError("transient maxsteps exceeded before t=$stop s"))
        left = start
        for piece in 1:pieces
            right = piece == pieces ? stop : start + (stop - start) * (piece / pieces)
            step = right - left
            step > 0 || throw(CircuitSolveError("transient step is not representable at t=$left s"))
            evaluation_time = piece == pieces && stop in breaks ? prevfloat(stop) : right
            _transient_inputs!(new_values, new_rhs, laws, evaluation_time)
            _step_reusable(stepper, step) || _linear_step!(stepper, step, right)
            mul!(work_rhs, stepper.B, state)
            @. work_rhs = work_rhs + (1 - theta) * rhs + theta * new_rhs
            _step_solve!(new_state, stepper.factor, work_rhs)
            @. midpoint = (1 - theta) * state + theta * new_state
            @. mid_values = (1 - theta) * values + theta * new_values
            work += step * _circuit_power(circuit, buffers.terms, midpoint, mid_values)
            isfinite(work) || throw(CircuitSolveError("transient integrated power overflowed at t=$right s"))
            state, new_state = new_state, state
            values, new_values = new_values, values
            rhs, new_rhs = new_rhs, rhs
            steps += 1
            left = right
        end
        if stop in breaks
            values, rhs = _transient_inputs(laws, m, stop)
            state = _transient_state(circuit, descriptor, descriptor.dynamic' * state, rhs)
        end
        if stop == time[output]
            _transient_record!(buffers, output, laws, state, values, work)
            output += 1
        end
    end
    currents, lazy = _linear_lazy_outputs(circuit, descriptor, branches, buffers.terms, laws, time,
        buffers.state, buffers.source_matrix, buffers.work, initial_energy, selected)
    return (; time, buffers.state, currents, buffers.sources, method, steps, lazy)
end

function _transient_record!(buffers, column, laws, state, values, work)
    buffers.state[:, column] .= state
    for (k, law) in enumerate(laws)
        buffers.sources[law.name][column] = values[k]
        buffers.source_matrix[k, column] = values[k]
    end
    buffers.work[column] = work
    return nothing
end

# Lazy currents and energies of a linear run from its recorded states:
# resistor/inductor/source/controlled-source currents per element from the
# states, capacitor currents from the consistent rates (one storage-block
# solve per sample, computed once for all capacitors on first need), stored
# energy and balance (stored − initial − integrated power). Same arithmetic
# as the former eager per-output recording.
# `save` (`OutputSelection`): currents kept (`nothing`: all).
function _linear_save_selection(circuit, save)
    sel = OutputSelection(save)
    _, elements = selection_keep_set(sel, circuit)
    return _selects_all_currents(sel) ? nothing : Set{String}(elements)
end

function _linear_lazy_outputs(circuit, descriptor, branches, terms, laws, time, X, S, work, initial_energy,
        selected=nothing)
    m, nt = size(X)
    rates = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
    rate_lock = ReentrantLock()
    function rate_matrix()
        lock(rate_lock) do
            rates[] === nothing || return rates[]
            R = zeros(m, nt)
            if descriptor.differential_factor !== nothing
                values, rhs = zeros(length(laws)), zeros(m)
                for j in 1:nt
                    _transient_inputs!(values, rhs, laws, time[j])
                    residual = rhs - circuit.K * X[:, j]
                    mul!(view(R, :, j), descriptor.dynamic, _transient_solve(descriptor.differential_factor,
                        descriptor.dynamic' * residual))
                end
            end
            rates[] = R
        end
    end
    currents = _LazyVectors{Float64}()
    for (k, b) in enumerate(branches)
        _reports_current(b.element) || continue
        name = b.element.name
        selected === nothing || lowercase(name) in selected || continue
        currents.pending[name] = () -> begin
            kind = terms.kind[k]
            R = kind === :C ? rate_matrix() : X
            out = Vector{Float64}(undef, nt)
            @inbounds for j in 1:nt
                x = view(X, :, j)
                current = if kind === :L || kind === :V
                    x[terms.row[k]]
                elseif kind === :R
                    _term_voltage(terms, k, x) / terms.value[k]
                elseif kind === :C
                    terms.value[k] * _term_voltage(terms, k, view(R, :, j))
                elseif kind === :I
                    S[terms.source[k], j]
                else
                    _term_current(terms, k, x)
                end
                isfinite(current) || throw(CircuitSolveError("transient current overflowed for $name"))
                out[j] = current
            end
            out
        end
    end
    energy = () -> begin
        stored = [_circuit_energy(circuit, terms, view(X, :, j)) for j in 1:nt]
        (stored, stored .- initial_energy .- work)
    end
    names = [b.element.name for b in branches]
    itemized = _TDEnergyTerms(components -> _energy_terms_series(time, X, S, terms, names, (), nothing,
        nothing, String[], nothing, components), nothing)
    return currents, _TDLazy(nothing, energy, itemized)
end

function solve_transient(circuit::LinearCircuit{T}, times; engine::Symbol=:legacy, kwargs...) where T
    _forward_scalar(T) && throw(ArgumentError(
        "ForwardDiff circuit-parameter AD currently supports linear DC/AC, not transient analysis"))
    engine in (:legacy, :unified) || throw(ArgumentError("engine must be :legacy or :unified"))
    if get(kwargs, :optimize, :none) !== :none
        # Optimized for the saved outputs; the optimized circuit is solved by
        # this same entry (engine, T lines) with `optimize=:none`.
        rest = Dict{Symbol,Any}(k => v for (k, v) in kwargs if !(k in (:save, :optimize, :tolerance, :bandwidth)))
        engine === :legacy || (rest[:engine] = engine)
        r = _optimized_transient(circuit, times, get(kwargs, :save, :all), kwargs[:optimize],
            get(kwargs, :tolerance, nothing), get(kwargs, :bandwidth, nothing); rest...)
        r === nothing || return r
        kwargs = Dict{Symbol,Any}(k => v for (k, v) in kwargs if !(k in (:optimize, :tolerance, :bandwidth)))
    end
    engine === :unified && return solve_transient_unified(circuit, times; kwargs...)
    _has_tlines(circuit) && isempty(get(kwargs, :nanowires, Dict())) &&
        return _solve_tline_linear_transient(circuit, times; kwargs...)
    result = _solve_linear_transient(circuit, times; kwargs...)
    result isa TransientResult && return result
    return TransientResult(circuit, result.time, result.state, result.currents, result.sources,
        Float64[], Float64[], result.method, result.steps,
        Dict{String,Vector{Float64}}(), Dict{String,Vector{Bool}}(), HotspotEvent[], result.lazy)
end

@doc (@doc _solve_linear_transient) solve_transient

# Hotspot-only and initialization-check keywords of the linear engine, which the
# adaptive engine does not take.
const _TLINE_LINEAR_DROPPED = (:initial_atol, :initial_rtol, :nanowires, :rtol, :atol,
    :resistance_atol, :maxiters)
# (`save` is passed on: the adaptive engine takes the same names.)

"""
Linear circuits with ideal `T` lines integrate on the adaptive nonlinear TD
engine (method of characteristics, `delays.jl`): the fixed-step linear engine
has no delay history. Keywords: `waveforms`, `initial` (storage dictionary;
omitted C voltages/L currents are zero, as in the linear engine), `method`,
`maxstep`, `breakpoints`, `maxsteps`, `minstep`, and adaptive-engine keywords
(`reltol`, `vntol`, `abstol`, `energy`, ...). Stored energy includes the energy
in flight on the lines (see the nonlinear `solve_transient`).
"""
function _solve_tline_linear_transient(circuit::LinearCircuit, times; initial=nothing, kwargs...)
    options = Dict{Symbol,Any}(k => v for (k, v) in kwargs if !(k in _TLINE_LINEAR_DROPPED))
    c = compile_nonlinear(ModelAssembly(ModelRegistry(), circuit.netlist))
    c.nodes == circuit.nodes && c.branches == circuit.branches ||
        throw(ArgumentError("internal: T-line circuit ordering differs between linear and nonlinear compilation"))
    init = initial
    if initial isa AbstractDict
        given = _transient_overrides(initial, c.storage_names, "initial storage")
        init = Dict{String,Float64}(name => Float64(get(given, name, 0.0)) for name in c.storage_names)
    end
    r = solve_transient(c, times; initial=init, options...)
    # Energies stay lazy (shared with the nonlinear result).
    return TransientResult(circuit, r.time, r.state, r.currents, r.sources, Float64[],
        Float64[], r.method, r.steps, Dict{String,Vector{Float64}}(),
        Dict{String,Vector{Bool}}(), HotspotEvent[], getfield(r, :lazy))
end

solve_transient(netlist::Netlist, times; kwargs...) =
    solve_transient(compile_netlist(netlist), times; kwargs...)

node_voltage(result::TransientResult, positive, negative="0") =
    _node_difference(result.circuit.nodes, _node_name(positive), _node_name(negative), result.state)

function branch_current(result::TransientResult, name)
    key = lowercase(string(name))
    haskey(result.currents, key) || throw(ArgumentError("unknown circuit element '$name'"))
    return copy(result.currents[key])
end

"""
    hotspot_resistance(result::TransientResult, name) -> Vector{Float64}

Hotspot resistance (Ω) of the attachment on host inductor `name` at the
result's sample times (`solve_transient(...; nanowires=...)`).
"""
function hotspot_resistance(result::TransientResult, name)
    key = lowercase(string(name))
    haskey(result.hotspot_resistances, key) || throw(ArgumentError("unknown hotspot '$name'"))
    return copy(result.hotspot_resistances[key])
end
