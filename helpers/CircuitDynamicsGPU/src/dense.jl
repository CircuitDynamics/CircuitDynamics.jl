struct DenseMNAAdapter{T<:AbstractFloat} <: AbstractSimulationAdapter
    node_names::Vector{String}
    branch_names::Vector{String}
    sources::Vector{CircuitDynamics.NetlistElement}
    K::Matrix{T}
    E::Matrix{T}
    source_matrix::Matrix{T}
    laws::Vector{BranchLaw{T}}
    law_positive::Vector{Int}
    law_negative::Vector{Int}
    law_rows::Vector{Int}
    storage::Matrix{T}
    storage_names::Vector{String}
    state_scales::Vector{T}
    row_scales::Vector{T}
    energy_map::Matrix{T}
    energy_weights::Vector{T}
end

function _dense_integer(value, name)
    value isa Integer && !(value isa Bool) && value > 0 ||
        throw(ArgumentError("$name must be a positive integer"))
    return Int(value)
end

function _dense_real(value, name; positive=false)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("$name must be real"))
    number = Float64(value)
    isfinite(number) && (positive ? number > 0 : number >= 0) ||
        throw(ArgumentError("$name must be finite and $(positive ? "positive" : "nonnegative")"))
    return number
end

function _dense_incidence(nodes, positive, negative, n, ::Type{T}) where T
    a = zeros(T, n)
    positive == "0" || (a[nodes[positive]] += one(T))
    negative == "0" || (a[nodes[negative]] -= one(T))
    return a
end

"""Retain the original, unreduced node KCL and constitutive charge/flux equations."""
function build_dense(snapshot, ::Type{T}; max_unknowns=512) where {T<:AbstractFloat}
    T in (Float32, Float64) || throw(ArgumentError("dense precision must be Float32 or Float64"))
    limit = _dense_integer(max_unknowns, "max_unknowns")
    elements, instances = snapshot.elements, snapshot.instances
    names = vcat(getfield.(elements, :name), getfield.(instances, :name))
    allunique(names) || throw(GPUCompileError(:duplicate_names, "assembled branch names must be unique"))
    nodes = String[]
    seen_nodes = Set{String}()
    for element in elements, node in (element.positive, element.negative)
        if node != "0" && !(node in seen_nodes)
            push!(nodes, node); push!(seen_nodes, node)
        end
    end
    for instance in instances
        length(instance.ports) == 1 ||
            throw(GPUCompileError(:unsupported_model, "$(instance.name) must have one oriented branch port"))
        for node in (only(instance.ports).positive, only(instance.ports).negative)
            if node != "0" && !(node in seen_nodes)
                push!(nodes, node); push!(seen_nodes, node)
            end
        end
    end
    branches = [e.name for e in elements if e.kind in (:L, :V)]
    nn, nb = length(nodes), length(branches)
    n = nn + nb + length(instances)
    n > 0 || throw(GPUCompileError(:empty_topology, "the circuit has no MNA unknowns"))
    n <= limit || throw(GPUCompileError(:max_unknowns,
        "$n original MNA unknowns exceed max_unknowns=$limit"))
    for port in snapshot.ports, node in (port.positive, port.negative)
        node == "0" || node in seen_nodes ||
            throw(GPUCompileError(:unknown_node, "port $(port.name) refers to unknown node $node"))
    end
    node_index = Dict(name => j for (j, name) in enumerate(nodes))
    branch_index = Dict(name => nn + j for (j, name) in enumerate(branches))
    sources = [e for e in elements if e.kind in (:V, :I)]
    source_index = Dict(e.name => j for (j, e) in enumerate(sources))
    K, E, B = zeros(T, n, n), zeros(T, n, n), zeros(T, n, length(sources))
    storage_rows, storage_names = Vector{T}[], String[]
    energy_rows, energy_weights = Vector{T}[], T[]
    state_scales = vcat(fill(T(1e-3), nn), fill(T(1e-6), nb + length(instances)))
    row_scales = vcat(fill(T(1e-6), nn), fill(T(1e-3), nb), zeros(T, length(instances)))
    for element in elements
        a = _dense_incidence(node_index, element.positive, element.negative, n, T)
        if element.kind in (:R, :L, :C)
            isfinite(T(element.value)) && T(element.value) > zero(T) ||
                throw(GPUCompileError(:precision_overflow, "$(element.name) is not representable in $T"))
        end
        if element.kind == :R
            K .+= (a * a') ./ T(element.value)
        elseif element.kind == :C
            E .+= T(element.value) .* (a * a')
            push!(storage_rows, a); push!(storage_names, element.name)
            push!(energy_rows, a); push!(energy_weights, T(element.value))
        elseif element.kind in (:L, :V)
            row = branch_index[element.name]
            K[:, row] .+= a
            K[row, :] .+= a
            if element.kind == :L
                E[row, row] = -T(element.value)
                s = zeros(T, n); s[row] = one(T)
                push!(storage_rows, s); push!(storage_names, element.name)
                push!(energy_rows, s); push!(energy_weights, T(element.value))
            else
                B[row, source_index[element.name]] = one(T)
            end
        elseif element.kind == :I
            B[:, source_index[element.name]] .= -a
        else
            throw(GPUCompileError(:unsupported_element, "unsupported primitive $(element.kind)"))
        end
    end
    laws = BranchLaw{T}[]
    positive, negative, rows = Int[], Int[], Int[]
    for (j, instance) in enumerate(instances)
        model, port = instance.implementation, only(instance.ports)
        law = adapt_law(model, T; name=instance.name)
        length(model.coordinates) == 2 && length(model.rows) == 1 ||
            throw(GPUCompileError(:unsupported_model, "$(instance.name) requires a two-coordinate branch law"))
        row = nn + nb + j
        a = _dense_incidence(node_index, port.positive, port.negative, n, T)
        K[:, row] .+= a
        push!(laws, law)
        push!(positive, get(node_index, port.positive, 0))
        push!(negative, get(node_index, port.negative, 0))
        push!(rows, row); push!(branches, instance.name)
        row_scales[row] = model.rows[1].unit == :volt ? T(1e-3) : T(1e-6)
        for index in model.storage_indices
            index in (1, 2) ||
                throw(GPUCompileError(:unsupported_model, "unsupported storage coordinate in $(instance.name)"))
            s = index == 1 ? copy(a) : zeros(T, n)
            index == 2 && (s[row] = one(T))
            push!(storage_rows, s)
            push!(storage_names, "$(instance.name).$(model.coordinates[index].name)")
        end
    end
    # Affine constitutive laws deliberately remain explicit blocks: no double stamp.
    S = isempty(storage_rows) ? zeros(T, 0, n) : reduce(vcat, transpose.(storage_rows))
    W = isempty(energy_rows) ? zeros(T, 0, n) : reduce(vcat, transpose.(energy_rows))
    all(isfinite, K) && all(isfinite, E) && all(isfinite, B) &&
        all(isfinite, energy_weights) ||
        throw(GPUCompileError(:precision_overflow, "original MNA coefficients overflow $T"))
    adapter = DenseMNAAdapter{T}(nodes, branches, sources, K, E, B, laws,
        positive, negative, rows, S, storage_names, state_scales, row_scales, W, energy_weights)
    values = _dense_host_values(adapter, zeros(Float64, n))
    _dense_spaces(adapter, values.dq)
    return adapter
end

function _dense_host_law(law::BranchLaw)
    return BranchLaw{Float64}(law.kind, Float64.(law.current), Float64.(law.charge),
        Float64(law.current_scale), Float64(law.voltage_scale), Float64(law.geometric),
        Float64(law.kinetic), Float64(law.current_star))
end

function _dense_host_values(adapter, x)
    q, f = Float64.(adapter.E) * x, Float64.(adapter.K) * x
    dq, df = Float64.(adapter.E), Float64.(adapter.K)
    for j in eachindex(adapter.laws)
        p, m, row = adapter.law_positive[j], adapter.law_negative[j], adapter.law_rows[j]
        v = (p == 0 ? 0.0 : x[p]) - (m == 0 ? 0.0 : x[m])
        values = law_values(_dense_host_law(adapter.laws[j]), v, x[row])
        q[row] += values.q; f[row] += values.f
        if p != 0
            dq[row, p] += values.dqv; df[row, p] += values.dfv
        end
        if m != 0
            dq[row, m] -= values.dqv; df[row, m] -= values.dfv
        end
        dq[row, row] += values.dqi; df[row, row] += values.dfi
    end
    all(isfinite, q) && all(isfinite, f) && all(isfinite, dq) && all(isfinite, df) ||
        throw(CircuitDynamics.CircuitSolveError("constitutive evaluation produced nonfinite data"))
    return (; q, f, dq, df)
end

function _dense_host_factor(J, context)
    n = size(J, 1)
    all(isfinite, J) || throw(CircuitDynamics.CircuitSolveError("$context contains nonfinite data"))
    rows = vec(maximum(abs.(J); dims=2))
    all(>(0), rows) || throw(CircuitDynamics.CircuitSolveError("$context is singular"))
    scaled = J ./ rows
    columns = vec(maximum(abs.(scaled); dims=1))
    all(>(0), columns) || throw(CircuitDynamics.CircuitSolveError("$context is singular"))
    scaled ./= transpose(columns)
    s = svdvals(scaled)
    minimum(s) > 64eps(Float64) * n * maximum(s) ||
        throw(CircuitDynamics.CircuitSolveError("$context is singular or higher-index"))
    return (; factor=lu(scaled), rows, columns)
end

_dense_host_solve(factor, b) =
    (factor.factor \ (b ./ factor.rows)) ./ factor.columns

function _dense_spaces(adapter, dq)
    n = size(dq, 1)
    S = Float64.(adapter.storage)
    if isempty(S)
        Q = zeros(n, 0)
        rank_storage = 0
    else
        s = svd(S; full=true)
        rank_storage = count(>(maximum(size(S)) * eps(Float64) * maximum(s.S)), s.S)
        Q = s.V[:, 1:rank_storage]
    end
    rows = vec(maximum(abs.(dq); dims=2))
    rows[rows .== 0] .= 1
    scaled = dq ./ rows
    columns = vec(maximum(abs.(scaled); dims=1))
    columns[columns .== 0] .= 1
    s = svd(scaled ./ transpose(columns); full=true)
    rank_q = count(>(64eps(Float64) * n * maximum(s.S)), s.S)
    rank_q == rank_storage ||
        throw(CircuitDynamics.CircuitSolveError("physical storage and charge/flux derivative ranks disagree"))
    D = s.U[:, 1:rank_q]' ./ transpose(rows)
    A = s.U[:, rank_q+1:end]' ./ transpose(rows)
    return (; Q, D, A)
end

function _dense_host_newton(eval, initial; atol, rtol, maxiter, reference=1.0)
    x = copy(initial)
    tolerance = atol + rtol * max(1.0, reference)
    for iteration in 0:maxiter
        residual, J = eval(x)
        normr = norm(residual, Inf)
        isfinite(normr) || throw(CircuitDynamics.CircuitSolveError("initialization produced nonfinite data"))
        factor = _dense_host_factor(J, "dense initialization Jacobian")
        normr <= tolerance && return x
        iteration < maxiter || break
        delta = _dense_host_solve(factor, -residual)
        accepted = false
        for reduction in 0:20
            trial = x + exp2(-reduction) * delta
            next = try
                norm(first(eval(trial)), Inf)
            catch e
                e isa CircuitDynamics.CircuitSolveError || rethrow()
                Inf
            end
            if isfinite(next) && (next <= tolerance || next < (1 - 1e-4 * exp2(-reduction)) * normr)
                x = trial; accepted = true
                break
            end
        end
        accepted || throw(CircuitDynamics.CircuitSolveError("dense initialization Newton line search failed"))
    end
    throw(CircuitDynamics.CircuitSolveError("dense initialization Newton exceeded maxiter=$maxiter"))
end

function _dense_project(adapter, physical, rhs; atol, rtol, maxiter)
    start = _dense_host_values(adapter, physical)
    Q = _dense_spaces(adapter, start.dq).Q
    target = Q' * physical
    rank_storage, n = size(Q, 2), length(physical)
    differential_rows = rank_storage == 0 ? Int[] :
        qr(transpose((start.dq * Q) ./ adapter.row_scales), ColumnNorm()).p[1:rank_storage]
    algebraic_rows = setdiff(1:n, differential_rows)
    function residual(x)
        values = _dense_host_values(adapter, x)
        mismatch = values.f - rhs
        if rank_storage == 0
            algebraic = mismatch
            algebraic_scales = Float64.(adapter.row_scales)
        else
            storage_derivative = values.dq * Q
            factor = _dense_host_factor(storage_derivative[differential_rows, :],
                "physical storage derivative")
            rate = _dense_host_solve(factor, mismatch[differential_rows])
            mixing = storage_derivative[algebraic_rows, :] *
                _dense_host_solve(factor, Matrix{Float64}(I, rank_storage, rank_storage))
            algebraic = mismatch[algebraic_rows] - storage_derivative[algebraic_rows, :] * rate
            algebraic_scales = Float64.(adapter.row_scales[algebraic_rows]) +
                abs.(mixing) * Float64.(adapter.row_scales[differential_rows])
        end
        scales = vcat(abs.(Q)' * Float64.(adapter.state_scales), algebraic_scales)
        return vcat(Q' * x - target, algebraic) ./ scales
    end
    function eval(x)
        r = residual(x)
        J = zeros(length(x), length(x))
        # The left nullspace of dq can vary with state (parallel nonlinear storage).
        # Differentiate the actual compatibility residual, not a frozen nullspace.
        for j in eachindex(x)
            h = cbrt(eps(Float64)) * max(abs(x[j]), Float64(adapter.state_scales[j]))
            xp, xm = copy(x), copy(x)
            xp[j] += h; xm[j] -= h
            J[:, j] .= (residual(xp) - residual(xm)) / (2h)
        end
        return r, J
    end
    return _dense_host_newton(eval, physical; atol=min(atol, 1e-12), rtol=min(rtol, 1e-12), maxiter,
        reference=norm(rhs ./ adapter.row_scales, Inf))
end

function _dense_initial(adapter, initial, rhs; atol, rtol, maxiter)
    n = size(adapter.K, 1)
    if initial === nothing || initial === :dc
        function eval(x)
            values = _dense_host_values(adapter, x)
            return (values.f - rhs) ./ adapter.row_scales,
                values.df ./ adapter.row_scales
        end
        x = _dense_host_newton(eval, zeros(n); atol, rtol, maxiter,
            reference=norm(rhs ./ adapter.row_scales, Inf))
    elseif initial === :zero
        x = zeros(n)
    elseif initial isa AbstractVector
        length(initial) == n || throw(DimensionMismatch("initial MNA state must have $n entries"))
        all(v -> v isa Real && !(v isa Bool) && isfinite(v), initial) ||
            throw(ArgumentError("initial MNA state must contain finite real values"))
        x = Float64.(initial)
    elseif initial isa AbstractDict
        normalized = Dict(lowercase(string(k)) => v for (k, v) in initial)
        length(normalized) == length(initial) &&
            Set(keys(normalized)) == Set(adapter.storage_names) ||
            throw(ArgumentError("supply every physical storage coordinate: " * join(adapter.storage_names, ", ")))
        target = [begin
            value = normalized[name]
            value isa Real && !(value isa Bool) && isfinite(value) ||
                throw(ArgumentError("initial $name must be finite and real"))
            Float64(value)
        end for name in adapter.storage_names]
        S = Float64.(adapter.storage)
        physical = isempty(S) ? zeros(n) : pinv(S) * target
        scales = abs.(S) * Float64.(adapter.state_scales)
        isempty(S) || norm((S * physical - target) ./ scales, Inf) <=
            atol + rtol * max(1, norm(target ./ scales, Inf)) ||
            throw(CircuitDynamics.CircuitSolveError("incompatible physical storage constraints"))
        x = _dense_project(adapter, physical, rhs; atol, rtol, maxiter)
    else
        throw(ArgumentError("initial must be :zero, :dc, nothing, a complete MNA vector, or a physical-storage dictionary"))
    end
    values = _dense_host_values(adapter, x)
    spaces = _dense_spaces(adapter, values.dq)
    _dense_host_factor(vcat(spaces.D * values.dq, spaces.A * values.df),
        "dense index-1 initialization")
    scales = abs.(spaces.A) * Float64.(adapter.row_scales)
    isempty(scales) || norm((spaces.A * (values.f - rhs)) ./ scales, Inf) <=
        atol + rtol * max(1, norm(rhs ./ adapter.row_scales, Inf)) ||
        throw(CircuitDynamics.CircuitSolveError("initial MNA state violates algebraic current/voltage constraints"))
    return x
end

@kernel function _dense_law_kernel!(q, f, dq, df, x, law, positive, negative, row)
    j = @index(Global, Linear)
    z = zero(eltype(x))
    v = (positive == 0 ? z : x[positive]) - (negative == 0 ? z : x[negative])
    values = law_values(law, v, x[row])
    if j == 1
        q[row] += values.q
        f[row] += values.f
    end
    a = (j == positive ? one(z) : z) - (j == negative ? one(z) : z)
    b = j == row ? one(z) : z
    dq[row, j] += values.dqv * a + values.dqi * b
    df[row, j] += values.dfv * a + values.dfi * b
end

@kernel function _dense_energy_kernel!(energies, x, law, positive, negative, row, slot)
    z = zero(eltype(x))
    v = (positive == 0 ? z : x[positive]) - (negative == 0 ? z : x[negative])
    energies[slot] = law_energy(law, v, x[row])
end

function _dense_device_values(adapter, backend, K, E, x)
    q, f, dq, df = E * x, K * x, copy(E), copy(K)
    kernel = _dense_law_kernel!(execution_backend(backend), 64)
    for j in eachindex(adapter.laws)
        kernel(q, f, dq, df, x, adapter.laws[j], adapter.law_positive[j],
            adapter.law_negative[j], adapter.law_rows[j]; ndrange=length(x))
    end
    synchronize_backend(backend)
    return (; q, f, dq, df)
end

function _dense_device_solve(J, b, backend)
    rows = maximum(abs.(J); dims=2)
    minimum(rows) > 0 && isfinite(maximum(rows)) ||
        throw(CircuitDynamics.CircuitSolveError("dense transient Jacobian is singular or nonfinite"))
    scaled = J ./ rows
    columns = maximum(abs.(scaled); dims=1)
    minimum(columns) > 0 && isfinite(maximum(columns)) ||
        throw(CircuitDynamics.CircuitSolveError("dense transient Jacobian is singular or nonfinite"))
    scaled = scaled ./ columns
    scaled_rhs = b ./ vec(rows)
    # Backend factorizations can use a different command queue than KA/broadcast.
    synchronize_backend(backend)
    value = try
        (scaled \ scaled_rhs) ./ vec(columns)
    catch e
        (e isa Union{SingularException, ZeroPivotException} ||
            (e isa LAPACKException && e.info > 0)) || rethrow()
        throw(CircuitDynamics.CircuitSolveError("dense backend linear solve failed: $(sprint(showerror, e))"))
    end
    synchronize_backend(backend)
    isfinite(maximum(abs.(value))) ||
        throw(CircuitDynamics.CircuitSolveError("dense transient solve produced nonfinite data"))
    return value
end

function _dense_step(adapter, backend, K, E, scales, x, rhs, next_rhs, h, theta;
        atol, rtol, maxiter)
    T = eltype(x)
    old = _dense_device_values(adapter, backend, K, E, x)
    one_minus = one(T) - theta
    reference = max(1.0, Float64(maximum(abs.(rhs ./ scales))),
        Float64(maximum(abs.(next_rhs ./ scales))),
        Float64(maximum(abs.(old.f ./ scales))))
    tolerance = atol + rtol * reference
    isfinite(reference) && isfinite(tolerance) ||
        throw(CircuitDynamics.CircuitSolveError("dense Newton scaling produced nonfinite data"))
    function eval(z)
        v = _dense_device_values(adapter, backend, K, E, z)
        residual = (v.q - old.q) ./ h + theta .* (v.f - next_rhs) +
            one_minus .* (old.f - rhs)
        jacobian = v.dq ./ h + theta .* v.df
        scaled_residual = abs.(residual ./ scales)
        residual_norm = Float64(maximum(scaled_residual))
        isfinite(residual_norm) && isfinite(maximum(abs.(jacobian))) ||
            throw(CircuitDynamics.CircuitSolveError("dense Newton produced nonfinite data"))
        # Charge cancellation is row-local; storage-free algebraic equations
        # receive no allowance from charge stored in a different equation.
        roundoff_rows = (T(8) * eps(T)) .* ((abs.(v.q) .+ abs.(old.q)) ./ h ./ scales)
        roundoff_bound = Float64(maximum(roundoff_rows))
        isfinite(roundoff_bound) ||
            throw(CircuitDynamics.CircuitSolveError("dense Newton roundoff bound is nonfinite"))
        row_accepted = all(scaled_residual .<= (T(tolerance) .+ roundoff_rows))
        return residual, jacobian, residual_norm, roundoff_bound, row_accepted
    end
    z = copy(x)
    for iteration in 0:maxiter
        r, J, normr, roundoff, row_accepted = eval(z)
        row_accepted && return (; state=z, scaled_residual=normr,
            requested_tolerance=tolerance, roundoff_bound=roundoff,
            requested_tolerance_satisfied=normr <= tolerance)
        iteration < maxiter || break
        delta = _dense_device_solve(J, -r, backend)
        accepted = false
        for reduction in 0:16
            damping = T(exp2(-reduction))
            trial = z + damping .* delta
            nextnorm, trial_accepted = try
                _, _, trial_norm, _, trial_rows_accepted = eval(trial)
                trial_norm, trial_rows_accepted
            catch e
                e isa CircuitDynamics.CircuitSolveError || rethrow()
                Inf, false
            end
            if trial_accepted ||
                    nextnorm < (1 - 1e-4 * Float64(damping)) * normr
                z = trial; accepted = true
                break
            end
        end
        accepted || throw(CircuitDynamics.CircuitSolveError("dense transient Newton line search failed"))
    end
    throw(CircuitDynamics.CircuitSolveError("dense transient Newton exceeded maxiter=$maxiter"))
end

function _dense_energy(adapter, backend, x, energy_map, weights, law_energies)
    T = eltype(x)
    energy = isempty(weights) ? zero(T) : sum(weights .* abs2.(energy_map * x)) / T(2)
    kernel = _dense_energy_kernel!(execution_backend(backend), 1)
    for j in eachindex(adapter.laws)
        kernel(law_energies, x, adapter.laws[j], adapter.law_positive[j],
            adapter.law_negative[j], adapter.law_rows[j], j; ndrange=1)
    end
    synchronize_backend(backend)
    isempty(adapter.laws) || (energy += sum(law_energies))
    isfinite(energy) || throw(CircuitDynamics.CircuitSolveError("stored energy is nonfinite"))
    return Float64(energy)
end

function _dense_checked_vector(::Type{T}, values, label) where T
    return T[checked_cast(T, value, "$label entry $j") for (j, value) in enumerate(values)]
end

"""
Integrate original charge/flux equations with implicit Newton. Acceptance tests the
each raw scaled residual row against `atol + rtol*reference + bound[row]`, where
`bound = 8eps(T)*(abs(q_new)+abs(q_old))./h./row_scales`. Storage-free algebraic
rows have zero bound and must satisfy the requested tolerance without relaxation.
Metadata distinguishes the requested tolerance from the accepted roundoff allowance.
"""
function solve_adapter(adapter::DenseMNAAdapter{T}, backend::AbstractBackend, times;
        waveforms=Dict(), initial=:zero, maxstep=nothing, method=:trapezoidal,
        breakpoints=Float64[], maxsteps=1_000_000, save_state=false, probes=nothing,
        atol=nothing, rtol=nothing, maxiter=40) where T
    method in (:trapezoidal, :backward_euler) ||
        throw(ArgumentError("dense MNA supports :trapezoidal and :backward_euler only"))
    save_state isa Bool || throw(ArgumentError("save_state must be Boolean"))
    budget = _dense_integer(maxsteps, "maxsteps")
    iterations = _dense_integer(maxiter, "maxiter")
    abstol = atol === nothing ? (T == Float32 ? 1e-5 : 1e-10) : _dense_real(atol, "atol")
    reltol = rtol === nothing ? (T == Float32 ? 1e-5 : 1e-8) : _dense_real(rtol, "rtol")
    abstol + reltol > 0 || throw(ArgumentError("atol and rtol cannot both be zero"))
    t = checked_times(times)
    limit = maxstep === nothing ? minimum(diff(t)) : _dense_real(maxstep, "maxstep"; positive=true)
    isfinite(T(limit)) && T(limit) > zero(T) ||
        throw(ArgumentError("maxstep must be representable and positive in $T"))
    laws = source_laws(adapter.sources, waveforms)
    events = simulation_events(t, laws, breakpoints)
    function source_rhs(time)
        values = source_samples(laws, time)
        samples = T[checked_cast(T, value, "source $(laws[j].name) at t=$time")
            for (j, value) in enumerate(values)]
        host_source_rhs = Float64.(adapter.source_matrix) * Float64.(samples)
        return Float64.(_dense_checked_vector(T, host_source_rhs, "source RHS at t=$time"))
    end
    raw_source_rhs(time) = Float64.(adapter.source_matrix) * source_samples(laws, time)
    host_rhs = source_rhs(t[1])
    host_x = _dense_initial(adapter, initial, host_rhs;
        atol=abstol, rtol=reltol, maxiter=iterations)
    x = backend_array(backend, _dense_checked_vector(T, host_x, "initialized MNA state"))
    K, E = backend_array(backend, adapter.K), backend_array(backend, adapter.E)
    scales = backend_array(backend, adapter.row_scales)
    energy_map = backend_array(backend, adapter.energy_map)
    weights = backend_array(backend, adapter.energy_weights)
    law_energies = backend_array(backend, zeros(T, length(adapter.laws)))
    rhs = backend_array(backend, _dense_checked_vector(T, host_rhs, "initial source RHS"))
    indices = probe_indices(adapter, probes)
    ni, bi = indices.nodes, indices.branches
    branch_rows = length(adapter.node_names) .+ bi
    # Gather on the backend; unrequested node/branch traces never cross to the host.
    selector_rows = vcat(ni, branch_rows)
    selector = zeros(T, length(selector_rows), length(x))
    for (row, column) in enumerate(selector_rows)
        selector[row, column] = one(T)
    end
    gather = backend_array(backend, selector)
    voltage, current = zeros(length(ni), length(t)), zeros(length(bi), length(t))
    state = zeros(length(x), save_state ? length(t) : 0)
    energy = zeros(length(t))
    theta = method == :trapezoidal ? T(1) / T(2) : one(T)
    stops = sort!(unique(vcat(t, events)))
    event_set = Set(events)
    clock, steps, refinements = t[1], 0, 0
    maximum_accepted_scaled_residual = 0.0
    maximum_requested_scaled_tolerance = 0.0
    maximum_accepted_roundoff_bound = 0.0
    requested_tolerance_satisfied = true
    roundoff_limited_steps = 0
    event_projections = 0
    sample = 1
    for stop in stops
        t[1] <= stop <= t[end] || continue
        nominal = stop == clock ? limit : (stop - clock) / max(1, ceil(Int, (stop - clock) / limit))
        while clock < stop
            steps < budget || throw(CircuitDynamics.CircuitSolveError("dense transient maxsteps=$budget exhausted"))
            h = min(nominal, stop - clock)
            while true
                clock + h > clock || throw(CircuitDynamics.CircuitSolveError("dense timestep cannot advance time"))
                endpoint = clock + h
                abs(endpoint - stop) <= 8eps(max(abs(endpoint), abs(stop))) && (endpoint = stop)
                at_event = endpoint == stop && stop in event_set && stop > t[1]
                next_rhs = backend_array(backend, _dense_checked_vector(T,
                    source_rhs(at_event ? prevfloat(stop) : endpoint), "step source RHS"))
                try
                    step = _dense_step(adapter, backend, K, E, scales, x, rhs, next_rhs,
                        checked_cast(T, h, "time step"; positive=true), theta;
                        atol=abstol, rtol=reltol, maxiter=iterations)
                    x = step.state
                    maximum_accepted_scaled_residual = max(maximum_accepted_scaled_residual, step.scaled_residual)
                    maximum_requested_scaled_tolerance = max(maximum_requested_scaled_tolerance, step.requested_tolerance)
                    maximum_accepted_roundoff_bound = max(maximum_accepted_roundoff_bound, step.roundoff_bound)
                    requested_tolerance_satisfied &= step.requested_tolerance_satisfied
                    roundoff_limited_steps += !step.requested_tolerance_satisfied
                    rhs = next_rhs; clock = endpoint
                    break
                catch e
                    e isa CircuitDynamics.CircuitSolveError || rethrow()
                    h /= 2; refinements += 1
                    h >= limit / 2^20 ||
                        throw(CircuitDynamics.CircuitSolveError("dense Newton failed after timestep refinement: $(e.message)"))
                end
            end
            steps += 1
        end
        if stop in event_set && stop > t[1]
            right = source_rhs(stop)
            raw_left, raw_right = raw_source_rhs(prevfloat(stop)), raw_source_rhs(stop)
            jump_scale = max(1.0, norm(raw_left, Inf), norm(raw_right, Inf))
            if norm(raw_left - raw_right, Inf) > 64eps(Float64) * jump_scale
                # A true jump changes algebraic coordinates, not capacitor voltage
                # or inductor current. This bounded event-only projection is on CPU.
                synchronize_backend(backend)
                projected = _dense_project(adapter, Float64.(Array(x)), right;
                    atol=abstol, rtol=reltol, maxiter=iterations)
                x = backend_array(backend, _dense_checked_vector(T, projected, "event-projected MNA state"))
                event_projections += 1
            end
            rhs = backend_array(backend, _dense_checked_vector(T, right, "right-sided source RHS"))
        end
        if sample <= length(t) && stop == t[sample]
            synchronize_backend(backend)
            selected = Float64.(Array(gather * x))
            voltage[:, sample] .= selected[1:length(ni)]
            current[:, sample] .= selected[length(ni)+1:end]
            save_state && (state[:, sample] .= Float64.(Array(x)))
            energy[sample] = _dense_energy(adapter, backend, x, energy_map, weights, law_energies)
            sample += 1
        end
    end
    synchronize_backend(backend)
    metadata = (; precision=T, topology=:general_mna, original_storage_retained=true, device_state=true,
        converged=true, refinements, initialization=initial isa Symbol ? initial :
            initial === nothing ? :dc : :supplied, event_projection=:host,
        event_projections,
        requested_tolerance=(atol=abstol, rtol=reltol),
        convergence_criterion=:per_row_scaled_residual_le_requested_tolerance_plus_charge_roundoff,
        residual_scope=:accepted_integration_steps, requested_tolerance_satisfied,
        maximum_accepted_scaled_residual, maximum_requested_scaled_tolerance,
        maximum_accepted_roundoff_bound, roundoff_limited_steps)
    return SimulationResult(adapter, backend_name(backend), t, adapter.node_names[ni],
        voltage, adapter.branch_names[bi], current, state, energy, steps, method, metadata)
end
