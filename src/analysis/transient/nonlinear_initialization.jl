export initialize_nonlinear

_nl_sparse(A::SparseMatrixCSC) = A
_nl_sparse(A::AbstractMatrix) = sparse(A)

"""
Index-1 consistent derivative `xdot`: differential rows satisfy
`dq*xdot = rhs - f`, algebraic rows the differentiated constraints
`df*xdot = rhs_rate`. Factored by `LinearSolveCache` (pivot rank test, no SVD).
`ev` must already hold the evaluation at `x`.
"""
function _nl_rate_from!(ev::NonlinearEvaluator, c, rhs, rhsrate, cache::LinearSolveCache)
    D, A = c.differential, c.algebraic
    J = vcat(D * _nl_sparse(ev.dq), A * _nl_sparse(ev.df))
    b = vcat(D * (rhs - ev.f), A * rhsrate)
    # Projections are usually dense; keep sparse storage only when it pays.
    if J isa SparseMatrixCSC
        nnz(J) > 0.2 * length(J) && (J = Matrix(J))
    elseif count(!iszero, J) < 0.05 * length(J)
        J = sparse(J)
    end
    factorize!(cache, J; context="nonlinear index-1 derivative (singular or higher-index topology)")
    return solve!(cache, b)
end
"""
Reusable workspace for repeated index-1 rates (TD output samples). The matrix
`[D*dq; A*df]` has a structure fixed by the evaluator pattern, so its nonzeros
are a precomputed linear combination of `nonzeros(ev.dq)`/`nonzeros(ev.df)`
(no sparse products, one symbolic factorization per run). Same arithmetic as
`_nl_rate_from!` up to summation order; dense storage when the pattern is
denser than 20 % (as there). The numeric factorization is reused while the
matrix values are unchanged (linear circuits, folded devices, piecewise
constant device Jacobians): identical solves without refactoring.
"""
struct _NLRateWorkspace{M<:AbstractMatrix{Float64}}
    J::M
    values::Vector{Float64}
    linear::Vector{Int}
    qindex::Vector{Int}
    qsource::Vector{Int}
    qcoefficient::Vector{Float64}
    findex::Vector{Int}
    fsource::Vector{Int}
    fcoefficient::Vector{Float64}
    D::SparseMatrixCSC{Float64,Int}
    A::SparseMatrixCSC{Float64,Int}
    target::Vector{Int}
    stacked::Vector{Float64}
    b::Vector{Float64}
    tmp::Vector{Float64}
    out::Vector{Float64}
    cache::LinearSolveCache
    factored::Vector{Float64}       # values of the current factorization
    valid::Base.RefValue{Bool}
end

function _nl_nz_index(S::SparseMatrixCSC, i, j)
    rv = rowvals(S)
    range = nzrange(S, j)
    p = searchsortedfirst(view(rv, range), i)
    return first(range) + p - 1
end

function _NLRateWorkspace(c, ev::NonlinearEvaluator)
    D, A = _nl_sparse(c.differential), _nl_sparse(c.algebraic)
    P = ev.dq
    n, r = size(P, 1), size(D, 1)
    rows, cols, sources, coefficients, fromq = Int[], Int[], Int[], Float64[], Bool[]
    prv = rowvals(P)
    for j in 1:n, p in nzrange(P, j)
        k = prv[p]
        for (M, offset, isq) in ((D, 0, true), (A, r, false)), e in nzrange(M, k)
            v = nonzeros(M)[e]
            iszero(v) && continue
            push!(rows, offset + rowvals(M)[e]); push!(cols, j)
            push!(sources, p); push!(coefficients, v); push!(fromq, isq)
        end
    end
    # Stacked rows are placed on a structural transversal (zero-free
    # diagonal): KLU runs without BTF, so the row order drives its ordering.
    candidates = [Int[] for _ in 1:n]
    for t in eachindex(rows)
        push!(candidates[rows[t]], cols[t])
    end
    target = _nl_transversal(candidates, n)
    # A new binding (not `rows = ...`): the comprehension below captures it,
    # and a reassigned captured variable would be boxed, making every use of
    # `rows` above a run-time dispatch.
    placed = target[rows]
    S = sparse(placed, cols, ones(length(placed)), n, n)
    index = [_nl_nz_index(S, placed[t], cols[t]) for t in eachindex(placed)]
    q, f = findall(fromq), findall(!, fromq)
    linear = Int[]
    J = if nnz(S) > 0.2 * n^2
        I, K, _ = findnz(S)
        linear = I .+ (K .- 1) .* n
        zeros(n, n)
    else
        S
    end
    return _NLRateWorkspace(J, zeros(nnz(S)), linear, index[q], sources[q], coefficients[q],
        index[f], sources[f], coefficients[f], D, A, target, zeros(n), zeros(n), zeros(n), zeros(n),
        LinearSolveCache(context="nonlinear index-1 derivative"), zeros(nnz(S)), Ref(false))
end

# Row permutation `target` (stacked row -> position) placing each row on a
# distinct column of its pattern where possible: maximum bipartite matching
# (greedy start, then iterative augmenting paths with lookahead, as MC21).
# Rows without a match take the remaining positions in order.
function _nl_transversal(candidates::Vector{Vector{Int}}, n::Int)
    row_of, col_of = zeros(Int, n), zeros(Int, n)
    for s in 1:n, j in candidates[s]
        if row_of[j] == 0
            row_of[j], col_of[s] = s, j
            break
        end
    end
    visited = zeros(Int, n)
    rows, positions, via = Int[], Int[], Int[]
    for s0 in 1:n
        col_of[s0] == 0 || continue
        empty!(rows); empty!(positions); empty!(via)
        push!(rows, s0); push!(positions, 1); push!(via, 0)
        while !isempty(rows)
            s = rows[end]
            free = 0
            for j in candidates[s]
                if row_of[j] == 0
                    free = j
                    break
                end
            end
            if free != 0
                j = free
                for l in length(rows):-1:1
                    r = rows[l]
                    row_of[j], col_of[r] = r, j
                    j = via[l]
                end
                break
            end
            next = 0
            while positions[end] <= length(candidates[s])
                j = candidates[s][positions[end]]
                positions[end] += 1
                if visited[j] != s0
                    visited[j] = s0
                    next = j
                    break
                end
            end
            if next == 0
                pop!(rows); pop!(positions); pop!(via)
            else
                push!(rows, row_of[next]); push!(positions, 1); push!(via, next)
            end
        end
    end
    free = [j for j in 1:n if row_of[j] == 0]
    k = 0
    for s in 1:n
        col_of[s] == 0 && (col_of[s] = free[k += 1])
    end
    return col_of
end

_nl_rate_fill!(J::SparseMatrixCSC, w) = (copyto!(nonzeros(J), w.values); J)
function _nl_rate_fill!(J::Matrix, w)
    @inbounds for p in eachindex(w.linear)
        J[w.linear[p]] = w.values[p]
    end
    return J
end

# Fill [D·∂q; A·∂f] at the evaluation in `ev` and factorize it unless the
# values equal those of the current factorization.
function _nl_rate_matrix!(w::_NLRateWorkspace, ev::NonlinearEvaluator)
    vals, dqv, dfv = w.values, nonzeros(ev.dq), nonzeros(ev.df)
    fill!(vals, 0.0)
    @inbounds for t in eachindex(w.qindex)
        vals[w.qindex[t]] += w.qcoefficient[t] * dqv[w.qsource[t]]
    end
    @inbounds for t in eachindex(w.findex)
        vals[w.findex[t]] += w.fcoefficient[t] * dfv[w.fsource[t]]
    end
    if !(w.valid[] && vals == w.factored)
        w.valid[] = false
        factorize!(w.cache, _nl_rate_fill!(w.J, w);
            context="nonlinear index-1 derivative (singular or higher-index topology)")
        copyto!(w.factored, vals)
        w.valid[] = true
    end
    return w
end

"""Index-1 rate into `w.out` (`ev` must hold the evaluation at the state)."""
function _nl_rate_from!(w::_NLRateWorkspace, ev::NonlinearEvaluator, rhs, rhsrate)
    r = size(w.D, 1)
    @. w.tmp = rhs - ev.f
    mul!(view(w.stacked, 1:r), w.D, w.tmp)
    mul!(view(w.stacked, r+1:length(w.stacked)), w.A, rhsrate)
    @inbounds for s in eachindex(w.target)
        w.b[w.target[s]] = w.stacked[s]
    end
    _nl_rate_matrix!(w, ev)
    return solve!(w.out, w.cache, w.b)
end

# Sparse form of the index-1 check in `nonlinear_values` (rows not proven at
# compile time must annihilate the state-dependent storage Jacobian).
function _nl_check_index(c, ev::NonlinearEvaluator)
    A = c.assembly.index_check
    size(A, 1) == 0 && return nothing
    As, dq = _nl_sparse(A), _nl_sparse(ev.dq)
    tolerance = 256eps() * max(size(dq, 1), 1)
    excess = abs.(As * dq) .- tolerance .* (abs.(As) * abs.(dq))
    maximum(nonzeros(excess); init=0.0) <= 0 ||
        throw(ArgumentError("state-dependent storage range is unsupported by this index-1 IR"))
    return nothing
end

function _nl_rate(c, x, rhs, rhsrate; ev=NonlinearEvaluator(c),
        cache=LinearSolveCache(context="nonlinear index-1 derivative"))
    evaluate!(ev, x)
    return _nl_rate_from!(ev, c, rhs, rhsrate, cache)
end

# Scaled damped Newton for initialization with a reusable LinearSolveCache
# (no SVD). Semantics and errors follow `_nl_newton`.
function _nl_init_newton(evaluate, initial, scales; atol, rtol, maxiter, max_backtracks=40,
        xtol_abs=nothing, xtol_rel=1e-3)
    a = _check_real(atol, "Newton atol"; minimum=0)
    r = _check_real(rtol, "Newton rtol"; minimum=0)
    iterations = _hb_integer(maxiter, "maxiter")
    tolerance = a + r
    tolerance > 0 && isfinite(tolerance) || throw(ArgumentError("Newton tolerance must be finite and positive"))
    cache = LinearSolveCache(context="initialization Newton Jacobian")
    x = copy(initial)
    for k in 0:iterations
        residual, J = try
            evaluate(x)
        catch e
            e isa DomainError || rethrow()
            throw(NonlinearConvergenceError(:initialization, :domain, k, Inf, "nonfinite initial/current constitutive evaluation"))
        end
        rn = norm(residual ./ scales, Inf)
        step = try
            factorize!(cache, J)
            rn <= tolerance && xtol_abs === nothing && return x
            -solve!(cache, residual)
        catch e
            e isa CircuitSolveError || rethrow()
            throw(NonlinearConvergenceError(:initialization, :singular, k, rn, e.message))
        end
        rn <= tolerance && _newton_update_converged(step,x,xtol_abs,xtol_rel) && return x
        k == iterations && throw(NonlinearConvergenceError(:initialization, :maxiter, k, rn, "residual tolerance not reached"))
        alpha, accepted = 1.0, false
        for _ in 0:max_backtracks
            trial = x + alpha * step
            tn = try
                norm(first(evaluate(trial)) ./ scales, Inf)
            catch e
                e isa DomainError || rethrow()
                Inf
            end
            if tn <= tolerance || tn < (1 - 1e-4alpha) * rn
                x = trial; accepted = true; break
            end
            alpha /= 2
        end
        accepted || throw(NonlinearConvergenceError(:initialization, :line_search, k, rn, "no finite decreasing Newton trial"))
    end
    error("unreachable")
end

_nl_law_value(law::Real, t) = Float64(law)
_nl_law_value(law, t) = law(t)

# Names accepted in an `initial` dictionary: physical storage coordinates and
# node voltages `v(node)` (SPICE `.ic`) or `v:node` (MNA unknown names).
_nl_hold_names(c) = lowercase.(vcat(c.storage_names, ["v($n)" for n in c.nodes],
    [u for u in c.unknown_names if startswith(u, "v:")]))

# Complete physical storage dictionary: storage coordinates fixed, algebraic
# constraints solved, differential rows free (exact index-1 initialization).
function _nl_storage_initialize(c, values, rhs; guess, atol, rtol, maxiter,
        xtol_abs=nothing, xtol_rel=1e-3)
    target = [_check_real(values[lowercase(key)],"initial $key") for key in c.storage_names]
    physical = c.storage \ target
    norm((c.storage*physical-target)./_nl_scale.(c.storage_units),Inf) <= atol+rtol*max(1,norm(target./_nl_scale.(c.storage_units),Inf)) ||
        throw(CircuitSolveError("inconsistent physical storage constraints (capacitor loops/shared phase coordinates)"))
    coordinates = c.dynamic'*physical
    init_ev = NonlinearEvaluator(c)
    dynamic_rows = _nl_sparse(c.dynamic)'
    eval = x->begin
        evaluate!(init_ev,x)
        (vcat(c.dynamic'*x-coordinates,c.algebraic*(init_ev.f-rhs)),
         vcat(dynamic_rows,_nl_sparse(c.algebraic)*_nl_sparse(init_ev.df)))
    end
    scales = vcat(vec(abs.(c.dynamic)'*c.state_scales),
        vec(abs.(c.algebraic)*c.row_scales))
    return _nl_init_newton(eval,guess===nothing ? physical : _nl_guess(c,guess),scales;
        atol,rtol,maxiter,xtol_abs,xtol_rel)
end

# Weight of the step penalty on hold currents (selects zero hold current for
# holds made redundant by ideal sources; no bias at convergence).
const _NL_HOLD_STEP_WEIGHT = 1e-6

"""
SPICE `.ic` semantics: a DC solve (every storage derivative zero) in which each
given storage coordinate or node voltage is held at its value by an exact
hold current injected along its storage direction (`dq*h`; at the node for node
voltages). Unspecified storage comes from the DC solution; held capacitors carry
their hold current as initial charging current. With every storage coordinate
held this equals the exact storage initialization. Holds that an ideal source
already fixes (storage on source-determined nodes) are redundant: the
least-squares Newton step (sparse QR) with a small penalty on hold-current
steps keeps their hold current at zero, and a hold value that contradicts the
source fails to converge (`NonlinearConvergenceError`). Directions left
undetermined by the circuit (DC-floating nodes) raise `CircuitSolveError`.
"""
function _nl_hold_initialize(c, values, rhs, sources; guess, atol, rtol, maxiter,
        xtol_abs=nothing, xtol_rel=1e-3)
    n = length(c.unknown_names)
    a = _check_real(atol, "Newton atol"; minimum=0)
    r = _check_real(rtol, "Newton rtol"; minimum=0)
    iterations = _hb_integer(maxiter, "maxiter")
    tolerance = a + r*max(1, norm(rhs ./ c.row_scales, Inf))
    x = if guess !== nothing
        _nl_guess(c, guess)
    else
        try
            copy(solve_dc(c; sources, atol, rtol, maxiter, xtol_abs, reltol=xtol_rel).state)
        catch e
            e isa NonlinearConvergenceError || e isa CircuitSolveError || rethrow()
            zeros(n)
        end
    end
    names = sort!(collect(keys(values)))
    m = length(names)
    unknown = Dict(lowercase(u) => i for (i, u) in enumerate(c.unknown_names))
    storage = Dict(lowercase(s) => k for (k, s) in enumerate(c.storage_names))
    ev = NonlinearEvaluator(c)
    evaluate!(ev, x)
    St = sparse(c.storage')
    HI, HJ, HV = Int[], Int[], Float64[]
    target, hscale = zeros(m), zeros(m)
    for (k, name) in enumerate(names)
        target[k] = _check_real(values[name], "initial $name")
        if haskey(storage, name)
            j = storage[name]
            h = Vector(St[:, j])
            hscale[k] = _nl_scale(c.storage_units[j])
        else
            node = startswith(name, "v(") ? name[3:end-1] : name[3:end]
            i = unknown["v:" * node]
            h = zeros(n); h[i] = 1.0
            hscale[k] = c.state_scales[i]
        end
        for i in 1:n
            iszero(h[i]) || (push!(HI, k); push!(HJ, i); push!(HV, h[i]))
        end
    end
    H = sparse(HI, HJ, HV, m, n)
    # Hold currents act along each held coordinate's storage direction at the
    # current iterate (`dq(x)*h`, normalized; for a node voltage the storage
    # attached to the node), so at convergence `f - rhs` lies in the range of
    # dq(x): the true algebraic constraints hold. A held quantity without
    # storage (algebraically determined) gets no hold current: its value must
    # then agree with the circuit.
    function hold_directions()
        PI, PJ, PV = Int[], Int[], Float64[]
        for k in 1:m
            p = Vector(ev.dq * H[k, :])
            pmax = maximum(abs, p; init=0.0)
            pmax > 0 || continue
            for i in 1:n
                iszero(p[i]) || (push!(PI, i); push!(PJ, k); push!(PV, p[i] / pmax))
            end
        end
        return sparse(PI, PJ, PV, n, m)
    end
    P = hold_directions()
    penalty = hcat(spzeros(m, n), sparse(_NL_HOLD_STEP_WEIGHT * I, m, m))
    λ = zeros(m)
    raw(x, λ) = vcat(ev.f - rhs + P * λ, H * x - target)
    physical = vcat(c.row_scales, hscale)
    rn = Inf
    for k in 0:iterations
        try
            evaluate!(ev, x)
        catch e
            e isa DomainError || rethrow()
            throw(NonlinearConvergenceError(:initialization, :domain, k, Inf, "nonfinite constitutive evaluation"))
        end
        P = hold_directions()
        res = raw(x, λ)
        rn = norm(res ./ physical, Inf)
        rn <= tolerance && xtol_abs === nothing && return x
        k == iterations && xtol_abs === nothing && break
        # Row-equilibrated least-squares Newton step (entries <= 1, so the
        # penalty rows stay above the QR rank tolerance).
        J12 = vcat(hcat(_nl_sparse(ev.df), P), hcat(H, spzeros(m, m)))
        rows = zeros(n + m)
        rv, nz = rowvals(J12), nonzeros(J12)
        for j in 1:n+m, q in nzrange(J12, j)
            rows[rv[q]] = max(rows[rv[q]], abs(nz[q]))
        end
        all(>(0), rows) || throw(CircuitSolveError(
            "initialization with held values is singular (empty row: undetermined equation)"))
        D = Diagonal(1 ./ rows)
        F = qr(vcat(D * J12, penalty))
        rank(F) == n + m || throw(CircuitSolveError(
            "initialization with held values is singular (DC-floating node or undetermined storage)"))
        step = -(F \ vcat(D * res, zeros(m)))
        all(isfinite, step) ||
            throw(NonlinearConvergenceError(:initialization, :singular, k, rn, "nonfinite initialization step"))
        rn <= tolerance && _newton_update_converged(view(step,1:n),x,xtol_abs,xtol_rel) && return x
        k == iterations && break
        merit = norm(D * res)
        alpha, accepted = 1.0, false
        for trial in 0:40
            xt = x .+ alpha .* view(step, 1:n)
            trial == 0 && limit_step!(ev, xt, x)
            λt = λ .+ alpha .* view(step, n+1:n+m)
            rt = try
                evaluate!(ev, xt; jacobian=false)
                raw(xt, λt)
            catch e
                e isa DomainError || rethrow()
                nothing
            end
            if rt !== nothing && (norm(D * rt) < (1 - 1e-4alpha)*merit || norm(rt ./ physical, Inf) <= tolerance)
                x, λ, accepted = xt, λt, true
                break
            end
            alpha /= 2
        end
        accepted || throw(NonlinearConvergenceError(:initialization, :line_search, k, rn,
            "initial values cannot be held consistently with the circuit (e.g. against an ideal source)"))
    end
    throw(NonlinearConvergenceError(:initialization, :maxiter, iterations, rn,
        "held initial values not reached (inconsistent with ideal sources or constraints?)"))
end

"""
Consistent physical initialization from C voltages, L/kinetic currents and
declared model storage coordinates (`initial` dictionary), or a complete MNA
state (vector / operating point, checked against algebraic constraints), or
the DC operating point (`initial=nothing`).
Returns `(; state, derivative)` with the original x and the index-1 rate xdot.

`initial` dictionaries name storage coordinates (`c.storage_names`) and/or node
voltages `v(node)` (SPICE `.ic`) or `v:node`. A dictionary with exactly every
storage coordinate fixes them all (exact index-1 initialization, as before).
Otherwise SPICE `.ic` semantics apply: a DC solve (all storage derivatives
zero) in which the named quantities are held exactly by hold currents along
their storage directions; unspecified storage comes from that DC solution.
Holds that an ideal source already fixes are redundant (zero hold current); a
value contradicting it raises `NonlinearConvergenceError`; an empty dictionary
raises `ArgumentError` (use `initial=nothing`).
Linear algebra uses `LinearSolveCache` (pivot rank test, no SVD).

Optional `xtol_abs` (unknown-name dictionary or full vector) and `reltol`
add the same Newton update test as DC to storage/held-value initialization.
Residual and physical-consistency checks still use `atol`/`rtol`; complete
state vectors and operating points are checked rather than re-solved.

Storage on a source-determined node (a capacitor, junction or overlap
capacitance directly across an ideal voltage source, a capacitor-voltage-source
loop) makes the index-1 rate system singular: the source current depends on
the second source derivative and is not determined by the state. Such circuits
still have a regular charge-form time-stepping matrix `a*dq + df` and are
integrated like SPICE does; here `derivative === nothing` is returned (the rate
is not fabricated). The same holds for nonlinear storage loops through
sources (voltage-dependent capacitances around a supply), whose algebraic
subspace depends on the state; their true constraints `f - rhs ∈ range(dq)`
are checked instead. In such loops the t0 values of the source and loop
currents are not determined by the storage (they depend on source and node
rates); the returned state carries one consistent choice. Time stepping
starts with backward Euler, whose solution depends on the initial charges;
the t0 currents only influence step selection (differences within the
integration tolerance). Circuits whose time-stepping matrix is singular too
(floating nodes, genuinely higher-index topologies) still raise
`CircuitSolveError`.
"""
function initialize_nonlinear(c::CompiledNonlinearCircuit;initial=nothing,t=0.0,
        waveforms=Dict(),guess=nothing,atol=1e-10,rtol=1e-8,maxiter=80,
        xtol_abs=nothing,reltol=1e-3)
    time = _check_real(t,"initial time";minimum=0)
    laws = _nl_laws(c,waveforms)
    _,rhs,rate = _nl_inputs(c,laws,time)
    xtol = xtol_abs === nothing ? nothing : _nl_tolerance_vector(
        _dc_xtol_abs(c,1e-6,1e-12),c.unknown_names,c.unknown_units,xtol_abs,"xtol_abs")
    xtol_rel = _check_real(reltol,"reltol";minimum=0)
    if initial === nothing
        op = solve_dc(c;sources=Dict(l.name=>_nl_law_value(l.law,time) for l in laws),
            initial=guess,atol,rtol,maxiter,xtol_abs=xtol,reltol=xtol_rel)
        x = copy(op.state)
    elseif initial isa NonlinearOperatingPoint || initial isa AbstractVector
        initial isa NonlinearOperatingPoint && initial.circuit !== c &&
            throw(ArgumentError("initial operating point belongs to a different circuit"))
        x = _nl_guess(c,initial)
    else
        values = _transient_overrides(initial,_nl_hold_names(c),"initial storage")
        isempty(values) && !isempty(c.storage_names) &&
            throw(ArgumentError("supply every physical storage coordinate: " * join(c.storage_names,", ") *
                " (or a subset / node voltages v(node) held during the DC solve, or initial=nothing)"))
        sources = Dict(l.name=>_nl_law_value(l.law,time) for l in laws)
        x = if Set(keys(values)) != Set(c.storage_names)
            _nl_hold_initialize(c,values,rhs,sources;guess,atol,rtol,maxiter,xtol_abs=xtol,xtol_rel)
        else
            try
                _nl_storage_initialize(c,values,rhs;guess,atol,rtol,maxiter,xtol_abs=xtol,xtol_rel)
            catch e
                # Storage on source-determined nodes makes the square storage
                # system singular; the hold formulation resolves it.
                e isa NonlinearConvergenceError && e.reason == :singular || rethrow()
                _nl_hold_initialize(c,values,rhs,sources;guess,atol,rtol,maxiter,xtol_abs=xtol,xtol_rel)
            end
        end
    end
    _validate_nonlinear_vector(x, length(c.unknown_names), "MNA state")
    ev = NonlinearEvaluator(c)
    evaluate!(ev,x)
    tolerance = atol+rtol*max(1,norm(rhs./c.row_scales,Inf))
    index1 = try
        _nl_check_index(c,ev)
        true
    catch e
        e isa ArgumentError && _nl_stepping_regular(ev) || rethrow()
        false
    end
    if !index1
        # Nonlinear storage loops through ideal sources (e.g. voltage-dependent
        # junction capacitances around a supply): the left null space of dq
        # depends on the state, so the compile-time algebraic rows are not the
        # constraints. Check the true ones, `f - rhs ∈ range(dq(x))`; rates
        # come from the integration history.
        _nl_range_residual(ev,rhs,c.row_scales) <= tolerance ||
            throw(CircuitSolveError("initial MNA state violates algebraic current/voltage constraints"))
        return (;state=x,derivative=nothing)
    end
    ar = c.algebraic*(ev.f-rhs)
    scale = abs.(c.algebraic)*c.row_scales
    norm(ar./scale,Inf) <= tolerance ||
        throw(CircuitSolveError("initial MNA state violates algebraic current/voltage constraints"))
    derivative = try
        _nl_rate_from!(_NLRateWorkspace(c,ev),ev,rhs,rate)
    catch e
        e isa CircuitSolveError && _nl_stepping_regular(ev) || rethrow()
        nothing
    end
    return (;state=x,derivative)
end

# Scaled least-squares residual of `dq(x) z = rhs - f(x)` (sparse QR): zero
# when the static residual can be balanced by storage derivatives.
function _nl_range_residual(ev::NonlinearEvaluator, rhs, row_scales)
    D = Diagonal(1 ./ row_scales)
    b = D * (rhs .- ev.f)
    M = D * _nl_sparse(ev.dq)
    nnz(M) == 0 && return norm(b, Inf)
    z = qr(M) \ b
    return norm(M * z .- b, Inf)
end

# Whether the charge-form time-stepping matrix `a*dq + df` (one fixed pattern)
# is regular for representative coefficients `a` relative to the dq/df scales
# (a regular pencil is singular for finitely many `a` only).
function _nl_stepping_regular(ev::NonlinearEvaluator)
    dq, df = nonzeros(ev.dq), nonzeros(ev.df)
    sq, sf = maximum(abs, dq; init=0.0), maximum(abs, df; init=0.0)
    sq > 0 || return false
    base = sf > 0 ? sf/sq : 1.0
    J = jacobian_prototype(ev)
    cache = LinearSolveCache(context="charge-form stepping matrix")
    for factor in (1.37, 1.13e4, 0.917e-4, 2.71e8, 3.3e-8)
        try
            factorize!(cache, combine_jacobian!(J, ev, factor*base, 1.0))
            return true
        catch e
            e isa CircuitSolveError || rethrow()
        end
    end
    return false
end
