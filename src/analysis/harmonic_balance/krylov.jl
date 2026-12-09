# Linear solvers and inexact Newton for the FFT harmonic-balance engine.

"""
Harmonic block-diagonal preconditioner: for each retained frequency `ωⱼ`,
`Ḡ + iωⱼC̄ + Σ A Y(ωⱼ) Aᵀ` with `Ḡ = mean_s df(tₛ)`, `C̄ = mean_s dq(tₛ)` and the
exact frequency-domain linear terms (complex sparse `LinearSolveCache`; the DC
block is real). Exact when the device side is linear. With several engine
threads the harmonic blocks are factored concurrently (one value buffer per
slot; each harmonic always owns its cache, so results do not depend on the
thread count).
"""
function _hb_precondition_factor!(e::_HBEngine)
    e.pre_ready && return e
    ns = e.ns
    @inbounds for p in eachindex(e.gbar)
        g = 0.0; c = 0.0
        for s in 1:ns
            g += e.DF[p, s]; c += e.DQ[p, s]
        end
        e.gbar[p] = g / ns; e.cbar[p] = c / ns
    end
    rvalues = nonzeros(e.pre_real)
    fill!(rvalues, 0.0)
    @inbounds for p in eachindex(e.gbar)
        rvalues[e.pre_map[p]] += e.gbar[p]
    end
    _hb_add_terms!(rvalues, e, 0)
    factorize!(e.pre_caches[1], e.pre_real; context="HB DC preconditioner block")
    slots = length(e.pre_slots)
    if slots == 1 || e.m < 2
        for j in 1:e.m
            _hb_factor_harmonic!(e, e.pre_complex, j)
        end
    else
        _hb_foreach_slot(slots) do t
            for j in t:slots:e.m
                _hb_factor_harmonic!(e, e.pre_slots[t], j)
            end
        end
    end
    e.pre_ready = true
    return e
end

function _hb_factor_harmonic!(e::_HBEngine, M::SparseMatrixCSC{ComplexF64,Int}, j::Int)
    values = nonzeros(M)
    fill!(values, zero(ComplexF64))
    ω = e.omega[j]
    @inbounds for p in eachindex(e.gbar)
        values[e.pre_map[p]] += complex(e.gbar[p], ω * e.cbar[p])
    end
    _hb_add_terms!(values, e, j)
    factorize!(e.pre_caches[j + 1], M; context="HB harmonic $j preconditioner block")
    return nothing
end

function _hb_add_terms!(values, e::_HBEngine, column::Int)
    for (t, positions) in zip(e.terms, e.term_positions)
        Y = t.Y[column + 1]
        k = 0
        _hb_term_products(t) do _, _, a, b, w
            k += 1
            values[positions[k]] += column == 0 ? w * real(Y[a, b]) : w * Y[a, b]
        end
    end
    return values
end

# Size and row scales of an engine's Jacobian operator (GMRES, preconditioner,
# factorization); a reduced engine (`reduction.jl`) has its own.
_hb_size(e::_HBEngine) = e.n * e.d
_hb_operator_scales(e::_HBEngine) = e.row_scales
_hb_jacobian_evaluations(e::_HBEngine) = e.jacobian_evaluations

# Row-scaled Jacobian operator `Dr⁻¹J` and right preconditioner `(Dr⁻¹J̄)⁻¹ = J̄⁻¹Dr`.
struct _HBScaledJacobian{E}
    e::E
end
struct _HBPreconditioner{E}
    e::E
end
for T in (:_HBScaledJacobian, :_HBPreconditioner)
    @eval begin
        Base.size(A::$T) = (_hb_size(A.e), _hb_size(A.e))
        Base.size(A::$T, i::Integer) = i <= 2 ? _hb_size(A.e) : 1
        Base.eltype(::$T) = Float64
    end
end
function LinearAlgebra.mul!(y::AbstractVector, A::_HBScaledJacobian, v::AbstractVector)
    _hb_jvp!(y, A.e, v)
    y ./= _hb_operator_scales(A.e)
    return y
end
function LinearAlgebra.mul!(z::AbstractVector, P::_HBPreconditioner, u::AbstractVector)
    e = P.e
    n, scales = e.n, e.row_scales
    @inbounds for i in 1:n
        e.rbuf[i] = u[i] * scales[i]
    end
    solve!(e.zbuf, e.pre_caches[1], e.rbuf)
    @inbounds for i in 1:n
        z[i] = e.zbuf[i]
    end
    for j in 1:e.m
        ro, io = (2j - 1) * n, 2j * n
        @inbounds for i in 1:n
            e.cbuf[i] = complex(u[ro + i] * scales[ro + i], u[io + i] * scales[io + i])
        end
        solve!(e.zcbuf, e.pre_caches[j + 1], e.cbuf)
        @inbounds for i in 1:n
            z[ro + i] = real(e.zcbuf[i]); z[io + i] = imag(e.zcbuf[i])
        end
    end
    return z
end

mutable struct _HBLinearSolver
    kind::Symbol
    direct::LinearSolveCache
    factored::Int
    memory::Int
    itmax::Int
    fallback_limit::Int
    linear_iterations::Int
    direct_steps::Int
    workspace::Any
end
_HBLinearSolver(kind; memory=50, itmax=500, fallback_limit=0) =
    _HBLinearSolver(kind, LinearSolveCache(; context="HB Jacobian"), -1, memory, itmax,
        fallback_limit, 0, 0, nothing)

# Restarted-GMRES workspace reused across Newton iterations (Krylov 0.9/0.10 names).
function _hb_gmres_workspace!(ls::_HBLinearSolver, N::Int)
    ws = ls.workspace
    ws !== nothing && length(ws.x) == N && return ws
    ls.workspace = isdefined(Krylov, :GmresWorkspace) ?
        Krylov.GmresWorkspace(N, N, Vector{Float64}; memory=ls.memory) :
        Krylov.GmresSolver(N, N, ls.memory, Vector{Float64})
    return ls.workspace
end

function _hb_direct_solve!(x, e, ls::_HBLinearSolver, b)
    if ls.factored != _hb_jacobian_evaluations(e)
        factorize!(ls.direct, _hb_assemble!(e); context="HB Jacobian")
        ls.factored = _hb_jacobian_evaluations(e)
    end
    solve!(x, ls.direct, b)
    ls.direct_steps += 1
    return x
end

"""
    _hb_linear_solve!(x, engine, solver, b, η) -> x

Solve `J x = b` at the engine's last Jacobian: sparse direct, or right-
preconditioned restarted GMRES on the row-scaled system with relative
tolerance `η` (inexact Newton). GMRES that makes no progress falls back to the
direct solver when `n·d ≤ fallback_limit`, else raises `CircuitSolveError`.
"""
_hb_linear_solve!(x::AbstractVector, e, ls::_HBLinearSolver, b::AbstractVector, η::Real) =
    _hb_operator_solve!(x, e, ls, b, η)

# Solve with the engine's own Jacobian operator (see `_hb_linear_solve!`).
function _hb_operator_solve!(x::AbstractVector, e, ls::_HBLinearSolver, b::AbstractVector, η::Real)
    ls.kind === :direct && return _hb_direct_solve!(x, e, ls, b)
    try
        _hb_precondition_factor!(e)
    catch err
        err isa CircuitSolveError || rethrow()
        length(x) <= ls.fallback_limit || rethrow()
        return _hb_direct_solve!(x, e, ls, b)
    end
    rhs = b ./ _hb_operator_scales(e)
    A = _HBScaledJacobian(e)
    ws = _hb_gmres_workspace!(ls, length(rhs))
    Krylov.gmres!(ws, A, rhs; N=_HBPreconditioner(e), restart=true, rtol=Float64(η), atol=0.0,
        itmax=ls.itmax)
    solution, stats = ws.x, ws.stats
    ls.linear_iterations += stats.niter
    if !stats.solved
        check = similar(rhs)
        mul!(check, A, solution)
        check .= rhs .- check
        relative = norm(check) / max(norm(rhs), floatmin())
        if !(relative <= 0.5)
            length(x) <= ls.fallback_limit && return _hb_direct_solve!(x, e, ls, b)
            throw(CircuitSolveError("HB GMRES stalled (relative residual $(relative)); increase gmres_memory/gmres_itmax or use solver=:direct"))
        end
    end
    all(isfinite, solution) || throw(CircuitSolveError("HB GMRES produced nonfinite values"))
    copyto!(x, solution)
    return x
end

_hb_scaled_norm(r, scales) = maximum(i -> abs(r[i] / scales[i]), eachindex(r); init=0.0)

"""
Damped (inexact) Newton on the HB engine residual with the `_nl_newton`
acceptance rules: residual-norm convergence, Armijo backtracking on the scaled
infinity norm, domain-invalid trials rejected. GMRES tolerances follow the
Eisenstat–Walker (choice 2) forcing sequence, floored so the linear residual
never needs to be far below the Newton tolerance.
"""
function _hb_newton!(e, ls::_HBLinearSolver, x0::AbstractVector; tolerance,
                     maxiter, max_backtracks, eta_max=0.1, eta0=1e-2, armijo=1e-4)
    scales = e.row_scales
    x = copy(x0)
    r, step, trial, rt, b = similar(x), similar(x), similar(x), similar(x), similar(x)
    try
        _hb_residual!(r, e, x; jacobian=true)
    catch err
        err isa DomainError || rethrow()
        throw(NonlinearConvergenceError(:hb, :domain, 0, Inf, "nonfinite initial/current constitutive evaluation"))
    end
    rn = _hb_scaled_norm(r, scales)
    previous, η = rn, eta0
    for k in 0:maxiter
        rn <= tolerance && return (; x, residual=r, iterations=k, residual_norm=rn, tolerance)
        k == maxiter && throw(NonlinearConvergenceError(:hb, :maxiter, k, rn, "residual tolerance not reached"))
        if ls.kind === :krylov
            if k > 0
                candidate = 0.9 * (rn / previous)^2
                0.9η^2 > 0.1 && (candidate = max(candidate, 0.9η^2))
                η = min(candidate, eta_max)
            end
            η = clamp(max(η, 0.5tolerance / max(norm(r ./ scales), floatmin())), 1e-14, 0.5)
        end
        b .= .-r
        try
            _hb_linear_solve!(step, e, ls, b, η)
        catch err
            err isa CircuitSolveError || rethrow()
            throw(NonlinearConvergenceError(:hb, :singular, k, rn, err.message))
        end
        accepted, with_jacobian, alpha, tn = false, false, 1.0, Inf
        for t in 0:max_backtracks
            @. trial = x + alpha * step
            with_jacobian = t == 0
            tn = try
                _hb_residual!(rt, e, trial; jacobian=with_jacobian)
                _hb_scaled_norm(rt, scales)
            catch err
                err isa DomainError || rethrow()
                Inf
            end
            if tn <= tolerance || tn < (1 - armijo * alpha) * rn
                accepted = true
                break
            end
            alpha /= 2
        end
        accepted || throw(NonlinearConvergenceError(:hb, :line_search, k, rn, "no finite decreasing Newton trial"))
        x .= trial; r .= rt
        previous, rn = rn, tn
        with_jacobian || try
            _hb_residual!(r, e, x; jacobian=true)
        catch err
            err isa DomainError || rethrow()
            throw(NonlinearConvergenceError(:hb, :domain, k + 1, rn, "nonfinite HB Jacobian at accepted iterate"))
        end
    end
    error("unreachable")
end
