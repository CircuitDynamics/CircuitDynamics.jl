# Source-amplitude continuation and the shared HB solve driver.

function _hb_solver_kind(e::_HBEngine, solver::Symbol, direct_limit::Integer)
    solver in (:auto, :direct, :krylov) ||
        throw(ArgumentError("HB solver must be :auto, :direct or :krylov"))
    return solver === :auto ? (e.n * e.d <= direct_limit ? :direct : :krylov) : solver
end

"""
Run Newton from `x0`; on a `NonlinearConvergenceError` (and `continuation=:auto`)
fall back to source continuation. `continuation=:always` skips the plain attempt,
`:none` disables it. Returns the λ=1 Newton result only.
"""
function _hb_drive!(e::_HBEngine, x0::AbstractVector; solver=:auto, continuation=:auto,
                    tolerance, maxiter, max_backtracks, direct_limit=2000,
                    gmres_memory=50, gmres_itmax=500, continuation_steps=200, armijo=1e-4)
    continuation in (:auto, :none, :always) ||
        throw(ArgumentError("HB continuation must be :auto, :none or :always"))
    limit = _hb_integer(direct_limit, "direct_limit")
    kind = _hb_solver_kind(e, solver, limit)
    ls = _HBLinearSolver(kind; memory=_hb_integer(gmres_memory, "gmres_memory"; minimum=1),
        itmax=_hb_integer(gmres_itmax, "gmres_itmax"; minimum=1), fallback_limit=4limit)
    if continuation !== :always
        try
            result = _hb_newton!(e, ls, x0; tolerance, maxiter, max_backtracks, armijo)
            return (; result..., solver=kind, linear=ls, continuation_steps=0)
        catch err
            err isa NonlinearConvergenceError && continuation === :auto && maxiter > 0 || rethrow()
            result, steps = _hb_continuation!(e, ls, x0; tolerance, maxiter, max_backtracks,
                max_steps=continuation_steps, original=err)
            return (; result..., solver=kind, linear=ls, continuation_steps=steps)
        end
    end
    result, steps = _hb_continuation!(e, ls, x0; tolerance, maxiter, max_backtracks,
        max_steps=continuation_steps)
    return (; result..., solver=kind, linear=ls, continuation_steps=steps)
end

"""
Amplitude continuation `rhs(λ) = rhs_DC + λ·rhs_AC`, λ: 0 → 1. Natural-parameter
steps are adaptive (secant predictor, warm starts); when the step collapses
(turning point / fold in λ) the path is followed by pseudo-arclength continuation
with a bordered Newton corrector. Only a solution converged at exactly λ=1 is
returned; every failure raises `NonlinearConvergenceError(:hb, :continuation, …)`.
"""
function _hb_continuation!(e::_HBEngine, ls::_HBLinearSolver, x0::AbstractVector; tolerance,
                           maxiter, max_backtracks, max_steps=200, original=nothing,
                           min_step=1 / 256)
    n = e.n
    full = copy(e.rhs)
    base = zero(full); base[1:n] .= view(full, 1:n)
    drive = full .- base
    setλ!(λ) = (e.rhs .= base .+ λ .* drive)
    stage_maxiter = min(maxiter, 40)
    stage(λ, guess, iterations=stage_maxiter) = begin
        setλ!(λ)
        _hb_newton!(e, ls, guess; tolerance, maxiter=iterations, max_backtracks)
    end
    reason = original === nothing ? "" : " (plain Newton: $(original.reason))"
    steps = 0
    try
        start = copy(x0); start[(n + 1):end] .= 0
        x = try
            stage(0.0, start, maxiter).x
        catch err
            err isa NonlinearConvergenceError || rethrow()
            throw(NonlinearConvergenceError(:hb, :continuation, 0, err.residual_norm,
                "source continuation could not solve the λ=0 (DC-drive) stage" * reason))
        end
        λ, Δ = 0.0, 0.25
        xprev, λprev = x, -1.0
        while true
            steps >= max_steps && throw(NonlinearConvergenceError(:hb, :continuation, steps, NaN,
                "source continuation exceeded $max_steps steps at λ=$(λ)" * reason))
            λt = min(1.0, λ + Δ)
            guess = λprev < 0 ? copy(x) : x .+ ((λt - λ) / (λ - λprev)) .* (x .- xprev)
            steps += 1
            result = try
                stage(λt, guess, λt == 1.0 ? maxiter : stage_maxiter)
            catch err
                err isa NonlinearConvergenceError || rethrow()
                nothing
            end
            if result !== nothing
                λt == 1.0 && return result, steps
                xprev, λprev = x, λ
                x, λ = result.x, λt
                result.iterations <= 6 && (Δ = min(2Δ, 1.0))
                continue
            end
            Δ /= 2
            Δ >= min_step && continue
            return _hb_arclength!(e, ls, x, λ, λprev < 0 ? nothing : xprev, λprev, setλ!, drive;
                tolerance, maxiter, max_backtracks, steps, max_steps, reason)
        end
    finally
        setλ!(1.0)
    end
end

function _hb_arclength!(e::_HBEngine, ls::_HBLinearSolver, x, λ, xprev, λprev, setλ!, drive;
                        tolerance, maxiter, max_backtracks, steps, max_steps, reason,
                        corrector_iterations=25)
    sx = e.state_scales
    N = length(x)
    r, z1, z2, xc = similar(x), similar(x), similar(x), similar(x)
    failure(msg, k=steps, rn=NaN) =
        throw(NonlinearConvergenceError(:hb, :continuation, k, rn, msg * reason))
    function evaluate!(xv, λv)
        setλ!(λv)
        _hb_residual!(r, e, xv; jacobian=true)
        return _hb_scaled_norm(r, e.row_scales)
    end
    # Unit tangent in scaled coordinates (x./sx, λ).
    tx, tλ = similar(x), 0.0
    if xprev === nothing
        try
            evaluate!(x, λ)
            _hb_linear_solve!(z2, e, ls, drive, 1e-8)
        catch err
            err isa Union{DomainError,CircuitSolveError} || rethrow()
            failure("arclength continuation could not form an initial tangent at λ=$(λ)")
        end
        tx .= z2 ./ sx; tλ = 1.0
    else
        tx .= (x .- xprev) ./ sx; tλ = λ - λprev
    end
    nt = hypot(norm(tx), tλ)
    tx ./= nt; tλ /= nt
    Δs = xprev === nothing ? 0.05 : max(nt, 1e-3)
    while true
        steps >= max_steps && failure("arclength continuation exceeded $max_steps steps at λ=$(λ)")
        steps += 1
        xc .= x .+ Δs .* tx .* sx
        λc = λ + Δs * tλ
        converged = false
        for _ in 1:corrector_iterations
            rn = try
                evaluate!(xc, λc)
            catch err
                err isa DomainError || rethrow()
                break
            end
            g = dot(tx, (xc .- x) ./ sx) + tλ * (λc - λ) - Δs
            if rn <= tolerance && abs(g) <= 1e-6 * Δs
                converged = true
                break
            end
            try
                _hb_linear_solve!(z1, e, ls, .-r, 1e-8)
                _hb_linear_solve!(z2, e, ls, drive, 1e-8)
            catch err
                err isa CircuitSolveError || rethrow()
                break
            end
            txs = tx ./ sx
            denominator = dot(txs, z2) + tλ
            (isfinite(denominator) && abs(denominator) > 1e-14) || break
            δλ = (-g - dot(txs, z1)) / denominator
            xc .+= z1 .+ δλ .* z2
            λc += δλ
        end
        if !converged
            Δs /= 2
            Δs < 1e-8 && failure("arclength continuation step collapsed at λ=$(λ)")
            continue
        end
        if λc >= 1
            θ = (1 - λ) / (λc - λ)
            guess = x .+ θ .* (xc .- x)
            setλ!(1.0)
            try
                return _hb_newton!(e, ls, guess; tolerance, maxiter, max_backtracks), steps
            catch err
                err isa NonlinearConvergenceError || rethrow()
                try
                    return _hb_newton!(e, ls, copy(xc); tolerance, maxiter, max_backtracks), steps
                catch err2
                    err2 isa NonlinearConvergenceError || rethrow()
                    Δs /= 2
                    Δs < 1e-8 && failure("could not converge at λ=1 after arclength continuation", steps, err2.residual_norm)
                    continue
                end
            end
        end
        λc < -0.5 && failure("arclength continuation path turned back below λ=0")
        tx .= (xc .- x) ./ sx; tλ = λc - λ
        nt = hypot(norm(tx), tλ)
        tx ./= nt; tλ /= nt
        x, λ = copy(xc), λc
        Δs *= 1.5
    end
end
