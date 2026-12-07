export NonlinearConvergenceError

"""
    NonlinearConvergenceError(analysis, reason, iterations, residual_norm, message)

Raised when a nonlinear solve fails. `analysis` is `:dc`, `:initialization`,
`:td`, `:hb` or `:section_td`; `reason` classifies the failure (`:maxiter`,
`:line_search`, `:singular`, `:domain`, `:minstep`, `:maxsteps`,
`:continuation`, or `:homotopy` with every DC strategy's reason in `message`);
`residual_norm` is the last scaled residual. No unconverged state is returned.
"""
struct NonlinearConvergenceError <: Exception
    analysis::Symbol
    reason::Symbol
    iterations::Int
    residual_norm::Float64
    message::String
end
Base.showerror(io::IO,e::NonlinearConvergenceError) =
    print(io,"$(e.analysis) $(e.reason): $(e.message) (scaled residual $(e.residual_norm))")

"""
    NewtonWorkspace(n, m=n)

Preallocated vectors for `_nl_newton!` (`n` unknowns, `m` residual rows). Reuse
one workspace across calls for allocation-free Newton solves.
"""
mutable struct NewtonWorkspace
    r::Vector{Float64}
    rtrial::Vector{Float64}
    step::Vector{Float64}
    trial::Vector{Float64}
end
NewtonWorkspace(n::Integer, m::Integer=n) = NewtonWorkspace(zeros(m), zeros(m), zeros(n), zeros(n))

"""
    NewtonProblem(evaluate!, residual!, jacobian, scales; limit=nothing, trial_jacobian=false)

In-place Newton problem for `_nl_newton!`:

- `evaluate!(r, J, x)` overwrites the residual `r` and the Jacobian storage `J`
  (always `jacobian`, whose structure must stay fixed) at `x`;
- `residual!(r, x)` overwrites `r` only (`nothing`: use `evaluate!`);
- `limit(x_trial, x_old) -> Bool` limits a proposed iterate in place (e.g.
  `(xt, xo) -> limit_step!(ev, xt, xo)`); `nothing` disables limiting;
- `scales` are the residual row scales of the convergence norm;
- `trial_jacobian=true` evaluates the full-step trial with its Jacobian, so an
  accepted full step needs no second evaluation (SPICE-style load).

Nonfinite device output must raise `DomainError` (rejected trial).
"""
struct NewtonProblem{E,R,L,M<:AbstractMatrix}
    evaluate::E
    residual::R
    limit::L
    jacobian::M
    scales::Vector{Float64}
    trial_jacobian::Bool
end
NewtonProblem(evaluate, residual, jacobian::AbstractMatrix, scales::AbstractVector;
              limit=nothing, trial_jacobian::Bool=false) =
    NewtonProblem(evaluate, residual, limit, jacobian, Vector{Float64}(scales), trial_jacobian)

_np_full!(p::NewtonProblem, r, x) = (p.evaluate(r, p.jacobian, x); nothing)
function _np_residual!(p::NewtonProblem, r, x)
    p.residual === nothing ? p.evaluate(r, p.jacobian, x) : p.residual(r, x)
    return nothing
end
_np_jacobian(p::NewtonProblem) = p.jacobian
_np_limit!(p::NewtonProblem, xt, xo) = p.limit === nothing ? false : p.limit(xt, xo)::Bool
_np_trial_jacobian(p::NewtonProblem) = p.trial_jacobian
_np_residual_overwrites_jacobian(p::NewtonProblem) = p.residual === nothing

# Closure-based problem used by `_nl_newton` (evaluate(x) -> (residual, J)).
mutable struct _ClosureNewtonProblem{E,R,L}
    evaluate::E
    residual::R
    limit::L
    jacobian::Any
end
function _np_full!(p::_ClosureNewtonProblem, r, x)
    residual, J = p.evaluate(x)
    copyto!(r, residual)
    p.jacobian = J
    return nothing
end
function _np_residual!(p::_ClosureNewtonProblem, r, x)
    copyto!(r, p.residual === nothing ? first(p.evaluate(x)) : p.residual(x))
    return nothing
end
_np_jacobian(p::_ClosureNewtonProblem) = p.jacobian
_np_limit!(p::_ClosureNewtonProblem, xt, xo) = p.limit === nothing ? false : p.limit(xt, xo)::Bool
_np_trial_jacobian(::_ClosureNewtonProblem) = false
_np_residual_overwrites_jacobian(::_ClosureNewtonProblem) = false

# Legacy `factorizer(J)` support returning `(; factor, rows, columns)` or a factorization.
mutable struct _CustomFactor{F}
    factorizer::F
    factor::Any
end
_newton_factor!(cache::LinearSolveCache, J) = (factorize!(cache, J); nothing)
_newton_factor!(f::_CustomFactor, J) = (f.factor = f.factorizer(J); nothing)
_newton_solve!(step, cache::LinearSolveCache, r) = solve!(step, cache, r)
function _newton_solve!(step, f::_CustomFactor, r)
    F = f.factor
    value = hasproperty(F, :rows) && hasproperty(F, :columns) ?
        (F.factor \ (r ./ F.rows)) ./ F.columns : F \ r
    all(isfinite, value) || throw(CircuitSolveError("Newton linear solve produced nonfinite values"))
    copyto!(step, value)
    return step
end

function _newton_norm(r, scales)
    m = 0.0
    @inbounds for i in eachindex(r, scales)
        v = abs(r[i]) / scales[i]
        isnan(v) && return Inf
        m = max(m, v)
    end
    return m
end

# SPICE update test on the Newton correction `step` at `x`:
# |dx_i| <= xtol_rel*max(|x_i|,|x_i+dx_i|) + xtol_abs_i.
function _newton_update_converged(step, x, xtol_abs, xtol_rel)
    @inbounds for i in eachindex(step, x)
        dx = abs(step[i])
        dx <= xtol_rel * max(abs(x[i]), abs(x[i] + step[i])) + xtol_abs[i] || return false
    end
    return true
end

function _newton_validate(atol, rtol, reference, maxiter, max_backtracks, xtol_abs, xtol_rel, n)
    a = _transient_real(atol, "Newton atol"; minimum=0)
    r = _transient_real(rtol, "Newton rtol"; minimum=0)
    iterations = _hb_integer(maxiter, "maxiter")
    backs = _hb_integer(max_backtracks, "max_backtracks")
    tolerance = a + r * max(1.0, reference)
    tolerance > 0 && isfinite(tolerance) || throw(ArgumentError("Newton tolerance must be finite and positive"))
    if xtol_abs !== nothing
        length(xtol_abs) == n || throw(DimensionMismatch("xtol_abs must have one entry per unknown"))
        all(t -> isfinite(t) && t >= 0, xtol_abs) || throw(ArgumentError("xtol_abs must be finite and nonnegative"))
        _transient_real(xtol_rel, "Newton xtol_rel"; minimum=0)
    end
    return tolerance, iterations, backs
end

_newton_domain(analysis, k, rn) =
    NonlinearConvergenceError(analysis, :domain, k, rn, "nonfinite initial/current constitutive evaluation")
_newton_singular(analysis, k, rn, e, converged) =
    NonlinearConvergenceError(analysis, :singular, k, rn, converged ? "converged Jacobian: $(e.message)" : e.message)

# Shared damped Newton loop. `x` is updated in place. Returns
# `(iterations, residual_norm)`; the Jacobian at the solution is `_np_jacobian(p)`.
function _newton_core!(p, x, scales, ws::NewtonWorkspace, fact, analysis, tolerance,
                       iterations, backs, xtol_abs, xtol_rel, jacobian_reuse::Bool)
    jvalid = false       # Jacobian storage corresponds to x
    rvalid = false       # ws.r corresponds to x
    fvalid = false       # `fact` holds the factorization of the Jacobian at x
    have_factor = false  # `fact` holds some (possibly stale) factorization
    limited = false      # the step that produced x was limited
    ratio, last_alpha = Inf, 0.0
    rn = Inf
    k = 0
    while true
        reuse = jacobian_reuse && have_factor && rvalid && !jvalid && ratio < 0.5 &&
            last_alpha == 1.0 && !limited
        if !jvalid && !reuse
            try
                _np_full!(p, ws.r, x)
            catch e
                e isa DomainError || rethrow()
                throw(_newton_domain(analysis, k, Inf))
            end
            jvalid = rvalid = true
            fvalid = false
        end
        rn = _newton_norm(ws.r, scales)
        have_step = false
        if rn <= tolerance && !limited
            if !jvalid
                try
                    _np_full!(p, ws.r, x)
                catch e
                    e isa DomainError || rethrow()
                    throw(_newton_domain(analysis, k, rn))
                end
                jvalid = true; fvalid = false
                rn = _newton_norm(ws.r, scales)
            end
            if rn <= tolerance
                if !fvalid
                    try
                        _newton_factor!(fact, _np_jacobian(p))
                    catch e
                        e isa CircuitSolveError || rethrow()
                        throw(_newton_singular(analysis, k, rn, e, true))
                    end
                    fvalid = have_factor = true
                end
                xtol_abs === nothing && return (k, rn)
                try
                    _newton_solve!(ws.step, fact, ws.r)
                catch e
                    e isa CircuitSolveError || rethrow()
                    throw(_newton_singular(analysis, k, rn, e, true))
                end
                ws.step .*= -1
                _newton_update_converged(ws.step, x, xtol_abs, xtol_rel) && return (k, rn)
                have_step = true
            end
        end
        k == iterations && throw(NonlinearConvergenceError(analysis, :maxiter, k, rn,
            rn <= tolerance ? "update (step) tolerance not reached" : "residual tolerance not reached"))
        if !have_step
            try
                if !reuse && !fvalid
                    _newton_factor!(fact, _np_jacobian(p))
                    fvalid = have_factor = true
                end
                _newton_solve!(ws.step, fact, ws.r)
            catch e
                e isa CircuitSolveError || rethrow()
                throw(_newton_singular(analysis, k, rn, e, false))
            end
            ws.step .*= -1
        end
        trial, step = ws.trial, ws.step
        trial .= x .+ step
        limited = _np_limit!(p, trial, x)
        limited && (step .= trial .- x)
        accepted = false
        alpha = 1.0
        overwrote = _np_residual_overwrites_jacobian(p)
        for t in 0:backs
            t > 0 && (trial .= x .+ alpha .* step)
            full = t == 0 && _np_trial_jacobian(p)
            tn = try
                full ? _np_full!(p, ws.rtrial, trial) : _np_residual!(p, ws.rtrial, trial)
                _newton_norm(ws.rtrial, scales)
            catch e
                e isa DomainError || rethrow()
                Inf
            end
            (full || overwrote) && (jvalid = false)
            # A device-limited full step is accepted whenever it is finite (SPICE
            # semantics: limiting replaces damping); it never counts as converged.
            if tn <= tolerance || tn < (1 - 1e-4 * alpha) * rn || (limited && t == 0 && isfinite(tn))
                copyto!(x, trial)
                ws.r, ws.rtrial = ws.rtrial, ws.r
                rvalid = true
                jvalid = full || overwrote
                fvalid = false
                ratio, last_alpha = tn / rn, alpha
                accepted = true
                break
            end
            alpha /= 2
        end
        if !accepted
            if reuse
                # Stale modified-Newton factorization: retry with a fresh Jacobian.
                ratio, have_factor = Inf, false
            else
                throw(NonlinearConvergenceError(analysis, :line_search, k, rn, "no finite decreasing Newton trial"))
            end
        end
        k += 1
    end
end

"""
    _nl_newton!(problem::NewtonProblem, x; analysis, atol=1e-10, rtol=1e-8,
                reference=1.0, maxiter=80, max_backtracks=40, xtol_abs=nothing,
                xtol_rel=1e-3, linear_cache=nothing, jacobian_reuse=false,
                workspace=nothing)

In-place damped Newton iteration; `x` is overwritten with the solution. With a
reused `workspace::NewtonWorkspace` and `linear_cache::LinearSolveCache` and a
fixed-pattern Jacobian, iterations allocate nothing. Same convergence rules,
return value and errors as `_nl_newton`.
"""
function _nl_newton!(p::NewtonProblem, x::Vector{Float64}; analysis::Symbol, atol=1e-10, rtol=1e-8,
                     reference=1.0, maxiter=80, max_backtracks=40, xtol_abs=nothing,
                     xtol_rel=1e-3, linear_cache=nothing, jacobian_reuse::Bool=false,
                     workspace=nothing)
    n, m = length(x), length(p.scales)
    tolerance, iterations, backs = _newton_validate(atol, rtol, reference, maxiter,
        max_backtracks, xtol_abs, xtol_rel, n)
    ws = workspace === nothing ? NewtonWorkspace(n, m) : workspace::NewtonWorkspace
    length(ws.step) == n && length(ws.r) == m || throw(DimensionMismatch("Newton workspace size mismatch"))
    cache = linear_cache === nothing ? LinearSolveCache(context="$analysis Newton Jacobian") :
        linear_cache::LinearSolveCache
    k, rn = _newton_core!(p, x, p.scales, ws, cache, analysis, tolerance, iterations, backs,
        xtol_abs, Float64(xtol_rel), jacobian_reuse)
    return (; x, iterations=k, residual_norm=rn, tolerance, jacobian=p.jacobian)
end

"""
Shared scaled Newton iteration for equation evaluators returning `(residual, J)`.

An optional `residual_evaluate` must return the same residual without building
`J`; it is used only for line-search trials. Converged Jacobians are still
evaluated and checked (pivot test of `LinearSolveCache`, no SVD).
Domain-invalid trials are rejected, never accepted.

Optional keywords:
- `limit(x_trial, x_old) -> Bool`: device limiting applied to every proposed
  step before the line search; a limited full step is accepted whenever its
  residual is finite (otherwise it is backtracked), and an iterate produced by
  a limited step never counts as converged.
- `xtol_abs` (per-unknown vector) and `xtol_rel`: SPICE update-norm test on the
  Newton correction at the candidate solution, required in addition to the
  residual test when `xtol_abs` is given.
- `linear_cache::LinearSolveCache`: reuse symbolic analysis across calls.
- `jacobian_reuse=true`: modified Newton (keep the factorization while the
  residual contraction ratio is below 0.5).
- `factorizer(J)`: legacy custom factorization `(; factor, rows, columns)`.
"""
function _nl_newton(evaluate,initial,scales; analysis,atol=1e-10,rtol=1e-8,
                    reference=1.0,maxiter=80,max_backtracks=40,factorizer=nothing,
                    residual_evaluate=nothing,limit=nothing,xtol_abs=nothing,xtol_rel=1e-3,
                    linear_cache=nothing,jacobian_reuse::Bool=false)
    x = Vector{Float64}(undef,length(initial))
    copyto!(x,initial)
    s = Vector{Float64}(undef,length(scales))
    copyto!(s,scales)
    tolerance,iterations,backs = _newton_validate(atol,rtol,reference,maxiter,
        max_backtracks,xtol_abs,xtol_rel,length(x))
    p = _ClosureNewtonProblem(evaluate,residual_evaluate,limit,nothing)
    ws = NewtonWorkspace(length(x),length(s))
    fact = factorizer === nothing ?
        (linear_cache === nothing ? LinearSolveCache(context="$analysis Newton Jacobian") :
         linear_cache::LinearSolveCache) : _CustomFactor(factorizer,nothing)
    k,rn = _newton_core!(p,x,s,ws,fact,analysis,tolerance,iterations,backs,
        xtol_abs,Float64(xtol_rel),jacobian_reuse)
    return (;x,iterations=k,residual_norm=rn,tolerance,jacobian=p.jacobian)
end
