# DC continuation (homotopy) strategies for `solve_dc`. Every strategy finishes
# with a Newton solve of the unperturbed circuit (lambda=1, gmin=0, no
# pseudo-transient term); intermediate, perturbed solutions are only used as
# warm starts and are never returned.

const _DC_STRATEGIES = (:gmin, :source, :pseudo_transient)

function _dc_strategies(homotopy)
    homotopy === :auto && return collect(_DC_STRATEGIES)
    homotopy === :none && return Symbol[]
    list = homotopy isa Symbol ? [homotopy] :
        homotopy isa Union{AbstractVector,Tuple} ? collect(homotopy) :
        throw(ArgumentError("homotopy must be :auto, :none, a strategy symbol or a list of strategies"))
    for s in list
        s isa Symbol && s in _DC_STRATEGIES ||
            throw(ArgumentError("unknown DC homotopy strategy $(repr(s)); use $(join(repr.(_DC_STRATEGIES), ", "))"))
    end
    allunique(list) || throw(ArgumentError("duplicate DC homotopy strategies"))
    return Vector{Symbol}(list)
end

# Newton on the current configuration starting from `start`; on failure `x`
# is restored to `start` and the error returned (not thrown).
function _dc_try!(d::_DCSolver, x, start; maxiter=d.maxiter)
    copyto!(x, start)
    try
        return _dc_newton!(d, x; maxiter), nothing
    catch e
        e isa NonlinearConvergenceError || rethrow()
        copyto!(x, start)
        return nothing, e
    end
end

_dc_fail(reason, stages, err, message) = NonlinearConvergenceError(:dc, reason, stages,
    err === nothing ? Inf : err.residual_norm,
    err === nothing ? message : "$message (last: $(err.reason): $(err.message))")

# Final unperturbed solve from the continuation end point.
function _dc_true_solve!(d::_DCSolver, x, start)
    _dc_reset!(d.system)
    return _dc_try!(d, x, start)
end

"""gmin stepping: conductance `g` from every node voltage to ground, decreased
from `gmin_start` by an adaptive factor (10, shrunk on failure) to `gmin_min`,
then removed entirely for the final solve."""
function _dc_gmin!(d::_DCSolver, x, guess; gmin_start, gmin_min)
    s = d.system
    isempty(s.gmin_rows) && throw(_dc_fail(:gmin, 0, nothing, "no node-voltage unknowns for gmin stepping"))
    good = copy(guess)
    g = Float64(gmin_start)
    stages = 0
    result, err = nothing, nothing
    for _ in 1:5
        _dc_reset!(s); s.gmin = g
        result, err = _dc_try!(d, x, good)
        result === nothing || break
        g *= 10
    end
    result === nothing && throw(_dc_fail(:gmin, stages, err, "initial gmin stage did not converge"))
    copyto!(good, x); stages += 1
    factor = 10.0
    while true
        if g <= gmin_min
            result, err = _dc_true_solve!(d, x, good)
            result === nothing && throw(_dc_fail(:gmin, stages, err, "removing gmin=$(g) failed"))
            return result, stages
        end
        next = max(g / factor, gmin_min)
        _dc_reset!(s); s.gmin = next
        result, err = _dc_try!(d, x, good; maxiter=d.stage_maxiter)
        if result === nothing
            factor = sqrt(factor)
            factor < 1.05 && throw(_dc_fail(:gmin, stages, err, "gmin stepping stalled at gmin=$(g)"))
        else
            copyto!(good, x); g = next; stages += 1
            factor = min(10.0, factor * 2)
        end
    end
end

"""Source stepping: all independent sources scaled by `lambda` from 0 to 1 with
an adaptive step; each stage is warm-started from the previous one. The last
stage (`lambda == 1`) is the unperturbed circuit."""
function _dc_source!(d::_DCSolver, x, guess)
    s = d.system
    good = copy(guess)
    _dc_reset!(s); _dc_set_lambda!(s, 0.0)
    result, err = _dc_try!(d, x, good)
    result === nothing && throw(_dc_fail(:source, 0, err, "zero-source stage did not converge"))
    copyto!(good, x)
    lambda, dl, stages = 0.0, 0.1, 1
    while true
        next = min(1.0, lambda + dl)
        next >= 1 - 1e-12 && (next = 1.0)
        _dc_reset!(s); _dc_set_lambda!(s, next)
        result, err = _dc_try!(d, x, good; maxiter=d.stage_maxiter)
        if result === nothing
            dl /= 4
            dl < 1e-6 && throw(_dc_fail(:source, stages, err, "source stepping stalled at lambda=$(lambda)"))
        else
            copyto!(good, x); lambda = next; stages += 1
            next == 1.0 && return result, stages - 1
            result.iterations <= 6 && (dl *= 2)
        end
    end
end

"""Pseudo-transient continuation: backward-Euler steps of
`(q(x)-q(x_prev))/tau + c_ptc*(x-x_prev)/tau + f(x) = rhs` (artificial node
capacitance `ptc_capacitance` on every node voltage) with growing `tau`; the
unperturbed DC problem is attempted whenever the pseudo-time step settles or
`tau` has grown enough."""
function _dc_pseudo_transient!(d::_DCSolver, x, guess; ptc_tau, ptc_capacitance, ptc_steps)
    s = d.system
    good = copy(guess)
    tau0 = Float64(ptc_tau)
    tau, stages, next_try = tau0, 0, tau0 * 1e4
    err = nothing
    for _ in 1:ptc_steps
        _dc_reset!(s)
        try
            evaluate!(s.ev, good; jacobian=false)
        catch e
            e isa DomainError || rethrow()
            throw(_dc_fail(:pseudo_transient, stages, err, "nonfinite constitutive evaluation at the pseudo-time start"))
        end
        copyto!(s.qprev, s.ev.q); copyto!(s.xprev, good)
        s.inv_tau, s.ptc_capacitance = 1 / tau, Float64(ptc_capacitance)
        result, err = _dc_try!(d, x, good; maxiter=d.stage_maxiter)
        if result === nothing
            tau /= 8
            tau < tau0 * 1e-6 && throw(_dc_fail(:pseudo_transient, stages, err, "pseudo-time step underflow"))
            continue
        end
        settled = _newton_update_converged(x .- good, good, d.xtol_abs, d.xtol_rel)
        copyto!(good, x); stages += 1
        tau *= result.iterations <= 3 ? 4 : 2
        if settled || tau >= next_try
            final, ferr = _dc_true_solve!(d, x, good)
            final === nothing || return final, stages
            err = ferr
            next_try = tau * 1e3
        end
    end
    throw(_dc_fail(:pseudo_transient, stages, err, "no steady state within $ptc_steps pseudo-time steps"))
end

function _dc_homotopy_options(; gmin_start, gmin_min, ptc_tau, ptc_capacitance, ptc_steps)
    g0 = _transient_real(gmin_start, "gmin_start"; minimum=0, strict=true)
    g1 = _transient_real(gmin_min, "gmin_min"; minimum=0, strict=true)
    g1 <= g0 || throw(ArgumentError("gmin_min must not exceed gmin_start"))
    return (; gmin_start=g0, gmin_min=g1,
        ptc_tau=_transient_real(ptc_tau, "ptc_tau"; minimum=0, strict=true),
        ptc_capacitance=_transient_real(ptc_capacitance, "ptc_capacitance"; minimum=0),
        ptc_steps=_hb_integer(ptc_steps, "ptc_steps"; minimum=1))
end

function _dc_homotopy!(d::_DCSolver, x, guess, strategies, newton_error;
                       gmin_start, gmin_min, ptc_tau, ptc_capacitance, ptc_steps)
    failures = ["newton: $(newton_error.reason) ($(newton_error.message))"]
    last = newton_error
    for strategy in strategies
        try
            result, stages = strategy === :gmin ? _dc_gmin!(d, x, guess; gmin_start, gmin_min) :
                strategy === :source ? _dc_source!(d, x, guess) :
                _dc_pseudo_transient!(d, x, guess; ptc_tau, ptc_capacitance, ptc_steps)
            return result, strategy, stages
        catch e
            e isa NonlinearConvergenceError || rethrow()
            push!(failures, "$strategy: $(e.reason) ($(e.message))")
            last = e
        finally
            _dc_reset!(d.system)
        end
    end
    copyto!(x, guess)
    throw(NonlinearConvergenceError(:dc, :homotopy, d.iterations, last.residual_norm,
        "plain Newton and every homotopy strategy failed: " * join(failures, "; ")))
end
