# Implicit integration formulas for the charge-form DAE  d q(x)/dt + f(x) = b(t).
#
# Every method advances one (sub)step by solving
#     a*q(x_{n+1}) + history + f(x_{n+1}) = b(t_{n+1}),
# where `a*q + history` is the method's approximation of dq/dt at t_{n+1}.
# The Newton matrix is therefore always `combine_jacobian!(J, ev, a, 1.0)` and
# shares one sparsity pattern across methods, steps and stages.

const _TD_METHODS = (:trapezoidal, :backward_euler, :bdf2, :trbdf2, :gear)
const _TRBDF2_GAMMA = 2 - sqrt(2)
# |LTE| of TR-BDF2 is |(-3γ²+4γ-2)/(12(2-γ))| H³ q''' (Hosea & Shampine 1996);
# expressed as a defect in dq/dt this becomes _TRBDF2_DEFECT * H² * q'''.
const _TRBDF2_DEFECT = abs(-3_TRBDF2_GAMMA^2 + 4_TRBDF2_GAMMA - 2) / (12 * (1 - _TRBDF2_GAMMA))

_td_method_order(method::Symbol) = method == :backward_euler ? 1 : 2

"""
Coefficients of `dq/dt(t_{n+1}) ≈ a*q_{n+1} + w1*q_n + w2*q_{n-1} + d*qdot_n`.
"""
struct _TDFormula
    a::Float64
    w1::Float64
    w2::Float64
    d::Float64
end

_td_backward_euler(h) = _TDFormula(1/h, -1/h, 0.0, 0.0)
_td_trapezoidal(h) = _TDFormula(2/h, -2/h, 0.0, -1.0)
# Variable-coefficient BDF2 (Gear-2) with h = t_{n+1}-t_n and hprev = t_n-t_{n-1}.
function _td_bdf2(h, hprev)
    ω = h / hprev
    return _TDFormula((1 + 2ω) / ((1 + ω) * h), -(1 + ω) / h, ω^2 / ((1 + ω) * h), 0.0)
end

"""history .= w1*q_n + w2*q_{n-1} + d*qdot_n (no allocation)."""
function _td_history!(history, formula::_TDFormula, q_n, q_nm1, qdot_n)
    @inbounds for i in eachindex(history)
        v = formula.w1 * q_n[i]
        formula.w2 == 0 || (v += formula.w2 * q_nm1[i])
        formula.d == 0 || (v += formula.d * qdot_n[i])
        history[i] = v
    end
    return history
end

# Defect of the method's dq/dt approximation (in dq/dt units) from samples of
# dq/dt; `err = J \ defect` is the local error in x (J = a*dq + df).
#   BE:     defect = h/2 q''               q'' ≈ DD1(qdot)
#   TR:     defect = h²/6 q'''             q''' ≈ 2 DD2(qdot)
#   BDF2:   defect = h(h+hprev)/6 q'''
#   TR-BDF2 (full step H): defect = _TRBDF2_DEFECT H² q'''
function _td_defect_order1!(defect, h, t0, qd0, t1, qd1)
    s = h / 2 / (t1 - t0)
    @inbounds for i in eachindex(defect)
        defect[i] = s * (qd1[i] - qd0[i])
    end
    return defect
end
function _td_defect_order2!(defect, coefficient, t0, qd0, t1, qd1, t2, qd2)
    # q''' ≈ 2 * second divided difference of qdot on (t0, t1, t2).
    inv01, inv12, inv02 = 1/(t1 - t0), 1/(t2 - t1), 1/(t2 - t0)
    s = 2 * coefficient * inv02
    @inbounds for i in eachindex(defect)
        defect[i] = s * ((qd2[i] - qd1[i]) * inv12 - (qd1[i] - qd0[i]) * inv01)
    end
    return defect
end

# Lagrange weights for interpolation/extrapolation through 1–3 points.
function _td_lagrange(τ, ts::NTuple{1,Float64})
    return (1.0,)
end
function _td_lagrange(τ, ts::NTuple{2,Float64})
    t0, t1 = ts
    return ((τ - t1) / (t0 - t1), (τ - t0) / (t1 - t0))
end
function _td_lagrange(τ, ts::NTuple{3,Float64})
    t0, t1, t2 = ts
    return ((τ - t1) * (τ - t2) / ((t0 - t1) * (t0 - t2)),
            (τ - t0) * (τ - t2) / ((t1 - t0) * (t1 - t2)),
            (τ - t0) * (τ - t1) / ((t2 - t0) * (t2 - t1)))
end
function _td_combine!(out, weights::NTuple{N,Float64}, xs::NTuple{N,<:AbstractVector}) where {N}
    @inbounds for i in eachindex(out)
        v = 0.0
        for k in 1:N
            v += weights[k] * xs[k][i]
        end
        out[i] = v
    end
    return out
end
_td_polynomial!(out, τ, ts, xs) = _td_combine!(out, _td_lagrange(τ, ts), xs)

# Derivatives of the Lagrange weights (rate of the interpolating polynomial).
function _td_lagrange_rate(τ, ts::NTuple{2,Float64})
    t0, t1 = ts
    return (1 / (t0 - t1), 1 / (t1 - t0))
end
function _td_lagrange_rate(τ, ts::NTuple{3,Float64})
    t0, t1, t2 = ts
    return (((τ - t1) + (τ - t2)) / ((t0 - t1) * (t0 - t2)),
            ((τ - t0) + (τ - t2)) / ((t1 - t0) * (t1 - t2)),
            ((τ - t0) + (τ - t1)) / ((t2 - t0) * (t2 - t1)))
end
_td_polynomial_rate!(out, τ, ts, xs) = _td_combine!(out, _td_lagrange_rate(τ, ts), xs)

# ---------------------------------------------------------------------------
# Variable-order, variable-step BDF (`method=:gear`, orders 1–5) in
# fixed-coefficient-free Lagrange form: the derivative of the polynomial
# interpolating `q` at `t_{n+1}, t_n, …, t_{n+1-k}` is `Σ α_j q_{n+1-j}`.

const _GEAR_MAXORDER = 5

"""Lagrange weights `w[j] = l_j(τ)` over the nodes `ts[1:m]`."""
function _gear_interp_weights!(w, ts, m, τ)
    @inbounds for j in 1:m
        v = 1.0
        for i in 1:m
            i == j || (v *= (τ - ts[i]) / (ts[j] - ts[i]))
        end
        w[j] = v
    end
    return w
end

"""Derivative weights `w[j] = l_j'(τ)` over the nodes `ts[1:m]`."""
function _gear_deriv_weights!(w, ts, m, τ)
    @inbounds for j in 1:m
        s = 0.0
        for i in 1:m
            i == j && continue
            v = 1 / (ts[j] - ts[i])
            for l in 1:m
                (l == i || l == j) && continue
                v *= (τ - ts[l]) / (ts[j] - ts[l])
            end
            s += v
        end
        w[j] = s
    end
    return w
end

"""
`out .= Σ_j w[j]*xs[j]` for the first `m` vectors, evaluated as
`base + Σ_j w[j]*(xs[j] - base)` (interpolation weights sum to one) or
`Σ_j w[j]*(xs[j] - base)` (`rate`: derivative weights sum to zero), so constant
histories are reproduced exactly.
"""
function _gear_combine!(out, w, xs, m, base, rate::Bool)
    if rate
        fill!(out, 0.0)
    else
        copyto!(out, base)
    end
    @inbounds for j in 1:m
        wj = w[j]
        x = xs[j]
        x === base && continue
        for i in eachindex(out)
            out[i] += wj * (x[i] - base[i])
        end
    end
    return out
end
