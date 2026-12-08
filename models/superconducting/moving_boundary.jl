export MovingBoundaryNanowire, MovingBoundaryState, moving_boundary_scales
export moving_boundary_rate, moving_boundary_derivative
export moving_boundary_transition, moving_boundary_correct

"""
    MovingBoundaryNanowire(; length=1e-6, width=100e-9, thickness=4e-9,
        sheet_resistance=400, critical_temperature=10.5, bath_temperature=2,
        critical_current_density=50e9, critical_current_correction=1,
        thermal_conductivity=0.108, volumetric_heat_capacity=4400,
        interface_conductance=50e3, regularizer=0.01)

Immutable parameters for the separate upstream moving-boundary resistance
equations, not the lumped thermal `Nanowire` model. Defaults and equations follow
MIT-licensed qnngroup/snspd-spice commit 3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28.
This is a source-equation helper, without a SPICE waveform validation claim.
All parameters are positive finite SI values; bath temperature must be below Tc.
"""
struct MovingBoundaryNanowire
    length::Float64
    width::Float64
    thickness::Float64
    sheet_resistance::Float64
    critical_temperature::Float64
    bath_temperature::Float64
    critical_current_density::Float64
    critical_current_correction::Float64
    thermal_conductivity::Float64
    volumetric_heat_capacity::Float64
    interface_conductance::Float64
    regularizer::Float64
    function MovingBoundaryNanowire(; length=1e-6, width=100e-9, thickness=4e-9,
            sheet_resistance=400, critical_temperature=10.5, bath_temperature=2,
            critical_current_density=50e9, critical_current_correction=1,
            thermal_conductivity=0.108, volumetric_heat_capacity=4400,
            interface_conductance=50e3, regularizer=0.01)
        values = (length, width, thickness, sheet_resistance, critical_temperature,
                  bath_temperature, critical_current_density, critical_current_correction,
                  thermal_conductivity, volumetric_heat_capacity, interface_conductance,
                  regularizer)
        names = (:length, :width, :thickness, :sheet_resistance, :critical_temperature,
                 :bath_temperature, :critical_current_density, :critical_current_correction,
                 :thermal_conductivity, :volumetric_heat_capacity, :interface_conductance,
                 :regularizer)
        checked = map((v,n) -> _check_real(v, string(n); minimum=0, strict=true, bool=true), values, names)
        checked[6] < checked[5] ||
            throw(ArgumentError("bath_temperature must be below critical_temperature"))
        candidate = new(checked...)
        moving_boundary_scales(candidate)
        return candidate
    end
end

"""
    MovingBoundaryState(mode=:superconducting, resistance=0)

Mode is `:superconducting` or `:normal`, and resistance is in ohms. Finite raw
trial resistances outside model bounds are permitted only so an integrator can
request an explicit `moving_boundary_correct` projection. Rate/event evaluation
requires a bounded state, with zero resistance in superconducting mode.
"""
struct MovingBoundaryState
    mode::Symbol
    resistance::Float64
    function MovingBoundaryState(mode::Symbol=:superconducting, resistance::Real=0)
        mode in (:superconducting, :normal) ||
            throw(ArgumentError("moving-boundary mode must be :superconducting or :normal"))
        new(mode, _check_real(resistance, "moving-boundary resistance"; bool=true))
    end
end

"""Derived Jc (A/m²), Isw/Ihs (A), psi, v0 (m/s), and uniform-wire Rnormal (Ω)."""
function moving_boundary_scales(m::MovingBoundaryNanowire)
    Jc = m.critical_current_correction * m.critical_current_density *
         (1 - (m.bath_temperature/m.critical_temperature)^2)^1.5
    Isw = Jc*m.width*m.thickness
    psi = m.sheet_resistance*(Jc*m.thickness)^2 /
          (m.interface_conductance*(m.critical_temperature-m.bath_temperature))
    v0 = sqrt(m.interface_conductance*m.thermal_conductivity/m.thickness) /
         m.volumetric_heat_capacity
    Ihs = sqrt(2/psi)*Isw
    Rnormal = m.sheet_resistance*m.length/m.width
    all(isfinite, (Jc,Isw,psi,v0,Ihs,Rnormal)) &&
        all(>(0), (Jc,Isw,psi,v0,Ihs,Rnormal)) ||
        throw(ArgumentError("moving-boundary scales must be finite and strictly positive"))
    return (; Jc, Isw, psi, v0, Ihs, Rnormal)
end

"""
    moving_boundary_rate(model, current)

Raw normal-domain `dR/dt` in Ω/s from the source moving-boundary equation.
It does not switch modes or suppress rates at the resistance bounds. Apply the
transition helper before derivative evaluation and explicit bound corrections
after a numerical resistance update. Photon current belongs only to the
synthetic switching condition, not to this growth rate or thermal deposition.
"""
function moving_boundary_rate(m::MovingBoundaryNanowire, current::Real)
    I = _check_real(current, "current"; bool=true)
    c = _mb_rate_constants(m)
    isfinite(c.psi*(I/c.isw)^2) || throw(ArgumentError("moving-boundary normalized current overflowed"))
    return _check_real(_mb_rate_law(c, I), "moving-boundary resistance rate"; bool=true)
end

# Constants of the rate law and the law itself, generic in the current's number
# type (the hotspot event device evaluates it with ForwardDiff numbers).
function _mb_rate_constants(m::MovingBoundaryNanowire)
    s = moving_boundary_scales(m)
    return (; prefactor=2m.sheet_resistance*s.v0/m.width, psi=s.psi, isw=s.Isw, delta=m.regularizer)
end
@inline function _mb_rate_law(c, I)
    u = c.psi*(I/c.isw)^2
    d = u-1
    root = _dvalue(d) > 0 ? sqrt(d) : zero(d)   # sqrt(max(u-1, 0)) without a NaN derivative
    return c.prefactor*(u-2)/(root + c.delta)
end
# Mode conditions shared by the reference helpers below and the hotspot event
# device guards (`event_guards!`): switching when positive in the
# superconducting mode, retrapping when positive in the normal mode.
@inline _mb_switch_guard(I, photon, isw, gain) = abs(I) - isw + gain*abs(photon)
@inline _mb_retrap_guard(I, ihs) = ihs - abs(I)
# Bound projection of a normal-domain resistance.
_mb_project(R, rnormal) = clamp(R, 0.0, rnormal)

function _moving_boundary_check(m, state)
    s = moving_boundary_scales(m)
    0 <= state.resistance <= s.Rnormal ||
        throw(ArgumentError("resistance is outside model bounds; apply moving_boundary_correct"))
    state.mode == :superconducting && state.resistance != 0 &&
        throw(ArgumentError("superconducting resistance must be zero; apply moving_boundary_correct"))
    return s
end
"""Resistance derivative in Ω/s: zero in SC mode, raw moving-boundary rate in N."""
function moving_boundary_derivative(m::MovingBoundaryNanowire,
                                    state::MovingBoundaryState, current::Real)
    _moving_boundary_check(m, state)
    I = _check_real(current, "current"; bool=true)
    return state.mode == :superconducting ? 0.0 : moving_boundary_rate(m, I)
end

"""
    moving_boundary_transition(model, state, current; photon_current=0)

Apply ONE source switching event using strict thresholds. SC -> N when
`abs(I)-Isw+10abs(Iph)>0`; N -> SC when `abs(I)<Ihs`, resetting R=0.
Returns `(state, event, resistance_correction)`; the correction explicitly
reports the retrapping reset. `photon_current` is a synthetic SPICE-like current
trigger, not an optical energy or a calibrated photon response.
"""
function moving_boundary_transition(m::MovingBoundaryNanowire,
                                    state::MovingBoundaryState, current::Real;
                                    photon_current=0)
    s = _moving_boundary_check(m, state)
    I, Iph = _check_real(current, "current"; bool=true), _check_real(photon_current, "photon_current"; bool=true)
    if state.mode == :superconducting
        trigger = _check_real(_mb_switch_guard(I, Iph, s.Isw, 10), "moving-boundary switching trigger"; bool=true)
        trigger > 0 && return (; state=MovingBoundaryState(:normal,0),
                                event=:switch, resistance_correction=0.0)
    elseif _mb_retrap_guard(I, s.Ihs) > 0
        return (; state=MovingBoundaryState(), event=:retrap,
                  resistance_correction=-state.resistance)
    end
    return (; state, event=:none, resistance_correction=0.0)
end

"""
    moving_boundary_correct(model, trial_state)

Explicit source-model bound projection. Normal resistance is bounded to
`[0,Rnormal]`; SC resistance is reset to zero. Returns
`(state, corrected, resistance_correction)` rather than silently changing a
caller's state. This is a resistance-state correction only, not a temperature
or current clamp or a thermal energy-balance model.
"""
function moving_boundary_correct(m::MovingBoundaryNanowire, trial::MovingBoundaryState)
    s = moving_boundary_scales(m)
    resistance = trial.mode == :superconducting ? 0.0 : _mb_project(trial.resistance, s.Rnormal)
    correction = resistance-trial.resistance
    return (; state=MovingBoundaryState(trial.mode,resistance),
              corrected=correction != 0, resistance_correction=correction)
end
