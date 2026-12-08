export Nanowire, SNSPD, NTron, GalvanicNTron, EnergyPulse, CurrentPulse, NanowireTrace
export NanowireIntegrationError, critical_current, nanowire_resistance
export nanowire_impedance, nanowire_network, simulate_snspd, simulate_ntron
export pulse_energy

"""
    Nanowire(; inductance, heat_capacity, thermal_conductance,
             bath_temperature, critical_temperature, critical_current,
             normal_resistance, residual_resistance=0,
             temperature_width=0.05, current_width=0.02,
             critical_current_law=nothing, resistance_law=nothing,
             heat_loss_law=nothing)

Immutable lumped wire parameters in SI units. Transition widths are dimensionless
fractions of Tc and Ic(T); `critical_current` is the zero-temperature current
scale for the built-in curve. Optional laws have signatures `(wire,T) -> A`,
`(wire,I,T) -> Ω`, and `(wire,T) -> W`, respectively. This is a reduced-order
electrothermal model, not a distributed SPICE implementation or a calibrated
detector. See the Superconducting nanowires page of the manual (https://www.itstorque.com/CircuitDynamics.jl/stable/nanowires/) for equations and limitations.
"""
struct Nanowire{F,R,H}
    inductance::Float64
    heat_capacity::Float64
    thermal_conductance::Float64
    bath_temperature::Float64
    critical_temperature::Float64
    critical_current::Float64
    normal_resistance::Float64
    residual_resistance::Float64
    temperature_width::Float64
    current_width::Float64
    critical_current_law::F
    resistance_law::R
    heat_loss_law::H
    function Nanowire(L::Float64, C::Float64, G::Float64, Tb::Float64, Tc::Float64,
                      Ic::Float64, Rn::Float64, R0::Float64, tw::Float64, iw::Float64,
                      iclaw::F, rlaw::R, hlaw::H) where {F,R,H}
        all(isfinite, (L,C,G,Tb,Tc,Ic,Rn,R0,tw,iw)) &&
            all(>(0), (L,C,G,Tb,Tc,Ic,Rn,tw,iw)) &&
            0 <= R0 <= Rn && Tb < Tc && tw < 1 && iw < 1 ||
            throw(ArgumentError("invalid Nanowire parameters"))
        new{F,R,H}(L,C,G,Tb,Tc,Ic,Rn,R0,tw,iw,iclaw,rlaw,hlaw)
    end
end

function Nanowire(; inductance, heat_capacity, thermal_conductance,
                  bath_temperature, critical_temperature, critical_current,
                  normal_resistance, residual_resistance=0,
                  temperature_width=0.05, current_width=0.02,
                  critical_current_law=nothing, resistance_law=nothing,
                  heat_loss_law=nothing)
    L = _check_real(inductance, "inductance"; minimum=0, strict=true, bool=true)
    C = _check_real(heat_capacity, "heat_capacity"; minimum=0, strict=true, bool=true)
    G = _check_real(thermal_conductance, "thermal_conductance"; minimum=0, strict=true, bool=true)
    Tb = _check_real(bath_temperature, "bath_temperature"; minimum=0, strict=true, bool=true)
    Tc = _check_real(critical_temperature, "critical_temperature"; minimum=0, strict=true, bool=true)
    Tb < Tc || throw(ArgumentError("bath_temperature must be below critical_temperature"))
    Ic = _check_real(critical_current, "critical_current"; minimum=0, strict=true, bool=true)
    Rn = _check_real(normal_resistance, "normal_resistance"; minimum=0, strict=true, bool=true)
    R0 = _check_real(residual_resistance, "residual_resistance"; minimum=0, bool=true)
    R0 <= Rn || throw(ArgumentError("residual_resistance must not exceed normal_resistance"))
    tw = _check_real(temperature_width, "temperature_width"; minimum=0, strict=true, bool=true)
    iw = _check_real(current_width, "current_width"; minimum=0, strict=true, bool=true)
    tw < 1 && iw < 1 || throw(ArgumentError("transition widths must be below one"))
    return Nanowire(L, C, G, Tb, Tc, Ic, Rn, R0, tw, iw,
                    critical_current_law, resistance_law, heat_loss_law)
end

"""Current-biased wire in parallel with a resistive output load (SI units)."""
struct SNSPD{W<:Nanowire}
    wire::W
    bias_current::Float64
    load_resistance::Float64
    function SNSPD(wire::W; bias_current, load_resistance=50) where {W<:Nanowire}
        new{W}(wire, _check_real(bias_current, "bias_current"; bool=true),
               _check_real(load_resistance, "load_resistance"; minimum=0, strict=true, bool=true))
    end
end

"""
Reduced thermal-gate surrogate: independent gate and channel electrical branches
share a reference return, and their thermal nodes exchange
`coupling*(Tgate-Tchannel)` watts. Each current-biased branch has its own parallel
resistive output load. There is no internal galvanic node where gate current
joins channel current: this is n-tron-inspired, h-tron-like thermal gating,
not an exact three-terminal n-tron electrical topology.
"""
struct NTron{G<:Nanowire,C<:Nanowire}
    gate::G
    channel::C
    gate_bias_current::Float64
    channel_bias_current::Float64
    gate_load_resistance::Float64
    channel_load_resistance::Float64
    thermal_coupling::Float64
    function NTron(gate::G, channel::C; gate_bias_current=0,
                   channel_bias_current, gate_load_resistance=50,
                   channel_load_resistance=50, thermal_coupling) where {G<:Nanowire,C<:Nanowire}
        new{G,C}(gate, channel,
                 _check_real(gate_bias_current, "gate_bias_current"; bool=true),
                 _check_real(channel_bias_current, "channel_bias_current"; bool=true),
                 _check_real(gate_load_resistance, "gate_load_resistance"; minimum=0, strict=true, bool=true),
                 _check_real(channel_load_resistance, "channel_load_resistance"; minimum=0, strict=true, bool=true),
                 _check_real(thermal_coupling, "thermal_coupling"; minimum=0, bool=true))
    end
end

"""
Three-terminal, shared-junction electrothermal reduction. Gate and drain currents
enter the junction; source current is their sum. The channel's inductance and
resistance are split between drain and source segments. Both segments heat the
same channel thermal node. This is a conserved lumped topology, not a calibrated
distributed n-tron or a transcription of an unlicensed SPICE library.
"""
struct GalvanicNTron{G<:Nanowire,C<:Nanowire}
    gate::G
    channel::C
    gate_bias_current::Float64
    channel_bias_current::Float64
    gate_load_resistance::Float64
    channel_load_resistance::Float64
    thermal_coupling::Float64
    drain_inductance_fraction::Float64
    drain_resistance_fraction::Float64
    function GalvanicNTron(gate::G, channel::C; gate_bias_current=0,
            channel_bias_current, gate_load_resistance=50,
            channel_load_resistance=50, thermal_coupling=0,
            drain_inductance_fraction=0.5,
            drain_resistance_fraction=0.5) where {G<:Nanowire,C<:Nanowire}
        lf = _check_real(drain_inductance_fraction, "drain_inductance_fraction"; bool=true)
        rf = _check_real(drain_resistance_fraction, "drain_resistance_fraction"; bool=true)
        0 < lf < 1 || throw(ArgumentError("drain_inductance_fraction must lie strictly between zero and one"))
        0 <= rf <= 1 || throw(ArgumentError("drain_resistance_fraction must lie between zero and one"))
        new{G,C}(gate, channel,
            _check_real(gate_bias_current, "gate_bias_current"; bool=true),
            _check_real(channel_bias_current, "channel_bias_current"; bool=true),
            _check_real(gate_load_resistance, "gate_load_resistance"; minimum=0, strict=true, bool=true),
            _check_real(channel_load_resistance, "channel_load_resistance"; minimum=0, strict=true, bool=true),
            _check_real(thermal_coupling, "thermal_coupling"; minimum=0, bool=true), lf, rf)
    end
end

"""Rectangular deposited-energy pulse: start/duration in s, total energy in J."""
struct EnergyPulse
    start::Float64
    duration::Float64
    energy::Float64
    function EnergyPulse(start, duration, energy)
        t = _check_real(start, "pulse start"; minimum=0, bool=true)
        d = _check_real(duration, "pulse duration"; minimum=0, strict=true, bool=true)
        e = _check_real(energy, "pulse energy"; minimum=0, bool=true)
        isfinite(t + d) && t + d > t ||
            throw(ArgumentError("pulse duration must have a representable finite endpoint"))
        isfinite(e / (t+d-t)) || throw(ArgumentError("pulse power must be finite"))
        new(t, d, e)
    end
end

"""Rectangular gate bias-current increment: start/duration in s, amplitude in A."""
struct CurrentPulse
    start::Float64
    duration::Float64
    amplitude::Float64
    function CurrentPulse(start, duration, amplitude)
        t = _check_real(start, "pulse start"; minimum=0, bool=true)
        d = _check_real(duration, "pulse duration"; minimum=0, strict=true, bool=true)
        a = _check_real(amplitude, "pulse amplitude"; bool=true)
        isfinite(t + d) && t + d > t ||
            throw(ArgumentError("pulse duration must have a representable finite endpoint"))
        new(t, d, a)
    end
end

"""Exact overlap integral in joules (including partial pulses)."""
function pulse_energy(p::EnergyPulse, t0::Real, t1::Real)
    a, b = _check_real(t0, "t0"; bool=true), _check_real(t1, "t1"; bool=true)
    b >= a || throw(ArgumentError("t1 must not precede t0"))
    endpoint = p.start + p.duration
    overlap = max(0.0, min(b, endpoint) - max(a, p.start))
    return p.energy * (overlap / (endpoint - p.start))
end

_nw_smoothstep(x) = x <= 0 ? 0.0 : x >= 1 ? 1.0 : x*x*(3 - 2x)

"""
Local temperature-dependent critical current, in amperes. The built-in curve
uses the upstream bath-temperature critical-current curve shape evaluated at the
local thermal-node temperature: a reduced-order extension, not an upstream
moving-boundary resistance or retrapping law.
"""
function critical_current(w::Nanowire, temperature::Real)
    T = _check_real(temperature, "temperature"; minimum=0, strict=true, bool=true)
    return _check_real(_nw_critical_current(w, T), "critical-current law result"; minimum=0, bool=true)
end

# Physics laws, generic in the number type (the transient device evaluates them
# with ForwardDiff numbers); the public functions above/below validate.
_nw_critical_current(w, T) = w.critical_current_law === nothing ?
    (T >= w.critical_temperature ? zero(T) :
     w.critical_current * (1 - (T / w.critical_temperature)^2)^1.5) :
    w.critical_current_law(w, T)

function _nw_resistance(w, I, T)
    w.resistance_law !== nothing && return w.resistance_law(w, I, T)
    Ic = _nw_critical_current(w, T)
    thermal = _nw_smoothstep((T / w.critical_temperature - 1 + w.temperature_width) /
                             w.temperature_width)
    electrical = Ic == 0 ? 1.0 :
        _nw_smoothstep((abs(I) / Ic - 1) / w.current_width)
    fraction = max(thermal, electrical)
    return w.residual_resistance + (w.normal_resistance - w.residual_resistance)*fraction
end

_nw_loss(w, T) = w.heat_loss_law === nothing ? w.thermal_conductance * (T - w.bath_temperature) :
    w.heat_loss_law(w, T)

"""Instantaneous phenomenological wire resistance in ohms."""
function nanowire_resistance(w::Nanowire, current::Real, temperature::Real)
    I = _check_real(current, "current"; bool=true)
    T = _check_real(temperature, "temperature"; minimum=0, strict=true, bool=true)
    w.resistance_law !== nothing &&
        return _check_real(w.resistance_law(w, I, T), "resistance law result"; minimum=0, bool=true)
    critical_current(w, T)   # validates a custom critical-current law
    return _nw_resistance(w, I, T)
end

function _nw_heat_loss(w, T)
    w.heat_loss_law === nothing && !isfinite(_nw_loss(w, T)) &&
        throw(_NanowireStepError("bath power overflowed"))
    loss = _check_real(_nw_loss(w, T), "heat-loss law result"; bool=true)
    (T - w.bath_temperature) * loss >= 0 ||
        throw(ArgumentError("heat-loss law must transfer heat toward the bath"))
    return loss
end

"""
    nanowire_impedance(wire, frequency; current=0, temperature=wire.bath_temperature)

Frozen-state series impedance `R(I,T) + j*2π*f*L`. This does not linearize
electrothermal feedback or predict transient detection from an S-parameter model.
"""
function nanowire_impedance(w::Nanowire, frequency::Real;
                            current=0, temperature=w.bath_temperature)
    f = _check_real(frequency, "frequency"; minimum=0, bool=true)
    z = complex(nanowire_resistance(w, current, temperature), 2π*f*w.inductance)
    isfinite(z) || throw(ArgumentError("frequency-domain impedance overflowed"))
    return z
end

nanowire_impedance(w::Nanowire, f::Frequency; kwargs...) =
    [nanowire_impedance(w, x; kwargs...) for x in f.hz]

"""Two-port series branch for existing RF/network and programmatic netlist APIs."""
function nanowire_network(w::Nanowire, f::Frequency; current=0,
                          temperature=w.bath_temperature, z0=50, name="nanowire")
    return series_impedance(f, nanowire_impedance(w, f; current, temperature); z0, name)
end

"""
    NanowireIntegrationError(message, time, attempts)

Failure of a nanowire simulation (`simulate_snspd`, `simulate_ntron`): an
unphysical initial state, or the transient engine's failure (step budget,
minimum step, Newton) wrapped in `message` (`time` is `NaN` when the engine
error carries it in the message).
"""
struct NanowireIntegrationError <: Exception
    message::String
    time::Float64
    attempts::Int
end
Base.showerror(io::IO, e::NanowireIntegrationError) =
    print(io, "nanowire integration failed at t=", e.time, " s after ",
          e.attempts, " attempts: ", e.message)

struct _NanowireStepError <: Exception
    message::String
end

"""
Owned SI time series. Rows are requested times; columns are `(:wire,)` or
`(:gate,:channel)`. `state` is `[I,T]` or `[Ig,Ic,Tg,Tc]`.
`energy_balance` is the total stored-energy change minus the integrated external
power (source + deposited photon - output load - heat to bath), in joules.
"""
struct NanowireTrace
    time::Vector{Float64}
    branches::Tuple
    state::Matrix{Float64}
    current::Matrix{Float64}
    temperature::Matrix{Float64}
    resistance::Matrix{Float64}
    output_voltage::Matrix{Float64}
    bias_current::Matrix{Float64}
    joule_power::Matrix{Float64}
    bath_power::Matrix{Float64}
    photon_power::Matrix{Float64}
    coupling_power::Matrix{Float64}
    source_power::Matrix{Float64}
    load_power::Matrix{Float64}
    stored_energy::Vector{Float64}
    deposited_energy::Matrix{Float64}
    source_energy::Vector{Float64}
    load_energy::Vector{Float64}
    bath_energy::Vector{Float64}
    energy_balance::Vector{Float64}
    metadata::NamedTuple
end

_nw_wires(d::SNSPD) = (d.wire,)
_nw_wires(d::NTron) = (d.gate, d.channel)
_nw_wires(d::GalvanicNTron) = (d.gate, d.channel)
_nw_loads(d::SNSPD) = (d.load_resistance,)
_nw_loads(d::NTron) = (d.gate_load_resistance, d.channel_load_resistance)
_nw_loads(d::GalvanicNTron) = (d.gate_load_resistance, d.channel_load_resistance)
_nw_biases(d::SNSPD) = (d.bias_current,)
_nw_biases(d::NTron) = (d.gate_bias_current, d.channel_bias_current)
_nw_biases(d::GalvanicNTron) = (d.gate_bias_current, d.channel_bias_current)

function _nw_inputs(d, photons, gate_pulses, t)
    nb = length(_nw_wires(d))
    bias = collect(_nw_biases(d))
    if d isa Union{NTron,GalvanicNTron}
        for p in gate_pulses
            p.start <= t < p.start + p.duration && (bias[1] += p.amplitude)
        end
    end
    power = zeros(nb)
    for (j, pulses) in enumerate(photons), p in pulses
        p.start <= t < p.start + p.duration &&
            (power[j] += p.energy / (p.start + p.duration - p.start))
    end
    all(isfinite, bias) && all(isfinite, power) ||
        throw(ArgumentError("overlapping stimuli overflowed"))
    return bias, power
end

function _nw_electrical(d, currents, temperatures, bias)
    wires, loads = _nw_wires(d), _nw_loads(d)
    R = [nanowire_resistance(wires[j], currents[j], temperatures[j]) for j in eachindex(wires)]
    V = [loads[j]*(bias[j] - currents[j]) for j in eachindex(wires)]
    joule = currents.^2 .* R
    magnetic = sum(0.5*wires[j].inductance*currents[j]^2 for j in eachindex(wires))
    return (; R, V, joule, magnetic)
end

# Segment currents/inductances/resistances of the shared-junction n-tron
# (`R` = `nanowire_resistance`, or the generic `_nw_resistance` in the device).
function _nw_segments(d::GalvanicNTron, currents, temperatures, R=nanowire_resistance)
    ig, id = currents
    tg, tc = temperatures
    source = ig + id
    lg = d.gate.inductance
    ld = d.drain_inductance_fraction*d.channel.inductance
    ls = (1-d.drain_inductance_fraction)*d.channel.inductance
    rg = R(d.gate, ig, tg)
    rd = d.drain_resistance_fraction*R(d.channel, id, tc)
    rs = (1-d.drain_resistance_fraction)*R(d.channel, source, tc)
    return (; ig, id, source, lg, ld, ls, rg, rd, rs)
end

function _nw_electrical(d::GalvanicNTron, currents, temperatures, bias)
    s = _nw_segments(d, currents, temperatures)
    V = collect(_nw_loads(d)) .* (bias - currents)
    R = [s.rg, s.rd+s.rs]
    joule = [s.rg*s.ig^2, s.rd*s.id^2+s.rs*s.source^2]
    magnetic = 0.5*(s.lg*s.ig^2+s.ld*s.id^2+s.ls*s.source^2)
    return (; R, V, joule, magnetic)
end

# Branch-current rates of the galvanic n-tron (`[Ig, Id, Tg, Tch]` state,
# output voltages `V`): the junction mass matrix solved for d[Ig, Id]/dt.
function _nw_galvanic_rates(d::GalvanicNTron, y, V)
    s = _nw_segments(d, y[1:2], y[3:4])
    a, b, c = s.lg+s.ls, s.ls, s.ld+s.ls
    determinant = s.lg*s.ld+s.lg*s.ls+s.ld*s.ls
    vg = V[1]-s.rg*s.ig-s.rs*s.source
    vd = V[2]-s.rd*s.id-s.rs*s.source
    return [(c*vg-b*vd)/determinant, (a*vd-b*vg)/determinant]
end

function _nw_observe(d, y, bias, photon)
    wires, loads = _nw_wires(d), _nw_loads(d)
    n = length(wires)
    currents, temperatures = y[1:n], y[n+1:2n]
    all(isfinite, currents) && all(isfinite, temperatures) ||
        throw(_NanowireStepError("integration stage contains a nonfinite state"))
    all(>(0), temperatures) ||
        throw(_NanowireStepError("integration stage temperature is nonpositive"))
    electrical = _nw_electrical(d, currents, temperatures, bias)
    R, V, joule = electrical.R, electrical.V, electrical.joule
    bath = [_nw_heat_loss(wires[j], temperatures[j]) for j in 1:n]
    coupling = zeros(n)
    if d isa Union{NTron,GalvanicNTron}
        flux = d.thermal_coupling*(temperatures[1] - temperatures[2])
        coupling[1], coupling[2] = -flux, flux
    end
    source, load = bias .* V, V.^2 ./ collect(loads)
    energy = electrical.magnetic + sum(
        wires[j].heat_capacity*(temperatures[j] - wires[j].bath_temperature) for j in 1:n)
    all(isfinite, (R..., V..., joule..., bath..., coupling..., source..., load..., energy)) ||
        throw(_NanowireStepError("electrothermal powers or stored energy overflowed"))
    return (; R, V, joule, bath, coupling, source, load, energy)
end

"""
Frozen-state three-port gate/drain/source RF model, using exactly the resistance
laws and branch inductances of `GalvanicNTron`. Thermal states do not evolve or
linearize in this model; its reference plane excludes the external bias loads.
"""
function nanowire_network(d::GalvanicNTron, f::Frequency; gate_current=0,
        drain_current=0, gate_temperature=d.gate.bath_temperature,
        channel_temperature=d.channel.bath_temperature, z0::Real=50,
        name="frozen galvanic n-tron")
    currents = [_check_real(gate_current, "gate_current"; bool=true),
                _check_real(drain_current, "drain_current"; bool=true)]
    temperatures = [_check_real(gate_temperature, "gate_temperature"; minimum=0, strict=true, bool=true),
                    _check_real(channel_temperature, "channel_temperature"; minimum=0, strict=true, bool=true)]
    s = _nw_segments(d, currents, temperatures)
    elements = NetlistElement[]
    for (label, positive, negative, inductance, resistance) in
        (("gate", "gate", "junction", s.lg, s.rg),
         ("drain", "drain", "junction", s.ld, s.rd),
         ("source", "junction", "source", s.ls, s.rs))
        middle = label*"_segment"
        push!(elements, NetlistElement("l"*label, :L, positive, middle; value=inductance))
        if resistance > 0
            push!(elements, NetlistElement("r"*label, :R, middle, negative; value=resistance))
        else
            push!(elements, NetlistElement("v"*label, :V, middle, negative))
        end
    end
    ports = [NetlistPort(label, label; z0) for label in ("gate", "drain", "source")]
    netlist = Netlist(elements; ports, title=name)
    return netlist_network(netlist, f)
end
