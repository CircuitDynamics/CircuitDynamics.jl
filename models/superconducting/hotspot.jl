export HotspotModel, hotspot_parameters, hotspot_rate, HotspotAttachment
export HotspotEvent, hotspot_resistance

"""
    HotspotModel(; kinetic_inductance, length=1e-6, width=100e-9, thickness=4e-9, ...)

Hybrid moving-normal-domain model adapted from MIT-licensed qnngroup/snspd-spice
revision 3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28. Geometry is in metres,
temperatures kelvin, sheet resistance ohms/square, and SI thermal/material units.
The electrical reduction uses **constant** kinetic inductance, not upstream's
nonlinear flux law. Photon control is a synthetic threshold trigger, not energy.
"""
struct HotspotModel
    kinetic_inductance::Float64
    length::Float64
    width::Float64
    thickness::Float64
    sheet_resistance::Float64
    critical_temperature::Float64
    bath_temperature::Float64
    depairing_current_density::Float64
    constriction::Float64
    thermal_conductivity::Float64
    heat_capacity::Float64
    interface_conductance::Float64
    delta::Float64
    trigger_gain::Float64
    reference::MovingBoundaryNanowire
    function HotspotModel(; kinetic_inductance, length=1e-6, width=100e-9,
            thickness=4e-9, sheet_resistance=400, critical_temperature=10.5,
            bath_temperature=2, depairing_current_density=50e9, constriction=1,
            thermal_conductivity=0.108, heat_capacity=4400,
            interface_conductance=50e3, delta=0.01, trigger_gain=10)
        positive = Float64.((kinetic_inductance, length, width, thickness,
            sheet_resistance, critical_temperature, depairing_current_density,
            constriction, thermal_conductivity, heat_capacity, interface_conductance,
            delta, trigger_gain))
        all(isfinite, positive) && all(>(0), positive) ||
            throw(ArgumentError("hotspot geometry, material parameters, inductance, delta and gain must be finite and positive"))
        tb = Float64(bath_temperature)
        isfinite(tb) && 0 < tb < critical_temperature ||
            throw(ArgumentError("hotspot bath temperature must satisfy 0 < Tb < Tc"))
        constriction <= 1 || throw(ArgumentError("constriction must not exceed one"))
        reference = MovingBoundaryNanowire(; length, width, thickness,
            sheet_resistance, critical_temperature, bath_temperature=tb,
            critical_current_density=depairing_current_density,
            critical_current_correction=constriction, thermal_conductivity,
            volumetric_heat_capacity=heat_capacity, interface_conductance,
            regularizer=delta)
        model = new(positive[1:5]..., positive[6], tb, positive[7:end]..., reference)
        parameters = hotspot_parameters(model)
        all(isfinite, values(parameters)) && parameters.psi > 2 ||
            throw(ArgumentError("hotspot parameters must be finite and psi > 2 for a retrapping/switching hysteresis"))
        return model
    end
end

_hotspot_reference(model::HotspotModel) = model.reference

"""
    hotspot_parameters(model) -> NamedTuple

Derived hotspot scales: `critical_current_density` (A/m²),
`switching_current` and `retrapping_current` (A), `psi`, `boundary_velocity`
(m/s) and `normal_resistance` (Ω), from the shared moving-boundary equations.
"""
function hotspot_parameters(model::HotspotModel)
    p = moving_boundary_scales(_hotspot_reference(model))
    return (; critical_current_density=p.Jc, switching_current=p.Isw,
            retrapping_current=p.Ihs, p.psi, boundary_velocity=p.v0,
            normal_resistance=p.Rnormal)
end

"""Normal-domain resistance velocity in ohms/second (before hybrid bounds)."""
function hotspot_rate(model::HotspotModel, current::Real)
    return moving_boundary_rate(_hotspot_reference(model), current)
end

"""
Attach a hotspot in series with an existing netlist L branch. `trigger_source`
names an independent current source whose signed value is used only as a
synthetic threshold control. Use a grounded zero-volt probe to give it zero
electrical power. The host inductance must match the model.
"""
struct HotspotAttachment
    model::HotspotModel
    trigger_source::Union{Nothing,String}
    initial_resistance::Float64
    initial_normal::Bool
    function HotspotAttachment(model::HotspotModel; trigger_source=nothing,
                              initial_resistance=0, initial_normal=false)
        resistance = Float64(initial_resistance)
        isfinite(resistance) && 0 <= resistance <= hotspot_parameters(model).normal_resistance ||
            throw(ArgumentError("initial hotspot resistance must lie in [0, Rnormal]"))
        initial_normal isa Bool || throw(ArgumentError("initial_normal must be Boolean"))
        initial_normal || resistance == 0 ||
            throw(ArgumentError("a superconducting initial hotspot must have zero resistance"))
        trigger = trigger_source === nothing ? nothing : _netlist_name(trigger_source, "trigger source")
        new(model, trigger, resistance, initial_normal)
    end
end

"""An actual localized hybrid transition, with continuous branch current."""
struct HotspotEvent <: AbstractTransientEvent
    time::Float64
    branch::String
    kind::Symbol
    current_before::Float64
    current_after::Float64
    resistance_before::Float64
    resistance_after::Float64
end

