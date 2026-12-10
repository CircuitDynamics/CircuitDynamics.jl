module NanowireCircuits

using CircuitDynamics
using SuperconductingDevices

"""Illustrative compact-model detector; parameters are not a measured-device fit."""
function snspd_circuit()
    wire = Nanowire(; inductance=80e-9, heat_capacity=2e-18,
                    thermal_conductance=2e-9, bath_temperature=2,
                    critical_temperature=8, critical_current=25e-6,
                    normal_resistance=1000)
    detector = SNSPD(wire; bias_current=22.6e-6, load_resistance=50)
    return (; wire, detector)
end

function ntron_circuits()
    gate = Nanowire(;inductance=5e-9,heat_capacity=0.5e-18,
                   thermal_conductance=0.5e-9,bath_temperature=2,
                   critical_temperature=8,critical_current=5e-6,
                   normal_resistance=1000)
    channel = Nanowire(;inductance=80e-9,heat_capacity=2e-18,
                      thermal_conductance=2e-9,bath_temperature=2,
                      critical_temperature=8,critical_current=25e-6,
                      normal_resistance=1000)
    device = NTron(gate,channel;channel_bias_current=22.6e-6,
                   gate_load_resistance=50,channel_load_resistance=50,
                   thermal_coupling=2e-9)
    disconnected = NTron(gate,channel;channel_bias_current=22.6e-6,
                         gate_load_resistance=50,channel_load_resistance=50,
                         thermal_coupling=0)
    return (; gate, channel, device, disconnected)
end

function galvanic_ntron_circuit()
    gate = Nanowire(; inductance=5e-9, heat_capacity=0.5e-18,
        thermal_conductance=0.5e-9, bath_temperature=2,
        critical_temperature=8, critical_current=5e-6, normal_resistance=1000)
    channel = Nanowire(; inductance=80e-9, heat_capacity=2e-18,
        thermal_conductance=2e-9, bath_temperature=2,
        critical_temperature=8, critical_current=25e-6, normal_resistance=1000)
    return GalvanicNTron(gate, channel; channel_bias_current=22.6e-6,
                         thermal_coupling=0)
end

function snspd_readout_circuit()
    circuit = compile_netlist(joinpath(@__DIR__, "..", "netlists", "snspd_readout.cir"))
    inductance = only(e.value for e in circuit.netlist.elements if e.name == "lwire")
    reference = HotspotModel(; kinetic_inductance=inductance)
    density = reference.depairing_current_density *
              (21e-6/hotspot_parameters(reference).switching_current)
    model = HotspotModel(; kinetic_inductance=inductance,
                         depairing_current_density=density)
    nanowires = Dict("lwire" => HotspotAttachment(model; trigger_source="iphoton"))
    return (; circuit, model, nanowires)
end

end
