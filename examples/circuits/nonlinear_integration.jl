module NonlinearIntegrationCircuits

using CircuitDynamics
using SuperconductingDevices

"""Existing constitutive-model instances and their physical bias/source networks."""
function nonlinear_fixtures()
    return [
        (tag="diode",id="nonlinear.diode",netlist="V1 s 0 DC 0.2\nR1 s a 100",
         parameters=Dict("saturation_current"=>1e-6,"thermal_voltage"=>0.1,
             "capacitance"=>1e-6,"transit_time"=>1e-4),
         source="v1",bias=0.2),
        (tag="charge",id="nonlinear.capacitor",netlist="V1 s 0 DC 0.1\nR1 s a 100",
         parameters=Dict("capacitance"=>1e-6,"cubic"=>2e-5),
         source="v1",bias=0.1),
        (tag="jj",id="nonlinear.josephson_rcsj",netlist="I1 0 a DC 0.3u",
         parameters=Dict{String,Float64}(),source="i1",bias=0.3e-6),
        (tag="kinetic",id="nonlinear.kinetic_inductor",netlist="V1 s 0 DC 0.001\nR1 s a 2",
         parameters=Dict("geometric_inductance"=>1e-6,"kinetic_inductance"=>1e-6,
             "current_scale"=>1e-3),source="v1",bias=0.001)]
end

function nonlinear_fixture_circuit(registry, spec)
    instance=instantiate_model(registry,spec.id,"xmodel";parameters=spec.parameters,
        ports=Dict("branch"=>("a","0")))
    return compile_models(ModelAssembly(registry,parse_netlist(spec.netlist);instances=[instance]))
end

end
