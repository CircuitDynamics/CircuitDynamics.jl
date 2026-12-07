module CurrentLawCapacitorCircuits

using CircuitDynamics

"""
Author the same two-terminal equation for every analysis:
    i = I(v) + dQ(v)/dt, v = v(p)-v(n), i positive p→n.
The explicit polynomial coefficients have A/C units at a 1 V voltage scale.
Loss is parallel leakage, not ESR or dielectric dispersion.
"""
function authored_capacitor(; capacitance=1e-6, cubic=0.0, conductance=0.002)
    return CurrentChargeLaw(
        current=(@poly(:voltage => :current, v, SIValue(conductance, :ampere)*v,
            input_scale=SIValue(1, :volt))),
        charge=(@poly(:voltage => :charge, v,
            SIValue(capacitance, :coulomb)*v + SIValue(cubic/3, :coulomb)*v^3,
            input_scale=SIValue(1, :volt))))
end

function current_law_assembly(law; topology=:rc, bias=0.1, amplitude=0.2)
    topology in (:rc, :rlc) || throw(ArgumentError("topology must be rc or rlc"))
    model = compile_current_charge(law)
    registry = ModelRegistry()
    register_model!(registry, ModelDefinition("example.authored_capacitor", 1, p->model;
        description="Authored polynomial current and charge capacitor",
        ports=[ModelPort("branch", "p", "n")], capabilities=[:dc, :ac, :td, :hb],
        validity="Positive odd polynomial charge and passive static current",
        energy=model.energy))
    instance = instantiate_model(registry, "example.authored_capacitor", "xcap";
        ports=Dict("branch"=>("a", "0")))
    text = "V1 s 0 DC $bias AC $amplitude\n" *
        (topology == :rc ? "R1 s a 100" : "R1 s b 100\nL1 b a 1m")
    return ModelAssembly(registry, parse_netlist(text); instances=[instance])
end

"""Same-physics independent primitive parallel R||C reference (no lossy-capacitor ID)."""
function primitive_leakage_reference(; topology=:rc, bias=0.1, amplitude=0.2,
        capacitance=1e-6, conductance=0.002)
    topology in (:rc, :rlc) || throw(ArgumentError("topology must be rc or rlc"))
    text = "V1 s 0 DC $bias AC $amplitude\n" *
        (topology == :rc ? "R1 s a 100" : "R1 s b 100\nL1 b a 1m")
    conductance == 0 || (text *= "\nRleak a 0 $(1/conductance)")
    return parse_netlist(text * "\nC1 a 0 $capacitance")
end

"""
Existing nonlinear-capacitor catalog path as a compatibility reference, with
leakage supplied by an independent primitive resistor. Its lossless charge
definition now uses the same higher-level frontend, not duplicate model physics.
"""
function nonlinear_catalog_reference(; topology=:rc, bias=0.1, amplitude=0.2,
        capacitance=1e-6, cubic=2e-5, conductance=0.002)
    registry = load_model_catalog()
    instance = instantiate_model(registry, "nonlinear.capacitor", "xcap";
        parameters=Dict("capacitance"=>capacitance, "cubic"=>cubic),
        ports=Dict("branch"=>("a", "0")))
    text = "V1 s 0 DC $bias AC $amplitude\n" *
        (topology == :rc ? "R1 s a 100" : "R1 s b 100\nL1 b a 1m")
    conductance == 0 || (text *= "\nRleak a 0 $(1/conductance)")
    return ModelAssembly(registry, parse_netlist(text); instances=[instance])
end

end
