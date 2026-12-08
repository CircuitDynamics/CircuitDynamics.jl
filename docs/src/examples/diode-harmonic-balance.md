# A diode pumped at 1 MHz (harmonic balance)

```@meta
Description = "Compute a 1 MHz pumped diode's harmonic spectrum in Julia using a SPICE diode catalog model and nonlinear harmonic balance."
```

Instantiate a SPICE diode model, bias it through a resistor and use
[`solve_hb`](@ref) to find its periodic steady state with seven harmonics.

```@example diode_hb
using CircuitDynamics

registry = load_model_catalog()
diode = instantiate_model(registry, "spice.diode", "xd";
    terminals=["a", "0"], parameters=Dict("is" => 1e-14, "n" => 1.0, "cjo" => 1e-12))
pumped = compile_models(ModelAssembly(registry,
    parse_netlist("V1 s 0 DC 0.5\nR1 s a 50"); instances=[diode]))
hb = solve_hb(NonlinearHBProblem(pumped, 1e6, 7;
    source_spectra=Dict("v1" => [0.5, 0.15, 0, 0, 0, 0, 0, 0]));
    operating_point=:auto)
round.(abs.(node_voltage(hb, "a")); digits=4)
```

The same diode definition would drive a transient or small-signal AC analysis
unchanged.

See [Harmonic balance](../harmonic-balance.md) for solver details, or
return to [Tutorials](../examples.md).
