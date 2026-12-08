# A user-written device with an internal state

```@meta
Description = "Define a stateful Julia circuit device with the @device constitutive-equation DSL, compile its model assembly and solve a DC operating point."
```

The [`@device`](@ref) DSL lets one device definition describe terminal currents,
stored charge and internal state equations. This example couples an internal
voltage state to a driven terminal and solves the circuit's DC operating point.

```@example custom_device
using CircuitDynamics

@device Memory(p, n; c=1e-9, r=1e3) energy=:external begin
    v = state(:v, :voltage)
    Q(v) <= c * v
    I(v) <= (v - V(p, n)) / r
    I(p, n) <= v / r
end
dev = device_instance(Memory(), "xm"; terminals=["a", "0"], reservoir="xm")
c = compile_nonlinear(ModelAssembly(load_model_catalog(),
    parse_netlist("V1 a 0 DC 1"); instances=[dev]))
node_voltage(solve_dc(c), "a")
```

See [Defining models](../models.md) for custom-device modeling, or return to
[Tutorials](../examples.md).
