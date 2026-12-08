# RC low-pass: DC, AC and transient SPICE simulation

```@meta
Description = "Run DC operating-point, AC frequency-response and transient analyses on one RC low-pass SPICE circuit in Julia with CircuitDynamics.jl."
```

Use one SPICE deck with [`run_netlist`](@ref) to solve an RC filter's operating
point, frequency response and response to a pulsed voltage source.

```@example rc_lowpass
using CircuitDynamics

deck = """RC low-pass
V1 in 0 DC 0 AC 1 PULSE(0 1 0 1n 1n 5m 10m)
R1 in out 1k
C1 out 0 1u
.op
.ac dec 5 1 10k
.tran 50u 5m
.end"""
run = run_netlist(deck)
ac = run["ac"]
tran = run["tran"]
(corner_gain = abs(ac["V(out)"][argmin(abs.(ac.scale .- 159.0))]),
 final_voltage = tran["V(out)"][end])
```

The −3 dB corner is ``1/(2\pi RC) \approx 159`` Hz, so the gain there is about 0.707.

See [Analyses](../analyses.md) for solver options, or return to [Tutorials](../examples.md).
