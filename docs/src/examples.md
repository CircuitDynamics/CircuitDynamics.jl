# Examples

Every block below is executed when the documentation is built. Longer standalone
scripts live in the repository's `examples/` folder and run with
`julia --project=. examples/<name>.jl`.

## RC low-pass, three analyses on one circuit

```@example ex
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

## A diode pumped at 1 MHz (harmonic balance)

```@example ex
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

## A user-written device with an internal state

```@example ex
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

## Scripts in the repository

| Script | Shows |
|---|---|
| `cmos_ring_oscillator.jl` | SPICE deck, MOS devices, ideal supply, `.ic`, adaptive TD, `.meas` |
| `bjt_amplifier.jl` | BJT `.op`/`.ac`, gain vs. small-signal hand estimate |
| `diode_mixer_hb.jl` | Multi-tone HB, S-parameter filter `LinearBlock`, vector-fitted block |
| `prima_rc_mesh.jl` | PRIMA reduction of an RC mesh, AC/TD accuracy and speed |
| `memristor_device.jl` | `@device` with an internal state vs. an independent RK4 reference |
| `threaded_sweep.jl` | `sweep(...; threads=true)` over `run_netlist` decks |
| `vector_fit_touchstone.jl` | Touchstone → passive rational model, hold-out check |
| `first_solve_latency.jl` | Fresh-process first-result latency |
