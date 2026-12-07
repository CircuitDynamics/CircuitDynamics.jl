# Analyses

Every analysis starts from a compiled circuit; see [Architecture](architecture.md)
for how it is built.

## DC

[`solve_dc`](@ref) finds ``f(x_0) = b_0`` with damped Newton, junction limiting and
a residual-only line search, falling back to gmin stepping, source stepping and
pseudo-transient continuation. `.dc` sweeps run through [`run_netlist`](@ref).
The result is a `NonlinearOperatingPoint`, which nonlinear AC and HB use as an
explicit bias (a bias is never inferred).

## AC

[`solve_ac`](@ref) solves the small-signal system around the operating point for
each frequency, threaded over frequency chunks. Linear circuits and biased
nonlinear circuits both work, and S-parameter or rational N-port `LinearBlock`s can
be included. Amplitudes are peak.

Ladder-shaped linear circuits (series and shunt R, L, C elements along a path,
grounded sources) are solved per frequency by a direct O(N) elimination, the same
recursion as cascading ABCD matrices; any other circuit uses the general sparse
solver. Frequency points run on threads when Julia has more than one (`julia -t N`).
From `run_netlist`, element currents such as `I(R1)` are computed on first access.
See [Performance](performance.md) for timings against scikit-rf and LTspice.

```@example analyses
using CircuitDynamics

rc = compile_netlist(parse_netlist("""
V1 in 0 DC 0 AC 1
R1 in out 1k
C1 out 0 1u
"""))
f = Frequency(1, 1000, 7; unit=:Hz)
ac = solve_ac(rc, f)
[abs(node_voltage(ac, "out")[i]) for i in eachindex(f.hz)]
```

## Transient

[`solve_transient`](@ref) integrates on the original ``q``. Nonlinear circuits use
adaptive LTE-controlled TR / BE / BDF2 / TR-BDF2 with breakpoints from PULSE, PWL
and other sources; linear circuits use exact fixed-step engines (no local error
control: refine the step or force `engine=:nonlinear`). Initial conditions must be
consistent with the algebraic constraints; a Newton guess is not an initial
condition. Ideal lossless transmission lines (`T`), event-driven hysteretic
switches and linear state-space blocks run on the nonlinear engine.

```@example analyses
td = solve_transient(rc, range(0, 5e-3; length=6);
    waveforms=Dict("v1" => PulseSource(0, 1, 0, 1e-9, 1e-9, 1, 2)))
node_voltage(td, "out")
```

## Harmonic balance

[`solve_hb`](@ref) computes periodic steady state. [`NonlinearHBProblem`](@ref) is
the general MNA problem (FFT residual, GMRES with block preconditioner or sparse
direct, continuation); [`MultiToneHBProblem`](@ref) handles several tones; `HBProblem`
is the optimized nodal formulation. Spectra are half-peak coefficients, DC first.

```@example analyses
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

Not supported: autonomous (oscillator) HB, stability certification and
cyclostationary device noise.

## Noise

Thermal, shot and flicker network noise with covariance propagation:
[`noise_figure`](@ref) of a [`NoiseNetwork`](@ref) with a [`ThermalNoise`](@ref)
source. Harmonic balance supports covariance mixing. Device noise from SPICE
models is not modeled.

[`CallenWeltonNoise`](@ref) adds opt-in symmetrized, zero-point-inclusive
thermal noise. [`thermal_noise_psd`](@ref) evaluates its matched source density;
use `source_model` and `reference_model` to select the same convention in
output and noise-figure calculations. Classical defaults are unchanged.
See the [cryogenic example](examples.md#Cryogenic-thermal-noise) and
`examples/cryogenic_noise.jl`.

## Reduction

[`simplify_netlist`](@ref) removes topology exactly (with [`reconstruct`](@ref) to
recover eliminated unknowns); [`reduce_linear`](@ref) applies PRIMA/SPRIM with
passivity checks, with projected transient and POD-based reduction for nonlinear
LC sections.
[`optimize_for_selection`](@ref) shrinks a circuit to what a selection of saved
quantities depends on: exact influence-cone pruning and simplification
(`:exact`), optionally PRIMA port blocks for unobserved linear subnetworks
(`:reduced`).

## RF networks

N-port networks keep scikit-rf-style conventions, except that indexing is
**`s[output_port, input_port, frequency]`** with 1-based ports and `ComplexF64`
data, `z0[port, frequency]` and frequencies in Hz.

```@example analyses
f = Frequency(1, 10, 5; unit=:GHz)
cable = transmission_line(f, hz -> 0.15 + 2pi*im*hz/2e8, 50, 0.02)
network = cascade(cable, attenuator(f, 6))
abs.(s2z(network)[1, 1, :])
```

Touchstone 1.x read/write and vector fitting with passivity enforcement
([`vector_fit`](@ref)) are included.

## Errors

Failures are typed: [`CircuitSolveError`](@ref), [`NonlinearConvergenceError`](@ref),
[`HBConvergenceError`](@ref), [`PassivityError`](@ref). No analysis silently
regularizes or fabricates a result.

## Limitations

Index-1 DAEs only; 27 °C SPICE models; Touchstone 1.x only; no calibration or
de-embedding. The repository README lists the current limits in full.
