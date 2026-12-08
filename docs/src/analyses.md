# Analyses

```@meta
Description = "Run DC operating-point, small-signal AC, transient, harmonic-balance, noise, and model-order reduction analyses of Julia circuits with CircuitDynamics.jl."
```

Every analysis starts from a compiled circuit (see
[Architecture](architecture.md)). This page summarizes each analysis and its
conventions; the linked guides give the details.

| Problem | Equations | Interpretation |
|---|---|---|
| DC | ``f(x_0) = b_0`` | stationary operating point |
| Small-signal AC | ``[J_f(x_0) + j\omega J_q(x_0)]\,\delta x = \delta b`` | peak phasors about an explicit operating point |
| Linear harmonics | the linear descriptor at DC and each harmonic | exact steady state of a linear circuit |
| Harmonic balance | Fourier derivative of the evaluated ``q`` plus the evaluated ``f`` | periodic or quasi-periodic steady state; convergence does not establish stability |
| Transient | ``d\,q(x)/dt + f(x) = b(t)`` | integration from a consistent initial state |

## DC

[`solve_dc`](@ref) solves ``f(x_0) = b_0`` with damped Newton iterations,
junction limiting and a residual-only line search. A solution is accepted when
the scaled residual is small **and** every update satisfies the SPICE test
``|\Delta x_i| \le \text{reltol}\,|x_i| + \text{xtol}_i`` (`vntol = 1e-6` V,
`abstol = 1e-12` A, `reltol = 1e-3` by default) without active limiting. If
plain Newton fails, `homotopy=:auto` tries gmin stepping, source stepping and
pseudo-transient continuation in turn; each ends with a Newton solve of the
unperturbed circuit, so perturbed solutions are never returned. `op.strategy`
and `op.stages` record what was needed, and `homotopy=:none` reports the plain
Newton failure. `.dc` sweeps run through [`run_netlist`](@ref).

The result is a [`NonlinearOperatingPoint`](@ref), which nonlinear AC and HB
use as an explicit bias: a bias is never inferred.

## AC

[`solve_ac`](@ref) solves the small-signal system around the operating point
for each frequency. Linear circuits and biased nonlinear circuits are
supported, and S-parameter or rational N-port [`LinearBlock`](@ref)s can be
included. Amplitudes are peak values.

Ladder-shaped linear circuits (series and shunt R, L, C elements along a path,
grounded sources) are solved per frequency by a direct O(N) elimination, the
same recursion as cascading ABCD matrices; other circuits use the sparse
solver with one symbolic factorization for the whole sweep. Frequency points
run on threads when Julia has more than one (`julia -t N`), with results
identical to a serial sweep. From `run_netlist`, element currents such as
`I(R1)` are computed on first access. [Performance](performance.md) compares
the AC solver with scikit-rf and LTspice.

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

[`solve_harmonics`](@ref) solves a linear circuit at DC and each harmonic of a
fundamental, with half-peak coefficients (see
[Julia netlists](netlists.md#Linear-harmonics)).

## Transient

[`solve_transient`](@ref) integrates on the original ``q``. Circuits with
devices use adaptive local-error control with the trapezoidal rule, backward
Euler, BDF2, TR-BDF2 or variable-order BDF, breakpoints at source corners and
event location; linear circuits use exact fixed-step engines, whose accuracy
is set by the step. Initial conditions must be consistent with the algebraic
constraints; a Newton guess is not an initial condition. Ideal transmission
lines, hysteretic switches and linear state-space blocks run on the adaptive
engine. See [Transient analysis](transient.md).

```@example analyses
td = solve_transient(rc, range(0, 5e-3; length=6);
    waveforms=Dict("v1" => PulseSource(0, 1, 0, 1e-9, 1e-9, 1, 2)))
node_voltage(td, "out")
```

## Harmonic balance

[`solve_hb`](@ref) computes the periodic steady state.
[`NonlinearHBProblem`](@ref) is the general formulation for compiled circuits
(FFT residual, GMRES with a block preconditioner or sparse direct solves,
continuation); [`MultiToneHBProblem`](@ref) handles several incommensurate
tones; [`HBProblem`](@ref) is a nodal formulation for programmatic circuits.
Spectra are half-peak coefficients, DC first. See
[Harmonic balance](harmonic-balance.md).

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

## Noise

Thermal, shot and flicker noise of linear networks with full covariance
propagation: [`noise_figure`](@ref) of a [`NoiseNetwork`](@ref) with, for
example, a [`ThermalNoise`](@ref) source. [`CallenWeltonNoise`](@ref) adds an
opt-in symmetrized, zero-point-inclusive thermal density for cryogenic
circuits, and harmonic balance propagates covariances about a periodic
solution. See [Noise analysis](noise.md) and the
[cryogenic noise tutorial](examples/cryogenic-noise.md).

## Model reduction

`save=...` with `optimize=:exact` simulates only the part of a circuit that
influences the saved outputs; [`simplify_netlist`](@ref) removes topology
exactly (with [`reconstruct`](@ref) to recover eliminated quantities);
[`reduce_linear`](@ref) applies PRIMA/SPRIM with passivity checks; and
POD-based methods reduce repeated nonlinear cells. See
[Model reduction](reduction.md).

## RF networks

N-port networks follow scikit-rf's conventions, except that indexing is
**`s[output_port, input_port, frequency]`** with 1-based ports, `ComplexF64`
data, `z0[port, frequency]` and frequencies in hertz.

```@example analyses
f = Frequency(1, 10, 5; unit=:GHz)
cable = transmission_line(f, hz -> 0.15 + 2pi*im*hz/2e8, 50, 0.02)
network = cascade(cable, attenuator(f, 6))
abs.(s2z(network)[1, 1, :])
```

Touchstone 1.x files and passive vector fitting ([`vector_fit`](@ref)) are
included. See [RF networks](rf-networks.md).

## Errors

Failures are typed: [`CircuitSolveError`](@ref), [`NonlinearConvergenceError`](@ref),
[`HBConvergenceError`](@ref), [`PassivityError`](@ref) and
[`ReductionToleranceError`](@ref). No analysis regularizes a singular system
or returns a partial result as a success.

## Limitations

- Index-1 DAEs only; higher-index topologies such as inductor and
  current-source cutsets are rejected.
- SPICE models at the nominal temperature only, MOSFET level 1, no device
  noise; no `.noise`, `.tf`, `.four`, `.sens` or `.pz` analyses (see
  [SPICE decks](spice.md#Limitations)).
- Harmonic balance does not solve autonomous (oscillator) problems, certify
  stability or model cyclostationary device noise.
- Touchstone 1.x only; no calibration or de-embedding.
- The linear fixed-step transient engine has no local error control.
