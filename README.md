<p align="center">
  <img src="docs/src/assets/logo-wordmark.svg" alt="CircuitDynamics.jl" width="480">
</p>

# CircuitDynamics.jl

[![Julia tests](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/ci.yml)
[![Docs](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/docs.yml)
[![Documentation: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://www.itstorque.com/CircuitDynamics.jl/dev/)

A native Julia circuit and RF simulator built around one shared equation form.
Circuits — from SPICE decks, Julia netlists, a versioned model catalog or
user-written devices — are elaborated into a single sparse modified-nodal DAE

```text
d q(x)/dt + f(x) = b(t)
```

(`q` = stored charge/flux, `f` = static currents and constraints, `b` =
independent sources) that every analysis shares: DC with homotopy, small-signal
AC, adaptive transient, single- and multi-tone harmonic balance and noise.
Devices are defined once as constitutive equations, not once per analysis, so a
model cannot behave differently in TD, AC and HB. N-terminal devices (SPICE
diode, BJT, MOSFET, JFET, switches, behavioral sources, `@device` models),
S-parameter blocks, PRIMA model-order reduction and an RF network layer (S/Z/Y,
Touchstone, vector fitting) sit on top of the same core.

Version 0.1, unregistered, and under active development: APIs may change
and coverage is incomplete (see [Limitations](#limitations)).

## Citation

If you use CircuitDynamics.jl in research, please cite the software using the
metadata in [CITATION.cff](CITATION.cff) and include the commit hash used, since
the project is under active development.

> Torque El Dandachi. *CircuitDynamics.jl: A native Julia circuit and RF
> simulator* [Computer software].
> <https://github.com/itstorque/CircuitDynamics.jl>.

The repository's **Cite this repository** link provides APA and BibTeX exports.
There is no companion paper yet; this citation refers to the software itself.

## Acknowledgments and references

CircuitDynamics.jl is an independent implementation, and it owes a lot to prior
work. Bracketed numbers refer to the [reference list](#references) below; the
[extended bibliography](docs/src/references.md) says exactly what was used from
each source.

- **scikit-rf** [1] inspired the RF network layer: its network conventions
  (S/Z/Y/T, media, Touchstone handling) and its test-driven, well-documented
  approach. Parity tests and timings run against scikit-rf as a numerical
  oracle.
- **JosephsonCircuits.jl** [2] (K. P. O'Brien) inspired how to structure
  harmonic-balance analysis of superconducting circuits in Julia and serves as a
  benchmark and cross-check for the Josephson-junction cases; the underlying
  method is described in [7]. Discussions with K. P. O'Brien helped shape this
  work.
- **Superconducting nanowires.** The models follow the electrothermal hotspot
  work of Yang, Berggren *et al.* [5], the SPICE nanowire models of Berggren
  *et al.* [21], the nTron [6], the MIT-licensed
  snspd-spice libraries [3] and Torque Dandachi's thesis on simulating
  superconducting nanowires [4]. Further theses and electro-thermal simulation
  papers are listed as TODO entries [13, 14].
- **Traveling-wave amplifiers.** KTWPA and JTWPA modeling is informed by [7, 8]
  (KTWPA simulation references: TODO [15]).
- **Berggren group.** Parts of this work were done in Karl K. Berggren's
  Quantum Nanostructures and Nanofabrication (QNN) group at MIT.
- **SPICE-family simulators.** LTspice [16] (primary reference for the matched
  benchmarks and `.raw` files), ngspice [17] (deck and `.raw` conventions) and
  Sandia's Xyce [18] (its shared charge/flux device contract and
  harmonic-balance loader informed the model design) shaped netlist semantics,
  device models and benchmarks. No code from these tools is included.
- **Numerical methods:** PRIMA [12], vector fitting [19] and KLU [20].
- **Cryogenic noise:** the opt-in Callen-Welton symmetrized thermal-noise
  convention follows [22]; the classical noise defaults are unchanged.

Attribution notices and redistribution terms are in [NOTICE](NOTICE) and
[LICENSE](LICENSE).

## References

**TODO:** entries marked TODO need full bibliographic details.

1. scikit-rf developers, *scikit-rf: RF and microwave engineering in Python*.
   <https://github.com/scikit-rf/scikit-rf> (BSD-3-Clause).
2. K. P. O'Brien, *JosephsonCircuits.jl*.
   <https://github.com/kpobrien/JosephsonCircuits.jl>.
3. qnngroup, *snspd-spice* (MIT license).
   <https://github.com/qnngroup/snspd-spice>.
4. T. El Dandachi, "Efficient Simulation of Large-Scale Superconducting Nanowire
   Circuits," M.Eng. thesis, Dept. of EECS, Massachusetts Institute of
   Technology, 2023 (supervisor: K. K. Berggren). <https://hdl.handle.net/1721.1/150197>.
5. J. K. W. Yang, A. J. Kerman, E. A. Dauler, V. Anant, K. M. Rosfjord and
   K. K. Berggren, "Modeling the electrical and thermal response of
   superconducting nanowire single-photon detectors," *IEEE Trans. Appl.
   Supercond.* **17**, 581 (2007).
6. A. N. McCaughan and K. K. Berggren, "A superconducting-nanowire
   three-terminal electrothermal device," *Nano Lett.* **14**, 5748 (2014).
7. K. P. O'Brien, C. Macklin, I. Siddiqi and X. Zhang, "Resonant phase matching
   of Josephson junction traveling wave parametric amplifiers," *Phys. Rev.
   Lett.* **113**, 157001 (2014).
8. B. H. Eom, P. K. Day, H. G. LeDuc and J. Zmuidzinas, "A wideband, low-noise
   superconducting amplifier with high dynamic range," *Nat. Phys.* **8**, 623
   (2012).
9. K. Kurokawa, "Power waves and the scattering matrix," *IEEE Trans. Microw.
    Theory Tech.* **13**, 194 (1965).
10. R. B. Marks and D. F. Williams, "A general waveguide circuit theory," *J.
    Res. Natl. Inst. Stand. Technol.* **97**, 533 (1992).
11. R. Redheffer (1959), linear fractional/star-product cascade, as cited in
    scikit-rf. **TODO:** exact reference.
12. A. Odabasioglu, M. Celik and L. T. Pileggi, "PRIMA: passive reduced-order
    interconnect macromodeling algorithm," *IEEE Trans. CAD* **17**, 645 (1998).
13. V. Karam, O. Medeiros, T. E. Dandachi, M. Castellani, R. Foster,
    M. Colangelo, K. Berggren *et al.*, "Parameter extraction for a
    superconducting thermal switch (hTron) SPICE model," *Phys. Rev. Applied*
    **24**, 024020 (2025). arXiv:[2401.12360](https://arxiv.org/abs/2401.12360).
14. Additional nanowire electro-thermal references. **TODO.**
15. KTWPA simulation papers/theses. **TODO.**
16. LTspice, Analog Devices. <https://www.analog.com/ltspice>.
17. ngspice. <https://ngspice.sourceforge.io/>.
18. Sandia National Laboratories, *Xyce Parallel Electronic Simulator*.
    <https://xyce.sandia.gov/>.
19. B. Gustavsen and A. Semlyen, "Rational approximation of frequency domain
    responses by vector fitting," *IEEE Trans. Power Delivery* **14**, 1052
    (1999).
20. T. A. Davis and E. Palamadai Natarajan, "Algorithm 907: KLU, a direct sparse
    solver for circuit simulation problems," *ACM Trans. Math. Softw.* **37**, 36
    (2010).
21. K. K. Berggren, Q.-Y. Zhao, N. Abebe, M. Chen, P. Ravindran, A. McCaughan
    and J. C. Bardin, "A superconducting nanowire can be modeled by using
    SPICE," *Supercond. Sci. Technol.* **31**, 055010 (2018).
    doi:[10.1088/1361-6668/aab149](https://doi.org/10.1088/1361-6668/aab149).
22. "A Multiport Approach to Thermal Noise and Scattering Parameter Simulation
    of Cryogenic Experiments," arXiv:2209.04008 (2022).
    <https://arxiv.org/abs/2209.04008>.

## Architecture: from definitions to solves

<p align="center">
  <img src="docs/src/assets/pipeline.svg" alt="Pipeline from authoring through the IR to the solvers" width="900">
</p>

**Model definitions.** A `ModelDefinition` is a versioned, trusted Julia
description of a device: named parameters with SI units, bounds and defaults;
named, oriented ports; the constitutive equations (or realization); and explicit
capability flags (validity range, energy, noise). `instantiate_model` binds
parameter overrides and terminals into an owned, validated `ModelInstance`.
Equations can be written as `@device` blocks with `Q(x) <= ...` / `I(x) <= ...`
branch laws and internal states, as explicit current/charge or polynomial
(`@poly`) laws, or as `TerminalDevice`s with ForwardDiff Jacobians. Hierarchical
`MetaComponent`s (the `.subckt` analogue) compose supported elements but do not
by themselves add equations. See
[component definitions and lowering](docs/component-definitions-and-lowering.md)
and the [model catalog](docs/models-v1.md).

**The IR.** The shared intermediate representation is not a symbolic tree. It is
the compiled circuit: the same stored charge/flux `q` and static equations `f`,
named physical coordinates (voltages, branch currents, charge, flux, phase), and
analytic Jacobians `dq/dx`, `df/dx`, usable by every solver. Linear circuits keep
the cheaper descriptor form `E x' + K x = b(t)` with sparse `E`, `K`; `E` may be
singular because storage and constraint rows coexist. Nonlinear circuits are
index-1 DAEs, checked on construction; higher-index topologies are rejected
rather than regularized. "Compile" here means elaboration and lowering into this
object, not code generation; Julia's own JIT is separate (see
[first-solve latency](docs/performance.md#precompile-coverage)).

**Solves.** All analyses read the same compiled circuit:

- **DC** (`solve_dc`): damped Newton with junction limiting and a residual-only
  line search; gmin stepping, source stepping and pseudo-transient continuation
  as fallbacks; `.dc` sweeps.
- **AC** (`solve_ac`): sparse small-signal sweeps, linear or around an explicit
  DC operating point, threaded over frequency.
- **Transient** (`solve_transient`): adaptive LTE-controlled implicit stepping
  (TR, BE, BDF2, TR-BDF2) on the original `q`, with breakpoints, `.ic`
  consistency checks and Jacobian reuse; purely linear decks use exact
  fixed-step linear engines.
- **Harmonic balance** (`solve_hb`): single- and multi-tone, FFT residual, GMRES
  with a block preconditioner or sparse direct solves, continuation.
- **Noise and reduction**: network noise covariance and noise figure; exact
  topology simplification and PRIMA/SPRIM reduction.

Sparse linear algebra uses KLU (with equilibration), LAPACK for small dense
systems and Krylov methods for HB. Failures raise typed errors
(`CircuitSolveError`, `NonlinearConvergenceError`, `HBConvergenceError`, ...);
no result is silently regularized. Details: [solvers](docs/solvers.md),
[harmonic balance](docs/harmonic_balance.md) and the
[architecture proposal](docs/model-language-architecture.md).

## Install

Julia 1.11 or newer (1.10 is the declared minimum, but the dense LU path
currently uses a 1.11-only LAPACK method). Runtime dependencies: FFTW, ForwardDiff, KLU, Krylov,
PrecompileTools, StaticArrays and standard libraries; Symbolics and SciMLBase
are optional (package extensions, see [extensions](docs/optional-linear-backends.md)).

```sh
git clone https://github.com/itstorque/CircuitDynamics.jl && cd CircuitDynamics.jl
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

From another project: `using Pkg; Pkg.develop(path="/absolute/path/to/CircuitDynamics.jl")`.
Precompilation takes 1–1.5 minutes; afterwards `using CircuitDynamics` takes ≈1.5 s
and first results of the precompiled analyses (SPICE decks with devices,
DC/AC/TD, single- and multi-tone HB, PRIMA) come back in well under a second
([cold start](docs/performance.md#precompile-coverage)). User-written
`@device` kernels compile on first use.

## Quick start: a SPICE deck

`run_netlist` takes a path or the deck text, executes every analysis directive
and returns named results (vectors `V(node)`, `I(element)`, any expression of
them, and `.meas` values):

```julia
using CircuitDynamics

run = run_netlist("""CMOS inverter driving 10 fF
.model nm NMOS(VTO=0.5 KP=200u LAMBDA=0.02 CGSO=1n CGDO=1n)
.model pm PMOS(VTO=-0.5 KP=80u LAMBDA=0.02 CGSO=1n CGDO=1n)
VDD vdd 0 1.8
VIN in 0 DC 0.9 PULSE(0 1.8 0.1n 50p 50p 1n 2n)
M1 out in 0 0 nm W=1u L=0.18u
M2 out in vdd vdd pm W=2u L=0.18u
CL out 0 10f
.op
.tran 5p 3n
.meas tran tphl TRIG V(in) VAL=0.9 RISE=1 TARG V(out) VAL=0.9 FALL=1
.end""")

run["op"]["V(out)"]              # operating point (VIN at its DC value 0.9 V)
tran = run["tran"]
tran.scale                       # time points (s)
tran["V(out)"]                   # waveform; tran["I(VDD)"], tran["V(in)-V(out)"], ...
measurement(run, "tphl")         # high-to-low propagation delay (s)
```

Decks with devices run on the nonlinear engine (adaptive, LTE-controlled TD);
purely linear decks use the exact linear engines. Supported: R/L/C/V/I,
E/G/F/H/K, X subcircuits with parameters, D/Q/M/J/S/W/B devices, `.param`,
`.func`, `.include`, `.lib`, `.model`, `.op/.dc/.ac/.tran`, `.ic`, `.nodeset`,
`.options`, `.step`, `.meas`, `.save`, PULSE/SIN/EXP/PWL/SFFM sources, and
LTspice `.raw` files (`write_raw`/`read_raw`). See
[SPICE-compatible decks](docs/netlists.md#spice-compatible-decks-run_netlist).

## Quick start: the Julia API

```julia
using CircuitDynamics

# Linear netlist: sparse MNA, AC sweep and fixed-step transient.
rc = compile_netlist(parse_netlist("""
V1 in 0 DC 0 AC 1 PULSE(0 1 0 1n 1n 50n 100n)
R1 in out 1k
C1 out 0 10p
"""))
ac = solve_ac(rc, Frequency(1, 100, 201; unit=:MHz))
gain_db = 20log10.(abs.(node_voltage(ac, "out")))
td = solve_transient(rc, range(0, 200e-9; length=401))

# A user-written device with an internal state, in an otherwise ordinary circuit.
@device LeakyIntegrator(in, out; tau=1e-6, g=1e-3) energy=:external begin
    x = state(:x, :voltage)
    Q(x) <= tau * x            # tau dx/dt = V(in) - x
    I(x) <= x - V(in)
    I(out) <= -g * x           # inject g*x amperes into `out`
end
registry = load_model_catalog()
integrator = device_instance(LeakyIntegrator(), "xint"; terminals=["in", "out"], reservoir="xint")
c = compile_nonlinear(ModelAssembly(registry, parse_netlist("V1 in 0 DC 0.5\nR1 out 0 1k");
    instances=[integrator]))
op = solve_dc(c)                                     # x = 0.5, V(out) = 0.5 V
step = solve_transient(c, range(0, 5e-6; length=101);
    waveforms=Dict("v1" => PulseSource(0, 1, 1e-6, 1e-9, 1e-9, 1, 2)))

# Harmonic balance of a diode from the model catalog, pumped at 1 MHz.
diode = instantiate_model(registry, "spice.diode", "xd"; terminals=["a", "0"],
    parameters=Dict("is" => 1e-14, "n" => 1.0, "cjo" => 1e-12))
pumped = compile_models(ModelAssembly(registry, parse_netlist("V1 s 0 DC 0.5\nR1 s a 50"); instances=[diode]))
hb = solve_hb(NonlinearHBProblem(pumped, 1e6, 7; source_spectra=Dict("v1" => [0.5, 0.15, 0, 0, 0, 0, 0, 0]));
    operating_point=:auto)
harmonics = abs.(node_voltage(hb, "a"))              # half-peak coefficients, DC first
```

RF networks keep the scikit-rf layout conventions except for indexing:
**`s[output_port, input_port, frequency]`**, 1-based ports, `ComplexF64` data,
`z0[port, frequency]`, frequencies in Hz.

```julia
using CircuitDynamics

f = Frequency(1, 10, 1001; unit=:GHz)
cable = transmission_line(f, hz -> 0.15 + 2pi*im*hz/2e8, 50, 0.02)
network = cascade(cable, attenuator(f, 6))
z = s2z(network)
nf_db = noise_figure(NoiseNetwork(network, ThermalNoise(290)))   # matched 290 K source
model = vector_fit(network; poles=8)            # causal, passive rational model
```

## Features

| Area | Implemented | Guide |
|---|---|---|
| Circuit input | SPICE decks (`run_netlist`, `parse_spice`, `spice_circuit`); strict Julia netlists (`parse_netlist`, `NetlistElement`); hierarchical meta-components; versioned model catalog | [netlists](docs/netlists.md), [meta-components](docs/metacomponents.md), [models](docs/models-v1.md) |
| Devices | SPICE diode (rs, depletion/diffusion charge, breakdown), BJT Gummel–Poon subset, MOSFET level 1 (Meyer charges, body effect), JFET, smooth V/I-controlled switch, behavioral B sources; `@device` / `TerminalDevice` with internal states and ForwardDiff Jacobians; catalog diode, nonlinear capacitor, Josephson junction, kinetic inductor; superconducting nanowire models | [devices](docs/devices.md), [nonlinear models](docs/nonlinear-models.md), [nanowires](docs/nanowires.md) |
| DC | SPICE-grade Newton (update-norm convergence, junction limiting, residual-only line search), gmin / source stepping, pseudo-transient continuation, `.dc` sweeps | [solvers](docs/solvers.md) |
| AC | Linear and biased-nonlinear sparse sweeps (threaded over frequency), S-parameter / rational N-port `LinearBlock`s | [solvers](docs/solvers.md) |
| Transient | Nonlinear: adaptive LTE control, TR / BE / BDF2 / TR-BDF2, predictor, breakpoints, PULSE/PWL/EXP/SFFM/callable sources, `.ic`, Jacobian reuse, threaded device evaluation. Linear: fixed-step TR/BE on the sparse descriptor | [solvers](docs/solvers.md), [netlists](docs/netlists.md) |
| Harmonic balance | Nodal `HBProblem`; general MNA `NonlinearHBProblem` (FFT residual, GMRES with block preconditioner or sparse direct, continuation); multi-tone `MultiToneHBProblem`; threaded | [harmonic balance](docs/harmonic_balance.md) |
| Noise | Thermal/shot/flicker network noise, covariance propagation, noise figure; HB covariance mixing | [noise](docs/noise.md) |
| Reduction | Exact topology simplification and resistive Schur condensation (`simplify_netlist`, `reconstruct`); PRIMA/SPRIM (`reduce_linear`) with passivity checks; port reduction; projected TD; POD + energy sampling for nonlinear LC sections | [network reduction](docs/network-reduction.md), [reduced TD](docs/reduced-td.md), [sections](docs/nonlinear-section-reduction.md) |
| RF networks | N-port S/Z/Y/T with complex references, cascade/connect/terminate, media, Touchstone 1.x read/write, vector fitting with passivity enforcement | [network](docs/network.md), [vector fitting](docs/vector-fitting.md) |
| Parallelism | Threaded `sweep`, AC frequency chunks, TD device kernels and output samples, HB samples and preconditioner; all bitwise identical to serial | [performance](docs/performance.md) |
| Extensions | Symbolics responses, SciML linear and nonlinear DAE problems (`sciml_circuit`) | [optional backends](docs/optional-linear-backends.md), [SciML nonlinear](docs/sciml-nonlinear.md) |

The full documentation index is [docs/README.md](docs/README.md); exported
names are grouped in the [API overview](docs/api.md) and every export has a
docstring (`?run_netlist`).

## Examples

Worked examples (each runs standalone and, at reduced size, in the test suite):

| Script | Shows |
|---|---|
| [cmos_ring_oscillator.jl](examples/cmos_ring_oscillator.jl) | SPICE deck, MOS devices, ideal supply, `.ic`, adaptive TD, `.meas` |
| [bjt_amplifier.jl](examples/bjt_amplifier.jl) | BJT `.op`/`.ac`, gain vs. small-signal hand estimate |
| [diode_mixer_hb.jl](examples/diode_mixer_hb.jl) | Multi-tone HB, S-parameter filter `LinearBlock`, vector-fitted block |
| [prima_rc_mesh.jl](examples/prima_rc_mesh.jl) | PRIMA reduction of an RC mesh, AC/TD accuracy and speed |
| [memristor_device.jl](examples/memristor_device.jl) | `@device` with an internal state vs. an independent RK4 reference |
| [threaded_sweep.jl](examples/threaded_sweep.jl) | `sweep(...; threads=true)` over `run_netlist` decks |
| [vector_fit_touchstone.jl](examples/vector_fit_touchstone.jl) | Touchstone → passive rational model, hold-out check |
| [first_solve_latency.jl](examples/first_solve_latency.jl) | Fresh-process first-result latency |

Earlier examples (run with `julia --project=. examples/<name>.jl`; circuit
factories live in [examples/circuits](examples/circuits), analysis drivers in
[examples/experiments](examples/experiments)): `network`, `noise`,
`harmonic_balance`, `hb_noise`, `rlc_resonator`, `netlist_resonator`,
`netlist_resonator_plots`, `parallel_rlc`, `coupled_resonators`,
`resonator_hybridization`, `metacomponents`, `telegraph_ladder`,
`reduced_transmission_line`, `nonlinear_section_line`, `model_catalog`,
`model_catalog_plots`, `nonlinear_integration`, `nonlinear_model_plots`,
`snspd`, `ntron`, `galvanic_ntron`, `snspd_netlist`, `network_reduction`,
`optional_linear_backends` (needs the optional environment). Plot drivers write
self-contained HTML/SVG to `examples/plots/` without a plotting package.

## Companion packages

<p align="center">
  <img src="docs/src/assets/ecosystem.svg" alt="How the packages relate" width="700">
</p>

Two separately loaded packages live in [helpers/](helpers); the main package and
its dependencies do not depend on them:

- [CircuitDynamicsGPU](helpers/CircuitDynamicsGPU/README.md): Metal/CUDA
  execution of selected linear and kinetic-inductor circuits. Element adapters
  lower the original charge/flux laws into fixed-size scalar IR, so circuit
  authors do not write GPU kernels or repeat model equations. Metal and CUDA are
  optional extensions.
- [NetlistSchematics](helpers/NetlistSchematics/README.md): a dependency-free
  netlist → SVG schematic generator (layout, routing and connectivity
  validation). It does not simulate.

All of these packages, like CircuitDynamics.jl itself, are **under active
development** (version 0.1, unregistered): APIs, file formats and numerical
coverage may change, and the limitations below apply.

A command-line entry point and sysimage recipe are in [app/](app/README.md).

## Performance

All numbers are from committed benchmark docs (Apple M1 Max, Julia 1.11.1,
`OPENBLAS_NUM_THREADS=1`, warm unless stated); reproduction commands are given there.

- LC-ladder AC sweep (351 points), CircuitDynamics.jl vs scikit-rf vs LTspice: at
  1000 sections 48 ms, 66 ms and 143 ms (LTspice's own timer; 212 ms including
  process start-up). Ladders use a direct O(N) solve per frequency
  ([comparison](docs/performance.md#ac-sweep-circuitdynamics-jl-scikit-rf-and-ltspice)).
- LC-ladder transient, 1000 sections: 1.1 s vs 6.8 s for LTspice, and 93 s vs
  698 s at 50,000 sections ([comparison](docs/performance.md#transient-against-ltspice)).
- Sparse linear analyses scale ≈ linearly: 10⁴-node RC ladder compile 5 ms,
  100-point AC 0.43 s, 1000-step TD 0.56 s ([performance](docs/performance.md#circuit-scaling-sparse-linear-analyses)).
- Nonlinear adaptive TD, diode ladder, 100 ns: 402 unknowns 13 ms, 40 002
  unknowns 1.38 s (1.09 s on 4 threads); zero allocations per step
  ([performance](docs/performance.md#nonlinear-td)).
- HB, 402 unknowns, 15 harmonics: ≈0.02 s ([harmonic balance](docs/harmonic_balance.md#performance-apple-m1-max)).
- PRIMA: 99 864-unknown RC mesh TD 3.14 s full vs 2.2 ms reduced, waveform
  error 1.2e-4 ([network reduction](docs/network-reduction.md)).
- Cold start: precompiled workloads cover SPICE decks with devices, multi-tone
  HB, PRIMA and sweeps ([precompile coverage](docs/performance.md#precompile-coverage)).
- LTspice: on the five small registered circuits all ten TD profile
  comparisons fall inside LTspice's matched error band, and warm Julia solves
  take 0.03–104 ms; the recorded fresh-process Julia times (10–19 s, compilation
  included) were measured before the precompile workload was added. See the
  [LTspice comparison](docs/ltspice-comparison.md) for scopes and caveats. No
  general "faster than LTspice" claim is made.
  Planned: device and large-circuit LTspice parity report.

## Limitations

- **SPICE coverage**: 27 °C only (no temperature scaling); no `.noise`, `.tf`,
  `.four`, `.sens`, `.pz`; no POLY/TABLE/LAPLACE sources; MOSFET level 1 only
  (no BSIM), BJT without substrate capacitance; device noise is not modeled.
- **DAE scope**: index-1 circuits; higher-index topologies (e.g. inductor /
  current-source cutsets) are rejected rather than regularized.
- **Transient**: the linear-netlist integrator (used by purely linear decks)
  has no local error control — refine `tstep`/`maxstep` or use
  `engine=:nonlinear`; reduced TD steps on a fixed grid.
- **HB**: no autonomous (oscillator) HB, no stability certification, no
  cyclostationary device noise.
- **RF**: Touchstone 1.x only; no calibration/de-embedding; noisy connections
  require equal real references.
- **Process**: only Julia 1.11.1 on macOS is exercised locally; 1.12 is a CI
  target and 1.10 fails until the `LAPACK.getrf!` compatibility fix lands. Precompilation takes 1–1.5 minutes after every source change.

Correctness policy: no silent regularization or fabricated results — failures
raise typed errors (`CircuitSolveError`, `NonlinearConvergenceError`,
`HBConvergenceError`, `PassivityError`, ...).

## Tests

```sh
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.test()'   # ≈10 min
julia -t 4 --project=. test/performance/threading.jl                  # threaded paths
```

The suite covers analytic circuit identities, SPICE-model physics, finite
difference Jacobians, LTspice-generated fixtures and golden waveforms,
scaling/allocation gates and the worked examples. Optional-extension tests use
the separate environment in `test/optional/` (see
[.github/workflows/ci.yml](.github/workflows/ci.yml)).

## Layout

[src/modeling](src/modeling) (authoring, IR, compilation), [src/analysis](src/analysis)
(solvers), [src/core](src/core) (sparse linear solves, evaluator, precompile),
[src/io](src/io) (Touchstone, netlists, SPICE, raw files), [src/reduction](src/reduction),
[src/rf](src/rf) (linear blocks, vector fitting), [models](models) (device
implementations and catalogs), [test](test), [benchmark](benchmark),
[docs](docs).
