<p align="center">
  <img src="docs/src/assets/logo-wordmark.svg" alt="CircuitDynamics.jl" width="480">
</p>

# CircuitDynamics.jl

[![Julia tests](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/ci.yml)
[![Docs](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/docs.yml)
[![Documentation](https://img.shields.io/badge/docs-blue.svg)](https://circuitdynamics.github.io/CircuitDynamics.jl/)
[![Documentation: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/)

CircuitDynamics.jl is a circuit and RF simulator written in Julia. SPICE
decks, Julia netlists, a versioned model catalog and user-written devices are
compiled into one sparse modified-nodal DAE,

```text
d q(x)/dt + f(x) = b(t)
```

(`q`: stored charge and flux, `f`: static currents and constraints, `b`:
independent sources), which every analysis shares: DC with homotopy,
small-signal AC, adaptive transient (TD), single- and multi-tone harmonic
balance (HB) and noise. Devices are defined once as constitutive equations and
used by every analysis. SPICE diode, BJT, MOSFET, JFET, switch and behavioral
models, N-terminal `@device` models, S-parameter blocks, model-order reduction
and an RF network layer (S/Z/Y/T parameters, Touchstone files, vector fitting)
build on the same core.

Read the [documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/)
(the [development version](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/)
follows `main`; a stable version is published with the first release).

> **Status.** Version 0.1.0, not yet registered in Julia's General registry.
> The package is under active development: interfaces may change and coverage
> is incomplete (see [Limitations](#limitations)).

## Installation

Julia 1.11 or newer is required (CI tests 1.11 and 1.12).

```sh
git clone https://github.com/CircuitDynamics/CircuitDynamics.jl
cd CircuitDynamics.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The RF network layer is the sub-package [`lib/RFNetworks`](lib/RFNetworks/README.md)
(see [Packages in this repository](#packages-in-this-repository)); the `[sources]`
entry of `Project.toml` locates it in a clone, and developing a checkout from
another project with `Pkg.develop(path="/path/to/CircuitDynamics.jl")` picks it up
the same way. Neither package is registered yet, and Pkg does not read a
dependency's `[sources]` when a package is added by URL, so install RFNetworks
from its subdirectory first:
`using Pkg; Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks"); Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")`.

Precompilation takes about two minutes; afterwards `using CircuitDynamics` takes about 1.5 s
and the precompiled analyses return their first results in well under a
second. Runtime dependencies are RFNetworks, FFTW, ForwardDiff, KLU, Krylov,
PrecompileTools, StaticArrays and standard libraries; Symbolics, SciMLBase and
the JosephsonCircuits HB backend are optional package extensions. The
[JosephsonCircuits backend guide](docs/src/josephson-backend.md) describes the
supported upstream revision and automatic lowering of compatible HB problems.

### Packages in this repository

| Package | Path | Contents |
|---|---|---|
| CircuitDynamics | [`.`](Project.toml) | circuit compilation, analyses, devices, reduction and the circuit-level RF embeddings |
| [RFNetworks](lib/RFNetworks/README.md) | [`lib/RFNetworks`](lib/RFNetworks) | `Network` data, S/Z/Y/T conversions, connections, ideal media, Touchstone files, noise networks and vector fitting; standard libraries only |
| [SuperconductingDevices](lib/SuperconductingDevices/README.md) | [`lib/SuperconductingDevices`](lib/SuperconductingDevices) | RCSJ Josephson junction, kinetic inductor, nanowire, SNSPD and nTron models, netlist hotspots; depends on CircuitDynamics |

RFNetworks and SuperconductingDevices also have home pages and short
documentation sites in the [CircuitDynamics](https://github.com/CircuitDynamics)
GitHub organization:
[RFNetworks.jl](https://github.com/CircuitDynamics/RFNetworks.jl)
([docs](https://circuitdynamics.github.io/RFNetworks.jl/)) and
[SuperconductingDevices.jl](https://github.com/CircuitDynamics/SuperconductingDevices.jl)
([docs](https://circuitdynamics.github.io/SuperconductingDevices.jl/)). Their code
stays in `lib/` of this repository, and their full API is documented in the
CircuitDynamics.jl manual.

`using CircuitDynamics` re-exports the complete RFNetworks API, so code written
for either package works unchanged with `using CircuitDynamics`. RFNetworks can
also be used on its own (`using RFNetworks`) without loading the circuit
simulator. SuperconductingDevices is loaded separately with
`using SuperconductingDevices`. In a checkout, the `[sources]` entries resolve
all three packages to the same tree (for example
`julia --project=lib/SuperconductingDevices`). From GitHub, while the packages
are unregistered, add them in dependency order, because Pkg does not follow a
dependency's `[sources]` for packages added by URL:

```sh
julia -e 'using Pkg
    Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
    Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
    Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/SuperconductingDevices")'
```

> **Migration.** `using SuperconductingDevices` is now required for
> `JosephsonJunction`, `REDUCED_FLUX_QUANTUM`, `KineticInductor`, `Nanowire`,
> `SNSPD`, `NTron`, `GalvanicNTron`, `EnergyPulse`, `CurrentPulse`,
> `simulate_snspd`, `simulate_ntron`, the hotspot types (`HotspotModel`,
> `HotspotAttachment`, `hotspot_resistance`, ...) and the moving-boundary
> functions, and for the catalog models `nonlinear.josephson_rcsj` and
> `nonlinear.kinetic_inductor` (SPICE decks that use them fail with a message
> naming the package when it is not loaded). Model IDs, parameters and results
> are unchanged; see the
> [migration notes](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/superconducting/#Migration-from-earlier-versions).

The separately loaded [companion packages](#companion-packages) are listed below.

## Quick start: a SPICE deck

[`run_netlist`](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/spice/)
takes a path or the deck text, executes every analysis directive and returns
named results (vectors `V(node)`, `I(element)`, any expression of them, and
`.meas` values):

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

Supported: R/L/C/V/I, E/G/F/H/K, T lines, `X` subcircuits with parameters,
D/Q/M/J/S/W/B devices, `.param`, `.func`, `.include`, `.lib`, `.model`,
`.op/.dc/.ac/.tran`, `.ic`, `.nodeset`, `.options`, `.step`, `.meas`, `.save`,
PULSE/SIN/EXP/PWL/SFFM sources and LTspice `.raw` files.

## Quick start: the Julia interface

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

RF networks follow scikit-rf's conventions except for indexing:
`s[output_port, input_port, frequency]`, 1-based ports, `ComplexF64` data,
`z0[port, frequency]` and frequencies in hertz.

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

| Area | Capabilities | Guide |
|---|---|---|
| Circuit input | SPICE decks; strict Julia netlists and `NetlistElement`s; hierarchical meta-components; versioned model catalog | [SPICE decks](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/spice/), [Julia netlists](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/netlists/), [model catalog](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/) |
| Devices | SPICE diode (series resistance, depletion and diffusion charge, breakdown), Gummel–Poon BJT, level-1 MOSFET (charge-conserving gate charge, body effect), JFET, switches with hysteresis, behavioral sources; `@device` models with internal states and automatic Jacobians; catalog diode and nonlinear capacitor; Josephson junction, kinetic inductor and superconducting nanowires in SuperconductingDevices.jl | [Devices](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/devices/), [SuperconductingDevices.jl](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/superconducting/) |
| DC | Newton with update-norm convergence, junction limiting and residual line search; gmin and source stepping; pseudo-transient continuation; `.dc` sweeps | [Analyses](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/analyses/) |
| AC | linear and biased nonlinear sparse sweeps, threaded over frequency; O(N) solves for ladders; S-parameter and rational N-port blocks | [Analyses](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/analyses/) |
| Transient | adaptive local-error control with trapezoidal, BE, BDF2, TR-BDF2 and variable-order BDF; breakpoints; event location; ideal transmission lines; Jacobian reuse; output selection; exact fixed-step linear engine | [Transient analysis](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/transient/) |
| Harmonic balance | general MNA formulation with FFT residuals, GMRES or sparse direct solves and continuation; multi-tone; nodal formulation; threaded | [Harmonic balance](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/harmonic-balance/) |
| Noise | thermal, Callen–Welton, shot and flicker noise; covariance propagation through connections; noise figure; HB covariance mixing | [Noise analysis](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/noise/) |
| Reduction | output-driven pruning; exact topology simplification; PRIMA/SPRIM with passivity checks; port reduction; reduced TD; POD with energy-conserving sampling for nonlinear cells | [Model reduction](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/reduction/) |
| RF networks | N-port S/Z/Y/T with complex references; cascade, connect, terminate; media; Touchstone 1.x; passive vector fitting | [RF networks](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/rf-networks/) |
| Parallelism | threaded sweeps, AC frequency chunks, transient device kernels and output samples, HB samples; results identical to serial runs | [Speeding up simulations](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/optimization/) |
| Integrations | Symbolics transfer functions; SciML ODE and DAE problems | [Optional integrations](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/integrations/) |

## Performance

Measured on an Apple M1 Max with Julia 1.11.1, single-threaded, warm unless
stated; the [Performance](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/performance/)
page states the full methodology.

- **Against LTspice, at matched accuracy:** faster on linear interconnect
  (2.4–3.8× on RC ladders of 10² to 10⁵ sections, up to 38× on 2-D RC meshes)
  and on CMOS ring oscillators and inverter chains from about ten stages
  (1.1–2.4×); on small device circuits that LTspice completes in a few
  milliseconds, at parity or faster on six of eight decks (1.0–2.1×) and slower
  on two (0.34× and 0.76×). See the
  [comparison with LTspice](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/benchmarks/).
- **AC sweep of a 1000-section LC ladder** (351 points): 48 ms, against 66 ms
  for scikit-rf and 143 ms logged by LTspice.
- **Scaling:** sparse linear analyses scale close to linearly up to 10⁵
  unknowns; adaptive nonlinear transient of a 40002-unknown diode ladder takes
  about 1.5 s, with no allocation per time step.
- **Start-up:** `using CircuitDynamics` takes about 1.5 s; a fresh process
  returns the first result of a small deck in about 2 s.

## Limitations

- **SPICE coverage:** nominal temperature (27 °C) only; no `.noise`, `.tf`,
  `.four`, `.sens` or `.pz`; no POLY, TABLE or LAPLACE sources; MOSFET level 1
  only; no BJT substrate capacitance; no device noise models.
- **DAE scope:** index-1 circuits; higher-index topologies (for example
  inductor and current-source cutsets) are rejected rather than regularized.
- **Transient:** the linear fixed-step engine, used by purely linear decks,
  has no local error control; refine `tstep`/`tmax` or use the adaptive
  engine (`engine=:nonlinear`).
- **Harmonic balance:** no autonomous (oscillator) problems, stability
  certification or cyclostationary device noise.
- **RF:** Touchstone 1.x only; no calibration or de-embedding; noisy
  connections require equal real references.

Failures raise typed errors (`CircuitSolveError`, `NonlinearConvergenceError`,
`HBConvergenceError`, `PassivityError`, …); no singular system is silently
regularized and no partial result is returned as a success.

## Examples

The [tutorials](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/examples/)
of the manual are executed when the documentation is built. Standalone
scripts are in [`examples/`](examples) and run with
`julia --project=. examples/<name>.jl`; the test suite runs each of them at
reduced size.

| Script | Shows |
|---|---|
| [cmos_ring_oscillator.jl](examples/cmos_ring_oscillator.jl) | SPICE deck with MOS devices, `.ic`, adaptive transient, `.meas` |
| [bjt_amplifier.jl](examples/bjt_amplifier.jl) | BJT `.op` and `.ac`; gain against a small-signal estimate |
| [diode_mixer_hb.jl](examples/diode_mixer_hb.jl) | multi-tone HB with an S-parameter filter block and a vector-fitted block |
| [prima_rc_mesh.jl](examples/prima_rc_mesh.jl) | PRIMA reduction of an RC mesh: AC and transient accuracy and speed |
| [memristor_device.jl](examples/memristor_device.jl) | `@device` with an internal state against an independent RK4 reference |
| [threaded_sweep.jl](examples/threaded_sweep.jl) | `sweep(...; threads=true)` over `run_netlist` decks |
| [vector_fit_touchstone.jl](examples/vector_fit_touchstone.jl) | Touchstone file to passive rational model, with a hold-out check |
| [first_solve_latency.jl](examples/first_solve_latency.jl) | first-result latency in a fresh process |
| [cryogenic_noise.jl](examples/cryogenic_noise.jl) | symmetrized thermal noise and a mixed-temperature noise budget |

Further scripts cover RF networks, noise, resonators, the telegrapher-equation
comparison, model-catalog and nonlinear-model validation, meta-components,
reduced transmission lines, nonlinear section reduction and superconducting
nanowires (these load SuperconductingDevices.jl; run them with
`--project=lib/SuperconductingDevices`); circuit factories are in [`examples/circuits`](examples/circuits)
and analysis drivers in [`examples/experiments`](examples/experiments). Plot
scripts write self-contained HTML and SVG files to `examples/plots/` without a
plotting package.

## Companion packages

<p align="center">
  <img src="docs/src/assets/ecosystem.svg" alt="How the packages relate" width="700">
</p>

The superconducting device models are a package of this repository,
[SuperconductingDevices](lib/SuperconductingDevices/README.md) in
[`lib/`](lib), which depends on CircuitDynamics.jl (see
[Installation](#installation)).

Three separately loaded packages extend CircuitDynamics.jl, which does not
depend on any of them. Two live in [`helpers/`](helpers):

- [CircuitDynamicsGPU](helpers/CircuitDynamicsGPU/README.md): Metal, CUDA or
  CPU execution of selected linear and kinetic-inductor circuits from the
  original charge and flux laws, without user-written GPU kernels. Home page:
  [CircuitDynamics/CircuitDynamicsGPU.jl](https://github.com/CircuitDynamics/CircuitDynamicsGPU.jl)
  ([docs](https://circuitdynamics.github.io/CircuitDynamicsGPU.jl/)).
- [NetlistSchematics](helpers/NetlistSchematics/README.md): a dependency-free
  generator of SVG schematics from netlists. It does not simulate. Home page:
  [CircuitDynamics/NetlistSchematics.jl](https://github.com/CircuitDynamics/NetlistSchematics.jl)
  ([docs](https://circuitdynamics.github.io/NetlistSchematics.jl/)).

The third has its own repository:

- [PortEmbedCertificates](https://github.com/CircuitDynamics/PortEmbedCertificates.jl)
  ([documentation](https://circuitdynamics.github.io/PortEmbedCertificates.jl/)):
  certified time-domain error bounds for simulations that embed measured
  S-parameters. A good fit alone does not bound how far the simulated
  waveform can be from the hardware; from deterministic VNA error bounds and
  stated physical assumptions, PortEmbedCertificates computes an error band
  around the CircuitDynamics transient result that is guaranteed under those
  assumptions, or refuses when the requested accuracy cannot be proved. Its
  CircuitDynamics adapter loads as a package extension when both packages
  are present. The packages are unregistered; on Julia 1.11 or newer,
  install them with
  `Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")`,
  `Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")` and
  `Pkg.add(url="https://github.com/CircuitDynamics/PortEmbedCertificates.jl")`.

All three are at version 0.1 and under active development. A command-line entry
point and a system-image recipe are in [`app/`](app/README.md).

## Testing

```sh
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.test()'   # about 15 minutes
julia -t 4 --project=. test/performance/threading.jl                  # threaded paths
julia --project=lib/RFNetworks -e 'using Pkg; Pkg.test()'              # RFNetworks, about 1 minute
julia --project=lib/SuperconductingDevices -e 'using Pkg; Pkg.test()' # SuperconductingDevices
```

The core suite loads SuperconductingDevices.jl from `lib/SuperconductingDevices`
as a test-only dependency (`[extras]` with a `[sources]` path).

The CircuitDynamics suite covers analytic circuit identities, SPICE-model physics,
finite-difference Jacobians, LTspice-generated fixtures and golden waveforms,
scaling and allocation gates, the worked examples and the code blocks of this
README and of several manual pages; the network, Touchstone, network-noise and
vector-fitting tests are the RFNetworks suite. Optional-extension tests use the separate
environment in `test/optional/` (see [`.github/workflows/ci.yml`](.github/workflows/ci.yml)).
Wall-clock assertions (speed ratios, scaling exponents, time limits) run only on
Apple Silicon macOS outside CI, or wherever `CIRCUITDYNAMICS_TIMING_TESTS=1` is
set (`timing_tests_enabled()` in `test/testhelpers.jl`); correctness and
allocation checks always run.

## Repository layout

| Path | Contents |
|---|---|
| [`src/modeling`](src/modeling) | authoring frontends, IR types, assembly, compilation, validation |
| [`src/analysis`](src/analysis) | DC, AC, transient, harmonic balance, noise, sweeps |
| [`src/core`](src/core) | sparse linear solves, evaluators, precompile workloads |
| [`src/io`](src/io) | netlists, SPICE decks, `.raw` files |
| [`src/reduction`](src/reduction), [`src/rf`](src/rf) | reduction; RF linear blocks and circuit realizations of fitted models |
| [`lib/RFNetworks`](lib/RFNetworks/README.md) | the RFNetworks sub-package: networks, Touchstone, network noise, vector fitting |
| [`models`](models) | device implementations and versioned catalogs |
| [`lib/SuperconductingDevices`](lib/SuperconductingDevices/README.md) | the SuperconductingDevices.jl package: Josephson, kinetic-inductor, nanowire and hotspot models |
| [`test`](test), [`benchmark`](benchmark), [`examples`](examples) | tests, benchmark scripts, examples |
| [`docs`](docs/README.md) | manual sources, [benchmark records](docs/benchmarks/README.md) and [design records](docs/design/README.md) |

## Citation

If you use CircuitDynamics.jl in research, please cite the software using the
metadata in [CITATION.cff](CITATION.cff) and include the commit hash used,
since the package is under active development:

> Torque El Dandachi. *CircuitDynamics.jl: A native Julia circuit and RF
> simulator* [Computer software].
> <https://github.com/CircuitDynamics/CircuitDynamics.jl>.

The repository's **Cite this repository** link provides APA and BibTeX
exports. There is no companion paper; the citation refers to the software.

## Acknowledgments and references

CircuitDynamics.jl is an independent implementation that builds on prior work.
Bracketed numbers refer to the list below; the
[references page](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/references/)
of the manual states what was used from each source.

- **scikit-rf** [1] inspired the RF network layer: its network conventions
  (S/Z/Y/T, media, Touchstone handling) and its test-driven approach. Parity
  tests and timings use scikit-rf as a numerical reference.
- **JosephsonCircuits.jl** [2] (K. P. O'Brien) informed the structure of
  harmonic-balance analysis of superconducting circuits in Julia and serves
  as a cross-check for the Josephson-junction cases; the method is described
  in [7]. Discussions with K. P. O'Brien helped shape this work.
- **Superconducting nanowires.** The models follow the electrothermal hotspot
  work of Yang, Berggren *et al.* [5], the SPICE nanowire models of Berggren
  *et al.* [19], the nTron [6], the MIT-licensed snspd-spice libraries [3],
  the hTron model of [13] and T. El Dandachi's thesis on simulating
  superconducting nanowire circuits [4].
- **Traveling-wave amplifiers.** Kinetic-inductance and Josephson
  traveling-wave amplifier modeling is informed by [7, 8].
- **Berggren group.** Parts of this work were done in Karl K. Berggren's
  Quantum Nanostructures and Nanofabrication (QNN) group at MIT.
- **SPICE-family simulators.** LTspice [14] (reference simulator for the
  benchmarks and `.raw` files), ngspice [15] (deck and `.raw` conventions) and
  Xyce [16] (its shared charge/flux device contract and harmonic-balance loader
  informed the model design). No code from these tools is included.
- **Numerical methods:** PRIMA [12], vector fitting [17] and KLU [18].
- **Cryogenic noise:** the opt-in Callen–Welton thermal-noise convention
  follows [20].

Attribution notices and redistribution terms are in [NOTICE](NOTICE) and
[LICENSE](LICENSE).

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
11. R. Redheffer, star product (linear fractional composition) of scattering
    matrices, as used for two-port cascades in scikit-rf.
12. A. Odabasioglu, M. Celik and L. T. Pileggi, "PRIMA: passive reduced-order
    interconnect macromodeling algorithm," *IEEE Trans. CAD* **17**, 645 (1998).
13. V. Karam, O. Medeiros, T. E. Dandachi, M. Castellani, R. Foster,
    M. Colangelo, K. Berggren *et al.*, "Parameter extraction for a
    superconducting thermal switch (hTron) SPICE model," *Phys. Rev. Applied*
    **24**, 024020 (2025). arXiv:[2401.12360](https://arxiv.org/abs/2401.12360).
14. LTspice, Analog Devices. <https://www.analog.com/ltspice>.
15. ngspice. <https://ngspice.sourceforge.io/>.
16. Sandia National Laboratories, *Xyce Parallel Electronic Simulator*.
    <https://xyce.sandia.gov/>.
17. B. Gustavsen and A. Semlyen, "Rational approximation of frequency domain
    responses by vector fitting," *IEEE Trans. Power Delivery* **14**, 1052
    (1999).
18. T. A. Davis and E. Palamadai Natarajan, "Algorithm 907: KLU, a direct sparse
    solver for circuit simulation problems," *ACM Trans. Math. Softw.* **37**, 36
    (2010).
19. K. K. Berggren, Q.-Y. Zhao, N. Abebe, M. Chen, P. Ravindran, A. McCaughan
    and J. C. Bardin, "A superconducting nanowire can be modeled by using
    SPICE," *Supercond. Sci. Technol.* **31**, 055010 (2018).
    doi:[10.1088/1361-6668/aab149](https://doi.org/10.1088/1361-6668/aab149).
20. "A Multiport Approach to Thermal Noise and Scattering Parameter Simulation
    of Cryogenic Experiments," arXiv:2209.04008 (2022).
    <https://arxiv.org/abs/2209.04008>.

## License

CircuitDynamics.jl is released under the BSD-3-Clause license; see
[LICENSE](LICENSE) and [NOTICE](NOTICE).
