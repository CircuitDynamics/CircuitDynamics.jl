# Verified circuit benchmark fixtures

This benchmark suite compares existing public circuit APIs on five modest
workloads. It uses shared fixture/operation contracts with the available
optimized native and constitutive backends—not a universal dense solver.
It adds no model physics, optional packages, or external simulator dependency.

The CPU run below was collected on **2026-12-06**, after the generic core owner
signalled readiness, sequentially in one process with five warmed samples per
operation. These are observations on a shared machine, not universal performance
guarantees. This CPU measurement asserts no LTspice/SPICE speed comparison.
An independently runnable, waveform-validated
[macOS LTspice comparison](ltspice-benchmarks.md) now exports these fixtures
and the full/Krylov transmission-line workload to the installed simulator.
The separate [matched-accuracy regression report](ltspice-comparison.md) records
default and tight LTspice runs, independent reference errors, fresh-process
Julia timings and warmed Julia timings. It does not reuse the historical
CPU-only table below as an equal-accuracy speed comparison.

## Workloads and actual analysis methods

Factories and validation live in
[`benchmark/circuit_fixtures.jl`](../benchmark/circuit_fixtures.jl).
The measurement driver is
[`benchmark/circuits.jl`](../benchmark/circuits.jl).

| Physical fixture | Realization | DC / AC | TD | Periodic method |
|---|---|---|---|---|
| Native RC | Native MNA: series R, grounded C | Direct linear DC / peak-phasor AC | Implicit trapezoidal | **Exact linear harmonics** |
| Native RLC | Native MNA: series R-L, grounded C | Direct linear DC / peak-phasor AC | Implicit trapezoidal | **Exact linear harmonics** |
| Lossy capacitor | Compiled `CurrentChargeLaw`: `I(v)=Gv`, `Q(v)=Cv` | Constitutive DC / explicitly biased AC | Implicit trapezoidal | Nonlinear Newton HB on an affine law |
| Same lossy capacitor reference | Independent primitive parallel R\|\|C after the same source R | Direct linear DC / peak-phasor AC | Implicit trapezoidal | **Exact linear harmonics** |
| Nonlinear capacitor | Existing `NonlinearCapacitor` | Constitutive DC / differential AC about the DC point | Implicit trapezoidal | Nonlinear Newton HB |
| Diode with diffusion charge | Existing `DiodeModel(Diode(...))` | Constitutive DC / differential AC about the DC point | Implicit trapezoidal | Nonlinear Newton HB |

There are five physical cases and six backend realizations. For each realization,
the runner measures build/compile, DC, an 81-point AC sweep, TD, and the available
periodic method. Native harmonic solving is not labelled a nonlinear Newton HB
benchmark. Each variant also reports unavailable methods with a reason; no
unsupported analysis produces a fabricated result or zero timing.

The compiled lossy law remains linear physics despite using the constitutive HB
API. Its reference has exactly the same parallel conductance, capacitance,
source resistance, bias, AC/TD amplitudes, output times and maximum TD step.
Leakage is a physical parallel resistor, not ESR or dielectric dispersion.
The reference is not a sampled-network approximation.

### Parameters and source conventions

All quantities are SI. Every circuit has a voltage source driving node `a`
through series resistance; the RLC case inserts series inductance as well.
Capacitors and leakage connect `a` to ground.

| Case | R (ohm) | L (H) | C (F) | Additional law | Bias / peak amplitude (V) | Fundamental |
|---|---:|---:|---:|---|---|---:|
| Native RC | 100 | — | 1e-6 | None | 0.1 / 0.2 | 1 kHz |
| Native RLC | 20 | 1e-3 | 1e-6 | None | 0.1 / 0.2 | 5 kHz |
| Lossy capacitor and reference | 100 | — | 1e-6 | G = 0.002 S; primitive Rleak = 500 ohm | 0.1 / 0.2 | 1 kHz |
| Nonlinear capacitor | 100 | — | 1e-6 | alpha = 2e-5 F/V² | 0.1 / 0.1 | 1 kHz |
| Diode/diffusion | 100 | — | 1e-6 | Is = 1e-6 A, VT = 0.1 V, tau = 1e-4 s | 0.2 / 0.04 | 1 kHz |

- AC uses the listed **peak amplitude**, not a unit-amplitude source that differs
  from TD/HB. Its logarithmic 81-point grid spans `f0/10` through `10*f0`.
- TD independently integrates `bias + amplitude*cos(2*pi*f0*t)`.
  It starts with zero capacitor voltage; the RLC also starts with zero inductor
  current. The output grid has 385 points: six periods, 64 intervals per period.
- The maximum internal step is one period / 256 for native RC, and one period /
  512 for every other realization. The lossy pair shares the latter step limit.
- Periodic sources have DC coefficient `bias`, fundamental coefficient
  `amplitude/2`, and zero imposed higher coefficients. Native and lossy cases use
  five retained harmonics; nonlinear capacitor and diode cases use seven.
- Nonlinear Newton calls use `rtol=1e-9`, `atol=1e-11`; these are scaled solver
  residual controls, not bounds on the voltage waveform. Native linear solves
  are direct; their TD discretization accuracy is governed by the step limit,
  not a claim that the nonlinear tolerances control native adaptive integration.
- Positive Fourier coefficients are **half-peak**. TD/HB comparisons reconstruct
  the full waveform with `hb_waveform`; they do not compare a peak phasor directly
  with a half-peak coefficient.

## Independent correctness references

The normal Julia test runner also includes the compact
[golden-waveform gate](../test/regression/golden_waveforms.jl), with reference
data and provenance under [golden fixtures](../test/fixtures/golden/).
That gate does not invoke LTspice, depend on a dense matrix representation, or
require an identical sequence of integration steps. It compares physical
observables on common grids, including complex AC and half-peak harmonic
coefficients. The benchmark registry and its larger workloads are separate
from these deliberately small, portable regression tests.

### Extending the LTspice comparison

[`BenchmarkCase`](../benchmark/ltspice/cases.jl) has the common interface
`BenchmarkCase(name, cir, build, probes, analyses, tolerances)`. The physical
`cir` body contains no title, analysis, save, or options cards. `build` returns
a compiled public circuit or a tuple with `circuit`, `waveforms`, and `initial`.
Probes are node names; analysis identifiers are `:dc`, `:ac`, and `:td`.
Optional metadata specifies SI grids, source and initialization conventions,
solver controls, and estimated cost. Builders must implement the same physics
as their physical decks; source waveforms are not inferred from a timing label.

`register_case!` adds independent generators to a registry. The
[public runner](../benchmark/ltspice/run.jl) accepts that registry through the
`cases` keyword of `write_catalog` and `solve_request`; generator adapters do not
need to modify the numerical solver. The built-in registry has five small cases
and five scalable families at three sizes. Registration does not compile the
large circuits. Those workloads remain explicitly guarded on the dense baseline.

The comparison separately measures a fresh single-analysis cold process and
internal warmed solves. Optional shared-JIT sweeps reduce measurement overhead,
but their aggregate wall time is never distributed across candidate cold times.
Every selected cold waveform must satisfy the same matching band as its warmed
counterpart. For DC/AC differences near Float64 roundoff, the reference can be
accurate while an error ratio is unresolved; the report suppresses that ratio.

For RC and parallel-loss RC, the transfer function is

```text
H(jw) = 1 / (1 + R*G + jw*R*C)
Vdc   = bias / (1 + R*G)
```

With zero initial voltage, the exact sinusoidal startup is

```text
v(t) = Vdc + amplitude*Re[H(jw)*exp(jw*t)]
       - (Vdc + amplitude*Re[H(jw)])*exp[-(1+R*G)*t/(R*C)]
```

The native RC sets `G=0`. The RLC independently uses
`H(jw)=1/(1-w²*L*C+jw*R*C)` and the closed-form underdamped startup solution
satisfying `v(0)=0` and `dv/dt(0)=0`. Both the DC value and fundamental
half-peak coefficient are checked against the analytic transfer, including zero
unforced higher harmonics.

For the nonlinear capacitor,
`Q(v)=C*v+alpha*v³/3`, so its DC voltage is the source bias and its differential
capacitance is `C+alpha*vdc²`. For the diode, independent scalar bisection solves

```text
vdc + R*Is*expm1(vdc/VT) = bias
g    = Is*exp(vdc/VT)/VT
Cdiff = C + tau*g
H(jw) = 1 / (1 + R*(g + jw*Cdiff))
```

The bisection does not call the circuit DC solver. Analytic biased AC references
use these differential laws. Assembled charge/static Jacobians are checked by
central finite differences with state-coordinate scaling.

Nonlinear TD is not reconstructed from HB: the final TD period is compared with
the independently solved HB waveform. Additional untimed validations increase
retained harmonics from seven to eleven and halve the TD maximum step on the
same output grid. They also require actual Newton convergence.

| Check | Absolute or relative acceptance tolerance |
|---|---:|
| Linear analytic DC / AC | 1e-10 V |
| RC/RLC analytic startup TD | 2e-5 V |
| Linear fundamental/DC/higher harmonic coefficients | 1e-9 V |
| Lossy current-law versus primitive DC/AC/TD/periodic voltage | 1e-9 V |
| Nonlinear analytic DC / differential AC | 1e-9 V |
| Scaled storage/static Jacobian finite differences | 2e-8 relative |
| Settled nonlinear TD/HB waveform | 2e-5 V |
| Seven-to-eleven-harmonic waveform refinement | 2e-6 V |
| TD step-halving waveform refinement | 3e-6 V |

These checks concern the listed circuits, amplitudes and grids, not a general
nonlinear accuracy certificate. Tolerances are enforced; a failure throws rather
than silently switching backend or accepting a reference as the computed result.

## Observed CPU results

Environment: Julia **1.11.1**, package version **0.1.0**, Apple **M1 Max**,
`arm64-apple-darwin22.4.0`, Darwin, **one Julia thread and one BLAS thread**,
ILP64 OpenBLAS through libblastrampoline, `--compiled-modules=existing`.
Other sessions can introduce shared-machine variation. The exact environment,
raw samples, solver statistics and validation errors are retained under
[`benchmark/results/circuits`](../benchmark/results/circuits/).

The run contains **30 measured operations**, with **30 first-observed samples**
and **150 warmed samples**. Every warmed median below uses five samples. Fixture
correctness tests passed **180/180**; solver-statistics serialization passed
**68/68** checks; the final output/sample/threshold audit passed **157/157**.
All **34 physical validation checks** met their original thresholds.

### Compile costs: first observed is not warmed

Build/compile includes parsing or authoring, instantiation and descriptor
compilation. Earlier cases can share already-compiled methods, so the first
observed column is **not** a guaranteed cold-compilation comparison.

| Case / backend | First wall (s) | First reported JIT (s) | First allocated bytes | Warm median (µs) | Warm median bytes |
|---|---:|---:|---:|---:|---:|
| RC / native | 1.620508 | 1.620036 | 397,655,688 | 53.33 | 17,400 |
| RLC / native | 0.007458 | 0.007328 | 315,312 | 61.04 | 21,856 |
| Lossy / compiled current law | 7.482542 | 7.480354 | 1,170,150,880 | 224.25 | 64,168 |
| Same lossy / primitive R\|\|C | 0.010583 | 0.010478 | 314,760 | 64.04 | 21,224 |
| Nonlinear capacitor / constitutive | 0.420761 | 0.419617 | 163,819,936 | 232.75 | 66,552 |
| Diode/diffusion / constitutive | 0.336920 | 0.336432 | 161,228,248 | 225.38 | 61,448 |

The first wall and JIT columns are separately reported, not subtracted to invent
an execution-only time. First-observed values for **all** analyses, not only
compilation, are in [`summary.csv`](../benchmark/results/circuits/summary.csv).

### Warmed analysis medians and allocations

Each cell is **wall time / allocated bytes**. AC covers 81 points; TD returns
385 samples. The periodic column uses the actual method in parentheses.

| Case / backend | DC (µs / B) | AC (µs / B) | TD (ms / B) | Periodic (ms / B) |
|---|---:|---:|---:|---:|
| RC / native | 34.42 / 3,864 | 68.83 / 68,768 | 4.584 / 7,876,296 | 0.05042 / 11,768 (exact linear) |
| RLC / native | 34.75 / 4,664 | 86.83 / 122,016 | 7.967 / 16,878,328 | 0.04821 / 16,008 (exact linear) |
| Lossy / compiled current law | 95.63 / 19,056 | 476.96 / 749,752 | 78.837 / 95,973,696 | 0.91042 / 565,392 (Newton HB) |
| Same lossy / primitive R\|\|C | 36.38 / 3,864 | 73.79 / 68,768 | 8.089 / 12,692,120 | 0.05546 / 11,768 (exact linear) |
| Nonlinear capacitor / constitutive | 102.83 / 19,312 | 526.71 / 749,816 | 130.793 / 158,765,232 | 3.81254 / 2,195,704 (Newton HB) |
| Diode/diffusion / constitutive | 184.04 / 58,464 | 535.92 / 752,552 | 228.364 / 191,781,552 | 5.80029 / 3,009,568 (Newton HB) |

The affine lossy pair has identical physics and agrees to **3.3913844e-15 V**
in TD, but the generic constitutive route is slower and allocates more in this
run than the optimized native primitive route. It has an additional branch
current unknown and uses Newton/collocation for periodic work instead of exact
linear harmonic solves. This comparison does not isolate law-evaluation cost,
nor imply that every circuit should use one backend.

Warmed median JIT was zero for these operations in this run; the raw fields
remain recorded rather than assuming future warmed calls never compile.
Diode TD had a separately computed median GC time of **0.010930292 s**.
GC incurred inside operations is included in wall time, not removed from the
reported measurement; per-field medians need not come from the same sample.

### Actual workload and solver statistics

These are properties of the first-observed validated results, not counts inferred
from requested step limits. Every realization requested and returned **81 AC
points** and **385 TD samples**. Five requested harmonics return six coefficients
including DC; seven return eight. Native storage ranks are numerical ranks of
descriptor `E`; constitutive ranks use the compiled independent-storage basis.
Neither is a reduced/POD model benchmark.

| Case / backend | Unknowns / storage rank | Accepted TD steps | TD refinements | DC iterations | Periodic method; requested H | HB iterations / collocation samples | Scaled HB residual / tolerance |
|---|---|---:|---:|---:|---|---|---|
| RC / native | 3 / 1 | 1,890 | — | — | Exact linear; 5 | — | — |
| RLC / native | 5 / 2 | 3,214 | — | — | Exact linear; 5 | — | — |
| Lossy / compiled current law | 4 / 1 | 3,426 | 0 | 1 | Newton HB; 5 | 1 / 41 | 3.2526065e-13 / 1.0001e-7 |
| Same lossy / primitive R\|\|C | 3 / 1 | 3,426 | — | — | Exact linear; 5 | — | — |
| Nonlinear capacitor / constitutive | 4 / 1 | 3,426 | 0 | 1 | Newton HB; 7 | 4 / 57 | 1.0857904e-13 / 1.0001e-7 |
| Diode/diffusion / constitutive | 4 / 1 | 3,426 | 0 | 3 | Newton HB; 7 | 3 / 57 | 3.3494455e-13 / 2.0001e-7 |

**— means missing/not applicable**, not zero: native TD does not expose a
refinement count, and exact linear solves do not expose Newton iterations or
collocation residuals. The explicit zero refinements above are actual reported
constitutive TD counts. [`solver_statistics.csv`](../benchmark/results/circuits/solver_statistics.csv)
stores literal `missing` plus method-specific explanations for unavailable
fields. Counts are obtained from properties/operation metadata, not model IDs.

### Actual physical validation errors

The complete per-check errors and unchanged thresholds are in
[`validation.csv`](../benchmark/results/circuits/validation.csv).

| Check | Actual error | Acceptance threshold |
|---|---:|---:|
| Native RC analytic startup | 1.07999471990472e-5 V | 2e-5 V |
| Native RLC analytic startup | 1.2639280506349104e-5 V | 2e-5 V |
| Lossy pair equality, maximum over DC/AC/TD/periodic | 3.391384395534658e-15 V | 1e-9 V |
| Maximum linear analytic AC error | 1.22614398128331e-16 V | 1e-10 V |
| Maximum nonlinear differential AC error | 2.7809732887839817e-17 V | 1e-9 V |
| Maximum scaled constitutive Jacobian error | 4.442511343151461e-12 relative | 2e-8 relative |
| Nonlinear capacitor settled TD/HB | 7.642965452331341e-7 V | 2e-5 V |
| Nonlinear capacitor harmonic refinement | 2.1431682992179013e-7 V | 2e-6 V |
| Nonlinear capacitor timestep refinement | 1.3174544223060192e-6 V | 3e-6 V |
| Diode settled TD/HB | 1.8237993146263953e-7 V | 2e-5 V |
| Diode harmonic refinement | 1.1407541578023483e-14 V | 2e-6 V |
| Diode timestep refinement | 1.967861952445471e-6 V | 3e-6 V |

## Run correctness only

From the repository root, with Julia 1.11 or newer:

```sh
OPENBLAS_NUM_THREADS=1 TMPDIR=test/fixtures \
  /Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia \
  --startup-file=no --compiled-modules=existing --project=. \
  -e 'include("test/cross_domain/circuit_benchmarks.jl")'
```

[`test/cross_domain/circuit_benchmarks.jl`](../test/cross_domain/circuit_benchmarks.jl)
includes only the fixture layer. It never runs timing repetitions or writes
benchmark result files. The root test runner is wired separately by its owner.
The helpers can also be called directly:

```julia
using CircuitDynamics
include("benchmark/circuit_fixtures.jl")
using .CircuitBenchmarkFixtures

fixtures = circuit_fixtures()
verified = validate_fixture(first(fixtures))
[(check.name, check.error, check.tolerance, check.units) for check in verified.checks]
```

## Reproduce the measured CPU run

The standalone process controls BLAS through its launch environment; the fixture
and measurement functions never change global numerical-library thread settings.
Choose an output directory and number of warmed samples:

```sh
OPENBLAS_NUM_THREADS=1 TMPDIR=test/fixtures \
  /Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia \
  --startup-file=no --compiled-modules=existing --project=. \
  benchmark/circuits.jl benchmark/results/circuits 5
```

The defaults are `benchmark/results/circuits` and five repetitions. Changing the
directory changes only output location. Programmatic callers can supply their
own `CircuitFixture`/`CircuitVariant`/`CircuitOperation` closures; measurement
contains no hardcoded case-name or circuit-type branches.

Build/compile includes fixture parsing or law authoring, model instantiation and
descriptor compilation. It excludes package loading and the shared frequency/
output-grid construction. DC is measured before AC
and HB, which reuse that operating point. TD includes initialization; periodic
timings include problem construction. Full independent validation and nonlinear
refinement solves occur outside measured regions.

### Recorded evidence

- `environment.toml`: Julia/package versions, CPU/OS/machine, Julia/BLAS threads
  and BLAS configuration, compiled-module mode, repetition/warmup counts, and
  measurement/source conventions.
- `workloads.toml`: exact parameters, frequency/output grids, backend names and
  explicit unavailable-method reasons.
- `samples.csv`: separate `first_observed` and every `warmed` sample, including
  wall seconds, allocated bytes, GC seconds, Julia-reported JIT compile seconds
  and recompile seconds.
- `summary.csv`: first-observed wall/allocation/JIT values separately from warmed
  medians. Even repetition counts average the two central values.
- `validation.csv`: measured error, actual tolerance and units for every check.
- `solver_statistics.csv`: descriptor unknowns, labelled independent-storage
  rank, requested/returned AC/TD/periodic counts, actual TD steps/refinements,
  DC/HB iterations, HB residual/tolerance/collocation count and explanations
  for missing/not-applicable fields.

The first observed call is **not guaranteed cold-package compilation**:
earlier cases may share compiled methods, and packages may already have caches.
Its wall time includes any JIT observed in that call; JIT is reported separately,
not subtracted to invent an execution-only result. After that call, one untimed
warmup is followed by the requested raw warmed samples. `GC.gc()` and result
validation are outside each timed region; GC inside an operation is still
recorded. Warmed calls can also compile, and their raw JIT fields retain that fact.
