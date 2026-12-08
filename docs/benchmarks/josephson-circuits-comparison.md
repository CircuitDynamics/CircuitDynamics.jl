# CircuitDynamics / JosephsonCircuits comparison harness

Measured on **2026-12-06** using the latest committed solver snapshot at the
start of this run, **`900e5c89e0f59aa9499891cf47fd384c853314c0`**. This includes
the merged wave-1/wave-2 improvements and subsequent main changes; it is not the
older dense LTspice baseline. The `josephson_circuits` branch integrates that
snapshot and keeps simulator-source changes separate from the benchmark.

These are **provisional shared-machine measurements**, not an idle-machine
performance certification. Other CPU-intensive Julia and LTspice jobs were
active. Pin and revalidate any newer solver revision before comparing it.

The harness lives in
[`benchmark/josephson_circuits/`](../../benchmark/josephson_circuits/).
It changes neither simulator's equations or solver implementation.

## Measured performance

Apple M1 Max, 32 GiB RAM, macOS 26.4, Julia **1.11.1**, CircuitDynamics **0.1.0** at
the pinned commit, JosephsonCircuits **0.5.4**. Each worker used one Julia, BLAS
and FFTW thread. AC workloads request the complete two-port S matrix at **nine
frequencies from 1 to 8 GHz**; HB workloads use a **5 GHz** fundamental.

Warm values below are medians of five fresh preparation-plus-analysis
observations at the fastest accepted control setting in the tested sweep.
Cold wall time is a separate single-analysis process, including benchmark
adapter compilation, package loading, audit and serialization. It is not a
pure package-load or solver-kernel timer.

| Workload | CircuitDynamics warm (ms) | JC warm (ms) | Warm median comparison | SC cold wall (s) | JC cold wall (s) |
|---|---:|---:|---|---:|---:|
| LC ladder, 8 cells, AC | 0.229 | 0.527 | SC 2.30x faster | 12.43 | 16.05 |
| LC ladder, 32 cells, AC | 1.148 | 0.204 | JC 5.62x faster | 9.89 | 14.85 |
| LC ladder, 128 cells, AC | 1.983 | 0.838 | JC 2.37x faster | 11.72 | 16.28 |
| RLC ladder, 32 cells, AC | 0.709 | 0.269 | JC 2.64x faster | 9.80 | 14.34 |
| RLC ladder, 128 cells, AC | 2.916 | 1.088 | JC 2.68x faster | 10.41 | 14.63 |
| Single JJ, DC | 0.144 | 0.084 | JC 1.72x faster | 11.95 | 12.42 |
| Single JJ, HB H=7 | 0.804 | 0.228 | JC 3.53x faster | 14.51 | 14.14 |
| Single JJ, HB H=15 | 1.695 | 0.466 | JC 3.64x faster | 18.16 | 21.25 |
| JJ ladder, 4 cells, HB H=7 | 2.510 | 0.464 | JC 5.41x faster | 15.57 | 14.25 |
| JJ ladder, 16 cells, HB H=7 | 7.951 | 1.039 | JC 7.65x faster | 18.49 | 20.71 |
| JJ ladder, 64 cells, HB H=7 | 21.072 | 2.712 | JC 7.77x faster | 16.27 | 14.75 |
| JJ ladder, 64 cells, HB H=15 | 52.390 | 10.336 | JC 5.07x faster | 14.37 | 12.44 |

All **12 comparisons** passed the shared output budget, physical audits,
reference confidence checks and selected cold-result accuracy checks. The
run completed **100 worker processes**: 52 warm candidates, 24 cold processes
and 24 higher-harmonic reference solves, totaling 412 requested analyses.
There were no failed or warned worker results.

### Interpretation and variability

**JosephsonCircuits is ahead on these warmed JJ/HB workloads.** The four JJ
ladder cases show approximately 5-8x lower warm medians. Their five-sample ranges
do not overlap, unlike several small cases. For example:

- 64 JJ, H=7: SC **19.73-21.57 ms**, JC **2.40-4.14 ms**.
- 64 JJ, H=15: SC **48.10-59.18 ms**, JC **9.88-12.04 ms**.

Do not generalize the 8-cell LC median exception into a CircuitDynamics speed advantage:
its SC **0.196-0.491 ms** and JC **0.194-0.768 ms** ranges overlap substantially.
Some small-case coefficients of variation exceed 0.5, and one exceeds 1.
These five-sample observations are descriptive, not statistical confidence
intervals or CI performance thresholds.

The result also exposes an allocation gap. At 64 JJ/H15 the warm
preparation-plus-solve allocation traffic is **88.21 MB for SC versus 19.33 MB
for JC**; at 16 JJ/H7 it is **13.87 MB versus 1.40 MB** (decimal MB, not peak RSS).
The CSV splits preparation and public solve costs. Their separately calculated
medians need not add to the median total.

This is **same-budget accuracy**, not identical measured error. On 64 JJ/H15,
the selected normalized errors are **0.000154 for SC and 0.123 for JC**,
both below the acceptance limit of 1. SC is substantially more accurate there.
Tolerances, FFT padding, coordinate choices and library-internal result
construction differ. SC uses its default twofold HB oversampling and a sparse
stored final Jacobian; JC uses its default minimal transform. Both pass the
independent physical/refinement checks. The tested SC solver is direct for the
smaller JJ cases and Krylov for the 64-cell cases. These are public API workload
comparisons, not identical-algorithm or pure factorization/FFT benchmarks.
Sampling, cache-reuse and alternative solver policies were not swept.

CSV tolerance columns identify the harness sweep level, not an equivalent
cross-library residual bound. The SC adapter passes that level times `0.01`
to its normalized Newton controls (with a further ampere conversion for DC);
JC receives it as `ftol`. Exact controls are in each worker's metadata.
Acceptance always uses the independently checked physical outputs.

### Saved results

The generated outputs are ignored by git and persist locally:

- [Full CSV](../benchmark/results/josephson_circuits/performance-900e5c8/report.csv)
- [Self-contained HTML and timing plot](../benchmark/results/josephson_circuits/performance-900e5c8/report.html)
- [All candidates and controls](../benchmark/results/josephson_circuits/performance-900e5c8/candidates.csv)
- [Selected-sample variability](../benchmark/results/josephson_circuits/performance-900e5c8/variability.csv)
- [Source, environment and harness provenance](../benchmark/results/josephson_circuits/performance-900e5c8/manifest.toml)

To regenerate all 12 comparisons from a checkout containing the pinned solver
and this harness, use a new output directory (or omit `--output`):

```sh
JULIA=/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia
OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 --project=. \
    benchmark/josephson_circuits/run.jl --benchmark --expected-revision 900e5c8 \
    --cases lc_ladder_n8,lc_ladder_n32,lc_ladder_n128,rlc_ladder_n32,rlc_ladder_n128,single_jj_dc,single_jj_hb_h7,single_jj_hb_h15,jj_ladder_n4_h7,jj_ladder_n16_h7,jj_ladder_n64_h7,jj_ladder_n64_h15 \
    --allow-large --repetitions 5 --tolerances 1e-8,1e-10,1e-12 --timeout 240 \
    --output benchmark/results/josephson_circuits/rerun-900e5c8
```

## Workloads and scope

The shared physical case registry is lowered independently to both public APIs.
It contains 21 cases: eight AC ladders, one DC resonator, three resonator HB
truncations, and nine size/harmonic combinations of the JJ ladder.

| Workload | CircuitDynamics | JosephsonCircuits 0.5.4 |
|---|---|---|
| Terminated linear RLC / LC ladder AC sweep | `netlist_network`, full two-port S | `hblinsolve`, full two-port S |
| DC-biased RCSJ resonator | Nonlinear DC | `hbnlsolve`, DC-only |
| Pumped RCSJ resonator operating point | General circuit HB | `hbnlsolve`, pump-only |
| Series-JJ ladder, size and harmonic scaling | General circuit HB | `hbnlsolve`, pump-only |

The resonator is a physical Josephson circuit, not a fitted gain constant.
Its pump solution is a useful JPA-like workload, **not a comparison of amplifier
gain, frequency conversion, quantum efficiency or noise**. Pumped small-signal
and noise analyses need their own matched output and normalization contracts.
The ladder is a controlled scaling fixture, not a certified phase-matched KTWPA.

In particular, JosephsonCircuits `hbsolve` combines a nonlinear pump solve with
a linearized signal sweep. Timing that combined API against a pump-only CircuitDynamics
solve would be misleading. This harness uses `hbnlsolve` for the pump comparison
and disables unrequested quantum/noise outputs in linear sweeps.

The isolated comparison environment pins JosephsonCircuits to **0.5.4**.
That release has no native public TD solver; development `main` has newer
interfaces and TD support. This implementation does not mix those versions or
claim a transient comparison.

## Running

Run from the checkout containing this branch. Use the same Julia executable for
both backends; on the development machine it is:

```sh
JULIA=/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia

# Resolve only the isolated JosephsonCircuits environment.
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/setup.jl

# List physical cases without loading either simulator.
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl --list

# Correctness validation only: no warm/cold benchmark or performance ratios.
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl --smoke
```

CircuitDynamics runs from this checkout's root project, while JosephsonCircuits runs
from its own project. They are never imported together in a measurement worker.
Both workers receive explicit Julia, BLAS and FFTW thread counts; startup files
and the user's default Julia package environment are excluded.
The root project must already be instantiated by the package's normal workflow.

For a different pinned solver revision or a smaller case selection, run:

```sh
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl \
    --benchmark --expected-revision "$(git rev-parse HEAD)" \
    --cases lc_ladder_n8,rlc_ladder_n8,single_jj_dc,single_jj_hb_h7,jj_ladder_n16_h7 \
    --repetitions 5 --tolerances 1e-8,1e-10,1e-12 --timeout 180 \
    --output benchmark/results/josephson_circuits/final
```

Select additional registry names from `--list`. Cases above 32 cells
require an additional `--allow-large`; they are not launched implicitly.
An existing nonempty output directory is never overwritten.
The benchmark refuses an expected revision that differs from the actual
solver/model/helper sources. It also checks for code changes during the run.
No command automatically checks out or merges the shared `main` branch.

## Electrical and Fourier conventions

Physical loads, capacitances, junction resistance and source currents are the
same on both sides. A JosephsonCircuits port declaration is a marker, not an
additional load. Its exactly-one port resistor rule is respected; the single
RCSJ shunt is not duplicated as another termination.

- CircuitDynamics analysis frequencies are Hz; JosephsonCircuits receives rad/s.
- Both junction models use the same reduced flux quantum and
  `Ic = phi_bar / Lj`.
- Junction phase is a dimensionless angle in radians, not a voltage proxy.
- Nonzero HB coefficients are **half peak**. A current `Ipeak*cos(ωt)` is
  passed as `current=Ipeak/2`; DC current is not halved.
- Voltage coefficients obey `Vh = im*h*ω*phi_bar*phase_h`.
- AC comparisons use complex same-frequency S entries. Converted-frequency
  photon-flux S entries are not silently compared to ordinary power waves.
- Actual retained modes and transform sampling are recorded by the adapters.
  A shared integer labelled “harmonics” alone is not proof of equal truncation.

## Accuracy and reference confidence

Every probe has a physical absolute floor. The default relative output budget
is `1e-4`, independently of either library's Newton tolerance. An error is:

```text
max(abs(actual - reference) / (probe_atol + output_reltol*abs(reference)))
```

AC and DC use package-independent circuit references. HB uses two separately
audited backends, tightened controls, and two larger harmonic truncations
(`2H+1` and `2H+3`). Four times each coarse/fine difference and cross-backend
fine agreement must each fit within 10% of the output budget. This is an
**empirical convergence check, not a rigorous error bound or analytic HB truth**.

HB checks both complex coefficients and reconstructed real waveforms on a
common grid. The refined reference's higher harmonics are included in the
waveform, so projecting away a significant truncation tail cannot manufacture
agreement. Physical audits additionally check the constitutive circuit laws.

Each backend's fastest candidate meeting the **same output budget** is selected.
This is **budget-matched accuracy**, not a claim that the two measured errors
are equal. Both normalized errors and actual solver controls remain in the CSV.
No speed ratio is emitted for failed, warned, timed-out, physically invalid,
unconverged-reference or validation-only cases.

Coarse truncations can legitimately fail: for example, the pinned JC single-JJ
H3 solve fails the independent KCL audit at the chosen drive. The harness keeps
that failure visible rather than loosening the audit to obtain a timing ratio.
Direct linear AC controls are not presented as a nonlinear tolerance sweep.

## Timing and provenance

The primary warmed observation includes **fresh preparation + public analysis
API + output extraction**. No already-converged pump, state or factorization
is reused between observations. Preparation and solve portions are also
reported separately. The public Josephson API can perform additional parsing
inside its solve portion; the primary total avoids comparing that against a
CircuitDynamics solve with its compilation cost hidden.

A warm worker performs a first call, one warmup, then the requested observations.
A cold worker performs **exactly one** requested analysis and has no warm samples.
Cold external wall time includes startup, package loading, the analysis,
independent audit, provenance collection and serialization. Package-load,
preparation and solve scopes are separately recorded. Warm worker wall time is
not labelled cold latency. Allocated bytes mean allocation traffic, not peak RSS.

The run produces:

- `report.csv` and a self-contained `report.html` with verified timing bars;
- all candidate errors, controls and failure/log paths in `candidates.csv`;
- source revision, harness hashes, environment hashes and settings in
  `manifest.toml`;
- per-case physical descriptions, references, audits, raw complex outputs,
  worker observations and logs.

Warnings are forwarded to stderr and invalidate the observation. This matters
because the pinned Josephson nonlinear solver can warn and return a value on
iteration exhaustion. Errors are preserved, not converted into zero timings.

## Validation

```sh
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/test_protocol.jl
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/test_worker.jl
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/test_runner.jl
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/test_adapters.jl

# The default adapter command tests SC only. Test JC in its isolated project.
JOSEPHSON_BENCHMARK_BACKEND=josephson \
"$JULIA" --startup-file=no --threads=1 \
    --project=benchmark/josephson_circuits/josephson_env \
    benchmark/josephson_circuits/test_adapters.jl

# Opt in to extended and largest correctness checks, separately for each backend.
JOSEPHSON_BENCHMARK_BACKEND=scikitrf \
JOSEPHSON_BENCHMARK_EXTENDED=true JOSEPHSON_BENCHMARK_LARGEST=true \
"$JULIA" --startup-file=no --threads=1 --project=. \
    benchmark/josephson_circuits/test_adapters.jl

JOSEPHSON_BENCHMARK_BACKEND=josephson \
JOSEPHSON_BENCHMARK_EXTENDED=true JOSEPHSON_BENCHMARK_LARGEST=true \
"$JULIA" --startup-file=no --threads=1 \
    --project=benchmark/josephson_circuits/josephson_env \
    benchmark/josephson_circuits/test_adapters.jl
```

The extended checks cover additional fixtures and refinements, not a blind
claim that every registry entry satisfies every budget. Adapter validation uses
separate backend processes/environments. The harness is
optional benchmark tooling and does not add JosephsonCircuits to CircuitDynamics's
runtime dependencies or require it for the ordinary package test suite.

## Official API sources

- [JosephsonCircuits stable documentation](https://josephsoncircuits.org/stable/)
- [Pinned public solve APIs](https://github.com/kpobrien/JosephsonCircuits.jl/blob/v0.5.4/src/hbsolve.jl)
- [Tagged JPA, source-convention and ladder examples](https://github.com/kpobrien/JosephsonCircuits.jl/blob/v0.5.4/docs/src/index.md)
- [Development conventions, including frequency-converted wave normalization](https://github.com/kpobrien/JosephsonCircuits.jl/blob/main/docs/src/conventions.md)
