# Performance measurements: record

This file records the measurements behind the
[Performance](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/performance/)
page of the manual, with their method and the commands that reproduce them.
The accuracy-matched LTspice comparison has its own record,
[`ltspice-parity.md`](ltspice-parity.md).

## Environment

Apple M1 Max (10 cores), macOS (arm64), Julia 1.11.1, `OPENBLAS_NUM_THREADS=1`
and one Julia thread unless thread counts are given. Python comparisons use
Python 3.12.7, NumPy 2.5.5, SciPy 1.18.1 and scikit-rf 2.3.0 (pinned checkout
`6905f71971bddc4a28978b273cbdae44ebc6fbdb`). The machine was not dedicated
to benchmarking; ratios are more reliable than absolute times. Warm times are
medians of repeated calls after a warm-up call in the same process.

Measurements were recorded on 2026-12-06 unless marked otherwise. Sections
marked *re-measured 2026-12-07* were repeated with the current transient
output path (demand-driven outputs and dense-output projection).

## AC sweep: CircuitDynamics.jl, scikit-rf and LTspice

Workload: the S21 sweep of an N-section LC ladder (100 nH series, 40 pF shunt,
50 Ω image impedance) between 50 Ω source and load, 351 log-spaced points
from 100 kHz to 316 MHz. Each tool reports S21 = 2 V(out)/V(source).

- **CircuitDynamics.jl:** the SPICE deck through `run_netlist` (parse,
  compile, full `.ac` sweep), warm, median of 7 runs.
- **scikit-rf:** the ladder built from `DefinedGammaZ0` media and cascaded
  with `**`, median of 7 runs after a warm-up.
- **LTspice:** `LTspice -b` on the same deck. *Process* includes start-up,
  reading the deck and writing the `.raw` file; *logged* is the simulator's
  "Total elapsed time" (1 ms resolution).

| Sections | CircuitDynamics.jl | scikit-rf | LTspice (process) | LTspice (logged) |
|---:|---:|---:|---:|---:|
| 10 | 2.19 ms | 1.03 ms | 69 ms | 2 ms |
| 100 | 5.91 ms | 6.97 ms | 82 ms | 14 ms |
| 1000 | 48.1 ms | 66.5 ms | 212 ms | 143 ms |

The first `run_netlist` call in a fresh process took 0.17 s for the
10-section deck. CircuitDynamics.jl agrees with scikit-rf to 4.3·10⁻¹¹
(maximum |ΔS21| at 1000 sections). LTspice differs from scikit-rf by up to
1.0·10⁻³, 1.0·10⁻² and 4.1·10⁻² (10, 100 and 1000 sections), concentrated near
the 159 MHz cutoff; this is consistent with the default series resistance of
LTspice inductors (see [`ltspice-parity.md`](ltspice-parity.md), "Accuracy
observations").

```sh
.venv/bin/python benchmark/three_way/bench.py --sizes 10 100 1000 --reps 7
```

Results: `benchmark/three_way/results.json`.

## LC ladder transient sweep

The same ladder driven by a 0–1 V pulse with 5 ns edges, `.tran 1n 5u 0 1n`,
run identically by both tools; warm `run_netlist` (parse, compile, transient)
against LTspice's logged time, 1–5 runs per size. This comparison is at equal
`.tran` settings, not at matched accuracy, and was recorded before the current
transient output path; it is superseded by the matched-accuracy comparison in
[`ltspice-parity.md`](ltspice-parity.md). The waveforms differ by up to
0.06 V because LTspice adds series resistance to its inductors by default.

| Sections | CircuitDynamics.jl (s) | LTspice logged (s) | Ratio |
|---:|---:|---:|---:|
| 100 | 0.175 | 0.545 | 3.1× |
| 1000 | 1.10 | 6.79 | 6.2× |
| 10000 | 14.0 | 93.5 | 6.7× |
| 20000 | 33.0 | 230 | 7.0× |
| 50000 | 93.1 | 698 | 7.5× |

```sh
.venv/bin/python benchmark/three_way/transient.py --sections 1000 --reps 5 --julia julia
sh benchmark/three_way/transient_sweep.sh                     # all sizes
.venv/bin/python benchmark/three_way/plot_transient.py         # writes docs/src/assets/transient_sweep.png
```

Results: `benchmark/three_way/transient_results_*.json`.

## RF network kernels against scikit-rf

Each workload has 100000 frequency points and two ports, `complex128` and
`ComplexF64`. Identical formulas construct the S data; Python stores
frequency-first C-contiguous arrays and Julia port-first column-major arrays.

| Operation | Python median | Julia median | Python / Julia |
|---|---:|---:|---:|
| Two-port Redheffer cascade | 4.017 ms | 1.294 ms | 3.10× |
| Network-object cascade | 4.463 ms | 3.074 ms | 1.45× |
| S to Z, real 50 Ω references | 424.835 ms | 31.334 ms | 13.56× |

Method: three warm-up evaluations, then 15 timed samples (median). Imports,
compilation, input construction and output validation are excluded; returned
arrays and all work inside each API are included. Python and Julia run
sequentially with one BLAS/OpenMP thread. The scikit-rf baseline is its direct
`cascade_2port_s`. scikit-rf regularizes near-singular S-to-Z conversions;
CircuitDynamics.jl raises an error instead, and the inputs are well
conditioned. The preallocated `cascade!` took 1.388 ms and allocates nothing.

A circuit-level comparison (component construction and composition,
100000 frequencies):

| End-to-end frequency sweep | Python median | Julia median | Speedup |
|---|---:|---:|---:|
| Construct R, L, C networks and cascade all three | 23.280 ms | 15.367 ms | 1.52x |
| Combined RLC branch, returning the full two-port network | 3.685 ms | 2.930 ms | 1.26x |

`benchmark/parity.jl` makes 66 comparisons against the pinned scikit-rf
checkout (S/Z/Y conversions, renormalization, cascades with matched and
mismatched references, chain scattering, internal connections, 2- and 3-port
Touchstone ordering, and reading Julia-written Touchstone files in Python).

```sh
git clone https://github.com/scikit-rf/scikit-rf.git upstream/scikit-rf
git -C upstream/scikit-rf checkout 6905f71971bddc4a28978b273cbdae44ebc6fbdb
python3 -m venv .venv
.venv/bin/python -m pip install -e upstream/scikit-rf
.venv/bin/python benchmark/reference.py --count 100000 --repeats 15
julia --startup-file=no --project=. benchmark/parity.jl
.venv/bin/python benchmark/reference.py --verify-touchstone
julia --startup-file=no --project=. benchmark/run.jl 100000 15
.venv/bin/python benchmark/report.py --min-speedup 1.1
```

Run these sequentially. Results are written to `benchmark/results/`, which is
not version-controlled; `report.py` checks that workload counts and repeats
agree before comparing.

## Scaling of sparse linear analyses

`benchmark/scaling.jl` (generators in `benchmark/scaling_circuits.jl`: RC
ladder, 50 Ω RLC line, diode ladder, diode bridges, nonlinear-capacitor
ladder, 2-D RC power grid, coupled resonator chain), medians of warm runs:

| RC ladder (10 Ω / 1 nF) | Unknowns | Time |
|---|---:|---:|
| `compile_netlist` | 1002 | 0.34 ms |
| `solve_dc` | 1002 | 0.65 ms |
| `solve_ac`, 100 points | 1002 | 34 ms |
| `compile_netlist` | 10002 | 4.5–5.5 ms |
| `solve_ac`, 100 points | 10002 | 0.40–0.43 s |
| `compile_netlist` / DC / AC (100 points) | 100002 | 94 ms / 0.12 s / 4.5 s |

Fitted exponents ``t \propto n^p`` (sizes with t ≥ 1 ms up to 10⁵ unknowns):

| Circuit | Compile | DC | AC | Linear TD |
|---|---:|---:|---:|---:|
| RC ladder | 1.32 | 1.18 | 1.03 | 1.02 |
| RLC line | 1.18 | 1.08 | 1.04 | 0.99 |
| 2-D RC mesh | 1.16 | 1.20 | 1.21 | 1.00 |
| Resonator chain | 1.25 | 1.13 | 1.04 | 1.02 |

The super-linear compile exponent comes from hashing and allocation; 2-D mesh
AC and DC grow with sparse-LU fill-in. Threaded AC (10⁴ unknowns, 100 points,
results identical bit for bit):

| Threads | RC ladder | 2-D mesh |
|---:|---:|---:|
| 1 | 0.42 s | 1.60 s |
| 4 | 0.18 s (2.4×) | 0.69 s (2.3×) |
| 8 | 0.11 s (3.8×) | 0.52 s (3.1×) |

Independent sources are stored as dense stamp vectors, so circuits with
thousands of sources use O(unknowns × sources) memory at compile time.

## Nonlinear transient (re-measured 2026-12-07)

Diode ladder (10 Ω / 1 nF sections, catalog diode at every node), 100 ns of a
100 MHz sine, 51 outputs, adaptive trapezoidal rule; `err_tight` is the
maximum state error against a `reltol=1e-6` run
(`julia [-t 4] --project=. benchmark/scaling.jl --td-report`; host load
average about 8):

| Unknowns | `jacobian_reuse=:never` | `:auto` | `:auto`, 4 threads | Steps | Newton iterations (never / auto) | err_tight (never / auto) |
|---:|---:|---:|---:|---:|---|---|
| 402 | 14.8 ms | 14.7–15.2 ms | 27.7 ms | 79 / 80 | 203 / 248 | 2.7·10⁻³ / 2.9·10⁻³ |
| 4002 | 144–149 ms | 145–154 ms | 157 ms | 79 / 80 | 203 / 248 | 2.7·10⁻³ / 2.9·10⁻³ |
| 40002 | 1.52–1.61 s | 1.51–1.52 s | 1.31 s | 79 / 80 | 203 / 248 | 2.7·10⁻³ / 2.9·10⁻³ |

Threaded device evaluation starts at 1024 devices and threaded output samples
at 2048 unknowns; below these sizes the threaded run only adds task overhead.
Jacobian reuse pays off when factorization dominates. On a 2-D diode mesh
(20 ns, 51 outputs; recorded 2026-12-06):

| Unknowns | `:never` | `:auto` | `:auto`, 4 threads | Error (both) |
|---:|---:|---:|---:|---:|
| 5002 | 338 ms | 278 ms | 198 ms | 1.1·10⁻³ |
| 20002 | 2.60 s | 1.94 s | 1.31 s | 5.8·10⁻⁴ |

**Parameter sweeps** (re-measured 2026-12-07): 32 points of compile, DC and
transient on the 402-unknown ladder, `julia -t 4 benchmark/scaling.jl
--sweep-report`: serial 0.781 s, 4 threads 0.275 s (2.85×).

## Harmonic balance

RC ladder with a catalog diode per node, ``H = 15``, 64 samples: about 0.02 s
at 402 unknowns (4 Newton and 6 GMRES iterations); one matrix-free `J*v`
about 0.2 ms with no allocation; the stored sparse Jacobian has 4.3·10⁵
nonzeros (about 5 MB, against 1.24 GB dense). One thread → four threads:

| Unknowns | residual + device Jacobians | 15 preconditioner factorizations | full solve |
|---:|---:|---:|---:|
| 402 | 1.19 → 0.50 ms | 0.56 → 0.27 ms | 22 → 16 ms |
| 4 002 | 12.5 → 4.9 ms | 5.8 → 2.4 ms | 294 → 241 ms |

## Model reduction

**PRIMA on an RC mesh** (`benchmark/prima_mesh.jl`): 316×316 RC mesh
(1 Ω, 0.1 pF per node, 99864 unknowns, 298945 elements), four ports driven by
pulse sources through 10 Ω, six probes. Times for the full model are for the
`compile_td` descriptor integrator and the linear MNA engine as recorded on
2026-12-06.

| Quantity | Value |
|---|---:|
| `compile_netlist` | 0.27 s |
| `reduce_linear` (PRIMA, rtol 1e-3, 2 GHz, 16 validation points) | 12.3 s, order 32 (2 rounds, 1 snapshot) |
| Max AC error, 11 off-grid frequencies, all probes | 1.0e-7 relative |
| Passivity | structure and sampled PR test pass |
| TD 386 trapezoidal steps, full sparse descriptor (`compile_td`, UMFPACK, factor reuse) | 3.14 s |
| TD same grid, reduced | 2.2 ms (1444×) |
| TD linear MNA solver (KLU, all element currents) | 6.9 s (3163×) |
| Max waveform mismatch per probe | 1.2e-4 relative |

The reduction costs about four full transient runs (dominated by 17 exact
complex validation factorizations).

**Network port reduction** (`examples/experiments/network_reduction.jl`,
`benchmark/reduction.jl`): 64-resonator array, 64 × 64 × 81 → 2 × 2 × 81,
warm seven-sample minimum, median and maximum (seconds):

| Operation | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Sampled matched compilation | 0.000966 | 0.001090 | 0.002684 |
| Circuit topology snapshot | 0.000284 | 0.000294 | 0.000410 |
| Full 64-column sweep | 0.063407 | 0.073091 | 0.096135 |
| Compiled 2-column sweep | 0.027109 | 0.031664 | 0.043411 |
| 100 full cached responses, selecting two outputs | 0.033738 | 0.042406 | 0.048112 |
| 100 reduced cached responses | 0.000439 | 0.000486 | 0.000878 |

Owned sampled storage: 5392239 → 8655 bytes.

**Output selection** (`benchmark/output_selection.jl`; transient times recorded
on 2026-12-06):

| Case | Selection | Unknowns | Engine | Full → optimized | Speedup | Difference on selection |
|---|---|---:|---|---:|---:|---|
| 1000-stage buffered diode chain (VCVS + RC + diode per stage), `:exact` | `o10` | 3002 → 32 | fixed-step TD (301 samples) | 0.303 s → 3.0 ms | 102× | 2.7e-9 rel. (Newton tolerance; 3e-14 with tight Newton tolerances) |
| same | `o10` | 3002 → 32 | adaptive TD | 0.215 s → 1.6 ms | 137× | within integration tolerance |
| same, `solve_transient(...; save=["V(o10)"], optimize=:exact)` end to end | `o10` | 3002 → 32 | adaptive TD incl. optimization | 0.213 s → 6.3 ms | 34× | within integration tolerance |
| same | `o10` | 3002 → 32 | DC | 0.9 ms → 0.02 ms | 44× | |
| 60×60 resistive grid, 59 capacitive taps, `:exact` (2269 nodes condensed) | 2 nodes | 3602 → 1331 | general engine, adaptive TD | 0.226 s → 0.175 s | 1.3× | |
| same | 2 nodes | 3602 → 1331 | linear engine TD | 0.046 s → 0.042 s | 1.1× | 5.8e-13 rel. |
| 150×150 RC mesh, `:reduced` (rtol 1e-3, 2 GHz; one 3-port block, order 24, passive) | 2 nodes | 22 502 → 28 | fixed-step / adaptive TD vs full linear engine (201 samples) | 0.522 s → 2.6 ms | 204× | AC 1.1e-9 rel.; TD 1.0e-4 (integrator difference included) |
| same, `solve_transient(...; optimize=:reduced, bandwidth=2e9)` end to end, 4001 samples | 2 nodes | 22 502 → 28 | reduction + reduced TD vs full linear engine | 5.38 s → 1.68 s | 3.2× | |

Optimization itself took 0.06 s (chain), 0.18 s (grid) and 2.8 s (mesh,
dominated by the exact PRIMA validation factorizations).

**Partitioned refactorization** (`benchmark/latency_mor.jl`), values changing
in one corner only, `partition=:domains`:

| Matrix | Monolithic KLU refactor | Partitioned | Speedup | Blocks / border |
|---|---:|---:|---:|---:|
| line, n = 20 000 (`domain_size` 1000) | 738 µs | 349 µs | 2.1× | 35 / 34 |
| line, n = 200 000 | 9.12 ms | 3.28 ms | 2.8× | 335 / 334 |
| mesh 100×100 (`domain_size` 1024) | 9.50 ms | 4.18 ms | 2.3× | 14 / 428 |
| mesh 200×200 | 88.4 ms | 38.6 ms | 2.3× | 62 / 2 031 |

Full sparse TD (`compile_td(…; mode=TD())`, 101 samples) of a 60×60 RC mesh
with diodes in one 4×4 corner: default 898 ms; `bypass=true` 868 ms
(4914 instead of 13696 kernel calls, maximum deviation 4·10⁻¹³ V);
`partition=:domains` 726 ms; both 723 ms (1.24×). Nonlinear TD of a 4000-node
diode ladder with `with_linear_solve_options(partition=:domains,
domain_size=512)`: identical results but 476 ms instead of 323 ms, because
every block changes in every Newton iteration.

**Reduced TD with local error control**: a 200-section RC line reduced to
order 21 (41 samples 5 ms apart, 0.1 ms pulse edges, error against a 2 µs
fixed-step reference):

| Run | Steps | Rejected | Max error (V) |
|---|---:|---:|---:|
| fixed, on the samples | 79 | 0 | 3.4e-1 |
| fixed, `maxstep = 0.5 ms` | 429 | 0 | 1.9e-3 |
| fixed, `maxstep = 50 µs` | 4 029 | 0 | 2.7e-6 |
| `adaptive=true, reltol=1e-3` | 124 | 6 | 2.3e-4 |
| `adaptive=true, reltol=1e-4` | 210 | 8 | 5.6e-5 |

**Nonlinear sections** (`examples/nonlinear_section_line.jl`; 48-cell
kinetic-inductance section trained on short lines, validated on a held-out
288-cell line; median of three warm runs):

| Model | Flux coordinates | Nonlinear branches per evaluation | Median solve | Allocated traffic | Held-out error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full sparse | 289 | 288 | 4.041 s | 10,798.986 MiB | reference |
| POD | 73 | 288 | 5.454 s | 13,852.792 MiB | 0.01777% |
| POD + ECSW | 73 | 144 | 3.597 s | 11,380.356 MiB | 0.08523% |

**Repeated subcircuits** (`benchmark/latency_mor.jl`): 32-stage varactor-loaded
R–L–C cell trained on a 2-cell circuit, held-out 16-cell line (1539 unknowns),
601 samples over 30 ns, `maxstep = 25 ps`:

| Model | Unknowns | Device evaluations | Solve | vs full (same integrator) | Max held-out error (peak-relative, 5 junctions) |
|---|---:|---:|---:|---:|---:|
| Full order (identity) | 1 539 | 5.45 M | 0.613 s | 1× | reference |
| POD (all devices) | 275 | 5.23 M | 0.854 s | 0.72× | 0.20 % |
| POD + ECSW (12 of 31 devices) | 275 | 2.12 M | 0.401 s | 1.53× | 0.18 % |

## User-defined components

Ratios to the same circuit written with primitive cards (medians of
interleaved a–b–b–a samples; `benchmark/user_component_parity.jl`, gated by
`test/performance/user_component_parity.jl` within 1.10× for evaluation, DC,
AC and TD and 1.25× for compilation):

| Component | TD | Compile (2k / 20k sections) |
|---|---:|---:|
| catalog `electrical.capacitor` (RC ladder) | 1.00 | 1.2 / 1.2–1.35 |
| `@device UserCap` (RC ladder) | 0.95–1.0 | 1.2 / 1.2–1.4 |
| `@device LCSection` (LC ladder) | 0.90–0.93 | — |
| `LinearStateSpaceBlock` LC ladder against an equal-size primitive ladder | 0.82–0.96 | — |
| user `@device` diode against `spice.diode`, `evaluate!` | 0.96–1.07 | — |

## Start-up latency

The current first-run latency of SPICE decks is in the cold-start table of
[`ltspice-parity.md`](ltspice-parity.md) (`using CircuitDynamics` 1.4–1.5 s;
first run of a covered small deck 0.08–0.5 s). `app/latency.jl` (ten first
linear and diode results in a fresh process) takes 0.19–0.25 s after
`using`. Whole worked examples in a fresh process, including `using`
(`time julia examples/<name>.jl`):

| Example | Time |
|---|---:|
| `cmos_ring_oscillator` | 5.1–6.0 s |
| `bjt_amplifier` | 2.7–3.3 s |
| `diode_mixer_hb` | 3.0–3.3 s |
| `prima_rc_mesh` | 3.4–3.6 s |
| `memristor_device` (user `@device`, compiled on first use) | 5.9–6.2 s |
| `vector_fit_touchstone` | 2.2–2.5 s |

Precompilation (`Base.compilecache`) takes about two minutes. The
PrecompileTools workloads (`src/core/precompile.jl`, plus the decks of
`src/core/precompile_decks.jl`) cover parse → compile → DC/AC/TD/HB on linear,
diode and nonlinear-capacitor circuits, a SPICE deck with MOS, BJT and diode
models, two-tone HB with an S-parameter block and a vector-fitted block, PRIMA
reduction and threaded sweeps. Each workload is guarded so that a failure
never breaks loading; `test/examples/worked_examples.jl` runs them unguarded.
`LocalPreferences.toml` with `[CircuitDynamics] precompile_workload = false`
disables the workloads during development.

## Test-suite performance gates

`test/performance/` (about 25 s):

- `allocations.jl`: zero allocations for warm `evaluate!` (with and without
  Jacobian), `combine_jacobian!`, KLU refactorization and solves (real and
  complex), the HB matrix-free product, and every transient step method with
  and without Jacobian reuse.
- `scaling_gates.jl`: exponents over about 8× size ranges at most 1.3 for RC
  ladder and mesh linear AC/TD and diode ladder and mesh nonlinear DC/TD
  (measured 0.98–1.25), and at most 1.6 for 2-D mesh AC (measured 1.35–1.5,
  the nested-dissection bound for direct factorization of a 2-D grid).
- `td_paths.jl`: Jacobian-reuse accuracy, charge balance, energy and rate
  evaluation, threaded-evaluator equality, sweep semantics and the unguarded
  precompile workload.
- `threading.jl`: a `julia -t 4` subprocess checks threaded sweeps,
  transient kernels and samples against the serial paths bit for bit.
