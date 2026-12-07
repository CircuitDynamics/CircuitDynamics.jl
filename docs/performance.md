# Correctness and performance evidence

How to use these results (engines, methods, tolerances, simplification,
reduction, threads, floating-point accuracy) is explained in the user guide
page `docs/src/optimization.md` ("Speeding up simulations").

## Transient against LTspice

The ladder is driven by a 0 to 1 V pulse with 5 ns edges. Both tools run the
identical SPICE deck with `.tran 1n 5u 0 1n` (5 µs, 1 ns maximum step).

| Sections (elements) | CircuitDynamics.jl | LTspice (logged) | Speedup |
|---:|---:|---:|---:|
| 100 (200) | 0.175 s | 0.545 s | 3.1× |
| 1,000 (2,000) | 1.1 s | 6.79 s | 6.2× |
| 10,000 (20,000) | 14 s | 93.5 s | 6.7× |
| 20,000 (40,000) | 33 s | 230 s | 7.0× |
| 50,000 (100,000) | 93.1 s | 698 s | 7.5× |

![Transient computation time versus ladder size](src/assets/transient_sweep.png)

CircuitDynamics.jl times `run_netlist` (parse, compile, transient), warm. The
first call in a fresh process at 1,000 sections took 2.69 s including
compilation. The LTspice time is the simulator's own logged "Total elapsed time",
which excludes process start-up. The sweep used 1 to 5 runs per size (1 for
N ≥ 10,000).

```sh
.venv/bin/python benchmark/three_way/transient.py --sections 1000 --reps 5 --julia julia
.venv/bin/python benchmark/three_way/transient.py --sections 50000 --reps 1 --julia julia
```

Raw numbers: `benchmark/three_way/transient_results_*.json`.

## AC sweep: CircuitDynamics.jl, scikit-rf and LTspice

One workload, run by all three tools: the AC sweep of an N-section LC ladder
(100 nH series, 40 pF shunt per section, so a 50 Ω image impedance) between 50 Ω
source and load, over 351 log-spaced points from 100 kHz to 316 MHz (100 per
decade). Every tool reports S21 = 2 V(out) / V(source).

- **CircuitDynamics.jl**: the SPICE deck through `run_netlist` (parse, compile and
  the full `.ac` sweep), warm, median of 7 runs.
- **scikit-rf**: the same ladder built from `DefinedGammaZ0` media (`inductor`
  and `shunt_capacitor`) and cascaded with `**`, median of 7 runs after a warm-up.
- **LTspice**: the same deck run with `LTspice -b`. The *process* time includes
  launching LTspice, reading the deck and writing the `.raw` file; the *logged*
  time is the simulator's own "Total elapsed time" (1 ms resolution).

| Sections | CircuitDynamics.jl | scikit-rf | LTspice (process) | LTspice (logged) |
|---:|---:|---:|---:|---:|
| 10 | 2.19 ms | 1.03 ms | 69 ms | 2 ms |
| 100 | 5.91 ms | 6.97 ms | 82 ms | 14 ms |
| 1000 | 48.1 ms | 66.5 ms | 212 ms | 143 ms |

Apple M1 Max, Julia 1.11.1 with one thread, Python 3.12.7, scikit-rf
2.3.0. The first `run_netlist` call in a fresh process took 0.18 s for the
10-section deck, including compilation of the precompiled workload.

What this does and does not show:

- CircuitDynamics.jl is faster than scikit-rf at 100 and 1000 sections (1.2× and
  1.4×) and about 2× slower at 10 sections, where fixed parse and compile costs
  dominate. A ladder-shaped circuit (series and shunt elements along a
  path, grounded sources) is solved by a direct O(N) elimination per frequency,
  the same recursion as an ABCD cascade, while every node voltage and branch
  current stays available. Other circuit shapes use the general sparse solver,
  which was 2.6× slower than scikit-rf here before this fast path. Frequency
  points are solved in parallel when Julia has more than one thread. Element
  currents (`I(R1)`, `I(C5)`, ...) are computed on first access rather than for
  every element of every sweep, which saved about 20 ms at 1000 sections.
- CircuitDynamics.jl and LTspice's logged simulation time are comparable (48 ms
  against 143 ms at 1000 sections). The LTspice process time is dominated by
  start-up for small circuits.
- CircuitDynamics.jl agrees with scikit-rf to 4.3e-11 (maximum absolute S21
  difference at 1000 sections). LTspice differs from scikit-rf by up to 1.0e-3,
  1.0e-2 and 4.1e-2 (10, 100 and 1000 sections), concentrated near the 159 MHz
  cutoff where the response is steep. The cause was not investigated, so
  treat LTspice's numbers here as a timing reference only.
- This is one linear AC workload on one machine. It says nothing about nonlinear
  or harmonic-balance performance, or about large non-chain circuits.

Reproduce (needs scikit-rf, `spicelib`, an installed LTspice and Julia):

```sh
.venv/bin/python benchmark/three_way/bench.py --sizes 10 100 1000 --reps 7
```

The raw numbers are in `benchmark/three_way/results.json`.

## RF kernel microbenchmarks (scikit-rf and CircuitDynamics.jl)

Host: Apple M1 Max, macOS arm64. Julia 1.11.1, one Julia thread and one OpenBLAS
thread. Python 3.12.7, NumPy 2.5.5, SciPy 1.18.1, scikit-rf 2.3.0.

Each workload has 100,000 frequency points and two ports. Both runtimes use
complex128/ComplexF64. Identical deterministic formulas construct the S data;
Python stores frequency-first C-contiguous arrays and Julia stores port-first
column-major arrays. Frequency matrices are contiguous in both representations.

| Matched allocating operation | Python median | Julia median | Python / Julia |
|---|---:|---:|---:|
| Two-port Redheffer cascade | 4.017 ms | 1.294 ms | 3.10x |
| Network-object cascade | 4.463 ms | 3.074 ms | 1.45x |
| S-to-Z, real 50-ohm references | 424.835 ms | 31.334 ms | 13.56x |

Julia's separately measured preallocated `cascade!` took 1.388 ms and allocated
**zero heap bytes** after compilation in the allocation test. Small differences
between allocating and in-place timing are within run-to-run/cache variability;
that in-place result is **not** used to inflate the speedup ratios.

These figures are one local run, not a universal guarantee. They do not establish
speedups for all N-port sizes, all conversions, noise simulation, or HB.
The additional [RLC circuit-level benchmark](rlc-resonator.md) measures
component construction and circuit composition, rather than only a numerical
kernel: 1.52x for composed R/L/C networks and 1.26x for a combined branch over
100,000 frequencies.
Scikit-rf's S-to-Z routine regularizes near-singular matrices using eigenvalue
checks; Julia uses explicit singular failures rather than performing that extra
work. The benchmark inputs are well-conditioned, and parity tests check matching
outputs; near-singular behavior is intentionally not equivalent.

## Method

- Three warm-up evaluations, then 15 timed samples; report the median.
- Exclude imports, JIT compilation, input construction, validation of returned
  benchmark outputs, and garbage collection of previous samples.
- Returned-array allocation and all work inside each tested API are included.
- The object-level cascade includes each implementation's metadata and reference
  checks; kernel timing does not.
- Run Python and Julia sequentially, not concurrently on the same CPU.
- Set `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, and
  `VECLIB_MAXIMUM_THREADS` to 1 for Python; explicitly set Julia BLAS threads to 1.
- Use current upstream's direct `cascade_2port_s`, not an artificially slow
  general connection path as the kernel baseline.

The core avoids materializing a large batched diagonal-matrix stack for
conversions, reuses per-frequency solve buffers, and uses scalar two-port cascade
arithmetic. It does not use unchecked fast-math or silently replace a singular
solve with a fabricated result.

## Reproduce

From the package root, with Julia and Python 3.10+ available:

```sh
# The checkout already exists in this workspace. For a fresh copy:
git clone https://github.com/scikit-rf/scikit-rf.git upstream/scikit-rf
git -C upstream/scikit-rf checkout 6905f71971bddc4a28978b273cbdae44ebc6fbdb

python3 -m venv .venv
.venv/bin/python -m pip install -e upstream/scikit-rf
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'

# Keep these benchmark processes sequential:
.venv/bin/python benchmark/reference.py --count 100000 --repeats 15
julia --startup-file=no --project=. benchmark/parity.jl
.venv/bin/python benchmark/reference.py --verify-touchstone
julia --startup-file=no --project=. benchmark/run.jl 100000 15
.venv/bin/python benchmark/report.py --min-speedup 1.1
```

Generated numerical fixtures and machine timings are in `benchmark/results/`,
excluded from version control. `report.py` verifies workload counts/repeats agree
before comparing. The optional 1.1x threshold checks **every matched operation**;
it is useful on the development machine but is not a cross-machine CI requirement.

## Correctness checks

At the original RF benchmark checkpoint, the Julia suite including resonator
and netlist support passed **677 checks**. This historical count is not the
current full-suite total; see the [README validation summary](../README.md).
It tests all three wave definitions,
complex and unequal references,
round-trip S/Z/Y and S/T identities, ideal components, frequency interpolation,
arbitrary feedback connections and their additive-noise transfer, zero-allocation
cascade, physical covariance checks and thermal equilibrium, Friis noise factor,
HB analytical Jacobians, nonlinear charge, independent dense-grid Fourier
residuals, explicit failure paths, and the network/HB/noise bridge.
Netlist tests add parsing, shared MNA stamps, source polarity, DC/AC/harmonic
normalization, RF port extraction, full resonator equivalence, nonlinear HB
embedding and singular-circuit diagnostics. The earlier timing tables do not
claim a speedup for netlist MNA simulation.

`benchmark/parity.jl` makes **66 comparisons** against the actual pinned Python
checkout: S/Z/Y conversions, renormalization, cascade with matched and mismatched
references, chain scattering conversion, internal connections, and 2-/3-port
Touchstone ordering. Python also reads Julia-written Touchstone files to check
the reverse direction. These optional checks require Python; normal Julia tests
do not.

The RF timings above are not circuit-solver or LTspice benchmarks.
[Representative circuit measurements](circuit-benchmarks.md) separately cover
compilation, DC, AC, transient and harmonic solves with physical correctness
and refinement gates. [Solver contracts](solvers.md) distinguish mathematical
scope, result conventions and numerical tolerances across backend families.

## Circuit scaling (sparse linear analyses)

`LinearCircuit.K/E` are `SparseMatrixCSC` built from COO triplets with O(1)
node lookup. Linear DC/AC (and `solve_harmonics`) refactor one fixed complex
pattern `K + 2πif E` per frequency through `LinearSolveCache`; frequency chunks
of 16 points each own a cache and run on `Threads.@threads` when Julia has
several threads (results are bit-identical to a serial sweep). Biased AC of
`CompiledNonlinearCircuit` linearizes once with `NonlinearEvaluator` and uses the
same sparse sweep (no SVD). Linear TD factors `E/h + θK` once per distinct step
(steps equal to 1e-12 relative reuse it above 64 unknowns) and replaces the
dense descriptor SVD by a structural capacitor-graph split above 64 unknowns.

Reproduce with `OPENBLAS_NUM_THREADS=1 julia --project benchmark/scaling.jl`
(writes `benchmark/results/scaling.csv`; `--quick` for a short run). Generators
in `benchmark/scaling_circuits.jl` (RC ladder, 50 Ω RLC line, diode ladder,
diode bridges, nonlinear-capacitor ladder, 2-D RC power grid, coupled resonator
chain) also emit LTspice decks via `ltspice_netlist`. Medians of warm runs,
Apple M1 Max, Julia 1.11.1, one thread unless noted, shared machine (loaded).
"Before" is the baseline commit measured with the same harness.

| RC ladder (10 Ω / 1 nF) | Unknowns | Before | After | Speedup |
|---|---:|---:|---:|---:|
| `compile_netlist` | 1 002 | 1.67 s | 0.34 ms | 4900× |
| `solve_dc` | 1 002 | 84 ms | 0.65 ms | 130× |
| `solve_ac`, 100 points | 1 002 | 8.41 s | 34 ms | 250× |
| `solve_transient`, 1000 steps | 1 002 | 22.6 s | 54 ms | 420× |
| `compile_netlist` | 10 002 | (dense: ~1.6 GB K/E) | 4.5–5.5 ms | |
| `solve_ac`, 100 points | 10 002 | | 0.40–0.43 s | |
| `solve_transient`, 1000 steps | 10 002 | | 0.56–0.61 s | |
| `compile_netlist` / DC / AC / TD | 100 002 | | 94 ms / 0.12 s / 4.5 s / 6.7 s | |

Fitted exponents `t ∝ unknowns^p` (before: 102–1 002 unknowns; after: sizes
with t ≥ 1 ms up to 10⁵ unknowns):

| Circuit | compile | DC | AC | linear TD |
|---|---|---|---|---|
| RC ladder | 3.04 → 1.32 | 2.81 → 1.18 | 2.71 → 1.03 | 2.31 → 1.02 |
| RLC line | 3.07 → 1.18 | 2.94 → 1.08 | 2.71 → 1.04 | 2.48 → 0.99 |
| 2-D RC mesh | 3.05 → 1.16 | 2.77 → 1.20 | 2.72 → 1.21 | 2.21 → 1.00 |
| Resonator chain | 3.09 → 1.25 | 2.84 → 1.13 | 2.68 → 1.04 | 2.32 → 1.02 |

The super-linear compile exponent comes from hash-table and allocation effects
(0.09 s at 10⁵ unknowns); the 2-D mesh AC/DC grow with sparse-LU fill-in.

Biased nonlinear AC (diode ladder, 100 points): 1 002 unknowns 94.3 s → 0.094 s
(1000×), exponent 2.90 → 1.76; the remaining super-linear part is the dense
baseline evaluator (`nonlinear_values`), which the sparse core replaces.

Threaded AC (10⁴ unknowns, 100 points, same results bit for bit):

| Threads | RC ladder | 2-D mesh |
|---:|---:|---:|
| 1 | 0.42 s | 1.60 s |
| 4 | 0.18 s (2.4×) | 0.69 s (2.3×) |
| 8 | 0.11 s (3.8×) | 0.52 s (3.1×) |

Nonlinear compile, DC, TD and HB rows in `scaling.csv` measure the earlier code paths (dense at the time of measurement; exponents 2.2–2.8).
`test/performance/scaling.jl` gates n → 10n time ratios below 30 for linear
compile/AC/TD and zero-allocation fixed-pattern refills.
Caveat: `source_stamps` remain one dense vector per independent source, so
circuits with thousands of sources pay O(unknowns × sources) memory at compile.

## Performance engineering

Apple M1 Max, Julia 1.11.1, `OPENBLAS_NUM_THREADS=1`, warm runs (best of 3)
unless noted. Reproduce with the commands under each table.

### Cold start

(See also [precompile coverage](#precompile-coverage).)
`src/core/precompile.jl` is a PrecompileTools workload (parse → compile →
DC/AC/adaptive TD/HB on tiny linear, diode and nonlinear-capacitor circuits,
plus `sweep`), guarded so a workload error never breaks loading
(`test/performance/td_paths.jl` runs it unguarded). Fresh processes,
`julia --startup-file=no --project=. app/latency.jl`:

| | Before | After |
|---|---:|---:|
| `using CircuitDynamics` | 0.51 s | 1.06 s |
| first `solve_transient` (linear RC, 101 samples) | 4.9 s | 0.016 s |
| first nonlinear DC / adaptive TD (diode) | 0.88 s / 2.9 s | 0.008 s / 0.026 s |
| first nonlinear AC / HB | 0.61 s / 2.6 s | 0.002 s / 0.035 s |
| all 10 first results (parse, compile, DC/AC/TD/HB) | 13.2 s | 0.15 s |
| `using` + all first results | 13.7 s | 1.2 s |

The package image grows (precompilation 3 s → ~33 s); `using` pays ~0.5 s for
loading it. A PackageCompiler sysimage removes the remaining load time for CLI
use; see `app/README.md` (`app/circuitdynamics-sim.jl` is the command-line entry point;
PackageCompiler is not a package dependency).

### Nonlinear TD

Diode ladder of the baseline (10 Ω / 1 nF sections, default catalog
diode at every node), 100 ns of a 100 MHz sine, 51 outputs, adaptive
trapezoidal; `err` is the maximum state error against a `reltol=1e-6` full
Newton run. `julia [-t 4] --project=. benchmark/scaling.jl --td-report`:

| Unknowns | Baseline | `:never`, 1 thread | `:auto`, 1 thread | `:auto`, 4 threads | err (never / auto) |
|---:|---:|---:|---:|---:|---|
| 402 | 17.6 ms | 13.6 ms | 13.2 ms | 13.2 ms (serial below thresholds) | 9.3e-3 / 8.8e-3 |
| 4 002 | 178 ms | 137 ms | 132 ms | 116 ms | 9.3e-3 / 8.8e-3 |
| 40 002 | 2.3 s | 1.44 s | 1.38 s (1.7×) | 1.09 s (2.1×) | 9.3e-3 / 8.8e-3 |

What changed (same accepted-step algorithm and tolerances):

- Output samples: energy/power through per-type device groups with flattened
  local maps (typed function barrier; no per-block dynamic dispatch or
  allocation: 1.9 → 0.8 ms and 1.9 → 0.5 ms per sample at 40 002 unknowns);
  index-1 rates through a fixed-pattern workspace whose nonzeros are a
  precomputed combination of `dq`/`df` (no sparse products, one symbolic
  factorization per run). Stored energy and the coarse balance are still
  computed at every sample, so all result fields keep their meaning.
- Step loop: concrete corrector type behind a function barrier, unboxed
  accumulators, sparse source stamps, lazily built messages: **zero bytes
  allocated per step** after warm-up (gated). `LinearSolveCache`
  equilibration without NaN-aware `max` and without a duplicate `rcond`
  (factorization 1.73 → 1.48 ms at 40 002 unknowns).
- `jacobian_reuse` (`:auto` default, `:always`, `:never`): modified Newton that
  keeps a factorization across iterations and across steps with the same
  Newton-matrix coefficient while the measured contraction is ≤ 0.3, may
  converge on a stale factorization only with contraction ≤ 0.5 (remaining
  error ≤ the SPICE update tolerance), and corrects stored charges with the
  factorized matrices (exact discrete charge balance). `:auto` enables it from
  64 unknowns. Benefit grows with factorization cost (fill-in): on the ladder
  the device evaluation dominates (≈ 4 %), on the 2-D diode mesh
  (`diode_mesh`, 20 ns, 51 outputs):

  | Unknowns | `:never` | `:auto` | `:auto`, 4 threads | err (both) |
  |---:|---:|---:|---:|---:|
  | 5 002 | 338 ms | 278 ms | 198 ms | 1.1e-3 |
  | 20 002 | 2.60 s | 1.94 s | 1.31 s | 5.8e-4 |

- Threads (`threaded=:auto`): `ThreadedEvaluator` (`src/core/threaded_evaluator.jl`)
  runs device kernels on parallel tasks and stamps their outputs serially in
  device order (q/f and Jacobian arrays concurrently), so results are bitwise
  identical to `evaluate!` for any thread count (40 002 unknowns: 1.41 →
  0.64 ms per Jacobian evaluation on 4 threads). Output samples run on
  parallel tasks with their own evaluator and workspaces, every task
  refactoring from the first sample's pivot order, again bitwise identical.
  Enabled when Julia has several threads, from 1024 devices (kernels) and
  2048 unknowns (samples).

Remaining single-thread cost at 40 002 unknowns: about 55 % device-kernel
evaluation (diode `exp`/`log`), 20 %
factorizations, 20 % output samples (one index-1 rate factorization each),
DC initialization 75 ms. The 2× target is reached with 4 threads; a single
thread gives 1.7×.

### Parameter sweeps

`sweep(f, values; threads=true, ntasks, setup)` (`src/analysis/sweep.jl`)
evaluates points on tasks that claim indices in increasing order; each point
builds its own circuit, evaluator and caches, results are returned in the
shape of `collect(values)` and are identical to `threads=false`; the first
failing point raises `SweepError`. 32 points of compile + DC + TD on the
402-unknown ladder (`julia -t 4 --project=. benchmark/scaling.jl --sweep-report`):
serial 0.65 s, 4 threads 0.22 s (**2.95×**).

### Gates (`test/performance/`, ~25 s)

- `allocations.jl`: zero allocations for warm `evaluate!` (with and without
  Jacobian), `combine_jacobian!`, KLU `factorize!` refactor and `solve!`
  (real and complex), HB matrix-free `J*v`, and no allocation per TD step for
  every method with and without Jacobian reuse.
- `scaling_gates.jl`: exponents `log(t2/t1)/log(n2/n1)` over ~8× size ranges
  ≤ 1.3 for RC ladder/mesh linear AC/TD and diode ladder/mesh nonlinear DC/TD
  (measured 0.98–1.25), except 2-D mesh AC ≤ 1.6 (measured 1.35–1.5): one
  complex sparse LU per frequency on a 2-D grid has fill-dominated cost
  ∝ n^1.5, the nested-dissection lower bound for direct factorization.
- `td_paths.jl`: Jacobian-reuse accuracy against tight references and full
  Newton, charge balance with reuse, grouped energy and structured rates
  against the reference forms, `ThreadedEvaluator` bitwise equality and error
  semantics, `sweep` semantics, the unguarded precompile workload.
- `threading.jl`: a `julia -t 4` subprocess checks threaded sweeps, threaded
  TD (kernels and samples) and `ThreadedEvaluator` against the serial paths
  bit for bit.

## Precompile coverage

The PrecompileTools workload (`src/core/precompile.jl`) now also runs: a SPICE
deck with level-1 MOS, Gummel–Poon BJT and junction diode through
`run_netlist` (`.param`, `.ic`, `.op`, `.ac`, adaptive `.tran`, `.meas`); a
two-tone HB mixer with a SPICE diode, an S-parameter `LinearBlock` and a
vector-fitted block (plus the same engine on a catalog diode); PRIMA
(`reduce_linear`, reduced AC and TD); and a threaded `sweep` over
`run_netlist`. Each workload is guarded (a failure never breaks loading) and
`test/examples/worked_examples.jl` runs all of them unguarded. Decks from
`precompile_workload_decks()` (if defined) are run too.

Fresh processes, Apple M1 Max, Julia 1.11.1, `OPENBLAS_NUM_THREADS=1`, on a
shared machine (load average 7–13 during the runs, so absolute times are
noisy). Before = the previous workload, two to four runs;
after = the final workload, one run (rounds alternated between variants; the
precompilation, `using` and whole-example ranges also include one round of an
intermediate variant without the catalog-diode multi-tone case):

| | Before | After |
|---|---:|---:|
| Precompilation (`Base.compilecache`) | 47–56 s | 77–78 s |
| `using CircuitDynamics` (2nd/3rd load after compiling) | 1.26–1.65 s | 1.46–1.66 s |
| first `run_netlist`, MOS/BJT/diode deck (.op/.ac/.tran) | 4.9–5.6 s | 0.34 s |
| first two-tone HB (catalog diode) | 1.9–2.1 s | 0.036 s |
| first PRIMA reduce + reduced AC/TD | 0.77–0.92 s | 0.053 s |
| first `sweep` (compile + DC per point) | 0.018 s | 0.021 s |
| sum of the four first results above | 7.6–8.7 s | 0.45 s |
| `app/latency.jl` (10 first linear/diode results) | 0.20–0.28 s | 0.19–0.25 s |

Whole worked examples, fresh process including `using` (`time julia
examples/<name>.jl`):

| Example | Before | After |
|---|---:|---:|
| `cmos_ring_oscillator` | 13.4–14.4 s | 5.1–6.0 s |
| `bjt_amplifier` | 10.2–10.9 s | 2.7–3.3 s |
| `diode_mixer_hb` | 19.9–20.2 s | 3.0–3.3 s |
| `prima_rc_mesh` | 8.4–8.8 s | 3.4–3.6 s |
| `memristor_device` (user `@device`: its kernel compiles on first use) | 7.4–7.9 s | 5.9–6.2 s |
| `vector_fit_touchstone` | 9.1–10.2 s | 2.2–2.5 s |

The worked-example tests (`test/examples/`) take ≈10 s instead of ≈44 s in a
fresh process. The cost is ≈25 s more precompilation (once per source change)
and ≈0.1 s more `using`. Reproduce with
`julia --startup-file=no --project=. examples/first_solve_latency.jl` (new
workloads) and `app/latency.jl` (basic analyses) in fresh processes, and
`julia --project=. -e 'Base.compilecache(Base.identify_package("CircuitDynamics"))'`
for the precompilation time.

LTspice parity decks (`precompile_workload_decks()`) may join the workload later;
re-measure afterwards.
