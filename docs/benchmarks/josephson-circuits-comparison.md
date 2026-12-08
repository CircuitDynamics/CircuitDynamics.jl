# JosephsonCircuits.jl comparison: record

This record compares CircuitDynamics.jl with
[JosephsonCircuits.jl](https://github.com/kpobrien/JosephsonCircuits.jl) 0.5.4
on linear AC sweeps and on nonlinear DC and harmonic-balance (HB) analyses of
Josephson-junction circuits. Both packages solve the same physical circuits
through their public APIs, each answer is checked against independent
references and physical audits, and a speed comparison is reported only when
both packages meet the same output-accuracy budget.

The harness lives in
[`benchmark/josephson_circuits/`](../../benchmark/josephson_circuits/). It
changes neither package's equations or solvers, and JosephsonCircuits.jl is
not a dependency of CircuitDynamics.jl.

## Summary

- **Nonlinear Josephson workloads: JosephsonCircuits.jl is faster.** On the
  pumped single junction and the 4- to 64-junction ladders it is 2.7–12.3×
  faster (warm median; 4.1–12.3× at H ≥ 7); on the DC operating point 1.8×.
- **Linear AC ladders: mixed.** From 1 to 8 cells the two packages are within
  1.6× of each other in either direction; at 32 and 128 cells
  JosephsonCircuits.jl is up to 3.7× faster, except the 128-cell LC ladder,
  where the two are at parity.
- **Allocation traffic:** CircuitDynamics.jl allocates 1.7–10× more bytes per
  analysis (4.6–10× on HB).
- **Accuracy:** both packages met the shared output budget on all 18 compared
  workloads. On HB, the CircuitDynamics.jl candidates selected for timing were
  far inside the budget (normalized error ≤ 1.3·10⁻³ except one coarse
  H = 3 case), while four JosephsonCircuits.jl candidates used 12–46 % of
  it.
- **Where CircuitDynamics.jl loses time on HB:** sparse direct factorization
  of a three-times-larger real-coordinate Jacobian on the direct path, and,
  after Newton has converged, a singularity-check factorization and an
  assembly of the Jacobian returned with the result. On the 64-junction,
  H = 15 ladder these two post-convergence steps take 78 % of the analysis
  and the Newton iterations 7 %; see [HB profile](#hb-profile).

## Environment

| Item | Value |
|---|---|
| Date | 7 December 2026 |
| Hardware | Apple M1 Max (10 cores), 32 GB, macOS 26.4 (arm64) |
| Julia | 1.11.1, official binary; every worker `--threads=1` |
| Threads | one Julia, one OpenBLAS (ILP64 OpenBLAS via libblastrampoline) and one FFTW thread per worker, set explicitly; HB device evaluation unthreaded (`threads=false`) |
| CircuitDynamics.jl | 0.1.0; solver sources (`src`, `ext`, `models`, `helpers`, `Project.toml`) identical to `main` at `e3f96a3` (`src` tree `ed0923e`) |
| JosephsonCircuits.jl | 0.5.4, in the isolated environment `benchmark/josephson_circuits/josephson_env` |
| Shared libraries | FFTW.jl 1.10.0 (FFTW 3.3.12) and KLU.jl 0.6.0 in both environments; Krylov.jl 0.10.12 (CircuitDynamics.jl) |
| Host load | Not a dedicated machine. No other benchmark ran concurrently, but unrelated processes kept the 1-minute load average between 10 and 16 on 10 cores throughout the run. Ratios are more reliable than absolute times; min–max ranges are reported with every median. |

## Workloads

The case registry (`cases.jl`) defines each physical circuit once; adapters
lower it to each package's public API. Nonlinear junctions use the resistively
and capacitively shunted junction (RCSJ) model with the reduced flux quantum
of JosephsonCircuits.jl 0.5.4 (`3.29105976e-16` Wb) on both sides.

| Workload | Circuit | CircuitDynamics.jl API | JosephsonCircuits.jl API |
|---|---|---|---|
| LC / RLC ladder, AC | N cells of 0.5 nH series (plus 0.5 Ω for RLC) and 0.2 pF shunt between matched 50 Ω ports; full two-port S matrix at 9 frequencies, 1–8 GHz | `netlist_network` on a parsed netlist | `hblinsolve`, noise, quantum-efficiency and commutation outputs disabled |
| Single JJ, DC | Ic = 1 µA, R = 50 Ω, C = 1 pF, 0.1 µA bias | `solve_dc` | `hbnlsolve`, DC only |
| Single JJ, HB | the same junction, 0.1 µA bias plus a 0.1 µA-peak 5 GHz pump; H = 3, 7, 15 | `NonlinearHBProblem` + `solve_hb` | `hbnlsolve`, pump only |
| JJ ladder, HB | N = 4, 16, 64 series junctions (Ic = 10 µA, R = 100 MΩ, C = 20 fF), 100 fF to ground at every node, 2 pF input coupling, 50 Ω ports; unbiased 1 µA-peak 5 GHz pump; H = 3, 7, 15 | `NonlinearHBProblem` + `solve_hb` | `hbnlsolve`, pump only, `dc=false` |

The ladder is a size- and harmonic-scaling fixture, not a phase-matched
traveling-wave amplifier, and the single junction is a pumped operating point,
not a gain measurement. The comparison does not cover pumped small-signal
(`hbsolve`), noise, gain, frequency conversion or transient analysis.

## Method

### What is timed

- **Warm**: one observation is a fresh preparation, the public analysis call
  and extraction of the physical outputs. Preparation is netlist parsing,
  model compilation and `NonlinearHBProblem` construction for
  CircuitDynamics.jl, and building the component list for
  JosephsonCircuits.jl, whose public solve call parses the circuit internally.
  No converged state, factorization or problem object is reused between
  observations, and every HB solve starts from a zero Fourier state. Each warm
  worker performs a first call, one warm-up call and five measured
  observations; the table reports the median and the range of the five.
- **Allocation**: bytes allocated during one warm observation (median), as
  reported by `@timed`; this is allocation traffic, not peak memory.
- **Cold**: wall time of a separate worker process that performs exactly one
  analysis, including Julia start-up, package loading, compilation of the
  harness and adapter code, the physical audit and result serialization. It is
  not the package's own time-to-first-result.

Every worker loads exactly one of the two packages, from its own project, with
startup files and the default environment excluded.

### Solver settings

| | CircuitDynamics.jl | JosephsonCircuits.jl |
|---|---|---|
| HB call | `solve_hb(problem; initial=zeros, atol=rtol=0.01·level, continuation=:none, threads=false, store_jacobian=:sparse)` with default solver selection (sparse direct when `n·(2H+1) ≤ 2000`, otherwise preconditioned GMRES) | `hbnlsolve(…; ftol=level)` |
| HB sampling | default 2× oversampling (30 samples at H = 7, 64 at H = 15) | default minimal transform (15 samples at H = 7, 31 at H = 15) |
| Unknowns (16-junction ladder) | 50 (node voltages, junction branch currents and phases) × 2H + 1 real coordinates | node fluxes × H complex modes |
| DC call | `solve_dc(…; homotopy=:none)` with absolute and relative tolerances scaled from the level | `hbnlsolve` with DC only, `ftol=level` |
| AC call | `netlist_network` (direct) | `hblinsolve` (direct) |

The nonlinear analyses are run at the control levels 10⁻⁸, 10⁻¹⁰ and 10⁻¹²;
AC sweeps, which are direct, at one level. The levels are a sweep index, not
equivalent residual bounds across the two packages. For each package the
fastest candidate that meets the accuracy budget is timed, so the comparison
is budget-matched rather than tolerance-matched.

### Accuracy criteria

Each probe (junction phase, junction voltage, port voltage, S-parameter entry)
has an absolute floor `atol` (2·10⁻⁹ rad, 2·10⁻¹² V and 10⁻⁹ respectively),
and the relative output budget is 10⁻⁴. The normalized error is

```text
max |actual − reference| / (atol + 1e-4 · |reference|)
```

and a candidate is accepted when it is at most 1. For HB it is evaluated both
on the retained Fourier coefficients and on the reconstructed periodic
waveforms on a common grid that includes the reference's higher harmonics, so
a truncated spectrum cannot pass by omitting its tail.

- **References.** AC: an independent cascaded-ABCD formula for the full
  two-port S matrix. DC: the closed-form RCSJ phase `asin(Ibias/Ic)`. HB: both
  packages solve the case again with 2H + 1 and 2H + 3 harmonics at tightened
  controls; four times the coarse-to-fine difference of each package and the
  cross-package difference of the fine solutions must each stay below 10 % of
  the budget. The JosephsonCircuits.jl 2H + 3 solution is then the reference.
  This is an empirical convergence check, not a rigorous error bound.
- **Physical audits**, applied to every observation including the first and
  warm-up calls: AC passivity, reciprocity and (for LC) unitarity to 10⁻⁸; DC
  junction current balance; HB nodal Kirchhoff current law and the RCSJ
  constitutive law re-evaluated on an independent dense quadrature (at least
  4093 points; limit 2·10⁻⁷ Ic), the phase–voltage relation, the stable
  zero-well branch (|φ| < π/2), anti-periodic symmetry of the unbiased ladder
  and a real DC coefficient.
- Any solver warning, failed audit, timeout or crash rejects the candidate;
  no speed ratio is reported unless both packages have an accepted candidate.

## Results

Warm times are medians of five observations in milliseconds, with the
min–max range in parentheses. "Faster" is the ratio of warm medians.
Allocation is in MB (10⁶ bytes) per warm observation.

| Workload | CircuitDynamics.jl warm (ms) | JosephsonCircuits.jl warm (ms) | Faster | CD alloc (MB) | JC alloc (MB) | CD cold (s) | JC cold (s) |
|---|---:|---:|---|---:|---:|---:|---:|
| LC ladder, 1 cell, AC | 0.133 (0.103–0.353) | 0.179 (0.124–0.487) | CD 1.34× | 0.35 | 0.08 | 17.2 | 18.2 |
| LC ladder, 8 cells, AC | 0.207 (0.175–0.444) | 0.151 (0.113–0.433) | JC 1.37× | 0.61 | 0.13 | 10.5 | 14.1 |
| LC ladder, 32 cells, AC | 0.648 (0.607–0.854) | 0.294 (0.227–0.572) | JC 2.20× | 1.52 | 0.26 | 12.0 | 25.1 |
| LC ladder, 128 cells, AC | 1.94 (1.84–2.37) | 1.87 (0.639–2.14) | JC 1.04× | 5.11 | 0.84 | 12.6 | 21.1 |
| RLC ladder, 1 cell, AC | 0.117 (0.097–0.339) | 0.147 (0.109–0.882) | CD 1.26× | 0.37 | 0.08 | 14.9 | 17.2 |
| RLC ladder, 8 cells, AC | 0.263 (0.243–0.478) | 0.415 (0.228–0.561) | CD 1.58× | 0.77 | 0.17 | 13.9 | 22.4 |
| RLC ladder, 32 cells, AC | 1.16 (0.959–1.50) | 0.316 (0.249–0.585) | JC 3.66× | 2.15 | 0.45 | 9.6 | 14.9 |
| RLC ladder, 128 cells, AC | 3.18 (2.79–25.9) | 0.985 (0.870–1.17) | JC 3.23× | 7.57 | 1.61 | 9.1 | 12.6 |
| Single JJ, DC | 0.181 (0.140–0.569) | 0.099 (0.069–0.384) | JC 1.82× | 0.12 | 0.07 | 13.6 | 14.9 |
| Single JJ, HB H=3 | not compared¹ | | | | | | |
| Single JJ, HB H=7 | 0.848 (0.579–1.22) | 0.192 (0.152–0.798) | JC 4.42× | 0.76 | 0.14 | 16.1 | 15.2 |
| Single JJ, HB H=15 | 1.98 (1.75–2.14) | 0.453 (0.432–0.793) | JC 4.37× | 2.59 | 0.32 | 19.9 | 13.7 |
| JJ ladder, 4 cells, HB H=3 | 1.01 (0.731–1.74) | 0.372 (0.198–0.590) | JC 2.71× | 1.10 | 0.22 | 12.5 | 13.7 |
| JJ ladder, 4 cells, HB H=7 | 2.56 (2.47–254)² | 0.340 (0.320–0.565) | JC 7.54× | 3.62 | 0.53 | 11.0 | 11.6 |
| JJ ladder, 4 cells, HB H=15 | 7.19 (6.26–20.0) | 0.887 (0.811–1.14) | JC 8.11× | 11.39 | 1.74 | 15.8 | 13.1 |
| JJ ladder, 16 cells, HB H=3 | not compared¹ | | | | | | |
| JJ ladder, 16 cells, HB H=7 | 7.52 (6.77–14.6) | 0.828 (0.741–1.01) | JC 9.08× | 13.96 | 1.37 | 12.4 | 13.6 |
| JJ ladder, 16 cells, HB H=15 | 29.4 (28.5–34.4) | 2.39 (2.24–3.24) | JC 12.3× | 51.40 | 5.20 | 12.0 | 11.5 |
| JJ ladder, 64 cells, HB H=3 | not compared¹ | | | | | | |
| JJ ladder, 64 cells, HB H=7 | 21.1 (20.0–23.7) | 2.69 (2.62–2.92) | JC 7.83× | 32.40 | 5.44 | 13.1 | 12.1 |
| JJ ladder, 64 cells, HB H=15 | 49.8 (47.0–53.7) | 12.1 (10.7–15.5) | JC 4.11× | 88.54 | 19.33 | 12.9 | 14.1 |

¹ Three harmonics do not resolve these responses to the output budget: the
CircuitDynamics.jl solutions exceed it by a factor of 2.2–71 (truncation
error). The JosephsonCircuits.jl solutions fail the physical audit
(Kirchhoff current law for the single junction, anti-periodic symmetry for
the 16- and 64-cell ladders) or exceed the budget. Both packages pass at
H = 7 and H = 15.
² One of the five observations was a 254 ms outlier caused by host load; the
median is unaffected.

Normalized errors of the timed HB candidates (budget = 1):

| Workload | CircuitDynamics.jl | JosephsonCircuits.jl |
|---|---:|---:|
| Single JJ, H=7 / H=15 | 2.1·10⁻⁵ / 3.5·10⁻⁶ | 2.4·10⁻³ / 2.4·10⁻³ |
| JJ ladder 4 cells, H=3 / H=7 / H=15 | 0.13 / 1.1·10⁻⁷ / 1.0·10⁻³ | 0.46 / 1.3·10⁻⁵ / 1.7·10⁻² |
| JJ ladder 16 cells, H=7 / H=15 | 5.2·10⁻⁶ / 2.2·10⁻⁷ | 0.24 / 0.24 |
| JJ ladder 64 cells, H=7 / H=15 | 1.2·10⁻³ / 1.5·10⁻⁴ | 1.7·10⁻³ / 0.12 |

The run comprised 178 worker processes and 742 analyses: 94 warm candidates,
36 selected cold analyses and 48 harmonic-refinement reference solves. No
worker produced a warning, crashed or timed out, and every reference passed
its convergence check. Eight JosephsonCircuits.jl H = 3 solves failed the
physical audit; the other rejected candidates exceeded the output budget
(every CircuitDynamics.jl H = 3 candidate, and JosephsonCircuits.jl at the
loosest control level on the 16-cell H = 3 and 64-cell ladders).

## Interpretation

### Linear AC sweeps

Both packages factor a small sparse system per frequency, and from 1 to 8
cells the times are within 1.6× in either direction, inside the observed
run-to-run spread. From 32 cells JosephsonCircuits.jl is faster on most
ladders. Part of the difference is per-call preparation: parsing and
compiling the netlist takes 0.7 ms (LC) to 1.2 ms (RLC) of the
CircuitDynamics.jl time at 128 cells, against 0.06 ms for building the
JosephsonCircuits.jl component list. The AC path was not profiled further.

### Nonlinear DC and HB

JosephsonCircuits.jl is faster on every nonlinear workload, by 2.7–12.3× on
HB.
The gap grows with harmonic count on the direct-solver cases (4 and 16
cells) and narrows on the 64-cell ladder, where CircuitDynamics.jl switches to
preconditioned GMRES. The two packages formulate HB differently.
JosephsonCircuits.jl solves for node fluxes, with H complex modes per node
for the unbiased ladder. CircuitDynamics.jl solves its general modified nodal
equations, which add a branch current and a phase unknown per junction, in
2H + 1 real Fourier coordinates. On the 16-junction ladder at H = 15 that is
1550 real coordinates against about 540, and the Josephson entries couple all
harmonics, so the sparse Jacobian has 1.3·10⁵ nonzeros. Factorizing it
dominates. The [HB profile](#hb-profile) quantifies this.

CircuitDynamics.jl also returns more accurate HB solutions at the selected
settings: with 2× oversampling, its errors are smaller than those of the
timed JosephsonCircuits.jl candidates on every HB case, by factors of 1.4 to
10⁶. The output
budget does not reward this, and solving to the same budget with fewer
samples was not tested, but the profile shows that FFTs and device evaluation
take only 1–5 % of the time, so sampling is not where the time goes.

### Allocation traffic

On HB, CircuitDynamics.jl allocates 4.6–10× more bytes than
JosephsonCircuits.jl (51 MB against 5.2 MB on the 16-junction ladder at
H = 15). Most of it is sparse Jacobian assembly: every Newton iteration
rebuilds the triplet arrays and the compressed matrix, and the
post-convergence check and the stored Jacobian assemble it again. Garbage
collection appears only on the 16- and 64-junction ladders and is a modest
share of the time there: the median garbage-collection time is 1.7–3.4 ms per
CircuitDynamics.jl observation (3.4 ms of 49.8 ms on the 64-junction, H = 15
ladder), against 0–1.1 ms for JosephsonCircuits.jl.

### Cold start

Cold worker times are 9–25 s for both packages and are dominated by Julia
start-up, package loading and compilation of harness code; they vary with
host load and do not separate the two packages. They do not measure either
package's time to first result.

## HB profile

`profile_circuitdynamics_hb.jl` times the stages of a warm
CircuitDynamics.jl HB analysis and attributes CPU-profile samples and
allocated bytes to solver phases. Shares are of the complete warm adapter
call (preparation, solve and output extraction), measured on one thread on
the same revision and host.

| Ladder | Real coordinates | Jacobian nonzeros | Linear solver | Newton linear solves | Newton residuals (FFT, devices) | Singularity check | Jacobian returned with result | `compile_models` |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| 4 cells, H=15 | 434 | 31 728 | direct | 56 % | 1 % | 24 % | 10 % | 4 % |
| 16 cells, H=7 | 750 | 30 308 | direct | 54 % | 3 % | 17 % | 7 % | 11 % |
| 16 cells, H=15 | 1550 | 126 180 | direct | 63 % | 1 % | 21 % | 10 % | 4 % |
| 64 cells, H=7 | 2910 | 120 884 | GMRES | 5 % | 5 % | 32 % | 13 % | 33 % |
| 64 cells, H=15 | 6014 | 503 988 | GMRES | 4 % | 3 % | 62 % | 16 % | 11 % |

Stage times of `solve_hb` alone (median of 15, milliseconds):

| Ladder | Engine setup | Newton (3 iterations) | Jacobian returned with result | Singularity check |
|---|---:|---:|---:|---:|
| 16 cells, H=15 | 0.18 | 19.4 | 1.66 | 6.22 |
| 64 cells, H=7 | 0.33 | 2.17 | 2.03 | 4.91 |
| 64 cells, H=15 | 0.34 | 4.11 | 7.44 | 25.5 |

Allocated bytes on the 64-cell, H = 15 ladder: 50 % in assembling the
returned Jacobian, 21 % in the singularity check, 14 % in `compile_models` and
6 % in GMRES and the preconditioner. On the 16-cell, H = 15 ladder, 66 % is
in the Newton direct solves, 19 % in the returned Jacobian and 8 % in the
check.

### Findings for optimization

1. **Post-convergence singularity check.** After Newton converges, the
   converged Jacobian is assembled and factorized from scratch with KLU,
   through a new cache that cannot reuse the Newton iterations' symbolic
   analysis. This happens whenever `n·(2H+1)` is at most four times
   `direct_limit` (8000), so it also applies to the 64-cell problems that
   Newton solved with GMRES: there it costs 62 % (H = 15) and 32 % (H = 7) of
   the analysis, against 4–5 % for GMRES. Using the preconditioner-pivot and
   GMRES probe for every GMRES-solved problem, and reusing the Newton
   factorization's symbolic analysis on the direct path, would remove most of
   this cost.
2. **Jacobian returned with the result.** `solve_hb` always assembles the
   final Jacobian for `NonlinearHBResult` (`store_jacobian` accepts `:auto`,
   `:dense` or `:sparse`). That is 7–16 % of the time and up to half of the
   allocations, and few callers use it. A lazy or opt-in Jacobian would remove
   it; the singularity check could reuse the same assembly.
3. **Direct-path factorization.** On the direct-solver cases, 54–63 % of the
   time is the per-iteration assembly and KLU factorization of the
   real-coordinate Jacobian. Each iteration rebuilds the triplet arrays and
   calls `sparse`, although the pattern is fixed; filling the nonzeros of a
   fixed pattern in place would remove most of the Newton allocations. A
   smaller formulation, such as eliminating the RCSJ branch current and
   voltage unknowns so that phases or node fluxes remain, would reduce the
   factorization itself (1550 against about 540 real coordinates on the
   16-junction ladder).
4. **`compile_models` scaling.** Model compilation takes 0.38, 1.6, 12.7 and
   33.6 ms at 4, 16, 64 and 128 cells (9.8 MB at 64 cells). At 64 cells,
   84 % of it is `_nl_spaces`, which decomposes the charge Jacobian with a
   dense singular-value decomposition of each connected capacitive component
   (here one component spanning the whole ladder) and then scans every entry
   of the dense basis. It is a third of the 64-cell, H = 7 analysis.
   Exploiting the sparsity of that component, or reusing the decomposition
   when only source spectra change, would help.

From the stage times, removing the check and the Jacobian assembly would bring
the 64-cell, H = 15 analysis from about 50 ms to about 17 ms, with
`compile_models` the next largest cost (JosephsonCircuits.jl: 12 ms). This
is an estimate from measured stage times, not a measurement of modified code.

## Limitations

- Shared host with 10–16 average load: absolute times carry tens of percent
  of uncertainty, and the five-sample ranges are descriptive, not confidence
  intervals.
- Public-API comparison of different formulations, sampling and Newton
  controls, not an identical-algorithm or kernel benchmark. Control levels
  map to different residual definitions in the two packages.
- Every observation prepares and solves from scratch. Workflows that reuse a
  compiled circuit, a converged pump or a factorization across a parameter
  sweep were not measured.
- Only pump-only HB, DC and linear AC are compared. JosephsonCircuits.jl's
  linearized signal analysis (`hbsolve`), noise and quantum-efficiency
  outputs, and transient analysis are out of scope, as is multi-tone HB.
- JosephsonCircuits.jl is pinned to 0.5.4, which has no public transient
  solver; later releases may perform differently.
- Cold times include harness compilation and are not package latency.

## Reproduce

From a checkout of the repository, with the root project instantiated:

```sh
JULIA=/path/to/julia   # Julia 1.11.1 was used

# Resolve the isolated JosephsonCircuits.jl 0.5.4 environment (once).
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/setup.jl

# List the 21 cases, or validate a 3-case subset without timing.
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl --list
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl --smoke

# Full comparison (about 45 minutes); run nothing else CPU-intensive meanwhile.
OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 --project=. \
    benchmark/josephson_circuits/run.jl --benchmark \
    --expected-revision "$(git rev-parse HEAD)" --allow-large \
    --repetitions 5 --tolerances 1e-8,1e-10,1e-12 --timeout 240 \
    --output benchmark/results/josephson_circuits/performance-"$(git rev-parse --short HEAD)"

# HB stage times and profile shares.
OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 --project=. \
    benchmark/josephson_circuits/profile_circuitdynamics_hb.jl \
    jj_ladder_n4_h15 jj_ladder_n16_h7 jj_ladder_n16_h15 jj_ladder_n64_h7 jj_ladder_n64_h15
```

`--expected-revision` names the commit whose solver sources (`src`, `ext`,
`models`, `helpers`, `Project.toml`) the checkout must match; the run refuses
to start, or stops, if they differ or change, and records their git tree ids.
Cases above 32 cells require `--allow-large`, and `--cases` selects a subset.
The run exits nonzero when a case cannot be compared, as for the three H = 3
cases above. An existing output directory is never overwritten.

Each run writes, under `benchmark/results/josephson_circuits/` (not
version-controlled): `report.csv` and a self-contained `report.html` with the
compared cases; `candidates.csv` with every candidate, its control level,
normalized error, timings and rejection reason; `manifest.toml` with the
source revision, solver tree ids, harness hashes, environment manifests and
host; and per-case directories with requests, raw outputs, audits, references
and worker logs.

The harness has its own tests:

```sh
for t in protocol worker runner adapters; do
    "$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/test_$t.jl
done
# Adapter checks for JosephsonCircuits.jl, in its own environment.
JOSEPHSON_BENCHMARK_BACKEND=josephson "$JULIA" --startup-file=no --threads=1 \
    --project=benchmark/josephson_circuits/josephson_env \
    benchmark/josephson_circuits/test_adapters.jl
```

Setting `JOSEPHSON_BENCHMARK_EXTENDED=true` and
`JOSEPHSON_BENCHMARK_LARGEST=true` adds harmonic-refinement checks on larger
fixtures for either backend.

### Conventions

Physical loads, capacitances, junction resistances and source currents are
identical on both sides; a JosephsonCircuits.jl port is a marker, so each port
carries exactly one explicit 50 Ω resistor. CircuitDynamics.jl takes
frequencies in Hz, JosephsonCircuits.jl angular frequencies. Nonzero HB
coefficients are half-peak (a pump `Ipeak·cos ωt` is passed as `Ipeak/2`); DC
is not halved. Junction voltages obey `V_h = i·h·ω·Φ₀/2π·φ_h`. The unbiased
ladder is compared without its DC column (JosephsonCircuits.jl `dc=false`);
the CircuitDynamics.jl adapter checks that its DC phases and voltages are zero
before dropping them. JosephsonCircuits.jl stores an imaginary part in its DC
coefficient that its inverse transform ignores; the adapter records it and
compares the real part.

### Sources

- [JosephsonCircuits.jl documentation](https://josephsoncircuits.org/stable/)
- [JosephsonCircuits.jl 0.5.4 solver API](https://github.com/kpobrien/JosephsonCircuits.jl/blob/v0.5.4/src/hbsolve.jl)
