# JosephsonCircuits.jl comparison: record

This record compares three ways of solving the same Josephson-junction
circuits:

- **CD**: CircuitDynamics.jl's native harmonic-balance (HB) solver,
  `solve_hb(problem)` with the default backend;
- **JC**: [JosephsonCircuits.jl](https://github.com/kpobrien/JosephsonCircuits.jl)
  0.5.4 (registered release) called directly (`hbnlsolve`);
- **CD+JC**: CircuitDynamics.jl with its optional JosephsonCircuits backend,
  `solve_hb(problem; backend=:josephson)`, which lowers the same
  `NonlinearHBProblem` to the pinned upstream JosephsonCircuits revision
  [`0e7bb92`](https://github.com/kpobrien/JosephsonCircuits.jl/commit/0e7bb92f174f82b434e6834dd24fedda407c3f54)
  and reconstructs and checks the CircuitDynamics solution
  (see [JosephsonCircuits HB backend](../src/josephson-backend.md)).

CD and JC are also compared on linear AC sweeps and a DC operating point;
the backend is HB-only. Every engine solves the same physical circuits through
its public API, each answer is checked against independent references and
physical audits, and speed ratios are reported only when the engines meet the
same output-accuracy budget.

The harness lives in
[`benchmark/josephson_circuits/`](../../benchmark/josephson_circuits/). It
changes no package's equations or solvers, and JosephsonCircuits.jl is not a
dependency of CircuitDynamics.jl. The current measurement (8 December 2026)
replaces the record of 7 December 2026, whose results are kept under
[Previous measurement](#previous-measurement-7-december-2026).

## Summary

Warm medians in milliseconds (fresh preparation plus solve, five
observations after a first call and a warm-up call), and ratios of warm
medians; a ratio above 1 means the first-named engine is slower.

| Workload | CD (ms) | JC (ms) | CD+JC (ms) | CD/JC | (CD+JC)/JC | CD/(CD+JC) |
|---|---:|---:|---:|---:|---:|---:|
| Single JJ, HB H=7 | 0.425 | 0.122 | 0.770 | 3.5 | 6.3 | 0.55 |
| Single JJ, HB H=15 | 1.35 | 0.275 | 1.56 | 4.9 | 5.7 | 0.86 |
| JJ ladder, 4 cells, HB H=3 | 0.657 | 0.190 | 1.64 | 3.5 | 8.6 | 0.40 |
| JJ ladder, 4 cells, HB H=7 | 1.71 | 0.407 | 2.59 | 4.2 | 6.4 | 0.66 |
| JJ ladder, 4 cells, HB H=15 | 4.76 | 0.851 | 5.53 | 5.6 | 6.5 | 0.86 |
| JJ ladder, 16 cells, HB H=7 | 5.14 | 0.868 | 6.00 | 5.9 | 6.9 | 0.86 |
| JJ ladder, 16 cells, HB H=15 | 20.6 | 2.52 | 17.8 | 8.2 | 7.1 | 1.16 |
| JJ ladder, 64 cells, HB H=7 | 13.4 | 2.72 | 21.7 | 4.9 | 8.0 | 0.62 |
| JJ ladder, 64 cells, HB H=15 | 16.3 | 11.0 | 40.4 | 1.5 | 3.7 | 0.40 |

- **Native HB is 1.4–2.0× faster than in the previous record, and 3.1× on the
  64-junction, H = 15 ladder** (49.8 → 16.3 ms), from the lazy result
  Jacobian, in-place Jacobian assembly and the cheaper converged-Jacobian
  check. JosephsonCircuits.jl 0.5.4 remains faster on every HB workload, but
  the gap is now 1.5–8.2× instead of 2.7–12.3×.
- **The JosephsonCircuits backend is 3.7–8.6× slower than calling
  JosephsonCircuits.jl 0.5.4 directly**, and slower than the native solver on
  eight of the nine workloads (1.2–2.5×); it is faster only on the 16-junction,
  H = 15 ladder (1.16×). Two causes dominate: the pinned upstream revision's
  own solve is 2.7–5.5× slower than 0.5.4 on the same circuit, and on
  problems with at most 2000 real coordinates the backend factorizes the
  full CircuitDynamics Jacobian from scratch to check nonsingularity (28–45 %
  of the call on the 4- and 16-junction ladders). See
  [Where the time goes](#where-the-time-goes).
- **First call:** in a fresh process, the first analysis takes 1.8–2.5 s for
  CD, 1.1 s for JC and 8.9–10.5 s for CD+JC, after package loading of 2.0,
  2.9 and 5.0 s respectively.
- **Accuracy:** all three engines met the shared output budget on the nine
  HB workloads above. The backend reproduces the native solution to within
  1.1·10⁻⁵ of the budget at matched control levels 10⁻¹⁰ and 10⁻¹²
  (3.5·10⁻⁶ up to 16 junctions), and it
  agrees with direct JosephsonCircuits.jl to within 1.3·10⁻³ of the budget at
  10⁻¹² for H ≥ 7.
- **Allocation traffic** per HB analysis: CD 1.0–4.6× JC (previously
  4.6–10×); CD+JC 2.7–7.2× JC.
- **Linear AC and DC** (CD and JC only; code paths unchanged): CD is faster
  on three of the four 1- and 8-cell ladders, JC is 1.6–3.2× faster from
  32 cells and 2.1× faster on the DC operating point.

## Environment

| Item | Value |
|---|---|
| Date | 8 December 2026, 21:19–23:38 PST |
| Hardware | Apple M1 Max (10 cores), 32 GB, macOS 26.4 (arm64) |
| Julia | 1.11.1, official binary; every worker `--threads=1` |
| Threads | one Julia, one OpenBLAS (ILP64 OpenBLAS via libblastrampoline) and one FFTW thread per worker, set explicitly; native HB device evaluation unthreaded (`threads=false`) |
| CircuitDynamics.jl (CD, CD+JC) | 0.1.0, harness commit `1748a07`; solver sources (`src`, `ext`, `models`, `helpers`, `Project.toml`) identical to `e66e845` (`src` tree `424da2e`): `main` at `e3f96a3` plus the JosephsonCircuits backend (`8f5b21f`) and the HB overhead reductions (`a205abf`, `e66e845`) |
| Baseline CircuitDynamics.jl | `main` at `1584276` (`src` tree `46231f2`), re-measured in the same session with its own harness (HB cases only) |
| JosephsonCircuits.jl (JC) | 0.5.4 registered release, isolated environment `benchmark/josephson_circuits/josephson_env` |
| JosephsonCircuits.jl (CD+JC) | upstream revision `0e7bb92f174f82b434e6834dd24fedda407c3f54` (also reports version 0.5.4), with CircuitDynamics.jl in the isolated environment `benchmark/josephson_circuits/josephson_backend_env` |
| Shared libraries | FFTW.jl 1.10.0 (FFTW 3.3.12) and KLU.jl 0.6.0 in all environments; Krylov.jl 0.10.12 (CircuitDynamics.jl) |
| Host load | Not a dedicated machine; every timing ran under the shared benchmark lock, so no other benchmark ran concurrently. The 1-minute load average from unrelated processes was 4.7–9.0 (median 6.0) during the full run. During the same-session `main` run and the repeat run it was mostly 4.5–8, with three short bursts (up to 136 at 22:39, 24 at 23:01 and 53 at 23:16); the affected observations show as outliers in the min–max ranges, and the medians agree between the two runs of this revision to within 20 % except where noted. |

Two complete measurements of this revision were taken: the full 21-case run,
and a repeat of the 12 HB cases about 35 minutes later, after the baseline
`main` run. The tables report the full run; [Repeatability](#repeatability)
compares the two.

## Workloads

The case registry (`cases.jl`) defines each physical circuit once; adapters
lower it to each engine's public API. Nonlinear junctions use the resistively
and capacitively shunted junction (RCSJ) model with the reduced flux quantum
of JosephsonCircuits.jl 0.5.4 (`3.29105976e-16` Wb). The backend converts
CircuitDynamics' `phi_bar` to the pinned revision's slightly different
constant internally, so all three engines solve the same physics.

| Workload | Circuit | CD API | JC API | CD+JC API |
|---|---|---|---|---|
| LC / RLC ladder, AC | N cells of 0.5 nH series (plus 0.5 Ω for RLC) and 0.2 pF shunt between matched 50 Ω ports; full two-port S matrix at 9 frequencies, 1–8 GHz | `netlist_network` on a parsed netlist | `hblinsolve`, noise, quantum-efficiency and commutation outputs disabled | not applicable (HB only) |
| Single JJ, DC | Ic = 1 µA, R = 50 Ω, C = 1 pF, 0.1 µA bias | `solve_dc` | `hbnlsolve`, DC only | not applicable |
| Single JJ, HB | the same junction, 0.1 µA bias plus a 0.1 µA-peak 5 GHz pump; H = 3, 7, 15 | `NonlinearHBProblem` + `solve_hb` | `hbnlsolve`, pump only | the same `NonlinearHBProblem` + `solve_hb(…; backend=:josephson)` |
| JJ ladder, HB | N = 4, 16, 64 series junctions (Ic = 10 µA, R = 100 MΩ, C = 20 fF), 100 fF to ground at every node, 2 pF input coupling, 50 Ω ports; unbiased 1 µA-peak 5 GHz pump; H = 3, 7, 15 | `NonlinearHBProblem` + `solve_hb` | `hbnlsolve`, pump only, `dc=false` | as for the single JJ |

The ladder is a size- and harmonic-scaling fixture, not a phase-matched
traveling-wave amplifier, and the single junction is a pumped operating point,
not a gain measurement. The comparison does not cover pumped small-signal
(`hbsolve`), noise, gain, frequency conversion or transient analysis.

## Method

### What is timed

- **Warm**: one observation is a fresh preparation, the public analysis call
  and extraction of the physical outputs. Preparation is netlist parsing,
  model compilation and `NonlinearHBProblem` construction for CD and CD+JC
  (identical code), and building the component list for JC, whose public
  solve call parses the circuit internally. For CD+JC the timed solve
  includes lowering the problem to JosephsonCircuits.jl (translation and the
  upstream `compile`), the upstream solve, reconstruction of the full
  CircuitDynamics state, and the backend's acceptance checks against the
  original CircuitDynamics equations. No converged state, factorization or
  problem object is reused between observations, and every HB solve starts
  from a zero Fourier state. Each warm worker performs a first call, one
  warm-up call and five measured observations; the tables report the median
  and the range of the five.
- **Allocation**: bytes allocated during one warm observation (median), as
  reported by `@timed`; this is allocation traffic, not peak memory.
- **First call and cold**: a separate worker process performs exactly one
  analysis. *Package load* is the time to import the engine's packages in
  that process; *first call* is the in-process time of that one analysis,
  including compilation of everything it reaches that is not already
  precompiled; *cold* is the wall time of the whole process, including Julia
  start-up, compilation of the harness, the physical audit and result
  serialization.

Every worker loads only its engine's packages, from its own project, with
startup files and the default environment excluded: CD from the repository
root project, JC from `josephson_env`, CD+JC (CircuitDynamics.jl, the pinned
JosephsonCircuits.jl and the package extension) from `josephson_backend_env`.
The worker verifies the loaded CircuitDynamics.jl path and, for CD+JC, the
upstream git revision.

### Solver settings

| | CD | JC | CD+JC |
|---|---|---|---|
| HB call | `solve_hb(problem; initial=zeros, atol=rtol=0.01·level, continuation=:none, threads=false)`; default solver selection (sparse direct when `n·(2H+1) ≤ 2000`, otherwise preconditioned GMRES) and default lazy result Jacobian | `hbnlsolve(…; ftol=level)` | `solve_hb(problem; backend=:josephson, initial=zeros, atol=rtol=0.01·level, continuation=:none, backend_options=(approximate=false,))`; default upstream method (`NewtonKrylov` with backtracking), default lazy result Jacobian |
| HB sampling | 2× oversampling (30 samples at H = 7, 64 at H = 15) | minimal transform (15 samples at H = 7, 31 at H = 15) | odd upstream grid of at least `problem.samples` points (31 at H = 7, 65 at H = 15); acceptance checked on the original grid |
| Unknowns (16-junction ladder) | 50 (node voltages, junction branch currents and phases) × (2H + 1) real coordinates | 18 node fluxes × H complex modes (`dc=false`) | 18 node fluxes × (H + 1) complex modes (`dc=true`), then the 50 × (2H + 1) CircuitDynamics coordinates for the checks |
| DC call | `solve_dc(…; homotopy=:none)` with tolerances scaled from the level | `hbnlsolve` with DC only, `ftol=level` | — |
| AC call | `netlist_network` (direct) | `hblinsolve` (direct) | — |

The nonlinear analyses are run at the control levels 10⁻⁸, 10⁻¹⁰ and 10⁻¹²;
AC sweeps, which are direct, at one level. The levels are a sweep index, not
equivalent residual bounds across engines. For each engine the fastest
candidate that meets the accuracy budget is timed, so the comparison is
budget-matched rather than tolerance-matched. `approximate=false` requires
exact lowering; the RCSJ junction lowers exactly to the upstream Josephson
element, so no approximation is involved.

Since the previous record, both CircuitDynamics adapters use the package's
default lazy result Jacobian instead of requesting eager sparse storage
(`store_jacobian=:sparse`); neither JosephsonCircuits call returns a
Jacobian. With the converged-Jacobian check reusing its matrix, eager sparse
storage would add 0–0.01 ms on the direct-solver cases and 1.2 and 6.2 ms on
the 64-junction H = 7 and H = 15 ladders (native stage timer).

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
  two-port S matrix. DC: the closed-form RCSJ phase `asin(Ibias/Ic)`. HB: CD
  and JC solve the case again with 2H + 1 and 2H + 3 harmonics at tightened
  controls; four times the coarse-to-fine difference of each package and the
  cross-package difference of the fine solutions must each stay below 10 % of
  the budget. The JosephsonCircuits.jl 2H + 3 solution is then the reference.
  This is an empirical convergence check, not a rigorous error bound. CD+JC
  is judged against the same reference; it does not contribute to it.
- **Physical audits**, applied to every observation including the first and
  warm-up calls: AC passivity, reciprocity and (for LC) unitarity to 10⁻⁸; DC
  junction current balance; HB nodal Kirchhoff current law and the RCSJ
  constitutive law re-evaluated on an independent dense quadrature (at least
  4093 points; limit 2·10⁻⁷ Ic), the phase–voltage relation, the stable
  zero-well branch (|φ| < π/2), anti-periodic symmetry of the unbiased ladder
  and a real DC coefficient.
- Any solver warning, failed audit, timeout or crash rejects the candidate.
  A CD/JC ratio requires both to have an accepted candidate; ratios involving
  CD+JC additionally require an accepted CD+JC candidate.

## Results

### Harmonic balance

Warm times are medians of five observations in milliseconds, with the
min–max range in parentheses. Allocation is in MB (10⁶ bytes) per warm
observation. First call and cold are in seconds (see [What is timed](#what-is-timed)).

| Workload | CD warm (ms) | JC warm (ms) | CD+JC warm (ms) | Alloc CD / JC / CD+JC (MB) | First call CD / JC / CD+JC (s) | Cold CD / JC / CD+JC (s) |
|---|---:|---:|---:|---:|---:|---:|
| Single JJ, HB H=3 | not compared¹ | | | | | |
| Single JJ, HB H=7 | 0.425 (0.394–0.835) | 0.122 (0.098–0.400) | 0.770 (0.686–1.54) | 0.39 / 0.14 / 0.66 | 1.82 / 1.08 / 8.90 | 11.3 / 11.7 / 21.0 |
| Single JJ, HB H=15 | 1.35 (1.03–1.71) | 0.275 (0.183–0.557) | 1.56 (1.11–1.84) | 1.06 / 0.32 / 1.48 | 1.95 / 1.11 / 9.88 | 11.8 / 12.3 / 22.7 |
| JJ ladder, 4 cells, HB H=3 | 0.657 (0.581–1.17) | 0.190 (0.118–0.441) | 1.64 (1.43–2.78) | 0.73 / 0.22 / 1.30 | 1.93 / 1.05 / 9.51 | 11.3 / 11.7 / 21.6 |
| JJ ladder, 4 cells, HB H=7 | 1.71 (1.60–1.76) | 0.407 (0.374–0.498) | 2.59 (2.50–2.76) | 1.64 / 0.52 / 2.68 | 2.30 / 1.06 / 10.0 | 12.0 / 12.2 / 22.6 |
| JJ ladder, 4 cells, HB H=15 | 4.76 (4.59–5.29) | 0.851 (0.831–1.16) | 5.53 (5.10–12.6) | 5.13 / 1.74 / 7.90 | 2.06 / 1.14 / 9.44 | 12.0 / 12.1 / 22.5 |
| JJ ladder, 16 cells, HB H=3 | not compared¹ | | | | | |
| JJ ladder, 16 cells, HB H=7 | 5.14 (5.06–5.75) | 0.868 (0.764–0.945) | 6.00 (5.89–11.8) | 6.25 / 1.37 / 9.83 | 1.95 / 1.11 / 9.59 | 11.9 / 12.1 / 22.0 |
| JJ ladder, 16 cells, HB H=15 | 20.6 (20.4–24.1) | 2.52 (2.32–9.31) | 17.8 (17.3–21.1) | 19.8 / 5.20 / 29.5 | 2.26 / 1.09 / 9.71 | 14.3 / 12.5 / 23.4 |
| JJ ladder, 64 cells, HB H=3 | not compared¹ | | | | | |
| JJ ladder, 64 cells, HB H=7 | 13.4 (13.2–15.7) | 2.72 (2.54–2.85) | 21.7 (20.9–23.5) | 15.8 / 5.44 / 28.0 | 2.52 / 1.11 / 10.2 | 12.3 / 12.3 / 22.6 |
| JJ ladder, 64 cells, HB H=15 | 16.3 (16.1–18.2) | 11.0 (10.4–13.6) | 40.4 (40.1–45.4) | 20.3 / 19.5 / 53.4 | 2.54 / 1.12 / 10.5 | 12.3 / 12.0 / 23.8 |

¹ Three harmonics do not resolve these responses to the output budget. The
CD and CD+JC solutions, which solve the same discretization and agree to
within 4·10⁻⁶ of the budget, exceed it by a factor of 2.2–71 (truncation
error). The JC solutions fail the physical audit (Kirchhoff current law for
the single junction, anti-periodic symmetry for the 16- and 64-cell ladders)
or exceed the budget. All engines pass at H = 7 and H = 15, and all three
pass on the 4-cell H = 3 ladder.

Package load in the first-call worker was 1.9–3.0 s for CD, 2.8–3.2 s for JC
and 4.8–5.5 s for CD+JC.

### Accuracy agreement

Normalized errors of the timed candidates against the reference (budget = 1),
and normalized differences between the engines' solutions (the second
solution taken as reference in the formula above). The timed candidates may
come from different control levels; the last two columns compare solutions at
the same level.

| Workload | CD | JC | CD+JC | CD+JC vs CD, timed | CD+JC vs CD, level 10⁻¹⁰ | CD+JC vs CD, level 10⁻¹² | CD+JC vs JC, level 10⁻¹² |
|---|---:|---:|---:|---:|---:|---:|---:|
| Single JJ, HB H=7 | 2.1·10⁻⁵ | 2.4·10⁻³ | 1.8·10⁻⁵ | 3.5·10⁻⁶ | 3.5·10⁻⁶ | 3.5·10⁻⁶ | 1.1·10⁻⁴ |
| Single JJ, HB H=15 | 3.5·10⁻⁶ | 2.4·10⁻³ | 3.5·10⁻⁶ | 2.6·10⁻⁹ | 3.5·10⁻⁶ | 3.5·10⁻⁶ | 1.5·10⁻⁵ |
| JJ ladder, 4 cells, HB H=3 | 0.13 | 0.46 | 0.13 | 8.6·10⁻⁸ | 8.6·10⁻⁸ | 8.6·10⁻⁸ | 0.46 |
| JJ ladder, 4 cells, HB H=7 | 1.0·10⁻³ | 0.02 | 9.1·10⁻⁸ | 1.0·10⁻³ | 3.0·10⁻⁸ | 3.0·10⁻⁸ | 1.2·10⁻⁵ |
| JJ ladder, 4 cells, HB H=15 | 1.0·10⁻³ | 0.02 | 5.5·10⁻⁸ | 1.0·10⁻³ | 4.4·10⁻⁸ | 4.4·10⁻⁸ | 1.2·10⁻⁵ |
| JJ ladder, 16 cells, HB H=7 | 5.2·10⁻⁶ | 0.24 | 5.1·10⁻⁶ | 4.0·10⁻⁸ | 4.0·10⁻⁸ | 4.0·10⁻⁸ | 7.1·10⁻⁶ |
| JJ ladder, 16 cells, HB H=15 | 2.2·10⁻⁷ | 0.24 | 2.1·10⁻⁷ | 2.4·10⁻⁸ | 2.4·10⁻⁸ | 2.4·10⁻⁸ | 1.9·10⁻⁷ |
| JJ ladder, 64 cells, HB H=7 | 2.3·10⁻³ | 1.7·10⁻³ | 1.2·10⁻³ | 1.1·10⁻³ | 6.5·10⁻⁶ | 6.9·10⁻⁸ | 1.3·10⁻³ |
| JJ ladder, 64 cells, HB H=15 | 1.5·10⁻⁴ | 5.1·10⁻⁷ | 1.5·10⁻⁴ | 1.1·10⁻⁵ | 1.1·10⁻⁵ | 8.5·10⁻⁸ | 1.5·10⁻⁴ |

The backend's solution is the native solution to within Newton tolerance:
at matched levels 10⁻¹⁰ and 10⁻¹² the two differ by at most 1.1·10⁻⁵ of the
budget (3.5·10⁻⁶ up to 16 junctions, below 10⁻⁷ on the 64-cell ladders at
10⁻¹²), and by up to 1.1·10⁻³ at 10⁻⁸, where the native Newton iteration
stops earlier. At 10⁻¹² it agrees with direct JosephsonCircuits.jl
to within 1.3·10⁻³ of the budget for H ≥ 7; the residual differences are the
two packages' different sampling grids and stopping tests. At H = 3 the
backend inherits CircuitDynamics' discretization and therefore its truncation
error, not JosephsonCircuits.jl's. The repeat run produced identical
normalized errors for every candidate.

The full run comprised 223 worker processes: 130 warm candidates, 48
harmonic-refinement reference solves and 45 cold first-call analyses of
selected candidates. No accepted candidate produced a warning, crashed or timed out, and
every HB reference passed its convergence check. Rejected candidates were the
H = 3 cases above and JC at the loosest level on the 64-cell ladders (normalized
error 67).

### Repeatability

Warm medians (ms) of the repeat run and the resulting ratios:

| Workload | CD | JC | CD+JC | CD/JC | (CD+JC)/JC | CD/(CD+JC) |
|---|---:|---:|---:|---:|---:|---:|
| Single JJ, HB H=7 | 0.483 | 0.131 | 1.25 | 3.7 | 9.5 | 0.39 |
| Single JJ, HB H=15 | 1.61 | 0.420 | 1.54 | 3.8 | 3.7 | 1.04 |
| JJ ladder, 4 cells, HB H=3 | 0.704 | 0.148 | 1.56 | 4.7 | 10.5 | 0.45 |
| JJ ladder, 4 cells, HB H=7 | 1.61 | 0.375 | 2.43 | 4.3 | 6.5 | 0.66 |
| JJ ladder, 4 cells, HB H=15 | 5.69 | 0.873 | 5.60 | 6.5 | 6.4 | 1.02 |
| JJ ladder, 16 cells, HB H=7 | 5.12 | 0.858 | 6.38 | 6.0 | 7.4 | 0.80 |
| JJ ladder, 16 cells, HB H=15 | 21.8 | 2.25 | 17.4 | 9.7 | 7.8 | 1.25 |
| JJ ladder, 64 cells, HB H=7 | 12.9 | 2.41 | 20.8 | 5.3 | 8.6 | 0.62 |
| JJ ladder, 64 cells, HB H=15 | 15.2 | 9.69 | 38.7 | 1.6 | 4.0 | 0.39 |

Medians of the 4- to 64-cell ladders at H = 7 and H = 15 agree to within
20 %. The sub-millisecond single-junction and 4-cell H = 3 cases vary more
(CD+JC on the single junction at H = 7: 0.77 against 1.25 ms; JC on the
single junction at H = 15: 0.28 against 0.42 ms, and on the 4-cell H = 3
ladder 0.19 against 0.15 ms), so their ratios carry roughly ±40 %
uncertainty. The qualitative ordering, JC fastest
and CD+JC slowest except on the 16-cell H = 15 ladder, is the same in both
runs; on the single junction and 4-cell ladder at H = 15, CD and CD+JC are
at parity within that uncertainty.

### Native HB against the previous measurement

Warm medians (ms) of CD. The previous record measured solver sources
identical to `main` at `e3f96a3`, which this revision extends with the
backend and HB overhead changes only. `main` at `1584276` additionally
contains later, unrelated pull requests that this revision does not; it was
re-measured here, in the same session and under the same lock, with its own
harness (eager sparse result Jacobian, the only Jacobian storage it offers
besides dense).

| Workload | Previous record (`e3f96a3`) | `main` `1584276`, this session | This revision, full run | This revision, repeat | Speed-up vs record | Speed-up vs `main` | CD/JC, record → now |
|---|---:|---:|---:|---:|---:|---:|---|
| Single JJ, HB H=7 | 0.848 | 0.492 | 0.425 | 0.483 | 2.0× | 1.16× | 4.4 → 3.5 |
| Single JJ, HB H=15 | 1.98 | 1.63 | 1.35 | 1.61 | 1.5× | 1.21× | 4.4 → 4.9 |
| JJ ladder, 4 cells, HB H=3 | 1.01 | 0.593 | 0.657 | 0.704 | 1.5× | 0.90× | 2.7 → 3.5 |
| JJ ladder, 4 cells, HB H=7 | 2.56 | 1.96 | 1.71 | 1.61 | 1.5× | 1.15× | 7.5 → 4.2 |
| JJ ladder, 4 cells, HB H=15 | 7.19 | 7.36 | 4.76 | 5.69 | 1.5× | 1.55× | 8.1 → 5.6 |
| JJ ladder, 16 cells, HB H=7 | 7.52 | 7.78 | 5.14 | 5.12 | 1.5× | 1.51× | 9.1 → 5.9 |
| JJ ladder, 16 cells, HB H=15 | 29.4 | 27.4 | 20.6 | 21.8 | 1.4× | 1.33× | 12.3 → 8.2 |
| JJ ladder, 64 cells, HB H=7 | 21.1 | 18.6 | 13.4 | 12.9 | 1.6× | 1.39× | 7.8 → 4.9 |
| JJ ladder, 64 cells, HB H=15 | 49.8 | 45.3 | 16.3 | 15.2 | 3.1× | 2.77× | 4.1 → 1.5 |

The previous record was taken under a higher host load (1-minute average
10–16) and some of its small-case times are correspondingly higher; the
same-session `main` column is the controlled comparison. Against it the
speed-up is 1.15–1.55× on the 4- to 64-cell H = 7 and H = 15 ladders and
2.8× on the 64-cell, H = 15 ladder; the 4-cell H = 3 and single-junction
cases are within run-to-run variation. JC timings in the `main` run were
within 15 % of this revision's full run except on the single junction at
H = 15 (0.19 against 0.28 ms) and the 4-cell H = 3 ladder (0.16 against
0.19 ms). Allocation per native HB analysis fell by 1.5–4.4× against `main`
(88.4 → 20.3 MB on the 64-cell, H = 15 ladder; 51.4 → 19.8 MB on the 16-cell,
H = 15 ladder).

### Linear AC and DC

CD and JC only; these code paths are not changed by the backend or the HB
work.

| Workload | CD warm (ms) | JC warm (ms) | Faster | CD alloc (MB) | JC alloc (MB) | CD first call (s) | JC first call (s) |
|---|---:|---:|---|---:|---:|---:|---:|
| LC ladder, 1 cell, AC | 0.102 (0.088–0.350) | 0.116 (0.092–0.383) | CD 1.13× | 0.35 | 0.08 | 0.34 | 2.69 |
| LC ladder, 8 cells, AC | 0.184 (0.170–0.392) | 0.247 (0.128–1.78) | CD 1.34× | 0.61 | 0.13 | 0.33 | 2.68 |
| LC ladder, 32 cells, AC | 0.638 (0.477–36.1) | 0.397 (0.242–0.582) | JC 1.61× | 1.52 | 0.26 | 0.35 | 2.72 |
| LC ladder, 128 cells, AC | 1.93 (1.79–2.04) | 0.704 (0.563–1.07) | JC 2.74× | 5.11 | 0.84 | 0.35 | 2.63 |
| RLC ladder, 1 cell, AC | 0.104 (0.091–0.309) | 0.254 (0.116–0.425) | CD 2.44× | 0.37 | 0.08 | 0.34 | 2.66 |
| RLC ladder, 8 cells, AC | 0.353 (0.254–28.6) | 0.324 (0.160–0.507) | JC 1.09× | 0.78 | 0.17 | 0.35 | 2.87 |
| RLC ladder, 32 cells, AC | 0.760 (0.713–1.03) | 0.463 (0.303–0.807) | JC 1.64× | 2.15 | 0.45 | 0.34 | 2.70 |
| RLC ladder, 128 cells, AC | 3.21 (2.82–3.61) | 1.01 (0.870–1.09) | JC 3.16× | 7.57 | 1.61 | 0.35 | 2.63 |
| Single JJ, DC | 0.172 (0.142–0.594) | 0.082 (0.064–0.346) | JC 2.10× | 0.12 | 0.07 | 1.18 | 1.12 |

All AC and DC candidates met the budget with normalized errors below
4·10⁻⁸. At 1 and 8 cells, where both packages take a fraction of a
millisecond, the differences are within the observed spread; the
128-cell LC ladder, at parity in the previous record (JC 1.87 ms, with a
0.64 ms minimum), is now 2.7× faster with JC.

## Where the time goes

### The JosephsonCircuits backend

`profile_josephson_backend_hb.jl` times the stages of a warm
`solve_hb(problem; backend=:josephson)` call (median of 15, milliseconds, at
the harness's 10⁻⁸ level), by calling the extension's internals in the same
order as the public call. `josephson_revision_timing.jl` times
`hbnlsolve` alone on the direct adapter's circuit in each JosephsonCircuits
environment. Both ran under the lock after the harness runs.

| Workload | Backend call | Prepare (shared with CD) | Lowering | Upstream solve | Reconstruction | Residual and solution checks | Nonsingularity check | `hbnlsolve`, 0.5.4 | `hbnlsolve`, `0e7bb92` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Single JJ, H=7 | 0.56 | 0.11 | 0.09 | 0.16 | 0.01 | 0.07 | 0.07 | 0.06 | 0.33 |
| Single JJ, H=15 | 0.96 | 0.14 | 0.11 | 0.28 | 0.01 | 0.07 | 0.31 | 0.11 | 0.42 |
| 4 cells, H=15 | 5.56 | 0.43 | 0.34 | 1.77 | 0.04 | 0.15 | 1.82 | 0.52 | 1.74 |
| 16 cells, H=7 | 7.27 | 1.18 | 0.86 | 1.84 | 0.07 | 0.26 | 2.05 | 0.45 | 1.58 |
| 16 cells, H=15 | 16.4 | 1.26 | 0.88 | 5.95 | 0.11 | 0.33 | 7.41 | 1.94 | 5.27 |
| 64 cells, H=7 | 20.3 | 7.92 | 2.75 | 5.56 | 0.18 | 0.83 | 0.82 | 1.56 | 5.80 |
| 64 cells, H=15 | 39.9 | 8.09 | 2.74 | 24.7 | 0.31 | 1.08 | 1.79 | 7.11 | 21.6 |

*Lowering* is compatibility analysis, translation to the typed upstream
circuit, the upstream `compile` and mapping of the initial state;
*reconstruction* rebuilds the full CircuitDynamics state from node fluxes;
the *checks* evaluate the original CircuitDynamics residual and the
Josephson phase-domain solution check; the *nonsingularity check* applies the
native policy to the converged CircuitDynamics Jacobian (a sparse KLU
factorization when `n·(2H+1) ≤ 2000`, otherwise preconditioner pivots and a
GMRES probe).

- **Upstream solve.** At the pinned revision, `hbnlsolve` takes 2.7–5.5× as
  long as 0.5.4 on the same tuple-API circuit (21.6 against 7.1 ms on the
  64-cell, H = 15 ladder), and the backend's upstream solve takes about as
  long as, or less than, the pinned revision's direct call. On the 64-cell, H = 15 ladder
  this accounts for most of the difference between CD+JC (40 ms) and JC
  (11 ms). The upstream solver choice does not matter here:
  `JosephsonCircuits.Newton()` instead of the default `NewtonKrylov` gives
  the same time within 10 %, and solving on the minimal 2H + 1 grid instead
  of the grid derived from the oversampled problem saves at most 10 %.
- **Nonsingularity check.** On direct-sized problems the backend has no
  Newton factorization to reuse, so the check performs a full symbolic and
  numeric KLU factorization of the real-coordinate Jacobian: 28–45 % of the
  call on the 4- and 16-cell ladders (7.4 ms of 16.4 ms at 16 cells,
  H = 15, against 3.5 ms for the native solver's numeric refactorization).
  Above 2000 coordinates the matrix-free check costs 4–5 %.
- **CircuitDynamics-side work.** Lowering, reconstruction and the residual
  checks together take 8–30 % of the call, at most 4.1 ms (64-cell, H = 15
  ladder); lowering is the largest part.
- **Preparation** is identical to CD and is dominated at 64 cells by
  `compile_models` (below).

### Native HB

`profile_circuitdynamics_hb.jl` times the stages of `solve_hb` and attributes
CPU-profile samples to solver phases, as shares of the complete warm adapter
call (preparation, solve and output extraction).

| Ladder | Real coordinates | Jacobian nonzeros | Linear solver | Newton (ms) | Converged check (ms) | Newton linear solves | Newton residuals (FFT, devices) | Converged check | `compile_models` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| Single JJ, H=15 | 93 | 5 888 | direct | 0.64 | 0.13 | 62 % | 3 % | 14 % | 8 % |
| 4 cells, H=15 | 434 | 31 728 | direct | 3.04 | 0.90 | 68 % | 2 % | 20 % | 4 % |
| 16 cells, H=7 | 750 | 30 308 | direct | 2.79 | 0.54 | 60 % | 4 % | 12 % | 15 % |
| 16 cells, H=15 | 1550 | 126 180 | direct | 15.1 | 3.49 | 74 % | 2 % | 15 % | 6 % |
| 64 cells, H=7 | 2910 | 120 884 | GMRES | 1.89 | 0.60 | 12 % | 6 % | 4 % | 58 % |
| 64 cells, H=15 | 6014 | 503 988 | GMRES | 3.97 | 1.39 | 16 % | 14 % | 9 % | 46 % |

On the same cases at `main` `1584276`, the converged check took 22.8 ms and
the eager result Jacobian 6.5 ms on the 64-cell, H = 15 ladder (79 % of the
analysis together), and Newton on the 16-cell, H = 15 ladder 17.8 ms. Those
two post-convergence costs are now 1.4 ms and zero, and the direct path's
Newton iterations refactor a fixed sparsity pattern in place.

### Where CD remains slower than JC

- **Up to 16 junctions (direct solver):** 60–74 % of the analysis is the
  Newton iterations' sparse LU factorization of the real-coordinate
  Jacobian, and 12–20 % the converged check's refactorization. CD's general
  modified nodal formulation carries a branch current and a phase unknown per
  junction in 2H + 1 real coordinates: on the 16-junction ladder at H = 15
  that is 1550 coordinates and 1.3·10⁵ nonzeros, against 270 complex
  node-flux unknowns for JC (18 nodes × 15 modes). A reduced (phase or
  node-flux) formulation would address this; it is the dominant remaining gap (8.2× at 16 cells, H = 15).
- **64 junctions (GMRES):** Newton takes 2–4 ms; model compilation takes
  46–58 % of the analysis (about 7.5 ms), which the previous record traced
  mainly to a dense decomposition of the charge Jacobian (`_nl_spaces`). Reusing
  the compiled circuit, or a sparse decomposition, is the next largest
  opportunity; at H = 15 CD is now within 1.5× of JC.
- **Allocation:** the remaining native allocation is mostly in the direct
  solves (58–82 %) and, at 64 cells, `compile_models` (46–58 %).

### First call

In a fresh process the CD+JC first analysis takes 8.9–10.5 s, against
1.8–2.5 s for CD and 1.1 s for JC, after 5.0 s of package loading. A split
measurement in the backend environment (16-cell, H = 7 ladder, two fresh
processes) loaded both packages in 4.0 s; a first *native* solve then took
6.0 s, against about 1.9 s in the CircuitDynamics-only environment, and the
first backend solve after it a further 4.2 s. Loading JosephsonCircuits.jl
and its dependencies therefore invalidates part of CircuitDynamics.jl's
precompiled code, and the backend path itself is not precompiled.

## Limitations

- Shared host: absolute times carry tens of percent of uncertainty on the
  sub-millisecond cases, and the five-sample ranges are descriptive, not
  confidence intervals.
- Public-API comparison of different formulations, sampling and Newton
  controls, not an identical-algorithm or kernel benchmark. Control levels
  map to different residual definitions in the engines.
- JC and CD+JC use different JosephsonCircuits.jl code: the registered 0.5.4
  release for JC, which the backend does not support, and the pinned
  upstream revision for CD+JC. The revision effect is quantified above but is
  part of every CD+JC ratio.
- Every observation prepares and solves from scratch. Workflows that reuse a
  compiled circuit, a converged pump or a factorization across a parameter
  sweep were not measured.
- Only pump-only HB, DC and linear AC are compared. JosephsonCircuits.jl's
  linearized signal analysis (`hbsolve`), noise and quantum-efficiency
  outputs, and transient analysis are out of scope, as is multi-tone HB.
- Cold times include harness compilation and are not package latency; first
  call excludes package loading.

## Reproduce

From a checkout of the repository, with the root project instantiated:

```sh
JULIA=/path/to/julia   # Julia 1.11.1 was used

# Resolve the isolated environments (once): CircuitDynamics.jl with
# SuperconductingDevices.jl (this checkout), JosephsonCircuits.jl 0.5.4, and
# CircuitDynamics.jl with the pinned upstream revision.
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/setup.jl

# List the 21 cases, or validate a 3-case subset without timing.
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl --list
"$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/run.jl --smoke

# Full comparison (about 55 minutes); run nothing else CPU-intensive meanwhile.
OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 --project=. \
    benchmark/josephson_circuits/run.jl --benchmark \
    --expected-revision "$(git rev-parse HEAD)" --allow-large \
    --repetitions 5 --tolerances 1e-8,1e-10,1e-12 --timeout 240 \
    --output benchmark/results/josephson_circuits/performance-"$(git rev-parse --short HEAD)"

# Native HB stage times and profile shares.
OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 \
    --project=benchmark/josephson_circuits/circuitdynamics_env \
    benchmark/josephson_circuits/profile_circuitdynamics_hb.jl \
    single_jj_hb_h15 jj_ladder_n4_h15 jj_ladder_n16_h7 jj_ladder_n16_h15 jj_ladder_n64_h7 jj_ladder_n64_h15

# Backend stage times, and hbnlsolve alone in each JosephsonCircuits environment.
B=benchmark/josephson_circuits
OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 --project=$B/josephson_backend_env \
    $B/profile_josephson_backend_hb.jl single_jj_hb_h7 single_jj_hb_h15 jj_ladder_n4_h15 \
    jj_ladder_n16_h7 jj_ladder_n16_h15 jj_ladder_n64_h7 jj_ladder_n64_h15
for env in josephson_env josephson_backend_env; do
    OPENBLAS_NUM_THREADS=1 "$JULIA" --startup-file=no --threads=1 --project=$B/$env \
        $B/josephson_revision_timing.jl single_jj_hb_h7 single_jj_hb_h15 jj_ladder_n4_h15 \
        jj_ladder_n16_h7 jj_ladder_n16_h15 jj_ladder_n64_h7 jj_ladder_n64_h15
done
```

`--expected-revision` names the commit whose solver sources (`src`, `ext`,
`models`, `helpers`, `lib/SuperconductingDevices`, `Project.toml`) the checkout must match; the run refuses
to start, or stops, if they differ or change, and records their git tree ids
and the hashes of the harness files and of the environments' project and
manifest files. Cases above 32 cells require `--allow-large`, and `--cases`
selects a subset. The run exits nonzero when a case cannot be compared, as
for the three H = 3 cases above. An existing output directory is never
overwritten.

Each run writes, under `benchmark/results/josephson_circuits/` (not
version-controlled): `report.csv` and a self-contained `report.html` with the
compared cases, three-engine timings and ratios; `candidates.csv` with every
candidate, its control level, normalized error, timings, first-call and
package-load times and rejection reason; `manifest.toml` with the source
revision, solver tree ids, harness hashes, environment manifests, the
upstream JosephsonCircuits revision and host; and per-case directories with
requests, raw outputs, audits, references and worker logs.

The harness has its own tests:

```sh
for t in protocol worker runner; do
    "$JULIA" --startup-file=no --project=. benchmark/josephson_circuits/test_$t.jl
done
# Adapter checks for CircuitDynamics.jl, JosephsonCircuits.jl and the backend,
# each in its own environment.
"$JULIA" --startup-file=no --threads=1 --project=benchmark/josephson_circuits/circuitdynamics_env \
    benchmark/josephson_circuits/test_adapters.jl
JOSEPHSON_BENCHMARK_BACKEND=josephson "$JULIA" --startup-file=no --threads=1 \
    --project=benchmark/josephson_circuits/josephson_env \
    benchmark/josephson_circuits/test_adapters.jl
JOSEPHSON_BENCHMARK_BACKEND=circuitdynamics_josephson "$JULIA" --startup-file=no --threads=1 \
    --project=benchmark/josephson_circuits/josephson_backend_env \
    benchmark/josephson_circuits/test_adapters.jl
```

Setting `JOSEPHSON_BENCHMARK_EXTENDED=true` and
`JOSEPHSON_BENCHMARK_LARGEST=true` adds harmonic-refinement checks on larger
fixtures for any engine; for the backend, the adapter test also checks that
it reproduces the native solution of the same prepared problem.

### Conventions

Physical loads, capacitances, junction resistances and source currents are
identical for every engine; a JosephsonCircuits.jl port is a marker, so each
port of the direct JC circuit carries exactly one explicit 50 Ω resistor,
while the backend lowers CircuitDynamics' current source to an unterminated
upstream port and its resistors one to one. CircuitDynamics.jl takes
frequencies in Hz, JosephsonCircuits.jl angular frequencies. Nonzero HB
coefficients are half-peak (a pump `Ipeak·cos ωt` is passed as `Ipeak/2`); DC
is not halved. Junction voltages obey `V_h = i·h·ω·Φ₀/2π·φ_h`. The unbiased
ladder is compared without its DC column (JosephsonCircuits.jl `dc=false`);
the CircuitDynamics.jl adapters check that their DC phases and voltages are
zero before dropping them. JosephsonCircuits.jl stores an imaginary part in
its DC coefficient that its inverse transform ignores; the direct adapter
records it and compares the real part.

## Previous measurement (7 December 2026)

Solver sources identical to `main` at `e3f96a3`, JosephsonCircuits.jl 0.5.4,
the same harness without the backend engine, with the CircuitDynamics.jl
adapter requesting an eager sparse result Jacobian; host load average 10–16.
CD-only HB stage costs measured then (post-convergence check and result
Jacobian assembly, 78 % of the 64-cell, H = 15 analysis) are superseded by
[Native HB](#native-hb) above. Warm medians in milliseconds with min–max
ranges; cold is the wall time of a one-analysis worker process.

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

### Sources

- [JosephsonCircuits.jl documentation](https://josephsoncircuits.org/stable/)
- [JosephsonCircuits.jl 0.5.4 solver API](https://github.com/kpobrien/JosephsonCircuits.jl/blob/v0.5.4/src/hbsolve.jl)
- [JosephsonCircuits.jl revision 0e7bb92](https://github.com/kpobrien/JosephsonCircuits.jl/tree/0e7bb92f174f82b434e6834dd24fedda407c3f54)
