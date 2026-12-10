# Performance

```@meta
Description = "CircuitDynamics.jl performance: benchmark methodology, comparisons with LTspice and scikit-rf, scaling of sparse circuit analyses, nonlinear transient and start-up latency."
```

This page summarizes measured performance and states how it was measured.
[Comparison with LTspice](benchmarks.md) covers the accuracy-matched transient
benchmark in detail, and [Speeding up simulations](optimization.md) explains
the settings that trade speed against accuracy.

## Methodology

Unless stated otherwise, all figures were measured as follows.

| Item | Value |
|---|---|
| Hardware | Apple M1 Max, 10 cores, macOS (arm64) |
| Software | Julia 1.11.1; Python 3.12.7 with scikit-rf 2.3.0, NumPy 2.5.5 and SciPy 1.18.1 for comparisons; LTspice XVII for macOS |
| Threads | one Julia thread and `OPENBLAS_NUM_THREADS=1`, except where thread counts are given |
| Warm time | median of repeated calls after a warm-up call in the same process (compilation excluded) |
| Cold time | a fresh `julia --startup-file=no` process, including package loading and any compilation not covered by the precompiled workloads |
| LTspice time | the simulator's logged "Total elapsed time" (excludes process start-up), unless a process wall time is given |
| Host | not a dedicated benchmark machine; background load changes absolute times by tens of percent, so ratios are more reliable than absolute values |

The complete records, with every table and the commands to reproduce them,
are in the repository under
[`docs/benchmarks/`](https://github.com/CircuitDynamics/CircuitDynamics.jl/tree/main/docs/benchmarks).

## Comparison with LTspice

At matched accuracy, CircuitDynamics.jl is faster than LTspice on linear
interconnect (1.2–3.8× on RC and RLC ladders, up to 38× on 2-D RC meshes) and
on CMOS ring oscillators and inverter chains from about ten stages (1.1–2.4×).
On small device circuits that LTspice completes in a few milliseconds it is
at parity or faster on six of eight decks (1.0–2.1×) and slower on the other
two (0.34× and 0.76×); a fresh Julia process needs about 2 s to its first
result.
See [Comparison with LTspice](benchmarks.md) for the method, the full results
and the reasons.

## AC sweep against scikit-rf and LTspice

The workload is the S21 sweep of an N-section LC low-pass ladder (100 nH
series and 40 pF shunt per section, 50 Ω image impedance) between 50 Ω
terminations, over 351 log-spaced points from 100 kHz to 316 MHz.

![N-section LC ladder](assets/ladder.svg)

| Sections | CircuitDynamics.jl | scikit-rf | LTspice (logged) | LTspice (process) |
|---:|---:|---:|---:|---:|
| 10 | 2.19 ms | 1.03 ms | 2 ms | 69 ms |
| 100 | 5.91 ms | 6.97 ms | 14 ms | 82 ms |
| 1000 | 48.1 ms | 66.5 ms | 143 ms | 212 ms |

- CircuitDynamics.jl times `run_netlist` on the SPICE deck (parse, compile,
  full `.ac` sweep), median of 7 runs; scikit-rf cascades `DefinedGammaZ0`
  media, median of 7 runs after a warm-up.
- CircuitDynamics.jl is 1.2× and 1.4× faster than scikit-rf at 100 and 1000
  sections and about 2× slower at 10 sections, where parsing and compilation
  dominate. Ladder-shaped circuits are solved per frequency by an O(N)
  elimination, with every node voltage and branch current still available.
- CircuitDynamics.jl and scikit-rf agree to 4.3·10⁻¹¹ (maximum |ΔS21| at 1000
  sections). LTspice differs from both by up to 4·10⁻² near the 159 MHz
  cutoff, consistent with the series resistance that LTspice adds to
  inductors by default (see [Model agreement](benchmarks.md#Model-agreement)).

Reproduce with `benchmark/three_way/bench.py --sizes 10 100 1000 --reps 7`
(requires scikit-rf, `spicelib` and LTspice); results are stored in
`benchmark/three_way/results.json`.

## RF network kernels against scikit-rf

Two-port networks with 100000 frequency points, `ComplexF64`/`complex128`,
median of 15 samples after three warm-ups, single-threaded BLAS in both
runtimes:

| Operation | scikit-rf | CircuitDynamics.jl | Ratio |
|---|---:|---:|---:|
| Two-port Redheffer cascade | 4.02 ms | 1.29 ms | 3.1× |
| Network-object cascade | 4.46 ms | 3.07 ms | 1.45× |
| S to Z conversion, real 50 Ω references | 425 ms | 31.3 ms | 13.6× |

The in-place `cascade!` kernel allocates nothing after compilation. scikit-rf
regularizes near-singular matrices during S-to-Z conversion, whereas
CircuitDynamics.jl raises an error; the benchmark inputs are well
conditioned. `benchmark/parity.jl` checks 66 conversions, connections and
Touchstone orderings against a pinned scikit-rf checkout.

## Scaling of sparse analyses

Assembly is sparse with a fixed Jacobian pattern, so linear analyses scale
almost linearly with circuit size. Fitted exponents ``t \propto n^p`` up to
10⁵ unknowns (`benchmark/scaling.jl`):

| Circuit | Compile | DC | AC | Linear TD |
|---|---:|---:|---:|---:|
| RC ladder | 1.32 | 1.18 | 1.03 | 1.02 |
| RLC line | 1.18 | 1.08 | 1.04 | 0.99 |
| 2-D RC mesh | 1.16 | 1.20 | 1.21 | 1.00 |
| Resonator chain | 1.25 | 1.13 | 1.04 | 1.02 |

On a 10⁴-node RC ladder, `compile_netlist` takes about 5 ms and a 100-point AC
sweep about 0.4 s. 2-D meshes grow faster in AC and DC because of LU
fill-in. AC frequency points run in parallel with bitwise-identical results:
on 10⁴ unknowns, 4 threads are 2.3–2.4× and 8 threads 3.1–3.8× faster than
one. The test suite gates these exponents (`test/performance/`).

## Nonlinear transient

A diode ladder (10 Ω / 1 nF sections with a catalog diode at every node,
100 ns of a 100 MHz sine, 51 outputs, adaptive trapezoidal rule), measured
with `benchmark/scaling.jl --td-report` on 2026-12-07:

| Unknowns | 1 thread | 4 threads |
|---:|---:|---:|
| 402 | 15 ms | — (below the threading threshold) |
| 4002 | 145 ms | 157 ms |
| 40002 | 1.52 s | 1.31 s |

A warm time step allocates nothing (gated by the test suite). Device kernels
run on threads from 1024 devices and output samples from 2048 unknowns, with
results bitwise identical to the serial path. Modified Newton with Jacobian
reuse (the default from 64 unknowns) pays off when factorization dominates,
for example on 2-D meshes; on the diode ladder, device evaluation dominates.

**Parameter sweeps.** [`sweep`](@ref) runs independent points in parallel: 32
points of compile, DC and transient analysis of the 402-unknown ladder take
0.78 s serially and 0.28 s on 4 threads (2.85×), with results identical to the
serial run.

**Harmonic balance.** A 402-unknown diode ladder with 15 harmonics solves in
about 20 ms (see [Harmonic balance](harmonic-balance.md#Performance)).

**Comparison with JosephsonCircuits.jl.** On pumped Josephson-junction
circuits, JosephsonCircuits.jl 0.5.4 is currently 1.5–8.2× faster than the
native CircuitDynamics.jl HB solver at matched output accuracy (1.5× on the
64-junction ladder at 15 harmonics). The optional
[JosephsonCircuits backend](josephson-backend.md) returns the same solutions
as the native solver but is currently 3.7–8.6× slower than calling
JosephsonCircuits.jl 0.5.4 directly, and slower than the native solver on most
of these circuits. On linear AC ladders the two packages are within 2.5× of
each other in either direction up to 8 cells. The
[comparison record](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/docs/benchmarks/josephson-circuits-comparison.md)
gives the method, the full three-way results and a breakdown of where the
harmonic-balance time goes.

**Model reduction.** PRIMA reduces a 316×316 RC mesh to an order-32 model whose
transient runs in milliseconds (see [Model reduction](reduction.md#PRIMA-and-SPRIM)).

## Start-up latency

Precompilation after installing or changing the package takes about two
minutes. In a fresh process `using CircuitDynamics` takes about 1.4 s, almost
all of it loading the package image. Precompiled workloads cover SPICE decks
with diodes, BJTs, MOSFETs, JFETs, switches and behavioral sources;
DC/AC/transient/HB analyses; PRIMA; and sweeps. The first `run_netlist` of a
covered small deck then takes 35–180 ms, and its first result arrives
1.5–1.7 s after the process starts. User-written `@device` kernels compile on
first use.

For command-line use, a custom system image removes the loading time:
`julia app/build_sysimage.jl` builds one with
[PackageCompiler.jl](https://github.com/JuliaLang/PackageCompiler.jl) (not a
package dependency; the script installs it in a separate environment), after
which a small deck's first result arrives 0.25–0.35 s after the process
starts. Rebuild the image after updating the package. See the repository's
[`app/README.md`](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/app/README.md)
for the options.

## Reproducing measurements

| Script | Measures |
|---|---|
| `benchmark/scaling.jl` | compile/DC/AC/TD scaling on ladders, meshes and diode circuits; `--td-report`, `--sweep-report` |
| `benchmark/parity/run.jl` | matched-accuracy comparison with LTspice (requires LTspice) |
| `benchmark/parity/profile_decks.jl` | where a warm `run_netlist` spends its time |
| `benchmark/three_way/bench.py` | AC sweep against scikit-rf and LTspice |
| `benchmark/reference.py`, `benchmark/run.jl`, `benchmark/report.py` | RF kernels against scikit-rf |
| `benchmark/user_component_parity.jl` | cost of one component written as a primitive, catalog model, `@device` or affine law |
| `benchmark/linear_block_folding.jl` | user-written and vector-fitted linear blocks against primitives |
| `benchmark/latency_mor.jl` | partitioned refactorization, bypass, reduced TD |
| `benchmark/prima_mesh.jl` | PRIMA on a large RC mesh |
| `benchmark/output_selection.jl` | output-driven pruning and PRIMA blocks |
| `benchmark/josephson_circuits/run.jl` | budget-matched comparison with JosephsonCircuits.jl and the JosephsonCircuits HB backend (separate environments) |
| `app/latency.jl`, `app/latency_using.jl`, `app/latency_decks.jl`, `app/latency_cold.jl` | start-up latency (`latency_cold.jl`: fresh processes per deck, optionally with a system image) |
| `test/performance/` | allocation, scaling-exponent and threading gates run by the test suite |

Each script documents its command line. Run benchmarks with
`OPENBLAS_NUM_THREADS=1` and sequentially, not concurrently with other
benchmarks.
