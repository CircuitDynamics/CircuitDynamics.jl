# Comparison with LTspice

```@meta
Description = "Accuracy-matched transient benchmarks of CircuitDynamics.jl against LTspice on RC/RLC interconnect, meshes, CMOS oscillators, logic chains and small device circuits."
```

This page compares CircuitDynamics.jl with LTspice on identical SPICE decks at
matched accuracy: for each circuit, CircuitDynamics.jl's tolerance settings are
tightened until its error is no larger than LTspice's error at LTspice's default
settings, and the run times are compared at that point. The complete record,
including every generated table, the supporting measurements and the
reproduction commands, is in the repository file
[`docs/benchmarks/ltspice-parity.md`](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/docs/benchmarks/ltspice-parity.md).

## Summary

- **Linear interconnect is faster**: 2.4–3.8× on RC ladders of 10² to 10⁵
  sections, 1.2–2.3× on RLC ladders, and 3.2×, 10.4× and 37.9× on 2-D RC
  meshes of 10², 32² and 100² nodes. The advantage grows with circuit size.
- **Oscillators and logic are at parity or faster**: 1.0× on a 5-stage CMOS
  ring oscillator, 1.7–2.3× from 11 to 101 stages, and 1.1× and 2.4× on
  inverter chains of 10 and 100 stages.
- **Small device circuits are mostly at parity or faster**: on circuits of
  7–12 unknowns, which LTspice completes in 2–13 ms, CircuitDynamics.jl is
  1.0–2.1× as fast as LTspice on the diode bridge, BJT amplifier, op-amp
  filter, diode clippers and the abrupt buck converter, and slower on the
  smooth buck converter (0.76×) and the transformer rectifier (0.34×).
- **Cold start is slower**: a fresh Julia process needs about 1.7–2.4 s to the
  first result; an LTspice process about 0.06–0.1 s.
- **The device models agree** to 10⁻⁶–10⁻⁴ of the signal swing, with the
  documented exceptions listed under [Model agreement](#Model-agreement).

## Methodology

### Circuits

`benchmark/parity/decks.jl` generates every deck, and both simulators read the
same file. `.save` limits both simulators to the probed vectors.

| Family | Sizes | Contents |
|---|---|---|
| RC ladder | 10²–10⁵ sections | 10 Ω / 0.1 pF sections, 1 V pulse train with 0.1 ns edges, 20 ns |
| RLC ladder | 10²–10⁴ sections | lumped 50 Ω line: 0.5 Ω / 1 nH / 0.4 pF, matched ends, 5 ns |
| 2-D RC mesh | 10²–316² nodes | 10 Ω / 0.1 pF grid driven at a corner, 10 ns |
| CMOS ring oscillator | 5–101 stages | level-1 MOS with overlap capacitances and 20 fF loads; metric: mean period |
| CMOS inverter chain | 10–1000 stages | 8 ns pulse train; metric: edge time |
| Small device circuits | 7–12 unknowns | diode bridge, BJT common-emitter amplifier, op-amp Sallen–Key filter, transformer rectifier, diode clippers driven by `B` sources, buck converters with smooth and abrupt switches |

### Matched accuracy

1. **Tight references.** Each simulator runs the same deck with
   `.options reltol=1e-7 trtol=0.1` and no step longer than the output spacing.
   Each simulator's error is measured against its own tight reference, so the
   comparison measures discretization error, not model differences.
2. **Error.** The maximum over the probed signals and over the simulator's own
   output points of |x − reference|. Oscillators use the relative error of the
   mean period, inverter chains the edge time.
3. **Matching.** CircuitDynamics.jl is run with its defaults and with a sweep
   of settings: the exact linear engine with TMAX = TSTEP/2, /4 and /8 (linear
   decks), the adaptive engine at `reltol` from 1e-2 to 1e-5, and the adaptive
   engine with `force_output_steps=true`. The *matched configuration* is the
   fastest setting whose error is at most LTspice's error at its defaults.
4. **Verification.** A comparison is *verified* when the uncertainty of both
   references (the change from `reltol=1e-6` to `1e-7`, plus an interpolation
   estimate for LTspice) is at most 10 % of the LTspice error being matched.

### What is timed

- **LTspice:** the simulator's own logged "Total elapsed time" (1 ms
  resolution), median of three batch runs (`LTspice -b`) after a first run.
  This excludes process start-up.
- **CircuitDynamics.jl, warm:** median of up to five `run_netlist` calls after
  a warm-up call in the same process. The timed scope (parse, elaborate,
  compile, operating point, transient, result vectors) matches LTspice's
  logged time.
- **CircuitDynamics.jl, cold:** a fresh `julia --startup-file=no` process per
  case: `using CircuitDynamics` plus the first `run_netlist`, with the
  package's precompiled workloads and no custom system image.

### Environment

Apple M1 Max (10 cores), macOS, Julia 1.11.1, LTspice XVII for macOS. Both
simulators run single-threaded (`--threads=1`, `OPENBLAS_NUM_THREADS=1`); a
separate pass re-times the larger cases with four Julia threads. The machine
was not dedicated to the benchmark, and the system load is recorded per case
in the full record.

## Results

Speed-up is LTspice's logged time divided by CircuitDynamics.jl's matched time;
values above 1 mean CircuitDynamics.jl is faster. Configuration labels:
`lin_h2` and `lin_h4` are the linear engine with TMAX = TSTEP/2 and /4,
`rt3e-04` is the adaptive engine at `reltol=3e-4`, `+fos` adds
`force_output_steps=true`, and `default` is the deck unchanged.

| Family | Size | Unknowns | LTspice (s) | CircuitDynamics.jl (s) | Matched configuration | Speed-up |
|---|---:|---:|---:|---:|---|---:|
| RC ladder | 100 | 102 | 0.017 | 0.0059 | `rt3e-03` | 2.9× |
| RC ladder | 1000 | 1002 | 0.157 | 0.064 | `lin_h2` | 2.4× |
| RC ladder | 10000 | 10002 | 2.78 | 0.740 | `lin_h2` | 3.8× |
| RC ladder | 100000 | 100002 | 73.3 | 23.4 | `rt1e-04` | 3.1× ¹ |
| RLC ladder | 100 | 303 | 0.031 | 0.015 | `lin_h2` | 2.0× |
| RLC ladder | 1000 | 3003 | 0.309 | 0.262 | `lin_h4` | 1.2× |
| RLC ladder | 10000 | 30003 | 6.29 | 2.79 | `lin_h4` | 2.3× |
| RC mesh | 10×10 | 102 | 0.025 | 0.0079 | `rt3e-04` | 3.2× |
| RC mesh | 32×32 | 1026 | 0.961 | 0.093 | `lin_h2` | 10.4× |
| RC mesh | 100×100 | 10002 | 49.6 | 1.31 | `lin_h2` | 37.9× |
| RC mesh | 316×316 | 99858 | did not finish in 1800 | 39.4 (default) | — | — ¹ |
| CMOS ring oscillator | 5 stages | 7 | 0.010 | 0.0096 | `rt1e-02+fos` | 1.0× |
| CMOS ring oscillator | 11 stages | 13 | 0.057 | 0.034 | `rt1e-03+fos` | 1.7× |
| CMOS ring oscillator | 21 stages | 23 | 0.192 | 0.101 | `rt1e-03+fos` | 1.9× |
| CMOS ring oscillator | 51 stages | 53 | 1.14 | 0.653 | `rt3e-04+fos` | 1.7× |
| CMOS ring oscillator | 101 stages | 103 | 4.41 | 1.90 | `rt3e-04` | 2.3× |
| CMOS inverter chain | 10 stages | 15 | 0.014 | 0.012 | `rt1e-04` | 1.1× |
| CMOS inverter chain | 100 stages | 105 | 0.379 | 0.156 | `rt1e-02+fos` | 2.4× |
| CMOS inverter chain | 1000 stages | 1005 | 33.3 | 23.8 | `rt3e-04` | 1.4× ¹ ² |
| Diode bridge | | 9 | 0.004 | 0.0027 | `default` | 1.5× |
| BJT amplifier | | 12 | 0.003 | 0.0014 | `default` | 2.1× |
| Op-amp filter | | 12 | 0.004 | 0.0026 | `rt3e-04` | 1.5× |
| Transformer rectifier | | 8 | 0.003 | 0.0088 | `rt3e-04` | 0.34× |
| Diode clipper, `B` source of `V()` | | 7 | 0.002 | 0.0020 | `rt3e-04` | 1.0× |
| Diode clipper, `B` source of `time` | | 7 | 0.002 | 0.0017 | `rt3e-03` | 1.2× |
| Buck converter, smooth switch | | 8 | 0.013 | 0.017 | `default` | 0.76× |
| Buck converter, abrupt switch | | 8 | 0.013 | 0.013 | `rt3e-03` | 1.0× |

¹ Large-tier run; not repeated with the current transient output path.
² Verified against CircuitDynamics.jl's reference only: LTspice's tight
reference did not finish within 600 s.

A 21-stage ring oscillator with the intrinsic MOS gate charge (`tox`) has no
result: CircuitDynamics.jl could not produce a tight reference for it (see
[Known limitations](#Known-limitations)).

**Operating point and AC.** On the BJT amplifier, CircuitDynamics.jl's `.op`
takes 0.39 ms and its `.ac` 1.0 ms warm (LTspice: 1 ms each, logged); the
two simulators' results agree to 3·10⁻⁶ V (operating point) and 1.5·10⁻⁶
relative (AC).

**Threads.** With four Julia threads the matched times of the cases with at
least 1000 unknowns are 0.85–1.11× their single-thread times, so the results
above are representative of multi-threaded runs at these sizes.

**Cold start.** In a fresh process `using CircuitDynamics` takes 1.4–1.8 s,
and the first `run_netlist` of a deck covered by the precompiled workloads
0.07–0.5 s; the first result of a small deck arrives 1.7–2.4 s after the
process starts. An LTspice batch process takes 0.06–0.1 s for the same small
decks.

## When to expect CircuitDynamics.jl to be faster or slower

**Faster: large linear interconnect.** Both simulators take a similar number
of time steps; the difference is the cost per step. CircuitDynamics.jl's exact
linear engine factors the step matrix once and then only back-substitutes,
so its time per step grows roughly linearly with circuit size. LTspice's time
per step grows much faster, most visibly on 2-D meshes, where the sparse
factorization has substantial fill-in. From 10² to 10⁴ nodes LTspice's run
time on the mesh grows about 2000×; CircuitDynamics.jl's about 120×.

**Faster: larger oscillators and logic.** Sparse Jacobians and factorization
reuse keep the cost per step low as the number of devices grows: from 5 to
101 ring stages LTspice's time per accepted step grows 29× and
CircuitDynamics.jl's 7×.

**Small device circuits: at parity, with two exceptions.** When the whole
LTspice run takes a few milliseconds, the cost per step and the number of
steps decide:

- *Cost per step.* An accepted step costs about 2.6–5 µs on these decks,
  against about 2 µs for LTspice; the buck converter with a smooth switch
  (0.76×) takes fewer steps than LTspice and is slower per step.
- *Steps for the max-norm match.* The transformer rectifier's error is a
  narrow spike at the diode turn-off; matching LTspice's maximum error needs
  `reltol=3e-4` (0.34×).
- *Per-output work and setup* are small: about 0.1–0.3 µs per output point,
  with fast or algebraic unknowns projected only where the step's midpoint
  check or a step-level screen does not already pass, and 0.2–1.4 ms for
  parsing, elaboration and compilation. The default model catalog is built
  once per session.
- *Step control.* The default `trtol = 7` follows SPICE3 (LTspice documents
  `trtol = 1`); with the algebraic midpoint check the default error is at or
  below LTspice's on these decks except the transformer rectifier (1.1×).

**Slower: cold start.** Loading the package image takes about 1.5–1.8 s per
process, and device kernels not covered by the precompiled workloads compile
on first use. For repeated runs,
keep one Julia session open; for command-line use, build a system image as
described in the repository's `app/README.md`.

To choose settings for other accuracy-matched runs, see
[Choosing settings for accuracy-matched runs](@ref) in the optimization guide.

## Model agreement

The tight references of the two simulators agree to 10⁻⁶–10⁻⁴ of the signal
swing for RC networks, diodes, BJTs, level-1 MOSFETs with overlap
capacitances and `B` sources: ring-oscillator periods agree to
2.5–6·10⁻⁶ relative (1.6·10⁻⁴ at 101 stages) and inverter-chain edges to
0.15–1 ps. The switch transition differs slightly (1.2·10⁻³ of the swing on
the buck converters). Known differences:

- **LTspice inductors are not ideal by default.** LTspice adds a series
  resistance and a finite parallel resistance to an inductor unless `Rser` and
  `Rpar` are given. On the RLC ladder this changes the waveform by 0.04 V; with
  `Rser=0 Rpar=1e30` on every inductor the simulators agree to 1·10⁻⁵ V.
- **Intrinsic MOS gate charge.** With `tox`, LTspice uses Meyer capacitances
  and CircuitDynamics.jl a charge-conserving gate-charge model, so the
  waveforms differ.
- **MOS junction capacitances.** `CBD` and `CBS` are voltage-dependent in
  LTspice and constant in CircuitDynamics.jl; the benchmark decks omit them.

## Known limitations

- **Tight tolerances with the intrinsic MOS gate charge.** The gate-charge
  model has a discontinuous trans-capacitance at the saturation edge, and the
  adaptive engine stops with a minimum-step error for `reltol ≤ 1e-5` when
  `tox` is given. Use the default tolerances or omit `tox`.
- **First-run compilation.** Device kernels outside the precompiled
  workloads compile on first use, and a `B` source of `time` specializes the
  transient engine on its source law (about 0.9 s on first use). `B`-source
  expressions themselves are interpreted and do not trigger compilation.
- **Default TMAX for linear decks.** Without an explicit TMAX the linear
  engine steps at the output spacing TSTEP, which is 2.2–2.8× less accurate
  than LTspice's default on ladders and meshes. Set TMAX = TSTEP/2 to match
  LTspice's default accuracy.
- **LTspice element options.** Inductor and capacitor parasitics given as
  instance options (`Rser`, `Rpar`, `Cpar`, `Lser`) and level-1 MOS `CBD`/`CBS`
  depletion parameters are not read; model them as explicit elements.

## Reproducing the results

The benchmark needs LTspice for macOS at
`/Applications/LTspice.app/Contents/MacOS/LTspice` (or set `LTSPICE`). From the
repository root:

```sh
export OPENBLAS_NUM_THREADS=1
julia --startup-file=no --project=. benchmark/parity/run.jl --threads 4
julia --startup-file=no --project=. benchmark/parity/run.jl --report-only --threads 4 --docs
```

The first command runs the default tier (about 1.5 hours); the second writes
the generated tables into `docs/benchmarks/ltspice-parity.md`. The record lists
the commands for the large tier, the cold-start pass, other integration
methods and every supporting measurement.
