# LTspice parity benchmark: record

This is the reproducible record of the matched-accuracy comparison between
CircuitDynamics.jl and LTspice. The user-facing summary, with guidance on when
to expect CircuitDynamics.jl to be faster or slower, is the
[Comparison with LTspice](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/benchmarks/)
page of the manual. This file holds the complete method, the generated result
tables and the supporting measurements behind that page.

The tables between the `parity:begin` and `parity:end` markers are written by
`benchmark/parity/run.jl --docs` and must not be edited by hand. Tables
outside the markers are copied from the markdown output of the helper scripts
named with each table (see [Reproduce](#reproduce)).

## Environment

| Item | Value |
|---|---|
| Hardware | Apple M1 Max, 10 cores, macOS (arm64) |
| Julia | 1.11.1, one Julia thread (`--threads=1`), `OPENBLAS_NUM_THREADS=1` |
| LTspice | LTspice XVII for macOS, batch mode (`LTspice -b deck.cir`) |
| Host load | Not a dedicated machine; the 1-minute load average at the start and end of every case is recorded in the cold-start table |

Rows for `rc_ladder_100000`, `rc_mesh_316x316`, `cmos_chain_1000` and
`cmos_ring_tox_21` come from a separate large-tier run and were not repeated
with the current transient output path. The rows of the small decks
(`rc_ladder_100`, `rlc_ladder_100`, `rc_mesh_10x10`, `diode_bridge`, the three
`bjt_ce_*` cases, `cmos_ring_5`, `cmos_ring_11`, `cmos_chain_10`,
`opamp_filter`, `transformer_rect`, both clippers and both buck converters)
were re-measured with the current code, including the algebraic midpoint
step control and the reduced per-deck overhead (cached model catalog,
step-level screening of dense-output projections); the remaining rows predate
those changes. The cold columns of the re-measured rows come from the same
run (no separate cold pass).

## Summary

At matched accuracy (CircuitDynamics.jl's error at most LTspice's default
error, each measured against its own tight reference), single thread, warm
`run_netlist` time against LTspice's logged run time:

- **Linear interconnect.** CircuitDynamics.jl is faster on every linear deck:
  RC ladder 2.9×, 2.4× and 3.8× (10², 10³ and 10⁴ sections) and 3.1× at
  10⁵ sections; RLC ladder 2.0×, 1.2× and 2.3× (303, 3003 and 30003
  unknowns); 2-D RC mesh 3.2× (10×10), 10.4× (32×32) and 37.9× (100×100).
  On the 316×316 mesh LTspice did not finish its default run within 1800 s;
  CircuitDynamics.jl's default run takes 39 s (no matched result).
- **Oscillators and logic.** CircuitDynamics.jl is at parity with LTspice on
  the 5-stage ring (1.0×) and faster from there: CMOS ring oscillators 1.7×
  (11 stages) to 2.3× (101 stages), inverter chains 1.1× (10 stages), 2.4×
  (100 stages) and 1.4× (1000 stages, unverified reference).
- **Small device circuits** (7–12 unknowns), which LTspice completes in
  2–13 ms: CircuitDynamics.jl is faster on the diode bridge (1.5×), the BJT
  amplifier (2.1×), the op-amp filter (1.5×) and the clipper driven by a `B`
  source of `time` (1.2×), at parity on the other clipper and the buck
  converter with an abrupt switch (1.0×), and slower on the buck converter
  with a smooth switch (0.76×) and the transformer rectifier (0.34×).
- **Operating point and AC.** On the BJT amplifier `.op` takes 0.39 ms and
  `.ac` 1.0 ms warm; LTspice logs 1 ms for each.
- **Cold start.** A fresh Julia process needs 1.95–2.25 s for a small deck
  (`using CircuitDynamics` about 1.75 s plus the first run); an LTspice
  process takes 0.06–0.1 s.
- **Model agreement.** The two simulators' tight references agree to
  10⁻⁶–10⁻⁴ of the signal swing, except where LTspice's default inductors are
  not ideal and for the intrinsic MOS gate-charge model.

## Method

### Decks

`benchmark/parity/decks.jl` generates every deck; the runner writes each deck
once and both simulators read the same file. The runner appends only
`.options plotwinsize=0 numdgt=15` (uncompressed Float64 `.raw` output in
LTspice; ignored by `run_netlist`). `.save` limits both simulators to the
probed vectors.

| Family | Sizes | Analysis | Contents |
|---|---|---|---|
| RC ladder | 10², 10³, 10⁴ (10⁵ in the large tier) sections | `.tran` 20 ns | 10 Ω / 0.1 pF, 1 V pulse train, 0.1 ns edges |
| RLC ladder (lumped line) | 10², 10³, 10⁴ sections | `.tran` 5 ns | 0.5 Ω / 1 nH / 0.4 pF (Z₀ = 50 Ω), matched ends |
| 2-D RC mesh | 10², 32², 100² (316² in the large tier) nodes | `.tran` 10 ns | 10 Ω / 0.1 pF grid driven at a corner |
| Diode bridge | 4 diodes | `.tran` 5 ms | 1N4148-like full-wave bridge into 1 kΩ ∥ 10 µF, 10 V / 1 kHz |
| BJT CE amplifier | 1 BJT | `.op`, `.ac`, `.tran` 3 ms | 2N3904-like Gummel–Poon (RB/RC/RE, VAF, IKF, CJE/CJC, TF/TR), divider bias, bypassed emitter |
| CMOS ring oscillator | 5, 11, 21, 51, 101 stages | `.tran` ≈ 10 periods | level-1 MOS with overlap capacitances and 20 fF loads, `.ic` start; metric: mean period |
| CMOS ring, intrinsic charge | 21 stages | `.tran` | as above with `tox` (gate charge enabled) |
| CMOS inverter chain | 10, 100, 1000 (10⁴ in the large tier) stages | `.tran` | 8 ns pulse train through the chain |
| Op-amp filter | 2 op-amps | `.tran` 3 ms | 4th-order Sallen–Key low-pass; op-amp subcircuit = G/R/C pole and a `B` source rail limit |
| Transformer rectifier | 1:2, k = 0.98 | `.tran` 2 ms | coupled inductors and a 1N4148 half-wave rectifier |
| Diode clipper with `B` source | 2 diodes | `.tran` 3 ms | cubic `B` driver of `V()` (`diode_clipper_b`); `B` source of `time` (`diode_clipper_btime`) |
| Buck converter | 1 switch, 1 diode | `.tran` 200 µs | 100 kHz; smooth switch (`Vh < 0`, `buck_smooth`) and abrupt switch (`Vh = 0`, event-located in CircuitDynamics.jl, `buck_hard`) |

A case whose deck needs an unsupported feature is reported as *pending*
together with the solver's error message.

### Errors and references

- **Own references.** Each simulator is compared with its own tight
  reference: the same deck with `.options reltol=1e-7 trtol=0.1` and `.tran`
  TMAX = TSTEP (no step longer than the output spacing; CircuitDynamics.jl
  also lands a step on every output time). The difference between the two
  tight references is reported separately (*Julia vs LT (tight)*); it
  measures model agreement, not discretization error.
- **Reference uncertainty** is the difference to the same profile at
  `reltol=1e-6` (per simulator) plus, for LTspice, an interpolation estimate
  (|quadratic − linear| interpolation of the reference at the candidate's
  points). A comparison is *verified* when all of these are at most 10 % of the
  LTspice error being matched.
- **Error metric.** The error is the maximum over the probes and over the
  simulator's own output points of |x − reference|: LTspice's time steps
  (LTspice output is never interpolated against it) and CircuitDynamics.jl's
  `.tran` grid (its dense output included). Oscillators use the relative
  error of the mean period (rising mid-supply crossings, first two skipped);
  inverter chains the edge time. `.op` uses max |ΔV|; `.ac` uses
  max |ΔV| / max |V|.
- **Large meshes.** For 2-D meshes from 10⁴ nodes (`rc_mesh_100x100`,
  `rc_mesh_316x316`) CircuitDynamics.jl's reference is the exact linear engine
  at TMAX = TSTEP/32 (uncertainty from TSTEP/16), and only its step is swept
  (`lin_h2`, `lin_h4`, `lin_h8`).
- **Fallback references.** If CircuitDynamics.jl cannot complete the tight
  deck, the reference falls back to variable-order BDF (`method=:gear`,
  orders 1–5) at `reltol=1e-7`, then to the trapezoidal rule at `reltol` 1e-7,
  1e-6 and 1e-5 with the default `trtol`. The profile used is listed in the
  references table, and the verification check still applies.
- **Tight LTspice profile.** The references use `reltol=1e-7 trtol=0.1` only,
  not the stricter profile of the LTspice regression harness
  (`benchmark/ltspice/`: `reltol=1e-7 abstol=1e-13 vntol=1e-10 chgtol=1e-19
  trtol=0.1`). With exactly that combination LTspice returns a visibly
  different waveform on the 10-stage MOS inverter chain: V(c1) at 1.1, 1.25
  and 1.3 ns is 2.975, 1.430 and 0.861 V, against 3.355–3.361, 1.168–1.172
  and 0.571–0.572 V for `reltol` 1e-5 to 1e-7, with or without `trtol=0.1`
  and for each of the extra options on its own
  (`benchmark/parity/lt_profiles.jl` prints the table).

### Matched accuracy

- **Candidates.** CircuitDynamics.jl runs the deck as is (*default*: the
  exact linear engine on the `.tran` grid for linear decks, the adaptive
  engine at `reltol=1e-3` for decks with devices); the linear engine with
  TMAX = TSTEP/2, /4 and /8 (`lin_h2`, `lin_h4`, `lin_h8`; linear decks); the
  adaptive engine at `reltol` 1e-2 to 1e-5 (`rt…`); and the adaptive engine
  with `force_output_steps=true` (`rt…+fos`; steps land on the output times,
  `reltol` 1e-2 to 1e-4).
- **Matched configuration.** The fastest candidate whose error is at most
  LTspice's default error. The tables use the trapezoidal rule, as does
  LTspice by default (modified trapezoidal). `--methods trbdf2,bdf2,gear`
  adds the same sweeps with another integration method.

### Timing

- **LTspice:** the log's `Total elapsed time` (LTspice's own timer, 1 ms
  resolution), median of three repeated `-b` runs after a first one. The wall
  time of the `-b` process is reported separately.
- **CircuitDynamics.jl, warm:** median of up to five `run_netlist` calls in a
  worker process after a warm-up call. The timed scope (parse → elaborate →
  compile → DC → transient → result vectors) matches the scope of LTspice's
  logged time.
- **CircuitDynamics.jl, cold:** one fresh `julia --startup-file=no
  --project=.` process per case: the time of `using CircuitDynamics`, of the
  first `run_netlist`, and the wall time from spawning the process to the
  first result. No custom system image is used.
- **Threads:** one thread throughout; a timing-only pass re-times the matched
  configuration with `julia -t 4` for cases with at least 1000 unknowns.
- **Budgets:** each worker has a time budget; configurations that would
  exceed it are skipped and listed as such (`maxsteps` is capped from the
  measured step cost).

## Results

<!-- parity:begin -->
_Host: Apple M1 Max, Darwin aarch64, Julia 1.11.1, OPENBLAS_NUM_THREADS=1, Julia workers `--threads=1`. Generated by `benchmark/parity/run.jl`._

### Matched accuracy (transient)

Errors are each simulator's own error against its own tight reference (reltol 1e-7, trtol 0.1, steps ≤ output spacing), at its own output points; *matched* is the fastest Julia configuration whose error is ≤ LTspice's default error. Times: LTspice's logged "Total elapsed time" (median of repeated `-b` runs) and Julia's warm `run_netlist` (median, same process, parse→results). Speed-up = LTspice log / Julia matched (> 1: Julia faster).

| Case | Unknowns | Metric | LT error | LT log (s) | Julia default error | Julia default (s) | Matched config | Matched error | Matched (s) | Speed-up vs LT log | Status |
|---|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---|
| rc_ladder_100 | 102 | V | 0.00441 | 0.017 | 0.00991 | 0.0049 | rt3e-03 | 0.00116 | 0.0059 | **2.9×** | ok |
| rc_ladder_1000 | 1002 | V | 0.0044 | 0.157 | 0.00991 | 0.043 | lin_h2 | 0.00198 | 0.064 | **2.4×** | ok |
| rc_ladder_10000 | 10002 | V | 0.0044 | 2.78 | 0.00991 | 0.539 | lin_h2 | 0.00198 | 0.740 | **3.8×** | ok |
| rc_ladder_100000 | 100002 | V | 0.0044 | 73.26 | 0.00991 | 21.51 | rt1e-04 | 0.000409 | 23.37 | **3.1×** | ok |
| rlc_ladder_100 | 303 | V | 0.00272 | 0.031 | 0.00741 | 0.0097 | lin_h2 | 0.00253 | 0.015 | **2.0×** | ok |
| rlc_ladder_1000 | 3003 | V | 0.00273 | 0.309 | 0.0065 | 0.094 | lin_h4 | 0.000706 | 0.262 | **1.2×** | ok |
| rlc_ladder_10000 | 30003 | V | 0.00273 | 6.29 | 0.0065 | 1.54 | lin_h4 | 0.000706 | 2.79 | **2.3×** | ok |
| rc_mesh_10x10 | 102 | V | 0.00108 | 0.025 | 0.00286 | 0.0054 | rt3e-04 | 0.000603 | 0.0079 | **3.2×** | ok |
| rc_mesh_32x32 | 1026 | V | 0.00102 | 0.961 | 0.00287 | 0.066 | lin_h2 | 0.000591 | 0.093 | **10.4×** | ok |
| rc_mesh_100x100 | 10002 | V | 0.00102 | 49.62 | 0.00287 | 0.912 | lin_h2 | 0.000591 | 1.31 | **37.9×** | ok |
| rc_mesh_316x316 | 99858 | V | — | — | — | 39.40 | — | — | — | — | lt_failed |
| diode_bridge | 9 | V | 0.00519 | 0.004 | 0.00244 | 0.0027 | default | 0.00244 | 0.0027 | **1.5×** | ok |
| bjt_ce_tran | 12 | V | 0.00158 | 0.003 | 0.00156 | 0.0014 | default | 0.00156 | 0.0014 | **2.1×** | ok |
| cmos_ring_5 | 7 | rel. period | 0.0036 | 0.010 | 0.00489 | 0.0094 | rt1e-02+fos | 0.00098 | 0.0096 | **1.0×** | ok |
| cmos_ring_11 | 13 | rel. period | 0.00342 | 0.057 | 0.0048 | 0.030 | rt1e-03+fos | 0.00171 | 0.034 | **1.7×** | ok |
| cmos_ring_21 | 23 | rel. period | 0.00342 | 0.192 | 0.00477 | 0.099 | rt1e-03+fos | 0.0024 | 0.101 | **1.9×** | ok |
| cmos_ring_51 | 53 | rel. period | 0.00342 | 1.14 | 0.0048 | 0.509 | rt3e-04+fos | 0.00178 | 0.653 | **1.7×** | ok |
| cmos_ring_101 | 103 | rel. period | 0.00342 | 4.41 | 0.00498 | 1.47 | rt3e-04 | 0.00185 | 1.90 | **2.3×** | ok |
| cmos_ring_tox_21 | 23 | rel. period | 0.00113 | 0.196 | — | 0.383 | — | — | — | — | no_match |
| cmos_chain_10 | 15 | edge time (s) | 2.35e-12 | 0.014 | 6.89e-12 | 0.0082 | rt1e-04 | 1.28e-12 | 0.012 | **1.1×** | ok |
| cmos_chain_100 | 105 | edge time (s) | 5.6e-11 | 0.379 | 7.29e-11 | 0.175 | rt1e-02+fos | 3.44e-11 | 0.156 | **2.4×** | ok |
| cmos_chain_1000 | 1005 | edge time (s) | 4.71e-10 | 33.31 | 7.91e-10 | 19.98 | rt3e-04 | 3.11e-10 | 23.81 | **1.4×** | unverified_reference |
| opamp_filter | 12 | V | 0.00475 | 0.004 | 0.00361 | 0.0026 | rt3e-04 | 0.00172 | 0.0026 | **1.5×** | ok |
| transformer_rect | 8 | V | 4.46 | 0.003 | 5.02 | 0.0081 | rt3e-04 | 3.34 | 0.0088 | 0.34× | ok |
| diode_clipper_b | 7 | V | 0.00109 | 0.002 | 0.000896 | 0.0024 | rt3e-04 | 0.00016 | 0.002 | **1.0×** | ok |
| diode_clipper_btime | 7 | V | 0.00312 | 0.002 | 0.000469 | 0.0021 | rt3e-03 | 0.00235 | 0.0017 | **1.2×** | ok |
| buck_smooth | 8 | V | 0.00398 | 0.013 | 0.00202 | 0.017 | default | 0.00202 | 0.017 | 0.76× | ok |
| buck_hard | 8 | V | 0.00362 | 0.013 | 0.00242 | 0.013 | rt3e-03 | 0.00299 | 0.013 | **1.0×** | ok |

### Operating point and AC

No tolerance sweep (direct solves). Error: op max |ΔV| (V), ac max |ΔV|/max|V| against the same simulator's tight run.

| Case | Unknowns | LT error | Julia error | Julia vs LT (tight) | LT log (s) | Julia warm (s) | Julia first (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| bjt_ce_op | 12 | 3.94e-05 | 0 | 3.11e-06 | 0.001 | 0.00039 | 0.077 |
| bjt_ce_ac | 12 | 0.000315 | 0 | 1.47e-06 | 0.001 | 0.001 | 0.145 |

### Cold start and wall time

Julia: fresh process per case — `using CircuitDynamics`, first `run_netlist` (compilation not covered by the package image included) and spawn→first-result wall. LTspice: wall time of a `-b` process (first and median). Load: 1-minute load average of the shared host at the start/end of the case (10 hardware threads; — = not recorded). The cold columns come from a separate cold-only pass with the final package image where marked †.

| Case | Julia `using` (s) | Julia first run (s) | Julia cold process (s) | Julia warm (s) | LT first wall (s) | LT wall (s) | Load (start/end) |
|---|---:|---:|---:|---:|---:|---:|---|
| rc_ladder_100 | 1.76 | 0.073 | 2.05 | 0.0049 | 0.084 | 0.082 | 4.4/4.6 |
| rc_ladder_1000 † | 1.47 | 0.246 | 1.83 | 0.043 | 0.218 | 0.215 | 4.1/3.6 |
| rc_ladder_10000 † | 1.48 | 0.728 | 2.33 | 0.539 | 2.93 | 2.85 | 4.0/3.1 |
| rc_ladder_100000 | 2.11 | 18.65 | 21.07 | 21.51 | 72.69 | 73.49 | 8.6/11.6 |
| rlc_ladder_100 | 1.77 | 0.282 | 2.17 | 0.0097 | 0.101 | 0.101 | 4.6/4.1 |
| rlc_ladder_1000 † | 1.45 | 0.360 | 1.92 | 0.094 | 0.361 | 0.364 | 3.1/3.1 |
| rlc_ladder_10000 † | 1.48 | 1.43 | 3.03 | 1.54 | 6.46 | 6.36 | 6.6/6.8 |
| rc_mesh_10x10 | 1.77 | 0.084 | 1.98 | 0.0054 | 0.095 | 0.090 | 4.1/3.9 |
| rc_mesh_32x32 † | 1.44 | 0.263 | 1.82 | 0.066 | 1.02 | 1.02 | 3.8/4.6 |
| rc_mesh_100x100 † | 1.44 | 1.14 | 2.69 | 0.912 | 49.03 | 49.70 | 4.4/3.2 |
| rc_mesh_316x316 | 1.72 | 31.36 | 33.21 | 39.40 | 1800.26 | — | 9.8/3.5 |
| diode_bridge | 1.77 | 0.133 | 2.02 | 0.0027 | 0.069 | 0.069 | 3.9/3.7 |
| bjt_ce_op | 1.75 | 0.077 | 1.95 | 0.00039 | 0.063 | 0.069 | 3.7/3.8 |
| bjt_ce_ac | 1.76 | 0.145 | 2.03 | 0.001 | 0.071 | 0.068 | 3.8/4.0 |
| bjt_ce_tran | 1.77 | 0.131 | 2.02 | 0.0014 | 0.069 | 0.069 | 4.0/3.6 |
| cmos_ring_5 | 1.78 | 0.492 | 2.39 | 0.0094 | 0.077 | 0.076 | 3.6/4.0 |
| cmos_ring_11 | 1.77 | 0.517 | 2.41 | 0.030 | 0.126 | 0.124 | 4.0/3.8 |
| cmos_ring_21 † | 1.52 | 0.502 | 2.14 | 0.099 | 0.254 | 0.253 | 3.5/3.0 |
| cmos_ring_51 † | 1.43 | 0.901 | 2.44 | 0.509 | 1.21 | 1.21 | 3.0/3.6 |
| cmos_ring_101 † | 1.44 | 1.98 | 3.54 | 1.47 | 4.55 | 4.47 | 3.6/3.9 |
| cmos_ring_tox_21 | 2.10 | 0.806 | 3.07 | 0.383 | 0.274 | 0.279 | 12.0/10.9 |
| cmos_chain_10 | 1.74 | 0.139 | 2.00 | 0.0082 | 0.082 | 0.082 | 3.8/3.8 |
| cmos_chain_100 † | 1.43 | 0.370 | 1.91 | 0.175 | 0.443 | 0.442 | 4.1/4.5 |
| cmos_chain_1000 | 2.58 | 20.82 | 23.64 | 19.98 | 31.69 | 33.44 | 11.1/12.1 |
| opamp_filter | 1.77 | 0.144 | 2.03 | 0.0026 | 0.070 | 0.071 | 3.8/4.1 |
| transformer_rect | 1.80 | 0.135 | 2.05 | 0.0081 | 0.069 | 0.069 | 4.1/3.8 |
| diode_clipper_b | 1.77 | 0.308 | 2.20 | 0.0024 | 0.070 | 0.070 | 3.8/3.9 |
| diode_clipper_btime | 1.76 | 0.346 | 2.23 | 0.0021 | 0.071 | 0.070 | 3.9/3.8 |
| buck_smooth | 1.75 | 0.137 | 2.00 | 0.017 | 0.081 | 0.081 | 3.8/3.8 |
| buck_hard | 1.71 | 0.185 | 2.02 | 0.013 | 0.083 | 0.080 | 4.0/3.9 |

### References and model agreement

Reference uncertainty: |reltol 1e-6 run − reltol 1e-7 run| per simulator, and the LTspice-reference interpolation estimate; *verified* needs all ≤ 10 % of the LTspice error. *Julia vs LT (tight)*: difference of the two tight references (model differences, not discretization). Steps: LTspice accepted/rejected (log) vs Julia default accepted/rejected.

| Case | Swing | LT ref unc. | Julia ref unc. | Julia ref profile | Interp. unc. | Verified | Julia vs LT (tight) | LT error vs Julia ref | LT steps | Julia steps |
|---|---:|---:|---:|---|---:|---|---:|---:|---:|---:|
| rc_ladder_100 | 0.995 | 2.29e-05 | 9.64e-07 | tight deck | 2.93e-06 | yes | 1.03e-05 | 0.00866 | 1076/11 | 1000 (fixed) |
| rc_ladder_1000 | 0.993 | 2.26e-05 | 9.81e-07 | tight deck | 3.94e-06 | yes | 9.82e-06 | 0.00866 | 1076/11 | 1000 (fixed) |
| rc_ladder_10000 | 0.993 | 2.26e-05 | 9.81e-07 | tight deck | 3.94e-06 | yes | 9.82e-06 | 0.00866 | 1076/11 | 1000 (fixed) |
| rc_ladder_100000 | 0.993 | 2.26e-05 | 9.81e-07 | tight deck | 3.94e-06 | yes | 9.82e-06 | 0.00866 | 1076/11 | 1000 (fixed) |
| rlc_ladder_100 | 0.599 | 2.61e-05 | 4.78e-05 | tight deck | 1.64e-06 | yes | 0.0406 | 0.0407 | 1083/14 | 1000 (fixed) |
| rlc_ladder_1000 | 0.603 | 1.87e-05 | 1.82e-05 | tight deck | 1.48e-06 | yes | 0.0367 | 0.0369 | 1084/14 | 1000 (fixed) |
| rlc_ladder_10000 | 0.603 | 1.87e-05 | 1.82e-05 | tight deck | 1.48e-06 | yes | 0.0367 | 0.0369 | 1084/14 | 1000 (fixed) |
| rc_mesh_10x10 | 1 | 8.15e-05 | 1.34e-06 | tight deck | 8.78e-06 | yes | 3.16e-05 | 0.00271 | 1054/3 | 1000 (fixed) |
| rc_mesh_32x32 | 0.935 | 1.44e-05 | 6.24e-07 | tight deck | 2.2e-06 | yes | 6.96e-06 | 0.00271 | 1054/3 | 1000 (fixed) |
| rc_mesh_100x100 | 0.769 | 9.22e-06 | 2.16e-06 | linear TSTEP/32 | 1.6e-06 | yes | 4.48e-06 | 0.00271 | 1055/3 | 1000 (fixed) |
| diode_bridge | 19.9 | 7.66e-05 | 5.13e-06 | tight deck | 4.19e-05 | yes | 0.000136 | 0.00512 | 1086/34 | 369/54 |
| bjt_ce_tran | 8.6 | 6.68e-06 | 6.42e-07 | tight deck | 1.06e-05 | yes | 3.47e-05 | 0.00156 | 1042/0 | 116/13 |
| cmos_ring_5 | 1.47e-09 | 4.11e-06 | 1.65e-06 | tight deck | 0 | yes | 3.29e-06 | 0.0036 | 1057/48 | 979/223 |
| cmos_ring_11 | 3.24e-09 | 3.93e-06 | 1.67e-06 | tight deck | 0 | yes | 6.14e-06 | 0.00342 | 2089/1293 | 2001/477 |
| cmos_ring_21 | 6.18e-09 | 3.93e-06 | 1.56e-06 | tight deck | 0 | yes | 2.48e-06 | 0.00343 | 3849/2393 | 3703/885 |
| cmos_ring_51 | 1.5e-08 | 3.92e-06 | 2.32e-06 | tight deck | 0 | yes | 4.45e-06 | 0.00342 | 9131/5695 | 8782/2051 |
| cmos_ring_101 | 2.97e-08 | 3.92e-06 | 9.11e-07 | tight deck | 0 | yes | 0.000162 | 0.00326 | 17934/11198 | 17175/4592 |
| cmos_ring_tox_21 | 1.23e-08 | 1.14e-06 | — | none | 0 | no | — | — | 3354/1455 | 4053/1782 |
| cmos_chain_10 | — | 8.68e-15 | 1.57e-15 | tight deck | 0 | yes | 1.53e-13 | 2.3e-12 | 1112/22 | 434/75 |
| cmos_chain_100 | — | 5.16e-14 | 1.59e-13 | gear reltol 1e-7 | 0 | yes | 9.69e-13 | 5.59e-11 | 1868/670 | 1939/321 |
| cmos_chain_1000 | — | — | 7.41e-12 | reltol 1e-7 | 0 | no | — | 4.71e-10 | 13743/927 | 14985/2420 |
| opamp_filter | 2.25 | 3.76e-05 | 3.38e-06 | tight deck | 4.92e-06 | yes | 1.54e-05 | 0.00472 | 1206/66 | 379/4 |
| transformer_rect | 18.5 | 0.00348 | 0.00399 | tight deck | 4.83e-05 | yes | 0.00376 | 4.46 | 1415/272 | 1386/313 |
| diode_clipper_b | 5 | 3.06e-05 | 1.96e-08 | tight deck | 1.72e-05 | yes | 5.17e-05 | 0.00109 | 1043/0 | 235/47 |
| diode_clipper_btime | 3.56 | 3.47e-05 | 3.15e-08 | tight deck | 2.72e-05 | yes | 8.06e-05 | 0.00312 | 1043/0 | 309/62 |
| buck_smooth | 7.93 | 5.4e-06 | 2.93e-06 | tight deck | 1.43e-07 | yes | 0.0093 | 0.0114 | 4839/1575 | 3568/890 |
| buck_hard | 7.93 | 5.12e-06 | 2.34e-06 | tight deck | 1.44e-07 | yes | 0.0093 | 0.011 | 4490/1477 | 3062/775 |

### Threads

Matched configuration re-timed in a fresh `julia -t 4` process (cases with ≥ 1000 unknowns).

| Case | Unknowns | Matched (1 thread, s) | Matched (4 threads, s) | Speed-up vs LT log (4 threads) |
|---|---:|---:|---:|---:|
| rc_ladder_1000 | 1002 | 0.064 | 0.064 | **2.5×** |
| rc_ladder_10000 | 10002 | 0.740 | 0.679 | **4.1×** |
| rc_ladder_100000 | 100002 | 23.37 | 19.91 | **3.7×** |
| rlc_ladder_1000 | 3003 | 0.262 | 0.245 | **1.3×** |
| rlc_ladder_10000 | 30003 | 2.79 | 2.77 | **2.3×** |
| rc_mesh_32x32 | 1026 | 0.093 | 0.090 | **10.6×** |
| rc_mesh_100x100 | 10002 | 1.31 | 1.45 | **34.2×** |
| cmos_chain_1000 | 1005 | 23.81 | 23.84 | **1.4×** |

### Not compared

| Case | Status | Detail |
|---|---|---|
| rc_mesh_316x316 | lt_failed | timeout after 1800.0 s |

### Notes

- cmos_ring_tox_21: no CircuitDynamics reference: every reference profile failed (td minstep: Newton (line_search) failed after step refinement at t=3.063291255333553e-11 s (scaled residual Inf))
- cmos_chain_1000: LT error against CircuitDynamics tight (LTspice tight: timeout after 600.0 s)
<!-- parity:end -->

## Analysis

All statements in this section refer to the generated tables above (single
thread, warm `run_netlist` against LTspice's logged time, matched accuracy)
unless a script is named.

### Where CircuitDynamics.jl is faster

| Family | ~10² unknowns | ~10³ | ~10⁴ |
|---:|---:|---:|---:|
| RC ladder | 2.9× | 2.4× | 3.8× |
| RLC ladder (3 unknowns per section) | 2.0× (303) | 1.2× (3003) | 2.3× (30003) |
| 2-D RC mesh | 3.2× | 10.4× | 37.9× |
| CMOS ring oscillator | 1.0× (7), 1.7× (13), 1.9× (23) | 1.7× (53), 2.3× (103) | |
| CMOS inverter chain | 1.1× (15), 2.4× (105) | 1.4× (1005, unverified reference) | |
| Device circuits (7–12 unknowns) | 0.34×–2.1× (see below) | | |

Large tier (`--large`, budget 1800 s): the 10⁵-section RC ladder is 3.1×
faster (LTspice 73.3 s, matched configuration `rt1e-04` 23.4 s; 3.7× with
4 threads). On the 316×316 mesh (99858 unknowns) LTspice's default run did not
finish within 1800 s; CircuitDynamics.jl's default run takes 39 s warm and
33 s in a fresh process. There is no matched-accuracy result for this case
because LTspice produced no output. The 10⁴-stage inverter chain was not run
(LTspice's tight 1000-stage run already exceeds 600 s).

The step counts of the two simulators are similar (1054–1084 accepted LTspice
steps on every linear deck); the difference is the cost per step, which
grows much faster with circuit size in LTspice:

- **Linear decks.** From 10² to 10⁴ ladder sections LTspice's logged time
  grows 174× (RC) and 203× (RLC); CircuitDynamics.jl's default 91× and 140×.
  On the 2-D mesh LTspice grows 38× from 10×10 to 32×32 and another 52× to
  100×100; CircuitDynamics.jl 8.5× and 14× (0.91 ms per step at 10⁴ nodes).
  The exact linear engine factors `E/h + θK` once per distinct step (KLU,
  AMD ordering) and then only back-substitutes; LTspice's per-step cost on
  the mesh is consistent with refactoring a matrix with 2-D fill at every
  step. The matched configuration is the linear engine one or two step
  refinements tighter than the default (`lin_h2`, TMAX = TSTEP/2; `lin_h4` on
  the 10³ and 10⁴ RLC ladders): at the output spacing, the default
  trapezoidal step is 2.2–2.8× less accurate than LTspice's default on these
  decks. On the 100-section RC ladder and the 10×10 mesh the adaptive engine
  (`rt3e-03`, `rt3e-04`) is faster than `lin_h2` at matched accuracy.
- **Oscillators and logic.** From 5 to 101 ring stages LTspice's time per
  accepted step grows 29× (8.5 → 246 µs) and CircuitDynamics.jl's 7×
  (12 → 86 µs; sparse Jacobian with factorization reuse). Step counts are
  similar (at 101 stages LTspice 17934 accepted / 11198 rejected,
  CircuitDynamics.jl 17175 / 4592).
- **Threads** do not change the picture at these sizes: with `julia -t 4` the
  matched times are 0.85–1.11× the single-thread times (table *Threads*).

### Where CircuitDynamics.jl is slower

Two device decks remain slower than LTspice at matched accuracy: the
transformer rectifier (0.34×) and the buck converter with a smooth switch
(0.76×). The clipper driven by a `B` source of `V()`, the buck converter with
an abrupt switch and the 5-stage ring are at parity (1.0×). LTspice completes
each device deck in 2–13 ms, logged with 1 ms resolution, so one logged
millisecond moves these ratios by up to a factor of 1.5. The remaining costs:

1. **Cost per step.** An accepted step costs 2.6–5.1 µs on the device decks
   and 6.6–11.5 µs on the 5-stage ring and the 10-stage chain
   (`overhead.jl`). LTspice's logged time corresponds to about 2 µs per step
   (accepted and rejected) on the transformer rectifier and the smooth buck
   converter. On the smooth buck converter CircuitDynamics.jl takes fewer
   steps than LTspice (3568 accepted / 890 rejected against 4839 / 1575) and
   is slower per step.
2. **Steps for the max-norm match.** The transformer rectifier's error is
   dominated by a narrow spike at the diode turn-off (see *Accuracy
   observations*); matching LTspice's maximum error needs `reltol=3e-4`
   (1898 accepted steps against LTspice's 1415).
3. **Work per output point and setup.** Results are demand-driven: a run
   stores states and source values at the output times, and currents, rates
   and energies are computed on first access. Dense outputs whose fast or
   algebraic unknowns miss their quasi-static values by more than the step's
   local-error tolerance are projected at the output time; a step whose
   midpoint update passes that test, or whose outputs pass a step-level
   screen at five outputs spread over the step, keeps its outputs without
   per-output evaluation. A warm run costs 0.1–0.3 µs per output point, and
   the projection at most 1 % of a small deck's run time (profile table
   below). Parse → elaborate → compile costs 0.2–1.4 ms per deck; the
   default model catalog is built once per session and reused.

**Step control at default settings.** The reader keeps SPICE3's
`trtol = 7` step-error allowance (LTspice documents `trtol = 1`). With the
algebraic midpoint check, CircuitDynamics.jl's default error is at or below
LTspice's on every device deck except the transformer rectifier (1.1×): 0.47×
on the bridge, 0.99× on the BJT amplifier, 0.76× on the op-amp filter, 0.82×
and 0.15× on the clippers, and 0.51× and 0.67× on the buck converters. The
matched configuration is the fastest setting that meets LTspice's error, which
on several decks is a looser `reltol` than the default.

### Supporting measurements

**Output selection.** Warm `run_netlist` with the deck's `.save` (2–4
vectors), against the same deck without `.save` and every vector read, and
with `derivative=:interpolated` (adaptive engine;
`benchmark/parity/save_effect.jl`):

| Deck | unknowns | `.save` (ms) | no `.save`, all vectors read (ms) | ratio | no `.save`, `derivative=:interpolated` (ms) | vectors |
|---|---:|---:|---:|---:|---:|---:|
| diode_bridge | 9 | 2.40 | 12.99 | 5.4× | 3.94 | 12 |
| bjt_ce_tran | 12 | 1.32 | 10.21 | 7.8× | 2.12 | 22 |
| opamp_filter | 12 | 2.11 | 6.88 | 3.3× | 2.91 | 26 |
| transformer_rect | 8 | 6.85 | 32.69 | 4.8× | 9.23 | 12 |
| diode_clipper_b | 7 | 1.57 | 5.70 | 3.6× | 2.13 | 8 |
| buck_smooth | 8 | 16.11 | 42.51 | 2.6× | 18.88 | 11 |
| cmos_ring_21 | 23 | 91.02 | 96.40 | 1.1× | 96.86 | 212 |
| cmos_chain_100 | 105 | 155.02 | 186.22 | 1.2× | 183.59 | 1006 |
| rc_ladder_1000 | 1002 | 36.50 | 70.95 | 1.9× | — | 3002 |
| rc_ladder_10000 | 10002 | 424.61 | 902.66 | 2.1× | — | 30002 |
| rlc_ladder_1000 | 3003 | 82.05 | 143.22 | 1.7× | — | 5005 |
| rc_mesh_32x32 | 1026 | 53.53 | 97.16 | 1.8× | — | 4035 |
| rc_mesh_100x100 | 10002 | 819.86 | 1553.76 | 1.9× | — | 39803 |

**Time per phase.** Where a warm run spends its time
(`benchmark/parity/profile_decks.jl`, decks with their `.save`). Columns are
the share of profile samples whose stack contains the phase, so they
overlap: output and projection work is part of "TD integration".

| Deck | warm (ms) | model catalog load | parse + elaborate + compile | initial operating point | TD integration (incl. outputs) | adaptive: output samples (rate solve) | adaptive: dense-output projection | adaptive: device currents | linear: output record (currents, rate, energy) | result vectors (copy, names, .save) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rc_ladder_1000 | 123.7 | 0 % | 21 % | 1 % | 54 % | 0 % | 0 % | 0 % | 1 % | 20 % |
| rc_ladder_10000 | 527.2 | 0 % | 31 % | 0 % | 53 % | 0 % | 0 % | 0 % | 1 % | 7 % |
| rc_ladder_100000 | 5667.4 | 0 % | 38 % | 0 % | 44 % | 0 % | 0 % | 0 % | 3 % | 8 % |
| rc_mesh_32x32 | 55.6 | 0 % | 34 % | 0 % | 49 % | 0 % | 0 % | 0 % | 2 % | 6 % |
| diode_bridge | 2.9 | 0 % | 4 % | 2 % | 74 % | 0 % | 0 % | 0 % | 0 % | 6 % |
| bjt_ce_tran | 1.6 | 0 % | 7 % | 6 % | 58 % | 0 % | 0 % | 0 % | 0 % | 8 % |
| cmos_ring_21 | 91.1 | 0 % | 1 % | 3 % | 92 % | 0 % | 0 % | 0 % | 0 % | 2 % |
| cmos_chain_100 | 155.4 | 0 % | 3 % | 2 % | 84 % | 0 % | 0 % | 0 % | 0 % | 5 % |
| opamp_filter | 6.7 | 0 % | 6 % | 3 % | 66 % | 0 % | 0 % | 0 % | 0 % | 9 % |
| transformer_rect | 7.2 | 0 % | 1 % | 1 % | 87 % | 0 % | 1 % | 0 % | 0 % | 5 % |
| buck_hard | 12.3 | 0 % | 1 % | 1 % | 89 % | 0 % | 0 % | 0 % | 0 % | 3 % |

With the deck's `.save` no rate solve and no device current is computed,
and the dense-output projection takes at most 1 % (most steps pass the
midpoint test or the step-level screen); the model catalog is built once per
session and no longer appears. The device decks spend 58–89 % in the
integration itself, rings and chains 84–92 % (their index-1 rate system is
singular because of capacitor–source loops, so the engine takes output rates
from the integration history and projects nothing). On the linear decks the
output record is at most 3 %; parsing and compiling (21–38 %) and naming the
result vectors (6–20 %) remain.

**Adaptive engine on 2-D meshes.** The adaptive engine reuses the
rate-system factorization while the matrix values are unchanged (once for a
linear circuit) and computes rates only when `derivative` or a capacitor
current is read (`benchmark/parity/mesh_rate_cost.jl`, which reads states
only; 114–119 accepted steps for every size):

| Mesh | Unknowns | Linear engine (s) | Adaptive (s) | Adaptive, 100× fewer outputs (s) | Steps (acc./rej.) | ms per output | ms per step |
|---|---:|---:|---:|---:|---|---:|---:|
| 10×10 | 102 | 0.007 | 0.010 | 0.007 | 114/19 | 0.00 | 0.05 |
| 20×20 | 402 | 0.023 | 0.039 | 0.027 | 116/16 | 0.01 | 0.21 |
| 32×32 | 1026 | 0.062 | 0.111 | 0.078 | 118/15 | 0.03 | 0.59 |
| 45×45 | 2027 | 0.123 | 0.263 | 0.186 | 119/15 | 0.08 | 1.39 |
| 60×60 | 3602 | 0.255 | 0.628 | 0.482 | 119/16 | 0.15 | 3.57 |

**Linear engine and TMAX.** Between output points the exact linear engine
takes equal pieces of at most TMAX and reuses the factorization of
`E/h + θK` for steps within 1e-9 relative of the factored step
(`benchmark/parity/linear_step_cost.jl`):

| Mesh | Unknowns | TMAX = TSTEP/1 | TMAX = TSTEP/2 | TMAX = TSTEP/4 | TMAX = TSTEP/8 | TMAX = TSTEP/16 | TMAX = TSTEP/32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 32×32 | 1026 | 0.09 s (91 µs/step) | 0.16 s (80 µs/step) | 0.14 s (36 µs/step) | 0.26 s (32 µs/step) | 0.56 s (35 µs/step) | 0.93 s (29 µs/step) |
| 60×60 | 3602 | 0.33 s (335 µs/step) | 0.37 s (183 µs/step) | 0.67 s (168 µs/step) | 1.14 s (143 µs/step) | 1.97 s (123 µs/step) | 4.01 s (125 µs/step) |

**Output-grid sensitivity.** Warm `run_netlist` with the deck's output grid
and with 10× and 100× fewer output points (same accepted steps;
`benchmark/parity/overhead.jl`, best of 5; LTspice: median logged time of
three runs, insensitive to TSTEP):

| Deck | outputs | CircuitDynamics.jl (ms) | 10× fewer | 100× fewer | LTspice log (ms), 1× / 10× / 100× | setup (ms) | µs per output | µs per step |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| diode_bridge | 5001 | 2.55 | 1.92 | 1.81 | 3 / 4 / 3 | 0.28 | 0.1 | 3.6 |
| bjt_ce_tran | 3001 | 1.32 | 0.98 | 0.99 | 3 / 3 / 3 | 0.33 | 0.1 | 5.1 |
| cmos_ring_5 | 2001 | 9.11 | 8.53 | 8.74 | 10 / 10 / 11 | 0.74 | 0.2 | 6.6 |
| cmos_chain_10 | 2001 | 7.81 | 7.35 | 7.22 | 14 / 14 / 15 | 1.38 | 0.3 | 11.5 |
| opamp_filter | 6001 | 2.20 | 1.51 | 1.46 | 3 / 4 / 4 | 0.34 | 0.1 | 2.9 |
| buck_smooth | 20001 | 16.57 | 13.00 | 11.94 | 16 / 14 / 7 | 0.21 | 0.2 | 2.6 |
| buck_hard | 20001 | 12.59 | 10.30 | 10.23 | 11 / 9 / 4 | 0.23 | 0.1 | 2.6 |
| transformer_rect | 20001 | 7.29 | 5.27 | 5.31 | 3 / 5 / 3 | 0.20 | 0.1 | 3.0 |
| rc_ladder_100 (linear engine: steps = outputs) | 1001 | 4.37 | 1.78 | 1.53 | 17 / 16 / 15 | 0.84 | — | — |

### Accuracy observations

- **Model agreement.** The two tight references agree to 10⁻⁶–10⁻⁴ of the
  swing for the RC decks, diode, BJT, level-1 MOS (overlap capacitances) and
  `B` sources (ring periods to 2.5–6·10⁻⁶ relative, 1.6·10⁻⁴ at 101 stages;
  inverter-chain edges to 0.15–1 ps). The switch transition differs slightly
  (buck converters, smooth and hard: 1.2·10⁻³ of the swing).
- **LTspice inductors are not ideal by default.** LTspice adds a series
  resistance and a finite parallel resistance unless `Rser`/`Rpar` are given.
  On the RLC ladder the tight references differ by 0.04 V; with
  `Rser=0 Rpar=1e30` on every inductor LTspice agrees with CircuitDynamics.jl
  to 1.0·10⁻⁵ V (`Rpar=1e30` alone: 3.4·10⁻⁴ V; `Rser=0` alone: 0.04 V;
  `benchmark/parity/lt_inductor_check.jl`).
- **Intrinsic MOS gate charge.** With `tox`, LTspice uses Meyer
  capacitances and CircuitDynamics.jl the charge-conserving
  `(2/3)Cox·a²/(a+b)` model, so the waveforms differ. MOS `CBD`/`CBS` are
  voltage-dependent depletion capacitances in LTspice but constant in
  CircuitDynamics.jl, so the decks omit them.
- **Transformer rectifier.** Both simulators' largest error is a narrow
  spike on the secondary at the diode's turn-off (≈ 61 µs; at most 37 output
  points above 10 % of the maximum): LTspice 4.46 V, CircuitDynamics.jl
  default 5.02 V, matched `rt3e-04` 3.34 V. With `force_output_steps`
  (`rt1e-04+fos`) CircuitDynamics.jl is 480× more accurate than LTspice's
  default in the max-norm (0.0093 V), at 3.8× the time of `rt3e-04`.
- **Adaptive engine on the LC ladder.** At equal `reltol` the adaptive
  engine's error on the lumped line is 7× LTspice's (`rt1e-03` 0.020 V
  against 0.0027 V on 10³ sections; dispersive ringing behind the edges).
  The exact linear engine matches with `lin_h2`.
- **Tight tolerances with the intrinsic gate charge.** With `tox` the
  adaptive engine stops with `td minstep … (scaled residual Inf)` for every
  `reltol ≤ 1e-5` (all reference profiles of `cmos_ring_tox_21`); without
  `tox` the same deck converges at `reltol=1e-7`. The hinged charge
  `(2/3)Cox·a²/(a+b)` with `a, b = max(·, 0)` has a discontinuous
  trans-capacitance at the saturation edge (∂q_gs/∂v_gd jumps from −(2/3)Cox
  to 0 at b = 0), which local-error control cannot resolve.
- **LTspice limits.** LTspice did not finish its tight reference of the
  1000-stage chain in 600 s, so that case is measured against
  CircuitDynamics.jl's reference and marked unverified. On the 316×316 mesh
  LTspice did not finish its default run in 1800 s.

## Latency

### `using CircuitDynamics`

`app/latency_using.jl` (fresh processes; host load 5–12): `using
CircuitDynamics` takes 1.52–1.74 s. Loading the dependencies first takes
0.48–0.55 s, after which CircuitDynamics.jl itself takes about 1.0 s and
compiles almost nothing (3.8–3.9 % of the time; 8 methods under
`--trace-compile`): the time is spent loading the 205.7 MB package image.
`@time_imports` reports 1082 ms for the `CircuitDynamics` module; the largest dependencies
are StaticArrays (112 ms), SparseArrays (102 ms), OpenSpecFun_jll (70 ms,
pulled in by ForwardDiff → SpecialFunctions), SuiteSparse_jll (42 ms) and
FFTW with AbstractFFTs and FFTW_jll (65 ms).

Without any PrecompileTools workload (`LocalPreferences.toml`:
`[CircuitDynamics] precompile_workload = false`) the image is 84.2 MB and
`using` takes 1.30 s; the package's own workloads (159.1 MB) add about
0.35 s, and the parity decks (205.7 MB) add no measurable time.

### First `run_netlist` with devices

The evaluator stores its device groups type-erased behind a function barrier,
so the engine (DC, transient corrector, AC, HB) compiles once and a deck with
a new device combination compiles only its new device kernels. `B`-source
expressions are evaluated by an allocation-free interpreter, so a new
expression needs no compilation. A deck whose only time dependence is a `B`
source of `time` specializes the transient engine on that source law, which
cost about 0.9 s on first use in the earlier cold-start measurement; the
current cold-start table shows 0.35 s for `diode_clipper_btime` against
0.31 s for `diode_clipper_b`. `src/core/precompile_decks.jl` covers 17 representative decks: linear
decks (all source waveforms, E/G/F/H/K, `.step`, `.meas`, adaptive engine) and
one deck per common device-model variant or ordered pair, with
`.op/.ac/.dc/.tran`, `.ic` starts, `.raw` round trips and decks large enough to
exercise the sparse and Jacobian-reuse paths.

The cold-start table in the generated results is the current measurement of
first-run latency. The following table (`app/latency_decks.jl`, fresh process,
the parity decks in sequence, best of two, host load 8–10) shows the effect of
the precompile workloads on package size and first-run time. It was recorded
before the device groups were type-erased; its `B`-source rows
(`diode_clipper_b`, `diode_clipper_btime`) are superseded by the cold-start
table (first runs 0.31 s and 0.35 s).

| | no workloads (PrecompileTools off) | package workloads, no parity decks | with parity decks (shipped) |
|---|---:|---:|---:|
| package image | 84.2 MB | 159.1 MB | 205.7 MB |
| precompilation (`Base.compilecache`) | 36.6 s | 80.5 s | 116.3 s |
| `using CircuitDynamics` (best of 2) | 1.299 s | 1.683 s | 1.625 s |
| first `run_netlist`: rc_ladder_100 | 11.615 s | 1.306 s | 0.053 s |
| first `run_netlist`: diode_bridge | 4.737 s | 2.157 s | 0.144 s |
| first `run_netlist`: bjt_ce_op | 1.664 s | 1.875 s | 0.007 s |
| first `run_netlist`: bjt_ce_ac | 0.445 s | 0.06 s | 0.06 s |
| first `run_netlist`: bjt_ce_tran | 1.876 s | 1.608 s | 0.021 s |
| first `run_netlist`: cmos_ring_5 | 3.625 s | 2.327 s | 0.056 s |
| first `run_netlist`: opamp_filter | 2.974 s | 2.844 s | 0.061 s |
| first `run_netlist`: transformer_rect | 0.098 s | 0.103 s | 0.065 s |
| first `run_netlist`: diode_clipper_b | 2.621 s | 2.803 s | 2.837 s |
| first `run_netlist`: diode_clipper_btime | 2.649 s | 2.822 s | 2.865 s |
| first `run_netlist`: buck_smooth | 2.461 s | 2.573 s | 0.127 s |
| first `run_netlist`: buck_hard | 2.112 s | 2.281 s | 0.128 s |
| all first runs | 37.032 s | 22.822 s | 6.548 s |

Decks run in this order in one process, so a deck can reuse code compiled for
an earlier one (the transformer reuses the bridge's diode code, `bjt_ce_ac`
the `.op` code of `bjt_ce_op`).

## Known limitations and open items

- **First-run compilation.** Device kernels outside the precompile
  workload compile on first use, and a `B` source of `time` specializes the
  transient engine on its source law (about 0.9 s on first use).
- **Result naming.** `run_netlist` names every node vector before applying
  `.save` (6–20 % of the linear decks).
- **Default TMAX for linear decks.** When a deck gives no TMAX the linear
  engine steps at TSTEP, which is 2.2–2.8× less accurate than LTspice's
  default on the ladders and meshes; set TMAX = TSTEP/2 to match. The default
  is kept because `run_netlist`'s `.tran` is defined to equal
  `solve_transient` on the same grid.
- **MOS intrinsic charge** is not C¹ at the saturation edge and in cutoff, so
  adaptive TD with `tox` fails at tight tolerances.
- **LTspice element options.** The reader does not accept LTspice's inductor
  `Rser`/`Rpar`/`Cpar` or capacitor `Rser`/`Lser`/`Rpar`/`Cpar` instance
  parameters, nor `CBD`/`CBS` depletion capacitances (PB, MJ) for level-1
  MOS; model them as explicit elements.
- **Other integration methods.** `run.jl --methods gear` on five stiff decks
  (one LTspice repetition, so the times are not in the tables): `gear`
  matches LTspice on the BJT amplifier without `force_output_steps`
  (`gear_rt1e-05`: 0.0011 V against LTspice's 0.0016 V, 99 steps against the
  trapezoidal rule's 147 for 0.0016 V) and is the most accurate on the
  21-stage ring at equal `reltol` (period error 5.2·10⁻⁵ against 2.4·10⁻⁴ at
  1e-5). The trapezoidal rule is better on the bridge (dense error 0.0074
  against 0.0013 V at 1e-5) and the transformer (2.78 against 1.31 V). Use
  `gear` for tight references rather than as the default.

## Device goldens

`test/regression/device_goldens.jl` checks 13 decks (diode including
breakdown, NPN/PNP Gummel–Poon, NMOS/PMOS with body effect and source/drain
swap, JFET, `B` sources, smooth switch; DC sweeps, AC, adaptive TD) against
committed LTspice references with tolerances of 4× the measured discrepancy
(recorded per probe in `test/fixtures/golden_devices/README.md`), and runs the
precompile-workload decks unguarded. Regenerate with
`benchmark/parity/goldens.jl` (requires LTspice).

## Reproduce

From the repository root, with LTspice at
`/Applications/LTspice.app/Contents/MacOS/LTspice` (or set `LTSPICE`):

```sh
export OPENBLAS_NUM_THREADS=1
julia --startup-file=no --project=. benchmark/parity/run.jl --threads 4             # default tier (about 1.5 h)
julia --startup-file=no --project=. benchmark/parity/run.jl --large --cases rc_ladder_100000,rc_mesh_316x316 \
    --budget 1800 --lt-timeout 1800 --reps 1 --threads 4                            # large tier
julia --startup-file=no --project=. benchmark/parity/run.jl --report-only --threads 4 --docs   # update the tables in this file
julia --startup-file=no --project=. benchmark/parity/run.jl --cold-only            # cold columns after a package-image change
julia --startup-file=no --project=. benchmark/parity/run.jl --methods gear --reps 1 \
    --cases diode_bridge,bjt_ce_tran,diode_clipper_b,cmos_ring_21,transformer_rect \
    --out benchmark/results/parity_methods                                          # other integration methods
julia --startup-file=no --project=. benchmark/parity/overhead.jl                   # output-grid sensitivity
julia --startup-file=no --project=. benchmark/parity/save_effect.jl                # output selection
julia --startup-file=no --project=. benchmark/parity/profile_decks.jl rc_ladder_1000 rc_ladder_10000 \
    rc_ladder_100000 rc_mesh_32x32 diode_bridge bjt_ce_tran cmos_ring_21 cmos_chain_100 \
    opamp_filter transformer_rect buck_hard                                         # time per phase
julia --startup-file=no --project=. benchmark/parity/mesh_rate_cost.jl             # adaptive engine on meshes
julia --startup-file=no --project=. benchmark/parity/linear_step_cost.jl           # linear engine and TMAX
julia --startup-file=no --project=. benchmark/parity/lt_inductor_check.jl          # LTspice inductor defaults
julia --startup-file=no --project=. benchmark/parity/lt_profiles.jl                # tight LTspice profile check
julia --startup-file=no --project=. app/latency_using.jl                           # `using` breakdown
julia --startup-file=no --project=. app/latency_decks.jl --compilecache --toml on.toml   # first runs
```

For the latency table, repeat `app/latency_decks.jl` with
`_PRECOMPILE_DECKS_ENABLED = false` in `src/core/precompile_decks.jl` ("no
parity decks") and with `[CircuitDynamics] precompile_workload = false` in
`LocalPreferences.toml` ("no workloads"), then combine the TOML files with
`app/latency_decks.jl --table "no workloads=a.toml,b.toml" "no decks=c.toml,d.toml" "with decks=on.toml"`.

Raw results (logs, `.raw` files, per-case TOML summaries and the markdown
tables of the helper scripts) are written to `benchmark/results/parity/`,
which is not version-controlled.
