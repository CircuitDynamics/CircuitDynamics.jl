# LTspice parity: accuracy and speed on realistic circuits

Identical SPICE decks run through LTspice XVII in
batch mode (`LTspice -b deck.cir`) and through `run_netlist`; each simulator's
error is measured against its own tight reference, CircuitDynamics's tolerance is
swept until it matches LTspice's default error, and the times are compared at
that matched accuracy. Every number below is produced by the committed
runners (`benchmark/parity/run.jl` and its helpers `overhead.jl`,
`whatif_device_currents.jl`, `mesh_rate_cost.jl`, `profile_decks.jl`,
`lt_inductor_check.jl`, `lt_profiles.jl`; `app/latency_using.jl`,
`app/latency_decks.jl`; commands under "Reproduce"); `run.jl --docs` splices
its tables in verbatim between the `parity` markers, the helpers' markdown
tables are copied from `benchmark/results/parity/*.md`. Host: Apple M1 Max
(10 cores), macOS, Julia 1.11.1, LTspice XVII, shared with other jobs.

## Summary

<!-- summary:begin -->
At matched accuracy (CircuitDynamics's error ≤ LTspice's default error, each
against its own tight reference), single thread, warm `run_netlist` against
LTspice's logged run time:

- **CircuitDynamics wins on large linear interconnect and large
  oscillators/logic**: RC ladder 1.3× (10³ sections) and 2.1× (10⁴), RLC
  ladder 2.0× (3·10⁴ unknowns), 2-D RC mesh 2.9× (32²) and 10.7× (100²),
  51/101-stage ring oscillator 1.1×/1.6×, 1000-stage inverter chain 1.4×
  (LTspice's tight reference timed out, so unverified), 10⁵-section RC
  ladder 3.1×; on the 316×316 mesh LTspice did not finish its default run in
  1800 s, CircuitDynamics's takes 39 s. LTspice's
  time per step grows much faster with the circuit size.
- **It is on par on the smaller linear decks** (0.88–1.2×: 10² ladders and
  mesh, 10³-section RLC ladder) and loses 1.1–5.6× on rings and chains up to
  105 unknowns.
- **It loses 8–17× on small device circuits** (diode bridge, BJT amplifier,
  op-amp filter, transformer rectifier, clippers, buck converters; 2–12 ms
  in LTspice). Not because of the integrator: per-output-point
  post-processing (device currents, index-1 rate solve) dominates, and with
  100× fewer output points the same decks run at 0.7–1.4× LTspice's time
  (transformer 3.3×). The adaptive engine's dense output of algebraic nodes
  is also inaccurate (diode bridge 30× LTspice's error at any `reltol`), so
  matching needs steps on every output point. A type-stable device-current
  pass (measured, bitwise-identical) gives 1.4–4.6×.
- **The adaptive engine cannot handle 2-D meshes of 10⁴ nodes** (per-output
  rate refactorization, cost ≈ n^2.3); the linear engine is unaffected.
- **Cold start**: a fresh process needs 2.0–2.8 s for a small deck, 5.5 s
  with a B source (`using` 1.5–2.6 s on the loaded host, first run
  0.09–0.65 s) against LTspice's 0.07–0.1 s process. The deck workload cuts the first `run_netlist` of an
  unseen deck from 1.3–2.9 s to 7–145 ms (11.6 s for the very first deck
  without any workload), except B-source decks (2.9 s: each
  expression compiles the engine anew).
- **Models agree**: tight references match to 10⁻⁶–10⁻⁴ of the swing, except
  LTspice's non-ideal default inductors and the MOS intrinsic charge model.

Concrete follow-ups: "Recommendations".
<!-- summary:end -->

## Method

### Decks

`benchmark/parity/decks.jl` generates every deck; the runner writes it once
and both simulators read the same file. Only `.options plotwinsize=0
numdgt=15` is appended (uncompressed Float64 `.raw` output in LTspice; ignored
by `run_netlist`). `.save` limits both simulators to the probed vectors.

| Family | Sizes | Analysis | Contents |
|---|---|---|---|
| RC ladder | 10², 10³, 10⁴ (10⁵ large tier) sections | `.tran` 20 ns | 10 Ω / 0.1 pF, 1 V pulse train, 0.1 ns edges |
| RLC ladder (lumped line) | 10², 10³, 10⁴ sections | `.tran` 5 ns | 0.5 Ω / 1 nH / 0.4 pF (Z₀ = 50 Ω), matched ends |
| 2-D RC mesh | 10², 32², 100² (316² large tier) nodes | `.tran` 10 ns | 10 Ω / 0.1 pF grid driven at a corner |
| Diode bridge | 4 diodes | `.tran` 5 ms | 1N4148-like full-wave bridge into 1 kΩ ∥ 10 µF, 10 V / 1 kHz |
| BJT CE amplifier | 1 BJT | `.op`, `.ac`, `.tran` 3 ms | 2N3904-like Gummel–Poon (RB/RC/RE, VAF, IKF, CJE/CJC, TF/TR), divider bias, bypassed emitter |
| CMOS ring oscillator | 5, 11, 21, 51, 101 stages | `.tran` ≈ 10 periods | level-1 MOS with overlap caps + 20 fF loads, `.ic` start; metric: mean period |
| CMOS ring, intrinsic charge | 21 stages | `.tran` | as above with `tox` (Meyer / charge-conserving gate charge) |
| CMOS inverter chain | 10, 100, 1000 (10⁴ large tier) stages | `.tran` | 8 ns pulse train through the chain |
| Op-amp filter | 2 op-amps | `.tran` 3 ms | 4th-order Sallen–Key low-pass; op-amp subcircuit = G/R/C pole + `B` rail limit |
| Transformer rectifier | 1:2, k = 0.98 | `.tran` 2 ms | coupled inductors + 1N4148 half-wave rectifier |
| Diode clipper with B source | 2 diodes | `.tran` 3 ms | cubic `B` driver of `V()` (`diode_clipper_b`); `B` source of `time` (`diode_clipper_btime`) |
| Buck converter | 1 switch, 1 diode | `.tran` 200 µs | 100 kHz; smooth switch (`Vh < 0`, `buck_smooth`) and abrupt switch (`Vh = 0`, event-located in CircuitDynamics, `buck_hard`) |

Cases whose deck needs a feature that is missing on this branch are reported
as *pending* with the solver's error message (no result is fabricated).

### Errors and references

- Each simulator is compared with **its own** tight reference: the same deck
  with `.options reltol=1e-7 trtol=0.1` and `.tran` TMAX = TSTEP (no step
  longer than the output spacing; CircuitDynamics additionally lands a step on every
  output time). The difference between the two tight references is reported
  separately (*Julia vs LT (tight)*): it measures model agreement, not
  discretization error. For the decks here it is 10⁻⁶–10⁻⁴ of the swing (the
  device models agree), except the RLC ladders (LTspice's default inductor
  resistances, "Accuracy observations") and the intrinsic-charge MOS variant
  (different gate-charge models).
- Reference uncertainty is the difference to the same profile at reltol 1e-6
  (per simulator) plus, for LTspice, an interpolation estimate
  (|quadratic − linear| interpolation of the reference at the candidate's
  points). A comparison is *verified* when all of them are ≤ 10 % of the
  LTspice error being matched.
- Error = max over the probes and over the simulator's **own output points**
  of |x − reference|: LTspice's time steps (no interpolation of LTspice's
  output is charged to it), CircuitDynamics's `.tran` grid (its dense output
  included). Oscillators: relative error of the mean period (rising
  mid-supply crossings, first two skipped). `.op`: max |ΔV|; `.ac`: max
  |ΔV| / max |V|.
- **2-D meshes from 10⁴ nodes** (`rc_mesh_100x100`, `rc_mesh_316x316`) use
  the exact linear engine as CircuitDynamics's reference (TMAX = TSTEP/32,
  uncertainty from TSTEP/16) and sweep only its step (`lin_h2/h4/h8`): the
  adaptive engine cannot finish there within a case budget (per-output rate
  solve, see "Losses"), so it is neither a reference nor a candidate.
- If CircuitDynamics cannot finish the tight deck (see below), it falls back to
  reltol 1e-7, 1e-6, then 1e-5 with default `trtol` (the profile used is
  listed); the reference check still applies.
- **Why not the regression gate's tight profile.** The regression gate (`benchmark/ltspice/`) uses `reltol=1e-7 abstol=1e-13
  vntol=1e-10 chgtol=1e-19 trtol=0.1`. On the 10-stage MOS inverter chain
  LTspice returns a visibly different waveform with exactly that combination:
  V(c1) at 1.1 / 1.25 / 1.3 ns = 2.975 / 1.430 / 0.861 V, against
  3.355–3.361 / 1.168–1.172 / 0.571–0.572 V for reltol 1e-5 … 1e-7, with or
  without `trtol=0.1`, and for each of the extra options on its own
  (`benchmark/parity/lt_profiles.jl` prints the table). The references here
  therefore use `reltol=1e-7 trtol=0.1` only. (With voltage-dependent MOS
  junction capacitances, `chgtol ≤ 1e-18` alone already triggered it in an
  earlier version of the deck.) The regression gate's small linear/two-terminal gate is not
  affected as far as this check goes, but its device cases should be re-checked.

### Matched accuracy and timing

- CircuitDynamics candidates: the default (`run_netlist` as is: the exact linear
  engine on the `.tran` grid for linear decks, adaptive reltol 1e-3 with
  devices), the linear engine with TMAX = TSTEP/2, /4, /8 (linear decks), the
  adaptive engine at reltol 1e-2 … 1e-5, and the adaptive engine with
  `force_output_steps=true` (steps land on the output times, like LTspice's
  output points; reltol 1e-2 … 1e-4). *Matched* is the fastest candidate
  whose error is ≤ LTspice's default error.
  `--methods trbdf2,bdf2` (or `gear` once merged) adds the same sweeps with
  another TD method (labels `<method>_rt…`); the tables below use the
  default trapezoidal rule, like LTspice's default (modified trap).
- LTspice time: the log's `Total elapsed time` (its own timer, 1 ms
  resolution), median of three repeated `-b` runs after a first one; wall time
  of the `-b` process separately. CircuitDynamics warm time: median of up to five
  `run_netlist` calls in the worker after a warm-up (parse → elaborate →
  compile → DC → TD → results, the same scope as LTspice's log time).
- CircuitDynamics cold: one fresh `julia --startup-file=no --project=.` process per
  case (the worker): `using CircuitDynamics` and the first `run_netlist`, and the wall
  time from spawning the process to the first result. No sysimage.
- One thread (`--threads=1`, `OPENBLAS_NUM_THREADS=1`); a timing-only pass
  re-times the matched configuration with `julia -t 4` for cases with ≥ 1000
  unknowns. Each worker has a time budget; configurations that would exceed it
  are skipped and listed as such (`maxsteps` is capped from the measured step
  cost).

## Results

<!-- parity:begin -->
_Host: Apple M1 Max, Darwin aarch64, Julia 1.11.1, OPENBLAS_NUM_THREADS=1, Julia workers `--threads=1`. Generated by `benchmark/parity/run.jl`._

### Matched accuracy (transient)

Errors are each simulator's own error against its own tight reference (reltol 1e-7, trtol 0.1, steps ≤ output spacing), at its own output points; *matched* is the fastest Julia configuration whose error is ≤ LTspice's default error. Times: LTspice's logged "Total elapsed time" (median of repeated `-b` runs) and Julia's warm `run_netlist` (median, same process, parse→results). Speed-up = LTspice log / Julia matched (> 1: Julia faster).

| Case | Unknowns | Metric | LT error | LT log (s) | Julia default error | Julia default (s) | Matched config | Matched error | Matched (s) | Speed-up vs LT log | Status |
|---|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---|
| rc_ladder_100 | 102 | V | 0.00441 | 0.017 | 0.00991 | 0.0097 | rt3e-03 | 0.00313 | 0.016 | **1.1×** | ok |
| rc_ladder_1000 | 1002 | V | 0.0044 | 0.164 | 0.00991 | 0.150 | lin_h2 | 0.00198 | 0.122 | **1.3×** | ok |
| rc_ladder_10000 | 10002 | V | 0.0044 | 3.18 | 0.00991 | 0.954 | lin_h2 | 0.00198 | 1.50 | **2.1×** | ok |
| rc_ladder_100000 | 100002 | V | 0.0044 | 73.26 | 0.00991 | 21.51 | rt1e-04 | 0.000409 | 23.37 | **3.1×** | ok |
| rlc_ladder_100 | 303 | V | 0.00272 | 0.031 | 0.00741 | 0.022 | lin_h2 | 0.00217 | 0.033 | 0.95× | ok |
| rlc_ladder_1000 | 3003 | V | 0.00273 | 0.321 | 0.0065 | 0.232 | lin_h2 | 0.0023 | 0.364 | 0.88× | ok |
| rlc_ladder_10000 | 30003 | V | 0.00273 | 6.36 | 0.0065 | 1.92 | lin_h2 | 0.0023 | 3.11 | **2.0×** | ok |
| rc_mesh_10x10 | 102 | V | 0.00108 | 0.026 | 0.00286 | 0.012 | lin_h2 | 0.000599 | 0.022 | **1.2×** | ok |
| rc_mesh_32x32 | 1026 | V | 0.00102 | 1.00 | 0.00287 | 0.215 | lin_h4 | 5.73e-05 | 0.343 | **2.9×** | ok |
| rc_mesh_100x100 | 10002 | V | 0.00102 | 67.91 | 0.00287 | 1.66 | lin_h2 | 0.000596 | 6.37 | **10.7×** | ok |
| rc_mesh_316x316 | 99858 | V | — | — | — | 39.40 | — | — | — | — | lt_failed |
| diode_bridge | 9 | V | 0.00519 | 0.003 | 0.155 | 0.043 | rt3e-04+fos | 8.2e-05 | 0.050 | 0.06× | ok |
| bjt_ce_tran | 12 | V | 0.00158 | 0.002 | 0.011 | 0.031 | rt1e-03+fos | 1.09e-06 | 0.033 | 0.06× | ok |
| cmos_ring_5 | 7 | rel. period | 0.0036 | 0.009 | 0.00489 | 0.048 | rt1e-03+fos | 0.00098 | 0.050 | 0.18× | ok |
| cmos_ring_11 | 13 | rel. period | 0.00342 | 0.071 | 0.0048 | 0.122 | rt1e-03+fos | 0.00171 | 0.129 | 0.55× | ok |
| cmos_ring_21 | 23 | rel. period | 0.00342 | 0.223 | 0.00477 | 0.262 | rt1e-03+fos | 0.0024 | 0.255 | 0.88× | ok |
| cmos_ring_51 | 53 | rel. period | 0.00342 | 1.22 | 0.0048 | 1.03 | rt3e-04+fos | 0.00178 | 1.16 | **1.1×** | ok |
| cmos_ring_101 | 103 | rel. period | 0.00342 | 5.09 | 0.00498 | 2.43 | rt3e-04+fos | 0.0018 | 3.09 | **1.6×** | ok |
| cmos_ring_tox_21 | 23 | rel. period | 0.00113 | 0.196 | — | 0.383 | — | — | — | — | no_match |
| cmos_chain_10 | 15 | edge time (s) | 2.35e-12 | 0.018 | 6.89e-12 | 0.086 | rt1e-04 | 1.28e-12 | 0.086 | 0.21× | ok |
| cmos_chain_100 | 105 | edge time (s) | 5.6e-11 | 0.445 | 7.27e-11 | 1.10 | rt1e-02+fos | 3.42e-11 | 1.02 | 0.44× | ok |
| cmos_chain_1000 | 1005 | edge time (s) | 4.71e-10 | 33.31 | 7.91e-10 | 19.98 | rt3e-04 | 3.11e-10 | 23.81 | **1.4×** | unverified_reference |
| opamp_filter | 12 | V | 0.00475 | 0.004 | 0.0127 | 0.037 | rt1e-04 | 0.00279 | 0.037 | 0.11× | ok |
| transformer_rect | 8 | V | 4.46 | 0.004 | 8.47 | 0.079 | rt3e-05 | 2.85 | 0.065 | 0.06× | ok |
| diode_clipper_b | 7 | V | 0.00109 | 0.002 | 0.0725 | 0.022 | rt3e-04+fos | 4.58e-08 | 0.024 | 0.08× | ok |
| diode_clipper_btime | 7 | V | 0.00312 | 0.003 | 0.292 | 0.019 | rt1e-04+fos | 2.06e-07 | 0.026 | 0.12× | ok |
| buck_smooth | 8 | V | 0.00398 | 0.010 | 0.00272 | 0.131 | rt3e-03 | 0.00318 | 0.123 | 0.08× | ok |
| buck_hard | 8 | V | 0.00362 | 0.012 | 0.00242 | 0.115 | rt3e-03 | 0.00299 | 0.103 | 0.12× | ok |

### Operating point and AC

No tolerance sweep (direct solves). Error: op max |ΔV| (V), ac max |ΔV|/max|V| against the same simulator's tight run.

| Case | Unknowns | LT error | Julia error | Julia vs LT (tight) | LT log (s) | Julia warm (s) | Julia first (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| bjt_ce_op | 12 | 3.94e-05 | 0 | 3.11e-06 | 0.001 | 0.0019 | 0.136 |
| bjt_ce_ac | 12 | 0.000315 | 0 | 1.47e-06 | 0.002 | 0.0031 | 0.200 |

### Cold start and wall time

Julia: fresh process per case — `using CircuitDynamics`, first `run_netlist` (compilation not covered by the package image included) and spawn→first-result wall. LTspice: wall time of a `-b` process (first and median). Load: 1-minute load average of the shared host at the start/end of the case (10 hardware threads; — = not recorded). The cold columns come from a separate cold-only pass with the final package image where marked †.

| Case | Julia `using` (s) | Julia first run (s) | Julia cold process (s) | Julia warm (s) | LT first wall (s) | LT wall (s) | Load (start/end) |
|---|---:|---:|---:|---:|---:|---:|---|
| rc_ladder_100 | 1.79 | 0.085 | 2.10 | 0.0097 | 0.126 | 0.089 | 8.5/7.9 |
| rc_ladder_1000 | 1.54 | 0.233 | 1.89 | 0.150 | 0.230 | 0.231 | 7.9/7.7 |
| rc_ladder_10000 | 1.68 | 1.24 | 3.04 | 0.954 | 3.19 | 3.26 | 7.5/6.4 |
| rc_ladder_100000 | 2.11 | 18.65 | 21.07 | 21.51 | 72.69 | 73.49 | 8.6/11.6 |
| rlc_ladder_100 | 1.63 | 0.626 | 2.38 | 0.022 | 0.113 | 0.095 | 12.1/11.1 |
| rlc_ladder_1000 | 1.51 | 0.765 | 2.39 | 0.232 | 0.380 | 0.387 | 11.1/7.2 |
| rlc_ladder_10000 | 1.63 | 2.62 | 4.36 | 1.92 | 6.44 | 6.44 | 7.1/5.0 |
| rc_mesh_10x10 | 1.82 | 0.087 | 2.03 | 0.012 | 0.113 | 0.086 | 4.7/4.8 |
| rc_mesh_32x32 | 1.66 | 0.302 | 2.09 | 0.215 | 1.06 | 1.07 | 4.8/9.9 |
| rc_mesh_100x100 | 1.88 | 2.22 | 4.25 | 1.66 | 63.62 | 68.03 | 10.0/5.7 |
| rc_mesh_316x316 | 1.72 | 31.36 | 33.21 | 39.40 | 1800.26 | — | 9.8/3.5 |
| diode_bridge | 1.91 | 0.322 | 2.37 | 0.043 | 0.103 | 0.074 | 7.1/7.0 |
| bjt_ce_op | 1.77 | 0.136 | 2.04 | 0.0019 | 0.083 | 0.075 | 7.0/6.8 |
| bjt_ce_ac | 1.76 | 0.200 | 2.10 | 0.0031 | 0.079 | 0.079 | 6.8/7.1 |
| bjt_ce_tran | 1.82 | 0.313 | 2.26 | 0.031 | 0.085 | 0.080 | 7.1/7.5 |
| cmos_ring_5 | 1.86 | 0.344 | 2.36 | 0.048 | 0.096 | 0.085 | 7.5/7.6 |
| cmos_ring_11 | 2.07 | 0.484 | 2.71 | 0.122 | 0.168 | 0.156 | 7.6/8.7 |
| cmos_ring_21 | 1.97 | 0.654 | 2.76 | 0.262 | 0.351 | 0.308 | 8.7/9.0 |
| cmos_ring_51 | 2.11 | 1.50 | 3.75 | 1.03 | 1.41 | 1.31 | 9.0/8.7 |
| cmos_ring_101 | 1.62 | 2.92 | 4.67 | 2.43 | 5.41 | 5.20 | 8.7/12.0 |
| cmos_ring_tox_21 | 2.10 | 0.806 | 3.07 | 0.383 | 0.274 | 0.279 | 12.0/10.9 |
| cmos_chain_10 | 2.21 | 0.486 | 2.87 | 0.086 | 0.120 | 0.098 | 10.9/11.7 |
| cmos_chain_100 | 2.57 | 1.65 | 4.39 | 1.10 | 0.554 | 0.529 | 11.7/11.1 |
| cmos_chain_1000 | 2.58 | 20.82 | 23.64 | 19.98 | 31.69 | 33.44 | 11.1/12.1 |
| opamp_filter | 1.90 | 0.324 | 2.35 | 0.037 | 0.101 | 0.073 | 10.8/10.4 |
| transformer_rect | 1.69 | 0.343 | 2.16 | 0.079 | 0.080 | 0.077 | 10.4/10.0 |
| diode_clipper_b | 1.74 | 3.57 | 5.45 | 0.022 | 0.074 | 0.075 | 10.0/10.1 |
| diode_clipper_btime | 1.74 | 3.62 | 5.50 | 0.019 | 0.075 | 0.072 | 10.1/9.6 |
| buck_smooth | 1.85 | 0.470 | 2.52 | 0.131 | 0.111 | 0.097 | 9.6/9.2 |
| buck_hard | 1.88 | 0.551 | 2.57 | 0.115 | 0.103 | 0.090 | 9.2/9.6 |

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
| diode_bridge | 19.9 | 7.66e-05 | 4.71e-06 | tight deck | 4.19e-05 | yes | 0.000136 | 0.00512 | 1086/34 | 196/34 |
| bjt_ce_tran | 8.6 | 6.68e-06 | 6.72e-07 | tight deck | 1.06e-05 | yes | 3.47e-05 | 0.00156 | 1042/0 | 76/7 |
| cmos_ring_5 | 1.47e-09 | 4.11e-06 | 1.65e-06 | tight deck | 0 | yes | 3.29e-06 | 0.0036 | 1057/48 | 979/223 |
| cmos_ring_11 | 3.24e-09 | 3.93e-06 | 1.67e-06 | tight deck | 0 | yes | 6.14e-06 | 0.00342 | 2089/1293 | 2001/477 |
| cmos_ring_21 | 6.18e-09 | 3.93e-06 | 1.56e-06 | tight deck | 0 | yes | 2.48e-06 | 0.00343 | 3849/2393 | 3703/885 |
| cmos_ring_51 | 1.5e-08 | 3.92e-06 | 2.32e-06 | tight deck | 0 | yes | 4.45e-06 | 0.00342 | 9131/5695 | 8782/2051 |
| cmos_ring_101 | 2.97e-08 | 3.92e-06 | 9.11e-07 | tight deck | 0 | yes | 0.000162 | 0.00326 | 17934/11198 | 17175/4592 |
| cmos_ring_tox_21 | 1.23e-08 | 1.14e-06 | — | none | 0 | no | — | — | 3354/1455 | 4053/1782 |
| cmos_chain_10 | — | 8.68e-15 | 1.57e-15 | tight deck | 0 | yes | 1.53e-13 | 2.3e-12 | 1112/22 | 434/75 |
| cmos_chain_100 | — | 5.16e-14 | 3.5e-13 | reltol 1e-7 | 0 | yes | 9.67e-13 | 5.57e-11 | 1868/670 | 1939/321 |
| cmos_chain_1000 | — | — | 7.41e-12 | reltol 1e-7 | 0 | no | — | 4.71e-10 | 13743/927 | 14985/2420 |
| opamp_filter | 2.25 | 3.76e-05 | 3.38e-06 | tight deck | 4.92e-06 | yes | 1.54e-05 | 0.00472 | 1206/66 | 247/2 |
| transformer_rect | 18.5 | 0.00348 | 0.00493 | tight deck | 4.83e-05 | yes | 0.00346 | 4.46 | 1415/272 | 813/263 |
| diode_clipper_b | 5 | 3.06e-05 | 4.58e-08 | tight deck | 1.72e-05 | yes | 5.17e-05 | 0.00109 | 1043/0 | 111/17 |
| diode_clipper_btime | 3.56 | 3.47e-05 | 6.03e-08 | tight deck | 2.72e-05 | yes | 8.06e-05 | 0.00312 | 1043/0 | 107/15 |
| buck_smooth | 7.93 | 5.4e-06 | 2.95e-06 | tight deck | 1.43e-07 | yes | 0.0093 | 0.0114 | 4839/1575 | 2975/803 |
| buck_hard | 7.93 | 5.12e-06 | 2.34e-06 | tight deck | 1.44e-07 | yes | 0.0093 | 0.011 | 4490/1477 | 3062/775 |

### Threads

Matched configuration re-timed in a fresh `julia -t 4` process (cases with ≥ 1000 unknowns).

| Case | Unknowns | Matched (1 thread, s) | Matched (4 threads, s) | Speed-up vs LT log (4 threads) |
|---|---:|---:|---:|---:|
| rc_ladder_1000 | 1002 | 0.122 | 0.142 | **1.2×** |
| rc_ladder_10000 | 10002 | 1.50 | 1.35 | **2.3×** |
| rc_ladder_100000 | 100002 | 23.37 | 19.91 | **3.7×** |
| rlc_ladder_1000 | 3003 | 0.364 | 0.321 | **1.0×** |
| rlc_ladder_10000 | 30003 | 3.11 | 3.44 | **1.9×** |
| rc_mesh_32x32 | 1026 | 0.343 | 0.443 | **2.3×** |
| rc_mesh_100x100 | 10002 | 6.37 | 7.64 | **8.9×** |
| cmos_chain_1000 | 1005 | 23.81 | 23.84 | **1.4×** |

### Not compared

| Case | Status | Detail |
|---|---|---|
| rc_mesh_316x316 | lt_failed | timeout after 1800.0 s |

### Notes

- cmos_ring_tox_21: no CircuitDynamics reference: every reference profile failed (td minstep: Newton (line_search) failed after step refinement at t=3.063291255333553e-11 s (scaled residual Inf))
- cmos_chain_1000: LT error against CircuitDynamics tight (LTspice tight: timeout after 600.0 s)
<!-- parity:end -->

## Where CircuitDynamics wins and loses

All statements below refer to the generated tables above (single thread,
warm `run_netlist` against LTspice's logged time, matched accuracy) unless a
script is named. The host was shared with other jobs (1-minute load average
5–12 on 10 hardware threads, recorded per case); the pre-merge run of the same
suite (before the `CircuitDynamics` rename and wave-3 engine merges) gave the
same picture (matched times within ±20 % per case).

### Wins: large linear interconnect, large oscillators and logic

CircuitDynamics wins from about 10³ unknowns:

| Family | ~10² unknowns | ~10³ | ~10⁴ |
|---|---:|---:|---:|
| RC ladder | 1.1× | 1.3× | 2.1× |
| RLC ladder (3 unknowns per section) | 0.95× (303) | 0.88× (3003) | 2.0× (30003) |
| 2-D RC mesh | 1.2× | 2.9× | 10.7× |
| CMOS ring oscillator (5 … 101 stages) | 0.18× – 0.88× (≤ 23) | 1.1× (53), 1.6× (103) | |
| CMOS inverter chain | 0.21× (15), 0.44× (105) | 1.4× (1005, unverified) | |

Large tier (`--large`, budget 1800 s): the 10⁵-section RC ladder wins 3.1×
(LTspice 73.3 s, matched `rt1e-04` 23.4 s; 3.7× with 4 threads). On the
316×316 mesh (99858 unknowns) LTspice's default run did not finish within
1800 s; CircuitDynamics's default run takes 39 s warm, 33 s in a fresh process
— no matched-accuracy result (LTspice produced no output, and
CircuitDynamics's TSTEP/32 reference did not finish in its budget: linear
engine step jitter, below). The 10⁴-stage inverter chain was not run
(LTspice's tight 1000-stage run already exceeds 600 s).

Why: LTspice's cost per time step grows much faster with the matrix size
than CircuitDynamics's, at nearly the same step counts (1054–1084 accepted LTspice
steps on every linear deck):

- **Linear decks.** From 10² to 10⁴ ladder sections LTspice's log time grows
  187× (RC) and 205× (RLC); CircuitDynamics's default 98× and 87×. On the 2-D
  mesh LTspice grows 38× from 10×10 to 32×32 and another 68× to 100×100
  (64 ms per step at 10⁴ nodes), CircuitDynamics 18× and 7.7× (1.7 ms per step).
  The exact linear engine factors `E/h + θK` once per distinct step (KLU, AMD
  ordering) and then only back-substitutes; LTspice's per-step cost on the
  mesh is consistent with refactoring a matrix with 2-D fill at every step.
  The matched configuration is the linear engine one step refinement tighter
  than the default (`lin_h2`, TMAX = TSTEP/2; `lin_h4` on the 32×32 mesh):
  the default trapezoidal step at the output spacing is 2.2–2.8× less accurate
  than LTspice's default on these decks (see recommendation 5).
- **Oscillators and logic.** From 5 to 101 ring stages LTspice's time per
  accepted step grows 33× (8.5 → 284 µs), CircuitDynamics's default 2.9× (49 →
  141 µs, sparse Jacobian with reuse). Step counts are similar (LTspice
  17934 accepted/11198 rejected, CircuitDynamics 17175/4592 at 101 stages).
- **Threads** do not help at these sizes (`julia -t 4` times are 0.85–1.29×
  the single-thread times, table "Threads"); the wins above are single-thread.

### Losses: small device circuits

On device circuits of 7–25 unknowns CircuitDynamics is 8–17× slower than
LTspice at matched accuracy (0.06–0.12×: diode bridge, BJT amplifier, op-amp
filter, transformer rectifier, both clippers, both buck converters; 2–12 ms
each in LTspice) and 1.1–5.6× slower on the rings and chains up to 23 / 105
unknowns (0.18–0.88×). The integration itself is not the reason:

1. **Per-output post-processing dominates.** With the deck's output grid a
   warm run costs 2.7–31.5 µs per output point (`overhead.jl`, below); with
   100× fewer output points (same accepted steps) CircuitDynamics is on par
   with LTspice on the same decks (diode bridge 3.8 vs 4 ms, BJT 2.8 vs 3 ms,
   5-stage ring 12.5 vs 12 ms, 10-stage chain 11.8 vs 15 ms, op-amp 2.9 vs
   5 ms, buck 15.5–19 vs 14 ms; the transformer 10 vs 3 ms), at 3.7–16.5 µs per
   step. Per output sample the engine (a) re-evaluates every N-terminal device
   through the validated, allocating `device_values` path for the device
   currents (`_nl_device_currents!`), and (b) solves the index-1 rate system
   with a fresh numeric factorization (`_td_output_sample!` →
   `_nl_rate_from!`). The type-stable replacement for (a) in
   `benchmark/parity/whatif_device_currents.jl` gives identical states and
   currents and 1.4–4.6× faster warm runs (table below).
2. **Dense output of algebraic unknowns.** Between accepted steps outputs come
   from the integration polynomial. For nodes that are algebraic in the DAE
   (a bridge or clipper node whose slope changes when a diode turns on inside
   the step, the transformer primary) this is far less accurate than the step
   points: the diode bridge's error is 0.15 V at every `reltol` from 1e-2 to
   1e-5 (LTspice 0.0052 V) and 8·10⁻⁵ V with `force_output_steps=true` (steps
   on the 1 µs output grid). The matched configurations of the bridge, BJT,
   clippers and small rings are therefore `+fos`, which costs 5000+ steps.
   Default errors relative to LTspice's: bridge 30×, clippers 66× / 94×, BJT
   7×; the buck converters are the exception (0.7× of LTspice's error).
3. **Fixed setup.** Parse → elaborate → compile costs 1.4–3.4 ms per deck
   (`overhead.jl`), comparable to LTspice's whole run.

Where a warm run spends its time (`benchmark/parity/profile_decks.jl`; share
of profile samples whose stack contains the phase, so the columns overlap:
the output and device-current work is part of "TD integration"):

| Deck | warm (ms) | model catalog load | parse + elaborate + compile | initial operating point | TD integration (incl. outputs) | adaptive: output samples (rate solve) | adaptive: device currents | linear: output record (currents, rate, energy) | result vectors (copy, names, .save) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rc_ladder_1000 | 224.5 | 1 % | 8 % | 0 % | 68 % | 0 % | 0 % | 47 % | 21 % |
| rc_ladder_10000 | 1257.2 | 0 % | 11 % | 0 % | 64 % | 0 % | 0 % | 43 % | 22 % |
| rc_ladder_100000 | 12787.2 | 0 % | 13 % | 0 % | 76 % | 0 % | 0 % | 57 % | 8 % |
| rc_mesh_32x32 | 123.0 | 1 % | 8 % | 0 % | 83 % | 0 % | 0 % | 26 % | 7 % |
| diode_bridge | 40.0 | 5 % | 2 % | 0 % | 91 % | 20 % | 66 % | 0 % | 1 % |
| bjt_ce_tran | 23.5 | 9 % | 3 % | 1 % | 86 % | 47 % | 33 % | 0 % | 1 % |
| cmos_ring_21 | 348.6 | 1 % | 3 % | 1 % | 94 % | 0 % | 57 % | 0 % | 1 % |
| cmos_chain_100 | 1320.6 | 0 % | 2 % | 1 % | 96 % | 0 % | 79 % | 0 % | 1 % |
| opamp_filter | 32.2 | 4 % | 2 % | 0 % | 88 % | 30 % | 48 % | 0 % | 5 % |
| transformer_rect | 69.6 | 3 % | 1 % | 0 % | 95 % | 34 % | 39 % | 0 % | 1 % |
| buck_hard | 185.7 | 2 % | 0 % | 0 % | 97 % | 21 % | 59 % | 0 % | 1 % |

On the device decks the device-current pass (33–79 %) and the per-output rate
solve (20–47 %) take 73–86 % of the run on the small decks; the corrector
steps themselves take 5–37 %. (The rings and chains show no rate solve: their
index-1 rate system is singular — capacitor–source loops — so the engine takes
output rates from the integration history, `history_rates`.) The
model catalog is re-loaded by every `run_netlist` (1–9 % on the small decks;
cache it). The linear engine spends 26–57 % recording every branch current,
the consistent rate and the energy at each output point and 7–22 % copying
and naming result vectors, although `.save` keeps 2–4 vectors
(recommendation 5).

### Losses: adaptive engine on large 2-D meshes

The adaptive (nonlinear) engine, which `run_netlist` uses for any deck with
devices and which the matched-accuracy method uses for the tight references,
cannot finish the 100×100 mesh: its per-output rate solve refactors a matrix
with 2-D fill at every output point, and that cost grows ≈ n^2.3
(`benchmark/parity/mesh_rate_cost.jl`; 114–119 accepted steps for every
size):

| Mesh | Unknowns | Linear engine (s) | Adaptive (s) | Adaptive, 100× fewer outputs (s) | Steps (acc./rej.) | ms per output | ms per step |
|---|---:|---:|---:|---:|---|---:|---:|
| 10×10 | 102 | 0.011 | 0.032 | 0.007 | 114/19 | 0.03 | 0.05 |
| 20×20 | 402 | 0.037 | 0.995 | 0.035 | 116/16 | 0.97 | 0.27 |
| 32×32 | 1026 | 0.105 | 6.530 | 0.149 | 118/15 | 6.45 | 1.12 |
| 45×45 | 2027 | 0.236 | 23.711 | 0.571 | 119/15 | 23.37 | 4.26 |
| 60×60 | 3602 | 0.495 | 112.270 | 1.774 | 119/16 | 111.61 | 13.14 |

At 10⁴ nodes this extrapolates to ≈ 1 s per output point (≈ 20 min per
1001-point run), so the 2-D meshes from 10⁴ nodes use the linear engine as
CircuitDynamics's reference (Method). The linear engine is unaffected (it
needs no rate solve). The same per-output cost applies to large circuits with
devices: a mesh-like device circuit (power grid with diodes, 2-D transistor
array) would be slow for the same reason (recommendation 1).

### Linear engine: refactorization on step jitter

Between output points the exact linear engine takes `ceil(TSTEP/TMAX)` equal
pieces and reuses the factorization of `E/h + θK` while a piece matches the
factored step to 1e-12 relative. The piece lengths jitter by ≈ eps·t/h, which
exceeds that tolerance once TMAX ≲ TSTEP/16 on these decks, and then every
step refactors (`benchmark/parity/linear_step_cost.jl`; TSTEP/1 includes the
output recording at every step):

| Mesh | Unknowns | TMAX = TSTEP/1 | TMAX = TSTEP/2 | TMAX = TSTEP/4 | TMAX = TSTEP/8 | TMAX = TSTEP/16 | TMAX = TSTEP/32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 32×32 | 1026 | 0.25 s (246 µs/step) | 0.29 s (145 µs/step) | 0.43 s (107 µs/step) | 0.72 s (90 µs/step) | 2.13 s (133 µs/step) | 4.01 s (125 µs/step) |
| 60×60 | 3602 | 1.60 s (1601 µs/step) | 1.65 s (823 µs/step) | 1.81 s (452 µs/step) | 3.95 s (493 µs/step) | 13.07 s (817 µs/step) | 26.99 s (844 µs/step) |

The cost per step doubles from TSTEP/8 to TSTEP/16 at 3602 unknowns; on the
316×316 mesh it made the TSTEP/32 reference run longer than the 1800 s case
budget. The matched configurations here (`lin_h2`, `lin_h4`) are not
affected.

### Output-grid sensitivity

Warm `run_netlist` with the deck's output grid and with 10× / 100× fewer
output points (same accepted steps; `benchmark/parity/overhead.jl`, best of 5;
LTspice: median log time of three runs, insensitive to TSTEP):

| Deck | outputs | CircuitDynamics (ms) | 10× fewer | 100× fewer | LTspice log (ms), 1× / 10× / 100× | setup (ms) | µs per output | µs per step |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| diode_bridge | 5001 | 41.18 | 6.83 | 3.78 | 3 / 5 / 4 | 1.72 | 7.6 | 8.7 |
| bjt_ce_tran | 3001 | 21.51 | 4.62 | 2.83 | 2 / 3 / 3 | 1.51 | 6.3 | 15.6 |
| cmos_ring_5 | 2001 | 42.79 | 14.51 | 12.45 | 12 / 12 / 12 | 2.44 | 15.3 | 8.3 |
| cmos_chain_10 | 2001 | 74.21 | 17.09 | 11.78 | 16 / 16 / 15 | 3.44 | 31.5 | 16.5 |
| opamp_filter | 6001 | 35.69 | 5.71 | 2.89 | 5 / 5 / 5 | 1.87 | 5.5 | 4.1 |
| buck_smooth | 20001 | 132.22 | 26.43 | 18.99 | 11 / 14 / 14 | 1.46 | 5.7 | 4.6 |
| buck_hard | 20001 | 97.96 | 23.22 | 15.52 | 10 / 13 / 14 | 1.45 | 4.2 | 3.7 |
| transformer_rect | 20001 | 63.33 | 14.44 | 10.04 | 4 / 3 / 3 | 1.42 | 2.7 | 8.1 |
| rc_ladder_100 (linear engine: steps = outputs) | 1001 | 10.12 | 3.77 | 3.20 | 19 / 17 / 18 | 0.84 | — | — |

### Proposed device-current post-processing

`benchmark/parity/whatif_device_currents.jl` swaps `_nl_device_currents!` for
a function-barrier version (per device type, static arrays, no per-sample
allocation; validated currents, events handled) in the running process only.
States and device currents are bitwise identical on every deck:

| Deck | current (ms) | proposed (ms) | speed-up | LTspice log (ms) |
|---|---:|---:|---:|---:|
| diode_bridge | 35.89 | 15.41 | 2.3× | 3 |
| bjt_ce_tran | 21.89 | 15.68 | 1.4× | 2 |
| cmos_ring_5 | 37.88 | 12.06 | 3.1× | 9 |
| cmos_ring_21 | 214.37 | 101.01 | 2.1× | 223 |
| cmos_chain_10 | 66.21 | 14.28 | 4.6× | 18 |
| cmos_chain_100 | 826.45 | 199.60 | 4.1× | 445 |
| opamp_filter | 36.75 | 19.76 | 1.9× | 4 |
| transformer_rect | 65.80 | 43.23 | 1.5× | 4 |
| diode_clipper_b | 18.49 | 8.70 | 2.1× | 2 |
| diode_clipper_btime | 19.08 | 8.17 | 2.3× | 3 |
| buck_smooth | 130.88 | 78.56 | 1.7× | 10 |
| buck_hard | 104.50 | 49.23 | 2.1× | 12 |

### Accuracy observations

- **Model agreement.** The two tight references agree to 10⁻⁶–10⁻⁴ of the
  swing for the RC decks, diode, BJT, level-1 MOS (overlap capacitances), B
  sources (ring periods to 2.5–6·10⁻⁶ relative, 1.6·10⁻⁴ at 101 stages; inverter
  chain edges to 0.15–1 ps), so the device models match LTspice's; the switch
  transition differs slightly (buck converters, smooth and hard: 1.2·10⁻³ of
  the swing).
  Exceptions: (a) **LTspice's inductors are not ideal by default** — it adds
  a series resistance and a finite parallel resistance unless `Rser`/`Rpar`
  are given: on the RLC ladder the tight references differ by 0.04 V; with
  `Rser=0 Rpar=1e30` on every inductor LTspice agrees with CircuitDynamics to
  1.0·10⁻⁵ V (`Rpar=1e30` alone: 3.4·10⁻⁴ V; `Rser=0` alone: 0.04 V;
  `benchmark/parity/lt_inductor_check.jl`). (b) The **intrinsic MOS gate charge**
  (`tox`) differs (LTspice: Meyer capacitances; CircuitDynamics: charge-conserving
  `(2/3)Cox·a²/(a+b)`), and CircuitDynamics cannot produce a tight reference with it
  (below). (c) MOS `CBD`/`CBS` are voltage-dependent depletion capacitances in
  LTspice but constant in CircuitDynamics, so the decks omit them.
- **Transformer rectifier: a turn-off spike decides the max-norm.** Both
  simulators' largest error is a narrow spike on the secondary at the diode's
  turn-off (≈ 61 µs; ≤ 37 output points above 10 % of the maximum): LTspice
  4.46 V, CircuitDynamics default 8.47 V, matched `rt3e-05` 2.85 V. Away from
  it LTspice is more accurate than the matched configuration (primary 0.020 vs
  0.040 V, output 0.013 vs 0.028 V), so this match flatters CircuitDynamics;
  with `force_output_steps` (`rt1e-04+fos`) CircuitDynamics is 150× more
  accurate than LTspice's default in max-norm at 1.4× the time of `rt3e-05`.
- **Our adaptive engine on the LC ladder.** At equal `reltol` the adaptive
  engine's error on the lumped line is 7× LTspice's (`rt1e-03` 0.020 V vs
  LTspice 0.0027 V on 10³ sections; dispersive ringing behind the edges);
  the exact linear engine matches with `lin_h2`.
- **Robustness at tight tolerances.** With the intrinsic MOS gate charge the
  adaptive engine stops with `td minstep … (scaled residual Inf)` for every
  reltol ≤ 1e-5 (all reference profiles of `cmos_ring_tox_21`); without
  `tox` the same deck converges at reltol 1e-7. The charge
  `(2/3)Cox·a²/(a+b)` with hinged `a, b = max(·, 0)` has a discontinuous
  trans-capacitance at the saturation edge (∂q_gs/∂v_gd jumps from −(2/3)Cox
  to 0 at b = 0) that the local-error control cannot resolve.
- **LTspice limits.** LTspice could not finish its tight reference of the
  1000-stage chain in 600 s, so that case is measured against
  CircuitDynamics's reference and marked unverified. On the 316×316 mesh LTspice did not finish even its default run in 1800 s. The
  regression-gate tight profile is unreliable for LTspice on MOS circuits (Method).

## Latency

### `using CircuitDynamics`

`app/latency_using.jl` (fresh processes; host load 5–12): `using
CircuitDynamics` takes 1.52–1.74 s; loading the dependencies first takes
0.48–0.55 s, after which CircuitDynamics itself takes 1.01–1.11 s. Loading
compiles almost nothing (3.8–3.9 % of the time; 8 methods under
`--trace-compile`); it is loading the 205.7 MB package image (160.9 MiB
allocated). `@time_imports`: CircuitDynamics 1082 ms; the largest dependencies
are StaticArrays 112 ms, SparseArrays 102 ms, OpenSpecFun_jll 70 ms (96 %
compilation in its `__init__`, pulled in by ForwardDiff → SpecialFunctions),
SuiteSparse_jll 42 ms and FFTW (+ AbstractFFTs, FFTW_jll) 65 ms.

Without any PrecompileTools workload (`LocalPreferences.toml`:
`[CircuitDynamics] precompile_workload = false`) the image is 84.2 MB and
`using` takes 1.30 s; the package's own workloads (159.1 MB) add ≈ 0.35 s, the
parity decks (205.7 MB) nothing measurable (1.68 vs 1.63 s; table below, host
load 8–10). So ≈ 1.3 s is the cost of the code as structured, and the
specializations cached by the workloads add a quarter of it.

### First `run_netlist` with devices

The nonlinear engine is specialized on `NonlinearEvaluator{…, G<:Tuple}`, the
ordered tuple of the deck's device-model types (diode with/without RS, BJT
parasitic flags, MOS RD/RS flags, switch kinds, and for B sources the whole
expression tree), so `solve_dc`, the TD corrector, rates and outputs compile
again for each new combination: in a fresh process without the deck workload
every first deck costs 1.3–2.9 s. `src/core/precompile_decks.jl` adds
17 representative decks — linear (all source waveforms, E/G/F/H/K, `.step`,
`.meas`, adaptive engine), and one deck per common device-model variant or
ordered pair (diode with/without RS, NPN/PNP with/without parasitics, MOS
with/without RD/RS, JFET, smooth switch + diode, event-located hard and
hysteretic switches, BJT + diode, op-amp macromodel with a `limit()` B source,
B sources of `time`/`V()`/`I()`), with `.op/.ac/.dc/.tran`, `.ic` starts,
`.raw` round-trips and larger decks past the sparse/Jacobian-reuse
thresholds. After the merge, `precompile.jl`'s `_precompile_extra_decks` hook
runs them (`precompile_workload_decks()` returns the deck texts).
`app/latency_decks.jl` (fresh process, the parity decks in sequence, best of
two; the package workload's own MOS/BJT/diode deck is in the last two
columns; host load 8–10):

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

(Decks run in this order in one process, so a deck can profit from code compiled
for an earlier one: the transformer reuses the bridge's diode code, `bjt_ce_ac`
the `.op` code of `bjt_ce_op`.)

The remaining first-run cost is the **B-source decks**: 2.6–2.9 s each, with
or without any workload, 99 % of it compilation (2.74 of 2.76 s for
`diode_clipper_b` in a later run of the same script, which records
`@timed` compilation per deck). The expression tree (`_BBin`/`_BCoord`/`_BConst`) is a
type parameter of the device kernel, so `TerminalDevice` →
`NonlinearEvaluator` → the whole engine (`_dc_newton!`, `_nl_newton!`,
`_td_integrate`, `_nl_rate_from!`, `_td_output_range!`, `device_values`, …;
`--trace-compile` lists them) compiles anew for every distinct expression; no workload can cover arbitrary
expressions (the workload's own `time`-driven B deck does not help
`diode_clipper_btime`). Any device combination not in the workload pays the
same 1.3–2.9 s.

## Recommendations

Ordered by expected effect on the comparison above.

1. **Per-output rate solve (transient engine).** `_td_output_sample!` →
   `_nl_rate_from!` refactors the index-1 rate matrix `[D·dq; A·df]` at every
   output point. It makes the adaptive engine unusable on 2-D meshes from a few
   thousand nodes (0.1 s per output at 3600 nodes, ≈ n^2.3) and is 20–47 % of
   a warm run on the small device decks (`profile_decks.jl`). Reuse the factorization while `dq`/`df` do not
   change (always, for linear circuits; per accepted step otherwise), take the
   rate from the integration polynomial between accepted steps, and let
   `run_netlist` skip it when no capacitor/charge current is saved.
2. **Device currents in TD results (transient engine).** Replace
   `_nl_device_currents!` with the function-barrier version in
   `benchmark/parity/whatif_device_currents.jl` (identical results, 1.4–4.6×
   faster warm `run_netlist` on every device deck; e.g. the 100-stage inverter
   chain 0.83 → 0.20 s against LTspice's 0.45 s, the 21-stage ring 0.21 →
   0.10 s against 0.22 s, measured on the default configuration — both
   losses would become ≈ 2× wins). Better still,
   compute device currents only for the vectors that `.save` keeps.
3. **Accurate dense output for algebraic unknowns (transient engine).**
   Re-solve the algebraic equations at each output time from the interpolated
   differential states (one Newton per output), or include the algebraic
   unknowns' interpolation error in the step control. This removes the need
   for `force_output_steps` on rectifiers/clippers (diode bridge: 0.15 V at
   the default step count, 8·10⁻⁵ V when every output point is a step) and
   with 1 and 2 would bring the
   small device decks to LTspice's speed at matched accuracy (the integration
   itself already costs about the same: "Output-grid sensitivity").
4. **Type-erase device groups and interpret B expressions (evaluator
   owners).** Keep terminal-device groups in a `Vector` behind a per-group
   function barrier (canonically ordered), and evaluate B-source expression
   trees with a small interpreter (or a `FunctionWrapper`-style erased
   callable) instead of type parameters. Then the engine compiles once, every
   deck whose device kernels are in the workload (and every B expression)
   starts in milliseconds, and the package image stops growing per device
   combination (+47 MB for the 17 workload decks today).
5. **Linear engine (transient engine).** (a) Record only what `.save`
   keeps: the engine stores every branch current, the consistent rate and
   the energy at each output point and `run_netlist` then copies and names
   all vectors (together 33–68 % of a warm linear run, `profile_decks.jl`).
   (b) Compute the piece length once per output interval (or compare with a
   relative tolerance of ~1e-9) so the factorization is reused for
   TMAX ≪ TSTEP (2× per step at TSTEP/16, "Linear engine: refactorization on
   step jitter"). (c) Default TMAX = TSTEP/2: the default step at the output
   spacing is 2.2–2.8× less accurate than LTspice's default on the
   ladders/meshes; TSTEP/2 matches LTspice's accuracy and still wins from 10³
   unknowns. (d) Cache the model catalog across `run_netlist` calls (1–9 % of
   the small decks).
6. **Higher-order methods and the coming `method=:gear` (transient engine).**
   `run.jl --methods trbdf2,bdf2` adds TR-BDF2/BDF2 sweeps to the trapezoidal
   one. On five stiff decks (bridge, BJT, clipper, 21-stage ring,
   transformer; `benchmark/results/parity_methods`, run alongside the large
   tier, so its times are not in the tables) they did not change the
   win/lose picture, but TR-BDF2 is more accurate at equal `reltol` on the
   transformer (reltol 1e-5: 0.75 V vs 1.31 V; with `+fos` at 1e-4: 0.011 V vs
   0.029 V). The tight trapezoidal references are where a variable-order BDF
   should pay off most: they need 1.4·10⁶ accepted steps (101-stage ring,
   76 s), 3·10⁵ (21-stage ring) and 2·10⁵ (1000-stage chain, after the tight
   deck itself failed), LTspice's own tight 1000-stage chain does not finish in
   600 s, and the `tox` ring has no reference at all. Once `method=:gear` is
   merged, rerun with `--methods gear` and add a gear reference profile in
   `plan_for` (higher order at reltol 1e-7: far fewer steps, no trapezoidal
   ringing at diode turn-off — the transformer's error spike).
7. **MOS intrinsic charge (device owners).** Make the gate charge C¹ at the
   saturation edge and in cutoff (smoothed hinge or SPICE's Meyer ramp) so
   that adaptive TD converges at tight tolerances with `tox`.
8. **SPICE reader (netlist owners).** Accept LTspice's inductor `Rser`/`Rpar`/
   `Cpar` (and capacitor `Rser`/`Lser`/`Rpar`/`Cpar`) instance parameters as
   explicit elements and document that LTspice's bare inductor has a series
   and a finite parallel resistance; accept CBD/CBS depletion capacitances
   (PB, MJ) for level-1 MOS.
9. **`using` time.** It is loading the package image, not compilation
   (CircuitDynamics 1.08 s of ≈ 1.6 s; compilation 4 %): ≈ 1.3 s without any
   workload, ≈ 0.35 s more for the cached workload specializations (the
   parity decks add nothing measurable). Recommendation 4 shrinks the
   specialization part; for a command-line tool, the sysimage in
   `app/README.md` removes it. Of the dependencies only FFTW (65 ms, needed
   for HB only) could be loaded lazily.
10. **Precompile workload (docs/performance.md).** The parity decks
    now run through `_precompile_extra_decks`; `docs/performance.md`'s
    "re-measure afterwards" note can point to the table above (precompilation
    80.5 → 116.3 s, image 159.1 → 205.7 MB).
11. **LTspice regression gate.** Its tight LTspice profile (`abstol=1e-13 vntol=1e-10
    chgtol=1e-19 trtol=0.1`) misbehaves on MOS circuits; re-check its device
    cases with `reltol=1e-7 trtol=0.1`.

## Device goldens

`test/regression/device_goldens.jl` checks 13 decks (diode incl. breakdown,
NPN/PNP Gummel–Poon, NMOS/PMOS with body effect and source/drain swap, JFET,
B sources, smooth switch; DC sweeps, AC, adaptive TD) against committed LTspice
references with tolerances of 4× the measured discrepancy (recorded per probe;
`test/fixtures/golden_devices/README.md`), and runs the precompile workload
decks unguarded. Regenerate with `benchmark/parity/goldens.jl` (needs LTspice).

## Reproduce

From the repository root, with LTspice at
`/Applications/LTspice.app/Contents/MacOS/LTspice` (or `LTSPICE`):

```sh
J=/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia
export OPENBLAS_NUM_THREADS=1
$J --startup-file=no --project=. benchmark/parity/run.jl --threads 4             # default tier (~1.5 h)
$J --startup-file=no --project=. benchmark/parity/run.jl --large --cases rc_ladder_100000,rc_mesh_316x316 \
    --budget 1800 --lt-timeout 1800 --reps 1 --threads 4                         # large tier
$J --startup-file=no --project=. benchmark/parity/run.jl --report-only --threads 4 --docs   # splice tables
$J --startup-file=no --project=. benchmark/parity/run.jl --cold-only            # cold columns after an image change
$J --startup-file=no --project=. benchmark/parity/run.jl --cases transformer_rect --methods trbdf2,bdf2 \
    --out benchmark/results/parity_methods                                       # other TD methods
$J --startup-file=no --project=. benchmark/parity/overhead.jl                   # output-grid table
$J --startup-file=no --project=. benchmark/parity/whatif_device_currents.jl     # device-current what-if
$J --startup-file=no --project=. benchmark/parity/mesh_rate_cost.jl             # adaptive engine on meshes
$J --startup-file=no --project=. benchmark/parity/lt_inductor_check.jl          # LTspice inductor defaults
$J --startup-file=no --project=. benchmark/parity/lt_profiles.jl                # regression-gate tight profile check
$J --startup-file=no --project=. app/latency_using.jl                           # `using` breakdown
$J --startup-file=no --project=. app/latency_decks.jl --compilecache --toml on.toml   # first runs; repeat with
#   _PRECOMPILE_DECKS_ENABLED = false (src/core/precompile_decks.jl) for "no decks", and with
#   LocalPreferences.toml `[CircuitDynamics] precompile_workload = false` for "no workloads", then
$J --startup-file=no app/latency_decks.jl --table "no workloads=a.toml,b.toml" "no decks=c.toml,d.toml" "with decks=on.toml,…"
```

Results (raw files, logs, per-case TOML, the markdown tables of the helper
scripts) are under the gitignored `benchmark/results/parity/`.
