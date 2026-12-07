# Output selection: simulate only what you observe

LTspice saves every node voltage and branch current (`save=:all`). When only a
few quantities are observed, the circuit can often be made much smaller without
changing them. `optimize_for_selection` implements this for the selection of
the transient engine (`save=...`, `optimize=...`) and can be called directly:

```julia
optimized, rec = optimize_for_selection(input, ["out", "mid"], ["rload"];
    level=:exact)                       # :none | :exact | :reduced
result = rec(solve_transient(compile_nonlinear(optimized), times))
node_voltage(result, "out")             # original names
branch_current(result, "rload")
```

`input` is a `Netlist`/`HierarchicalNetlist`, `LinearCircuit`, `ModelAssembly`
or `CompiledNonlinearCircuit`; the optimized input has the same representation
(`:reduced` returns a `ModelAssembly`, or a compiled nonlinear circuit for a
compiled input, because PRIMA blocks are model instances). Selected names are
nodes and elements or model instances (their currents); unknown names raise
`ArgumentError`. `rec(result)` (= `reconstruct(rec, result)`) returns a
`SelectedResult` that answers the selected quantities under their original
names, forwards other fields (`time`, `frequency`, …) and raises an
`ArgumentError` explaining why for quantities that were optimized away.

## Levels and guarantees

| `optimize` | What is applied | Selected quantities |
|---|---|---|
| `:none` | nothing (input returned) | identical |
| `:exact` (default for selections) | influence-cone pruning, exact keep-set simplification, resistive Schur condensation | same equations: round-off (linear), Newton tolerance (nonlinear) |
| `:reduced` | `:exact` plus PRIMA port blocks for unobserved linear subnetworks | sampled-band error ≤ tolerance, reported per block |

**Error control is never loosened.** Adaptive transient error control acts on
every state that remains in the optimized circuit. States that were removed
because they cannot influence the selection no longer restrict the step size,
so an adaptive run of the optimized circuit takes the steps the selected
quantities need; its difference to the full adaptive run is integration error
(within the requested tolerance), not an approximation of the circuit.
DC, AC, HB and fixed-step transients of `:exact` circuits agree with the full
circuit to round-off for linear circuits; nonlinear solves converge the same
equations, so they agree to the Newton tolerance (convergence norms cover the
retained unknowns only).

### 1. Influence-cone pruning (exact)

MNA pairs each unknown with an equation row (node voltage with its KCL row,
branch current with its branch row, device state with its state row). Row `i`
depends on column `j` when the union Jacobian pattern of `q` and `f` has an
entry `(i, j)`: the constant `E` and `K` (R/L/C, sources, E/G/F/H controlled
sources, K couplings, folded linear devices and `LinearStateSpaceBlock`s) and
the footprint of every non-folded device. The kept set `S` is the closure of the
selected unknowns under this dependence — the union of the strongly connected
components (BTF blocks) that can reach a selected quantity. Then
`A[S, ~S] = 0`: the system is block triangular, `A[S, S]` is nonsingular
whenever the full system is, and `x_S` solves `A[S, S] x_S = b_S` on its own, in
DC, AC, HB and every implicit transient step.

Elements that stamp only rows outside `S` are removed. Elements and instances
stamping a row in `S` are kept whole (their remaining terminals join the
selection) except that an output terminal of a current injection (I, G, F)
outside `S` is grounded, which only drops its stamp into a removed KCL row. The
compiled pruned netlist reproduces `A[S, S]`, `b_S` and the nonlinear rows
entry by entry (tested on `K`, `E`, source stamps, `q`, `f` and both
Jacobians).

What prunes: loads behind VCVS/VCCS/CCCS/CCVS buffers (and folded linear
behavioral sources such as `V = 3*V(k)`), monitoring branches, one-way coupled
subcircuits, everything downstream of the observed stage of a buffered chain.
What does not (conservatively coupled in all directions): resistive or
capacitive connections (bidirectional by physics), K couplings, ideal
transmission lines (both ports and both branches), event devices and
non-folded nonlinear devices — their full terminal footprint is treated as
coupled, so e.g. a MOSFET gate is assumed to load its driver even when its
model has no gate current. A node read by the selection keeps every element on
it. Floating or singular parts that cannot influence the selection are removed
with the rest (the full circuit would have failed to solve).

### 2. Exact keep-set simplification

[`simplify_netlist`](network-reduction.md#exact-topology-simplification-of-netlists)
runs on the pruned netlist with the selection, the selected elements' terminals,
device terminals and ports pinned: 0 V shorts, series resistors, parallel
R/C/L, dangling branches and (`condense=true`, default) Schur condensation of
unobserved resistor-only nodes in minimum-degree order within `fill_budget`
(default 0.5) and `max_degree` (default 8), emitted as positive resistors.

### 3. `:reduced` — PRIMA port blocks (approximate, opt-in)

Every linear R/L/C subnetwork with at least `min_internal` (default 16)
unobserved internal nodes is bounded by its non-internal nodes (selected nodes,
device, source and controlled-source terminals, ports; ground is the reference).
Each is reduced with `reduce_linear` (PRIMA, voltage-source ports at the
boundary nodes, adaptive order, validation over `bandwidth` with tolerance
`tolerance`, positive-real/structure passivity check) and inserted as a
`LinearStateSpaceBlock` instance (`port_block`, `state_space_instance`) named
`xprima#k`. `tolerance` is a relative tolerance (with `bandwidth` in Hz) or a
full `ReductionOptions`. `rec.report.blocks` lists each block's ports, number
of internal nodes, order, sampled `validation_ratio`/`validation_error` and
passivity status; subnetworks whose reduction fails validation are kept exact
and listed in `rec.report.unreduced` with the reason. The sampled-band
criterion is not a waveform certificate: choose a band covering the excitation.

## Report

`rec.report` holds `original_unknowns`, `optimized_unknowns`,
`pruned_unknowns`, `pruned_nodes`, `pruned_elements`, `kept_components` (BTF
blocks in the kept set), the `simplification` report, `blocks` and
`unreduced`.

## Measurements

`benchmark/output_selection.jl` (Apple M1 Max, Julia 1.11.1, one thread):

| Case | Selection | Unknowns | Engine | Full → optimized | Speedup | Difference on selection |
|---|---|---:|---|---:|---:|---|
| 1000-stage buffered diode chain (VCVS + RC + diode per stage), `:exact` | `o10` | 3002 → 32 | fixed-step TD (301 samples) | 0.477 s → 4.6 ms | 104× | 2.8e-9 rel. (Newton tolerance) |
| same | `o10` | 3002 → 32 | adaptive TD | 0.317 s → 2.2 ms | 146× | within integration tolerance |
| same | `o10` | 3002 → 32 | DC | 1.2 ms → 0.03 ms | 38× | |
| 60×60 resistive grid, 59 capacitive taps, `:exact` (2269 nodes condensed) | 2 nodes | 3602 → 1331 | general engine, adaptive TD | 1.42 s → 0.47 s | 3.0× | |
| same | 2 nodes | 3602 → 1331 | linear engine TD | 0.061 s → 0.059 s | 1.0× | 5.8e-13 rel. |
| 150×150 RC mesh, `:reduced` (rtol 1e-3, 2 GHz; one 3-port block, order 24, passive) | 2 nodes | 22 502 → 28 | fixed-step / adaptive TD vs full linear engine | 0.871 s → 7.4 / 4.7 ms | 118× / 184× | AC 1.1e-9 rel.; TD 1.3e-4 (integrator difference included) |

Optimization itself took 0.07 s (chain), 0.15 s (grid) and 3.2 s (mesh,
dominated by the exact PRIMA validation factorizations). The linear engine's
transient on the condensed grid is bound by recording every element current,
so condensation does not speed it up; it pays off for the general engine.
