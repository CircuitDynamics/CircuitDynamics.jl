# Model reduction and output selection

```@meta
Description = "Reduce circuit models in Julia: output-driven pruning, exact topology simplification, PRIMA/SPRIM, network port reduction, reduced transient models and POD/ECSW for nonlinear sections."
```

CircuitDynamics.jl offers two kinds of reduction:

- **Exact** reductions change the equations only by algebraic identities.
  Results agree with the full circuit to round-off (linear analyses) or to the
  Newton tolerance (nonlinear analyses), and the removed quantities can be
  reconstructed or are provably irrelevant to the requested outputs.
- **Approximate** reductions replace part of a circuit by a smaller model that
  is accurate over a stated frequency band or training set. They are never
  applied by default, every method reports its own error measure, and none of
  these measures is a global waveform guarantee: validate on the waveforms of
  interest.

| Method | Entry point | Kind | Typical use |
|---|---|---|---|
| Output selection | `save=…, optimize=:exact` | exact | simulate only what influences the saved outputs |
| Topology simplification | [`simplify_netlist`](@ref), [`reconstruct`](@ref) | exact | shorts, series/parallel elements, resistor-only subnetworks |
| Network port reduction | [`reduce_ports`](@ref), [`compile_network`](@ref) | exact (sampled) | hide terminated ports of an N-port |
| PRIMA / SPRIM | [`reduce_linear`](@ref) | approximate (band) | large linear RLC networks, interconnect |
| PRIMA port blocks | `optimize=:reduced`, [`port_block_instance`](@ref) | approximate (band) | linear networks embedded in nonlinear circuits |
| Reduced transient models | [`compile_reduced_td`](@ref), [`compile_td`](@ref) | approximate (band) | linear storage around retained devices |
| Nonlinear sections and subcircuits | [`train_reduced_section`](@ref), [`train_subcircuit_reduction`](@ref) | approximate (training set) | repeated nonlinear cells, kinetic-inductance lines |

[Speeding up simulations](optimization.md) places these methods among the
other performance options.

## Output selection

SPICE simulators save every node voltage and branch current by default
(`save=:all`). When only a few quantities are observed, the circuit can often
be made much smaller without changing them. Select the outputs with `save`
and choose an `optimize` level:

```julia
r = solve_transient(circuit, times; save=["V(out)", "I(rload)"], optimize=:exact)
node_voltage(r, "out"); branch_current(r, "rload")      # original names

r = solve_transient(circuit, times; save=["V(out)"], optimize=:reduced,
    tolerance=1e-3, bandwidth=2e9)                     # PRIMA blocks; band required
r.reconstruction.report.blocks                          # order, validation error, passivity

run = run_netlist("deck.cir"; optimize=:exact)          # .save and .meas vectors select
run = run_netlist("deck.cir"; save=["V(out)"], optimize=:reduced, bandwidth=1e9)
```

| `optimize` | Applied | Accuracy of the selected quantities |
|---|---|---|
| `:none` (default) | nothing | identical |
| `:exact` | influence-cone pruning, exact keep-set simplification, resistive condensation | same equations: round-off (linear), Newton tolerance (nonlinear) |
| `:reduced` | `:exact` plus PRIMA port blocks for unobserved linear subnetworks | sampled-band error at most `tolerance`, reported per block |

[`OutputSelection`](@ref) accepts `:all`, selectors such as `"V(n)"`,
`"V(a,b)"`, `"I(R1)"`, `"I(V1)"` and device terminal currents `"I(xm1.d)"`, and
the classes `:nodes`, `:currents`, `:derivatives` and `:energy`. In decks,
`.save` and every vector referenced by `.meas` form the selection.

- `solve_transient` returns a [`SelectedResult`](@ref) when something was
  optimized. It answers the saved quantities under their original names and
  forwards other fields (`time`, `state`, `currents`, …) to the result of the
  optimized circuit. With `save=:all` nothing is optimized and the usual
  result type is returned.
- `run_netlist` keeps vector names unchanged; vectors of removed quantities
  are absent, as for unsaved ones.
- Waveform overrides, initial-storage dictionaries, `guess`/`initial` vectors
  and per-unknown tolerances are mapped onto the optimized circuit by name;
  entries for removed quantities are dropped. Names used in initial
  conditions (and `.ic`/`.nodeset`) are protected from simplification.
  Positional vectors cannot be mapped onto PRIMA block states; use a
  name-keyed `Dict`. `nanowires` attachments are not supported with
  `optimize`.
- On the linear engine, `:reduced` integrates the circuit with its PRIMA
  blocks on the general engine with the same fixed step grid, starting from
  the DC solution.

**Error control is never loosened.** Adaptive error control acts on every
state that remains in the optimized circuit. States removed because they
cannot influence the selection no longer restrict the step size, so the
difference from the full adaptive run is integration error within the
requested tolerance, not an approximation of the circuit.

The optimizer is also available directly through
[`optimize_for_selection`](@ref), and [`selection_keep_set`](@ref) converts a
selection into the node and element keep set it uses:

```julia
optimized, rec = optimize_for_selection(input, ["out", "mid"], ["rload"]; level=:exact)
result = rec(solve_transient(compile_nonlinear(optimized), times))
node_voltage(result, "out")
```

`input` is a `Netlist`, `HierarchicalNetlist`, [`LinearCircuit`](@ref),
[`ModelAssembly`](@ref) or compiled nonlinear circuit, and the optimized input
has the same representation (`:reduced` returns a `ModelAssembly`, or a
compiled circuit for a compiled input, because PRIMA blocks are model
instances). `rec.report` lists the original and optimized unknown counts, the
pruned nodes and elements, the simplification report, the PRIMA blocks and
any subnetworks left unreduced with the reason.

### Influence-cone pruning

Each unknown is paired with an equation row. Row `i` depends on column `j`
when the union Jacobian pattern of `q` and `f` has an entry `(i, j)`. The kept
set is the closure of the selected unknowns under this dependence: the union of
the strongly connected components that can reach a selected quantity. The
system is then block triangular, and the kept unknowns solve their own
subsystem exactly in DC, AC, harmonic balance and every implicit transient
step.

Pruning removes loads behind controlled-source buffers, monitoring branches,
one-way coupled subcircuits and everything downstream of the observed stage of
a buffered chain. It is conservative: resistive and capacitive connections,
`K` couplings, ideal transmission lines, event devices and non-folded
nonlinear devices count as coupled in every direction (a MOSFET gate is
assumed to load its driver). On a 1000-stage buffered diode chain observed at
stage 10, `:exact` reduces 3002 unknowns to 32.

### `:reduced`: PRIMA port blocks

Every linear R/L/C subnetwork with at least `min_internal` (default 16)
unobserved internal nodes is bounded by its non-internal nodes (selected
nodes, device and source terminals, ports) and reduced with
[`reduce_linear`](@ref): voltage-source ports at the boundary, adaptive order,
validation over `bandwidth`, and a passivity check. It is inserted as a
[`LinearStateSpaceBlock`](@ref) instance named `xprima#k`. `tolerance` is a
relative tolerance (with `bandwidth` in hertz) or a full
[`ReductionOptions`](@ref). Subnetworks whose reduction fails validation are
kept exact. On a 150×150 RC mesh observed at two nodes, `:reduced` replaced
22502 unknowns by a 3-port block of order 24 (28 unknowns in total), with an
AC error of 1.1·10⁻⁹ relative and a transient difference of 1.0·10⁻⁴.

## Exact topology simplification

```julia
simplified, map = simplify_netlist(netlist; keep=["out"], condense=true)
result = reconstruct(map, solve_ac(compile_netlist(simplified), frequency))
node_voltage(result, "internal_node")   # every original node and element
branch_current(result, "vsense")
```

[`simplify_netlist`](@ref) returns an ordinary `Netlist` usable by every
analysis and a [`SimplificationMap`](@ref). All passes are exact algebraic
identities of the MNA equations; the tests check every original node voltage
and element current (DC, AC and transient) to 10⁻¹² relative to the
observable scale.

- **0 V shorts.** Unexcited voltage sources merge their nodes, unless the merge
  would join two pinned nodes, close a loop of shorts, make an
  inductor/source/opaque/kept element a self-loop, or remove the control of an
  `F`/`H` element. The short's current is recovered by KCL.
- **Series resistors** through unpinned nodes with exactly two resistor
  connections, **parallel R, C or L** of the same kind (inductors named by a `K`
  coupling are never merged), and **dangling** R/C/L branches.
- **Source-free floating subgraphs** are removed and listed in
  `map.report.floating`. They make the original MNA singular, so their
  observables are undetermined and `reconstruct` raises `ArgumentError` for
  them.
- **Resistive condensation** (`condense=true`): internal nodes touched only by
  resistors are eliminated by star–mesh transformation in minimum-degree
  order. The Schur complement of a resistive Laplacian is again a Laplacian
  and is emitted as positive resistors (`rschur*`). Fill is bounded by
  `max_degree` (default 8) and `fill_budget` (default 0.5: at most 1.5× the
  resistor count before condensation).

Pinned nodes are never removed: ground, `keep` nodes, ports, nodes of
`reducible=false` elements, and every terminal or control node of elements
other than R/L/C/V/I. Merged elements are named `<first>#m`.

Two passes turn ill-posed circuits into well-posed ones and are reported: a
dangling capacitor leaves its open node without a DC path in the original
(which raises `CircuitSolveError`), whereas the simplified circuit gives the
`f → 0` limit; parallel ideal inductors have an indeterminate DC loop
current, whereas the merged inductor does not. Both are exact for AC
(`f > 0`) and for transients without an initial circulating current.

`compile_models(assembly; simplify=true, keep=[...])` applies the same pass to
an assembly's base netlist and pins every node bound to a device; removed
nodes are then absent from the compiled circuit.

## PRIMA and SPRIM

```julia
reduced = reduce_linear(circuit; probes=[("voltage", "out", "0"), ("current", "rs1")],
    options=ReductionOptions(rtol=1e-3, atol=1e-9, bandwidth=2e9, max_order=96,
        validation_points=16), method=:prima)   # or :sprim
solve_ac(reduced, frequency); solve_dc(reduced)
solve_transient(reduced, times; waveforms)
passivity_check(reduced)
```

Inputs are the circuit's independent sources (in netlist order) and outputs
are the probes. The MNA pencil is put in passive form so that `G + Gᵀ ⪰ 0`
and `C ⪰ 0` for R/L/C/V/I circuits. Block Arnoldi builds an orthonormal basis
at several real expansion points (default `2π·bandwidth·[0, 1/8, 1]`), each
factored once with KLU, and the congruence projection preserves both
properties. SPRIM splits the basis into node-voltage and branch-current blocks
and preserves the 2×2 MNA structure.

- **Adaptive order.** After each round the reduced transfer function is
  compared with the exact one at `validation_points` log-spaced frequencies up
  to `bandwidth` (plus DC when solvable), with the per-entry criterion
  `|error| ≤ atol + rtol·max|H|`. A failing round adds the exact solution at
  the worst frequency and further Krylov blocks. Exceeding `max_order` raises
  [`ReductionToleranceError`](@ref); an unvalidated model is never returned.
  This is a sampled criterion, not a certificate over the continuous band or
  for every waveform.
- **Passivity.** [`passivity_check`](@ref) tests the structure of the reduced
  matrices and the sampled positive-real condition of the port transfer. For
  R/L/C/V/I circuits it must pass at construction, otherwise
  [`PassivityError`](@ref) is raised; for other element kinds passivity is not
  claimed (`passivity_status = :not_claimed`).
- Current probes support R/L/V/I elements; use a voltage probe for capacitors.

On a 316×316 RC mesh (99864 unknowns, four driven ports, six probes,
`rtol=1e-3`, 2 GHz band) PRIMA built an order-32 model whose AC response
matched at 11 off-grid frequencies to 1.0·10⁻⁷ relative and whose transient
waveforms matched to 1.2·10⁻⁴ relative. The reduced transient took 2.2 ms
against 3.14 s for the full model on the same integrator; building the model
took 12.3 s, about four full transient runs, so reduction pays off for
repeated transients, long simulations, source sweeps or AC sweeps
(`benchmark/prima_mesh.jl`).

### PRIMA blocks inside nonlinear circuits

A reduced network whose inputs are voltage sources at its ports is a port
admittance. [`port_block_matrices`](@ref) returns its power-conjugate
realization `E ẋ = A x + B v`, `i = C x + D v` (port voltages in, currents
into the block out), [`port_block`](@ref) converts it into a
[`LinearStateSpaceBlock`](@ref), and [`port_block_instance`](@ref) binds it
into a nonlinear circuit, where it folds into the constant matrices like any
linear device:

```julia
r = reduce_linear(network; probes=[("current", "vp1"), ("current", "vp2")], options)
inst = port_block_instance("xblk", r; ports=[("a0", "0"), ("b", "0")])
```

The same basis is used for inputs and outputs, so the block admittance matches
the full port-admittance moments at every expansion point and is passive by
construction for R/L/C/V/I networks. `validated` is `true` when every
port-source current was a probe of `reduce_linear`, so that the admittance was
part of the sampled-band check. Current-source inputs are rejected.
[Speeding up simulations](optimization.md) has an executed example.

## Network port reduction

An N-port network can be reduced to an exact sampled n-port after choosing
loads at every hidden port:

```julia
small = compile_network(large, [7, 2]; impedance=50)
b = port_response(small, [1, 0])   # retained-port × frequency outgoing waves
```

[`reduce_ports`](@ref) and sampled [`compile_network`](@ref) return an
ordinary [`Network`](@ref) or [`NoiseNetwork`](@ref), so interpolation,
conversions, composition and noise analysis continue to work. The retained
order is the caller's order. Exactly one load keyword may be given:

- `reflection`: a dimensionless boundary coefficient with
  `a_hidden = Γ·b_hidden` (default: matched, noiseless loads);
- `impedance`: ohms, or `:open`, `:short`, `:matched`.

Each accepts a scalar, a vector over the hidden ports in ascending order, a
hidden-port × frequency matrix, or a function of frequency. The reduced
scattering matrix is `S_ee + S_ei Γ (I − S_ii Γ)⁻¹ S_ie`, computed with LU
solves; singular feedback raises `CircuitSolveError` with the frequency. With
complex power-wave references, the network-side coefficient of a load is
`(Z − z₀)/(Z + z₀*)`. Active loads are supported, but the result is not
claimed passive.

For a `NoiseNetwork` all internal correlations are propagated. Loads are
noiseless by default; `load_temperature` (same shapes, in kelvin) adds
thermal load noise, so that passive loads at the network temperature recover
thermal equilibrium:

```julia
warm = NoiseNetwork(large, ThermalNoise(300))
small_warm = reduce_ports(warm, [7, 2]; impedance=50, load_temperature=300)
```

[`compile_network`](@ref) also accepts a [`LinearCircuit`](@ref) and returns
a [`CompiledPortNetwork`](@ref) that is evaluated on any frequency grid with
[`evaluate_network`](@ref). Only the incident-wave columns of the retained
ports are solved, but each frequency still factors the full circuit. Independent
sources must be zero when extracting this homogeneous scattering model.

Port reduction is a frequency-domain operation. Hiding a port does not remove
capacitor voltages, inductor currents or thermal states, and sampled S data do
not define a unique causal, passive time-domain model; for transient use,
reduce the circuit with PRIMA or fit a rational model with
[`vector_fit`](@ref) (see [RF networks](rf-networks.md)).

## Reduced transient models

[`compile_td`](@ref) and [`compile_reduced_td`](@ref) compile a netlist with
probes for a dedicated transient integrator. `mode=TD()` keeps the full model;
[`ReducedTD`](@ref) projects eligible passive linear storage by sparse rational
Krylov projection while nonlinear devices, their internal states and their
terminals stay explicit:

```julia
probes = [("voltage", "load", "0")]
full = compile_td(netlist; probes, mode=TD())
reduced = compile_reduced_td(netlist; probes,
    options=ReductionOptions(rtol=1e-3, atol=1e-6, bandwidth=500e6, max_order=64))
result = solve_transient(reduced, times; waveforms=Dict("vdrive" => pulse),
    initial=:zero, maxstep=dt, save_state=false)
result.outputs   # probe × saved time
```

`node_voltage` and `branch_current` access compiled probes only. The
`ReductionOptions` tolerances control sampled transfer matching over the band;
they are not integration tolerances, and `maxstep` must be converged
separately. Inputs other than R/L/C/V/I elements, meta-components and
constitutive branches are rejected.

- **Integrator.** Each step is solved by damped Newton on a fixed sparse
  pattern with one KLU factorization cache for the whole run. By default
  steps follow the nominal grid (output samples, breakpoints, `maxstep`) and
  are halved down to `minstep` when Newton fails. `adaptive=true` adds
  local-truncation-error control with steps that still land on every output
  sample and breakpoint.
- **Eligibility.** `reducible=false` on a `MetaComponent`, `ModelDefinition` or
  `NetlistElement`, and `reduction=false` on an instance, keep the
  corresponding coordinates exact.
- **Latency options.** `bypass=true` skips re-evaluating devices whose inputs
  moved less than the bypass tolerances (SPICE `BYPASS`), and
  `partition=:domains|:btf|:auto` partitions the corrector's linear solves so
  that only changed blocks are refactored. Both pay off only when activity is
  localized: on a 60×60 RC mesh with diodes in one corner they made the run
  1.24× faster, whereas on a diode ladder with activity everywhere
  partitioning made it slower.

On a 200-section RC line reduced to order 21, `adaptive=true` at
`reltol=1e-3` took 124 steps for a maximum error of 2.3·10⁻⁴ V, where a fixed
step needed about 430 steps for 1.9·10⁻³ V.

## Nonlinear LC sections and repeated subcircuits

POD with energy-conserving sampling and weighting (ECSW) reduces repeated
nonlinear cells. The reduced model is trained on transients of a short
circuit and validated on held-out runs of a larger one.

**Kinetic-inductance sections.** [`compile_lc_section`](@ref) compiles a
passive two-port LC section with kinetic-inductor overlays;
[`train_reduced_section`](@ref) learns a port-retaining POD basis and, with
`hyperreduce=true`, nonnegative ECSW weights on a subset of the nonlinear
branch energies; [`assemble_section_chain`](@ref) joins full or reduced
sections; [`validate_section_reduction`](@ref) compares held-out outputs:

```julia
using SuperconductingDevices  # KineticInductor

section = compile_lc_section(netlist; ports=["n0", "n48"],
    kinetic_inductors=Dict("l1" => KineticInductor(geometric_inductance=0.2e-9,
        kinetic_inductance=0.8e-9, current_scale=1e-3)), name="cellblock", reducible=true)
training = [solve_transient(section, times; waveforms=left_drive,
                resistances=(35.0, 90.0), save_state=true),
            solve_transient(section, times; waveforms=right_drive,
                resistances=(90.0, 35.0), save_state=true)]
options = SectionReductionOptions(pod_rtol=1e-5, sampling_rtol=1e-3, max_order=12, max_samples=24)
sampled = train_reduced_section(section, training; options, hyperreduce=true)
line = assemble_section_chain(fill(sampled, 6))
report = validate_section_reduction(reference, solve_transient(line, heldout_times;
    waveforms=heldout_drive, resistances=(35.0, 90.0), maxstep=20e-12, save_state=false);
    rtol=0.005, atol=1e-6, throw_on_failure=true)
```

Because ECSW samples complete branch Hamiltonians with nonnegative weights,
convex branch energies stay convex and the reduced model keeps a consistent
energy and Hessian; this is not the same as DEIM force interpolation. The
implicit-midpoint integrator does not exactly conserve a general
non-quadratic Hamiltonian. For pumped lines, a pump can dominate a
peak-voltage tolerance; check incremental (pump-subtracted) waveforms with
`reference_baseline` and `candidate_baseline` before drawing conclusions about
weak signals or gain.

**Repeated subcircuits.** The same workflow applies to repeated instances of
any `MetaComponent` or `.subckt` with arbitrary devices:

```julia
model = train_subcircuit_reduction(train, training; instances=["x1", "x2"],
    options=SubcircuitReductionOptions(pod_rtol=1e-4, sampling_rtol=1e-3))
reduced = reduce_subcircuits(target, model; instances=["x$k" for k in 1:16])
candidate = solve_transient(reduced, heldout_times; waveforms=heldout, maxstep=dt)
report = validate_subcircuit_reduction(reference, candidate; nodes=["p0", "p8", "p16"],
    rtol=0.005, atol=1e-6, throw_on_failure=true)
node_voltage(candidate, "x3:n2")   # interior observables are reconstructed
```

Port nodes stay exact; each instance interior is replaced by its reduced
coordinates, and devices outside the reduced instances are evaluated exactly.
`reduce_subcircuits(target, nothing)` runs the unreduced circuit on the same
integrator, which is the fair full-order baseline.

On a held-out 16-cell varactor-loaded line (1539 unknowns, trained on a 2-cell
circuit), POD with ECSW sampling 12 of 31 devices per cell used 275 unknowns
and ran 1.53× faster than the full model on the same integrator, with a
maximum held-out error of 0.18 % of the peak. POD without sampling was slower
than the full model; the speed-up comes from evaluating fewer devices. The
model metadata (`pod_error`, `sampling_error`) describes the training domain
only: validate on trajectories not used for training, including different
drive amplitudes.

## Limitations

- Approximate reductions are validated on sampled frequencies or training
  trajectories, not certified for every input.
- Network port reduction is frequency-domain only.
- Nonlinear section reduction supports passive two-port RLC sections with
  kinetic-inductor overlays and no internal sources; changes of pump
  frequency, amplitude, bias or load can leave the trained domain.
