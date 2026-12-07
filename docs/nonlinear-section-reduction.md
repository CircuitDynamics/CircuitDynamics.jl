# Reusable nonlinear LC sections: POD + ECSW

Run the independent demonstration:

```sh
julia --project=. examples/nonlinear_section_line.jl
```

It writes `examples/plots/nonlinear_section_line.svg` and a self-contained,
offline `examples/plots/nonlinear_section_line.html`. The optional positional
argument changes the output directory. No plotting package is needed: this
example reuses the existing netlist-resonator SVG renderer.

## What the experiment measures

The default source-free section is a **48-cell symmetric-pi LC netlist**, with
1 nH series inductance and 0.4 pF shunt capacitance per cell. Every series L
is replaced by a kinetic-inductor law with 80% kinetic inductance and 1 mA
current scale. Its total zero-current inductance matches its original L card.
The two boundary capacitors each have half a cell's capacitance. Joining six
explicit copies adds those halves at the shared nodes: a **288-cell line**.
The low-amplitude impedance is approximately 50 ohms and the discrete LC
cutoff is approximately 15.9 GHz. These are ladder parameters, not a guarantee
of operating bandwidth or engineered dispersion.

Only the **short original section** is trained. Two saved-state trajectories
use separate left/right pump-plus-pulse excitations, stronger 0.045 V training
amplitudes, distinct pump frequencies and reversed 35/90-ohm terminations.
The held-out longer-line drive uses a 0.03 V, 0.20 GHz pump and a gated
0.31 GHz signal, with mismatched source and load resistances. That waveform
and the full-length line are absent from training.

The same trained section is assembled repeatedly as:

1. Full sparse nonlinear sections.
2. Port-retaining POD sections, evaluating all nonlinear branches.
3. The same POD basis with ECSW nonlinear branch sampling and weighting.

The dashboard overlays the load and middle-junction waveforms, shows signed
candidate-minus-full errors, and plots **actual** median warmed solve runtimes
and nonlinear evaluation counts. It reports flux-coordinate counts and twice
those counts for flux-plus-momentum entries, branch counts, compilation,
assembly and training timings. These counts include the uniform-flux gauge,
not minimal independent energy-storage states. Construction/training are separate single-run measurements;
training may include first-use JIT. Solve timing uses BLAS=1, warms each model
and takes the median of three runs. Allocation traffic is **not peak memory**.
The full baseline uses the same sparse solver, not a deliberately slow dense
reference. If sampling or projection is slower, the dashboard says so.

The plotted driven/damped energy-balance residual uses each model's own
Hamiltonian; it is not proof that the reduced energy matches the original.
The default run also halves the full-model maximum timestep, independently of
the reduction comparison. Implicit midpoint must converge in timestep
separately; a small reduction error at one timestep is insufficient.
The default output spacing is `2^-36` seconds (approximately 14.55 ps), with
half that maximum integration step. A binary-exact grid keeps repeated
subdivision steps identical instead of varying them through decimal-time
roundoff.

One measured macOS / Julia 1.11.1 run produced the following dashboard. Timings
are machine- and workload-dependent, not promised acceleration:

| Model | Flux coordinates | Nonlinear branches per evaluation | Median solve | Allocated traffic | Held-out error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full sparse | 289 | 288 | 4.041 s | 10,798.986 MiB | reference |
| POD | 73 | 288 | 5.454 s | 13,852.792 MiB | 0.01777% |
| POD + ECSW | 73 | 144 | 3.597 s | 11,380.356 MiB | 0.08523% |

The reusable section retained eleven internal modes plus two ports, and sampled
24 of its 48 nonlinear branches. The full/POD solves evaluated 9,697,824
nonlinear branches; ECSW evaluated 4,848,912. All seven junction outputs passed
their individual 0.5%-plus-1-uV tolerances. Halving the full-model maximum
timestep changed outputs by 0.05478% of the reference peak. Separate compilation
and training measurements are recorded in the generated dashboard. The real
pump-only-subtracted checks passed every junction at the same tolerance,
with POD/ECSW peak-normalized incremental errors of **0.09454% / 0.23238%**.
For this recorded accuracy-constrained run, the full/ECSW timing ratio is only
approximately **1.124×**. ECSW allocates more traffic than full sparse; POD
alone is slower and also allocates more traffic. These are cumulative
allocations, not peak memory. The
[generated dashboard](../examples/plots/nonlinear_section_line.html) records
the actual measurements on every run; this table describes one recorded local
run, not a universal benchmark or stable speedup guarantee.

This is a **KTWPA-style passive kinetic nonlinear line demonstration**, not a
certified amplifier-gain result. Pump depletion, phase matching, designed
dispersion, gain, noise and bias engineering are not established here.

## Section workflow

```julia
using CircuitDynamics

section = compile_lc_section(netlist;
    ports=["n0", "n48"],
    kinetic_inductors=Dict(
        "l1" => KineticInductor(geometric_inductance=0.2e-9,
            kinetic_inductance=0.8e-9, current_scale=1e-3),
        # One matching overlay for each nonlinear series L.
    ),
    name="cellblock", reducible=true)

training = [
    solve_transient(section, times; waveforms=left_drive,
        resistances=(35.0, 90.0), save_state=true),
    solve_transient(section, times; waveforms=right_drive,
        resistances=(90.0, 35.0), save_state=true),
]
options = SectionReductionOptions(pod_rtol=1e-5, sampling_rtol=1e-3,
    max_order=12, max_samples=24)
pod = train_reduced_section(section, training; options, hyperreduce=false)
sampled = train_reduced_section(section, training; options, hyperreduce=true)

full_line = assemble_section_chain(fill(section, 6))
reduced_line = assemble_section_chain(fill(sampled, 6))
mixed_line = assemble_section_chain([sampled, section, sampled])
restored_line = assemble_section_chain(fill(sampled, 6); reduction=false)
```

The example's circuit builder supplies all matching overlays automatically.
Netlist component `reducible` flags are preserved by compilation; section and
instance reduction controls are explicit, not automatic spatial partitioning.
`reduction=false` restores each reduced section's `.source`; a `Vector{Bool}`
selects individual section instances. This initial API joins explicit two-port
sections in a chain. It does **not** provide arbitrary macro stamping, automatic
METIS partitioning or whole-design reusable-subsection discovery.
Compiled/reduced sections own snapshots of their matrices; `.source` restores
the original full-order physics, without promising mutable object identity.

Training trajectories must belong to that original section and save its state.
`save_state=false` retains requested junction outputs and energy diagnostics
without storing internal flux/voltage histories. For one section, `.outputs`
has two rows; for a chain it has `section_count + 1` rows.

```julia
reference = solve_transient(full_line, heldout_times;
    waveforms=heldout_drive, resistances=(35.0, 90.0),
    maxstep=20e-12, save_state=false)
candidate = solve_transient(reduced_line, heldout_times;
    waveforms=heldout_drive, resistances=(35.0, 90.0),
    maxstep=20e-12, save_state=false)
report = validate_section_reduction(reference, candidate;
    rtol=0.005, atol=1e-6, throw_on_failure=true)
```

Validation compares identical times and every requested junction. Each output
has its own actual reference peak: the tolerance is
`atol + rtol * maximum(abs, reference.outputs[row, :])`. Reports include
`max_error`, `relative_error`, `ratios` and `passed`. This is a measured
trajectory check, **not a global trajectory certificate**.

**The pump can dominate a peak-voltage tolerance.** A passing total-waveform
comparison can still miss errors in a much weaker signal or generated idler.
This experiment therefore validates kinetic-line waveform acceleration, **not
amplifier-gain accuracy or weak-sideband accuracy**. Before making such claims,
compare pump-plus-signal minus pump-only responses and resolved signal/idler
Fourier coefficients with appropriate sideband-scale tolerances. The default
example now runs matching **real pump-only controls** for full/POD/ECSW and
reports a separate incremental-voltage check:

```julia
incremental = validate_section_reduction(reference, candidate;
    reference_baseline=full_pump_only, candidate_baseline=reduced_pump_only,
    rtol=0.005, atol=1e-6, throw_on_failure=false)
```

This compares `(reference - full_pump_only)` against
`(candidate - reduced_pump_only)` at each junction's *incremental* peak, with
`observable=:incremental_voltage`. A failed incremental check is reported,
not hidden by relaxing the total-waveform tolerance. Control solves are
separate validation work, excluded from benchmark timings and evaluation
counts. Set `check_incremental=false` to omit them. Resolved signal/idler
Fourier coefficients and amplifier design remain outside this demonstration;
even passing incremental waveforms do not certify amplifier gain.

The initial looser `pod_rtol=1e-4` retained six internal modes and passed the
total waveform check, but its incremental ECSW error was **1.8055%**, failing
the same 0.5%-plus-1-uV tolerance at the incremental scale. Tightening only
the POD training tolerance to `1e-5` retained eleven internal modes and resolved
that failure; the held-out tolerance was not relaxed. This accuracy/cost
tradeoff is why waveform-peak agreement must not be advertised as gain accuracy.

## Why ECSW is not ordinary DEIM

The section's node-flux formulation is

```text
C Φ̈ + G Φ̇ + Σ_b a_b i_b(a_bᵀ Φ) = external current.
```

The branch incidence vector `a_b` maps node flux into branch flux. A
port-retaining projection `Φ = T q` retains explicit boundary flux coordinates,
and projects the variational system consistently:

```text
C_r = Tᵀ C T,   G_r = Tᵀ G T,   p = C_r q̇.
```

The capacitive kinetic energy and canonical momentum use the same reduced
capacitance. The associated cotangent embedding is consistent with that
momentum; projecting voltage and momentum as unrelated Euclidean coordinates
would not establish a canonical reduction.

POD alone keeps every nonlinear branch energy. ECSW instead learns
**nonnegative** weights for a selected sum of the **full kinetic branch
Hamiltonians**, not merely a signed nonlinear correction:

```text
U_sampled(q) = Σ_(b sampled) w_b H_b(a_bᵀ T q),   w_b ≥ 0.
```

Its gradient and Hessian are differentiated from the *same sampled energy*.
With convex branch energies and nonnegative weights, their convexity is
preserved; exact capacitive/resistive and ordinary linear-inductor contributions
remain. The assembled potential can be positive semidefinite: a uniform-flux
gauge direction has zero energy. Nonnegative sampled branch energy and
nonnegative dissipation support continuous-model passivity, not exact
energy conservation by the discrete midpoint integrator.
Ordinary DEIM force interpolation does not generally supply this common
energy or its consistent Hessian. ECSW should not be described as ordinary DEIM
with an energy-conservation guarantee.

Retained ports are exact coordinates and interface connectivity is preserved.
The **internal nonlinear response is still an approximation**. Metadata such
as `pod_error`, `sampling_error` and `stiffness_error` is useful training-domain
evidence, not a universal error bound. The implicit-midpoint time integrator
does not exactly conserve a general nonquadratic Hamiltonian. Driven/damped
circuits are not globally symplectic flows, and there is no blanket
“symplectic plus zero energy drift” guarantee.

## Validity and limits

Changing pump frequency, amplitude, bias, load or reflected-wave environment
can invalidate the trained operating domain. Representative bilateral training
helps cover traveling and reflected waves but does not guarantee arbitrary
longer-line accuracy. Revalidate held-out assembled trajectories; enrich
training, order or samples when needed, and check timestep convergence.

This section compiler is limited to its supported passive RLC topology with
matching kinetic-inductor overlays. No sources belong inside a section.
The first chain API requires exactly two ports. Its capacitor graph must be
connected to ground, producing a positive-definite capacitance matrix, and each
interior node needs an inductive path to a retained port or ground.
Unsupported kernels/topologies must be rejected: this example does not
authorize Josephson, active or arbitrary nonlinear devices. Node-flux dynamics
use the **zero trapped-loop-flux sector**; nonzero loop-flux initial conditions
are not represented by this demonstration.

The focused test in `test/cross_domain/nonlinear_section_example.jl` exercises
the physical short-section netlist, independent short-section training,
full/POD/ECSW longer-line outputs, measured error reports and an explicit mixed
raw/reduced chain. It never trains the full-length line.

## Generalization: repeated nonlinear subcircuits (wave 3)

The same POD + nonnegative cubature (ECSW) workflow applies to **any repeated
nonlinear subcircuit** of a compiled nonlinear circuit (`MetaComponent` /
SPICE `.subckt` instances, any device kinds: `TerminalDevice`s such as
`spice.diode`/BJT/MOS and constitutive branches), not only to passive kinetic
LC sections:

```julia
train = spice_compile(spice_circuit(parse_spice(two_cell_deck)))     # training circuit
training = [solve_transient(train, times; waveforms=drive_a),
            solve_transient(train, times; waveforms=drive_b)]
model = train_subcircuit_reduction(train, training; instances=["x1", "x2"],
    options=SubcircuitReductionOptions(pod_rtol=1e-4, sampling_rtol=1e-3))
model.metadata    # order, pod_error, projection_error, sampling_error, sampled_devices, ...

target = spice_compile(spice_circuit(parse_spice(sixteen_cell_deck)))  # held-out circuit
full = reduce_subcircuits(target, nothing)                            # identity: same integrator
reduced = reduce_subcircuits(target, model; instances=["x$k" for k in 1:16])
reference = solve_transient(full, heldout_times; waveforms=heldout, maxstep=dt)
candidate = solve_transient(reduced, heldout_times; waveforms=heldout, maxstep=dt)
report = validate_subcircuit_reduction(reference, candidate; nodes=["p0", "p8", "p16"],
    rtol=0.005, atol=1e-6, throw_on_failure=true)
node_voltage(candidate, "x3:n2")   # interior observables are reconstructed (x = T ξ)
```

**Instances and templates.** An instance is named by its hierarchical name
(`"x1"`): its interior unknowns are the node voltages `x1:…`, branch currents of
elements touching them and the internal states of devices touching them; port
nodes (exterior) are kept exactly. Local keys replace the instance name by `•`,
so every instance of the same definition shares one layout; a different
definition (or a different size) is rejected. Devices whose names do not carry
the instance name (model instances attached to `MetaComponent` nodes) are keyed
by the interior nodes they touch and their model type, and their own unknowns
(constitutive branch currents, internal states) by device and position. Those
algebraic device unknowns are projected like any interior unknown; truncating
their directions costs accuracy quickly (a 12-stage RC cell with three attached
diodes: order 9 of 15 gave 0.5 % held-out error, order 12 0.08 %), so use a
tight `pod_rtol` there.

**Training (offline).** POD of the interior snapshots of every listed training
instance (scaled by the unknown scales, energy truncation `pod_rtol`, at most
`max_order`), then ECSW: for every snapshot projected onto the basis, each
device's Galerkin-projected charges and currents (interior rows through the
basis, port rows exact) form one column; Lawson–Hanson NNLS with greedy early
termination selects a sparse set of devices with **nonnegative** weights that
reproduces the sum of all devices to `sampling_rtol` (charge and current blocks
normalized separately). Devices outside the reduced instances are always exact.

**Projection.** `x = T ξ` keeps every exterior unknown and replaces each
instance interior by `basis*z`. Residual rows are tested with `W = D T`, where
`D` negates netlist branch-current rows: the *passive form* used by PRIMA, so
the projected linear part keeps `G + Gᵀ ⪰ 0`, `C ⪰ 0` for R/L/C elements. (A
plain Galerkin projection of the unsymmetric MNA produced spurious stiff
dynamics and Newton failures in development.) `E`, `K` and source stamps are
projected exactly.

**Integrator.** `solve_transient(::ReducedNonlinearCircuit, times; maxstep,
method=:trapezoidal|:backward_euler, initial, partition)`: fixed nominal grid
(samples, breakpoints, source corners), chord Newton from a linear predictor
with the factorization kept across equal steps, typed allocation-free device
groups. `reduce_subcircuits(c, nothing)` runs the unreduced DAE on the same
integrator: the fair full-order baseline.

**Measured** (`benchmark/latency_mor.jl`, M1 Max, one thread, other jobs
running). Cell: 32-stage varactor-loaded R–L–C line (95 interior unknowns, 31
interior diodes); trained on a 2-cell circuit with two drives (0.6 V/200 MHz,
0.8 V/330 MHz); held out: a **16-cell** line (1 539 unknowns) driven at
0.7 V/260 MHz, never trained, 601 samples over 30 ns, `maxstep = 25 ps`:

| Model | Unknowns | Device evaluations | Solve | vs full (same integrator) | Max held-out error (peak-relative, 5 junctions) |
|---|---:|---:|---:|---:|---:|
| Full order (identity) | 1 539 | 5.45 M | 0.613 s | 1× | reference |
| POD (all devices) | 275 | 5.23 M | 0.854 s | 0.72× | 0.20 % |
| POD + ECSW (12 of 31 devices) | 275 | 2.12 M | 0.401 s | **1.53×** | 0.18 % |

POD order 16 (`pod_error` 8.9e-5), ECSW `sampling_error` 6.9e-4, training
3.1 s (plus two full training solves). POD alone is *slower* than full order:
every device's Galerkin Jacobian contribution is a dense rank-`R` update of an
`r×r` block, more expensive than its 2×2 full-order stamp; the speedup comes
from sampling devices and from chord Newton keeping the (small, dense)
factorization. The adaptive full-order nonlinear TD (`solve_transient(c, …)`,
LTE control at its default `reltol=1e-3`) takes 0.366 s on this case with far
fewer steps, but deviates from the fixed-25-ps reference by up to 7 %, so it is not
an equal-accuracy comparison. As for sections, these are measured training-
domain trajectory checks, not a global bound; one-dimensional chains are the
least favourable case for projection (the full sparse factorization is already
`O(n)`).

Tests: `test/analysis/nonlinear_mor.jl` (instance discovery and layout checks,
identity projection equals the full-order DAE term by term, identity run vs the
adaptive full TD, training reports, held-out 6-cell validation for POD and
POD+ECSW at 0.5 %, interior reconstruction, mixed reduced/exact instances,
projected initial states).
