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
