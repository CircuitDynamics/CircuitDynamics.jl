# Shared nonlinear models: diode, charge, Josephson phase and kinetic flux

This implements a bounded nonlinear slice of the
[joint-model architecture](model-language-architecture.md). Four
[catalog entries](../models/catalog.toml) use
[trusted constitutive definitions](../models/nonlinear) and
**one storage/static residual law** for nonlinear DC, biased stationary AC,
transient TD and periodic harmonic balance.

The eight [linear catalog models](models-v1.md) remain available through their
existing APIs. One catalog now stores both families; `load_nonlinear_catalog()`
retains the four-entry nonlinear view with the same registry, parameter schema
and assembly interfaces. The nonlinear compiler adds actual phase/current
unknowns rather than disguising them as passive circuit elements.

## Review the simulations

Open the [nonlinear review gallery](../examples/plots/nonlinear_model_review.html):

- [Diode with diffusion charge](../examples/plots/nonlinear_diode.svg).
- [Nonlinear capacitor](../examples/plots/nonlinear_charge.svg).
- [RCSJ Josephson junction](../examples/plots/nonlinear_jj.svg), including
  its physical phase trajectory.
- [Nonlinear kinetic inductor](../examples/plots/nonlinear_kinetic.svg).

Each plot compares independently integrated TD with periodic HB on the final
settled period, shows nonlinear harmonics, and checks biased AC against an
independent analytical differential law. **The AC sweep is a small-signal
experiment at a DC operating point, not a prediction of the large-drive
waveform or pump-induced gain.**

From the project root:

```sh
julia --project=. examples/experiments/nonlinear_integration.jl
julia --project=. examples/experiments/nonlinear_model_plots.jl
```

The [integration example](../examples/experiments/nonlinear_integration.jl) also accepts
an output directory argument to write waveform, harmonic and AC CSVs.
It can be called as `results = nonlinear_integration()` after inclusion;
each entry returns `spec, circuit, op, ac, hb, td, error`.
The [plot generator](../examples/experiments/nonlinear_model_plots.jl) evaluates additional
complex AC and settled-TD Fourier comparisons before writing its outputs.

### Measured agreement

Executed on Julia **1.11.1**, with the fixtures in the integration example:

| Model | Maximum settled TD/HB voltage difference | Biased AC analytical relative error |
| --- | --- | --- |
| Diode | `3.313e-8 V` | `2.818e-16` |
| Nonlinear capacitor | `5.770e-7 V` | `2.315e-16` |
| Josephson junction | `3.499e-11 V` | `4.182e-16` |
| Kinetic inductor | `2.436e-9 V` | `2.804e-16` |

The maximum TD step is one period divided by 1280; outputs are 160 points per
period. Simulations run for 10-100 periods depending on settling time.
The gallery requires relative waveform and Fourier-coefficient differences
below `1e-3`, and analytical complex AC relative error below `1e-9`.
The spectrum display omits DC and clips only the **display** below -120 dBc;
this is not a solver cutoff or harmonic truncation criterion.

These are illustrative mathematical fixtures, not calibrated devices or a
general error guarantee. In particular, the diode fixture uses deliberately
large capacitance/transit time to make charge dynamics easy to review.

## Catalog and constitutive laws

Every new entry is version 1, has an oriented `branch` port and declares
`dc`, `ac`, `td`, `hb`. Numerical overrides are in the stated SI units;
`SIValue` additionally checks explicit unit tags.

### `nonlinear.diode`

Parameters: positive `saturation_current` (A), `thermal_voltage` (V),
`ideality` (dimensionless); nonnegative `capacitance` (F) and `transit_time` (s).

```text
s = ideality*thermal_voltage
I(v) = saturation_current*expm1(v/s)
G(v) = saturation_current*exp(v/s)/s
Q(v) = capacitance*v + transit_time*I(v)
Cdiff(v) = capacitance + transit_time*G(v)
i = I(v) + dQ/dt
```

The current/conductance reuse the existing unclipped diode law. Exponential
overflow is rejected, not silently clipped. Stored energy and dissipated power
are:

```text
W = capacitance*v^2/2
    + transit_time*((v-s)*I(v) + saturation_current*v)
P_loss = v*I(v)
```

A near-zero analytical series avoids cancellation in the energy expression.
This is a Shockley/diffusion-charge model, not a breakdown, depletion-capacitance
or transistor fit. No noise is inferred.

### `nonlinear.capacitor`

Parameters: positive `capacitance` (F), nonnegative `cubic` (F/V^2).
The explicit SI tag for the latter is `:farad_per_volt_squared`.

```text
Q(v) = capacitance*v + cubic*v^3/3
Cdiff(v) = capacitance + cubic*v^2
i = dQ/dt
W(v) = capacitance*v^2/2 + cubic*v^4/4
```

Differential capacitance is positive throughout the finite numerical domain.
The lossless model has no hysteresis or events. Its zero-cubic limit is checked
against a primitive linear capacitor.

Its factory now uses the [shared current/charge frontend](../src/modeling/frontend/current_charge.jl)
with the same `Q(v)` and parameters, rather than a separately maintained
capacitor kernel. The
[current-law experiment](../examples/experiments/current_law_capacitors.jl)
compares authored RC/RLC circuits with the original analytical constitutive
reference across DC, AC, TD and HB. The additional
`electrical.lossy_capacitor` catalog entry uses linear `Q(v)=C*v` and
parallel-leakage `I(v)=G*v`; it is not an ESR or dielectric-relaxation model and
does not change the four-entry nonlinear compatibility view.

### `nonlinear.josephson_rcsj`

Parameters: positive `critical_current` (A), `resistance` (ohms), and
nonnegative `capacitance` (F). The reduced flux quantum is
`REDUCED_FLUX_QUANTUM = 2.067833848e-15/(2pi)` Wb.

```text
i = critical_current*sin(delta) + v/resistance + capacitance*dv/dt
v = REDUCED_FLUX_QUANTUM*d(delta)/dt
W = capacitance*v^2/2
    + REDUCED_FLUX_QUANTUM*critical_current*(1-cos(delta))
P_loss = v^2/resistance
```

`delta` is an actual radian phase unknown. On the supported stable zero-well
DC branch:

```text
delta0 = asin(Ibias/critical_current)
Lsmall = REDUCED_FLUX_QUANTUM/(critical_current*cos(delta0))
Ysmall(jw) = 1/resistance + jw*capacitance + 1/(jw*Lsmall)
```

DC/AC require zero junction voltage, strictly subcritical current and
`abs(delta0) < pi/2`; exact critical bias and unstable/well-shifted guesses are
rejected. The DC solver does not silently switch phase wells.

TD may traverse phase wells when initialized consistently. **HB is narrower:**
the retained solution must librate in the zero well, with collocation phase
`abs(delta) < pi`, mean phase below `pi/2` in magnitude, and zero mean voltage.
Nonzero `winding` and directly imposed nonzero mean junction voltage are
rejected. These are representation/validity checks, not a dynamical stability
certificate or a proof against between-sample excursions. Refine harmonics
and collocation samples near validity boundaries.

This primitive is not yet a SQUID, JPA or pumped sideband amplifier.

### `nonlinear.kinetic_inductor`

Parameters: nonnegative `geometric_inductance` and `kinetic_inductance` (H),
with a positive total; positive `current_scale` (A).

```text
Ldiff(i) = Lgeo + Lkin*(1 + (i/current_scale)^2)
lambda(i) = (Lgeo+Lkin)*i + Lkin*i^3/(3*current_scale^2)
v = d(lambda)/dt
W(i) = (Lgeo+Lkin)*i^2/2 + Lkin*i^4/(4*current_scale^2)
```

The quoted inductance is **differential**, `d(lambda)/di`, not the secant
`lambda/i`. Energy obeys `dW/di = i*Ldiff(i)`; using `integral(lambda*di)`
would give the wrong energy. Geometric and kinetic contributions remain
separate. Biased AC uses the differential inductance at the solved DC current.
The zero-kinetic limit is checked against a primitive linear inductor.

The model is lossless and lumped: there is no heating, distributed propagation,
dispersion engineering, pump depletion or complete KTWPA.

## Run a junction in all supported analyses

```julia
using CircuitDynamics

registry = load_nonlinear_catalog()
junction = instantiate_model(
    registry, "nonlinear.josephson_rcsj", "xjj";
    parameters=Dict(
        "critical_current" => SIValue(1e-6, :ampere),
        "resistance" => SIValue(1000, :ohm),
        "capacitance" => SIValue(1e-12, :farad)),
    ports=Dict("branch" => ("a", "0")))

base = parse_netlist("I1 0 a DC 0.3u")
circuit = compile_models(ModelAssembly(registry, base; instances=[junction]))
op = solve_dc(circuit; rtol=1e-11)

# A separate small-signal experiment, not the large HB/TD drive:
ac = solve_ac(circuit, Frequency([3e9]);
    operating_point=op, sources=Dict("i1" => 1e-9))

f0, H = 3e9, 15
spectrum = vcat([0.3e-6, 0.18e-6/2], zeros(H-1))
problem = NonlinearHBProblem(circuit, f0, H;
    source_spectra=Dict("i1" => spectrum))
hb = solve_hb(problem; operating_point=op, rtol=1e-10, atol=1e-12)

times = collect(range(0, 100/f0; length=16001))
td = solve_transient(circuit, times;
    waveforms=Dict("i1" => SinusoidalSource(0.18e-6, f0; offset=0.3e-6)),
    maxstep=1/(1280*f0), rtol=1e-10, atol=1e-12)

voltage = node_voltage(td, "a")
current = branch_current(td, "xjj")
phase = model_state(td, "xjj.phase")
periodic = hb_waveform(hb, times)  # reconstruction, not transient integration
```

The current-source orientation is `0 -> a`, injecting positive current.
Device branch current is positive from its positive to negative terminal.
AC values are peak perturbation phasors, not the DC operating point plus
perturbation. HB column 1 is real DC; positive-frequency coefficients are half
peak:

```text
x(t) = X0 + 2*real(sum(Xk*exp(j*k*2pi*f0*t)))
```

`SinusoidalSource` uses a cosine, peak amplitude, Hz and phase in radians.
Source overrides are explicit. AC cards never implicitly define TD waveforms.

### Composition and initialization

`ModelAssembly` accepts actual R/L/C/V/I base netlists, flattened hierarchy,
and nonlinear catalog branches with arbitrary oriented terminal pairs.
To use linear catalog meta-components in the same assembly, register their
definitions into the nonlinear registry so its component library is present:

```julia
linear = load_model_catalog()
register_model!(registry, linear.definitions[("electrical.resistor", 1)])
```

Mixing `RealMultiport` RF wave realizations into this nonlinear compiler is
currently rejected. External RLC loading and sources are real circuit elements;
no hidden termination or stabilizing shunt is invented.

TD `initial=nothing` solves stationary equilibrium for the **instantaneous
source values at the first time**. In the example above the initial current
is `0.48 uA`, not the separate `0.3 uA` AC/HB bias. This initialization is not
a periodic steady state.

An explicit storage dictionary must supply **every** key from
`circuit.storage_names`, in `circuit.storage_units`. Unlike the linear V1
initializer, an empty dictionary does not mean "zero all unspecified states."
Alternatively supply a complete physical MNA vector or compatible operating
point. Algebraic constraints must match the actual initial source; a DC
operating point from a different initial source is not automatically valid.
`initialize_nonlinear` returns both the checked physical state and derivative.

## One equation contract, four lowerings

[Constitutive authoring](../src/modeling/frontend/equations.jl) and
[local derivative kernels](../src/modeling/derivatives.jl) use local coordinates
`y = [voltage, current, internal_states...]`, storage `q(y)`, static
residual `f(y)` and analytic Jacobians. The
[nonlinear circuit compiler](../src/modeling/compilation/nonlinear.jl) stamps KCL,
primitive RLC/source equations and these branch laws into:

```text
d(q(x))/dt + f(x) = rhs(t)
```

This preserves capacitor charge, inductor flux and junction phase:

- **DC:** solve `f(x0) = rhs_dc` with a checked nonsingular Newton Jacobian.
- **Stationary AC:** at the explicit DC operating point, solve
  `(df(x0) + jw*dq(x0))*delta_x = delta_rhs`.
- **TD:** use the original nonlinear storage difference
  `(q(x_new)-q(x_old))/dt`, not a frozen small-signal inductance/capacitance.
- **HB:** project the original `q` and `f` from oversampled collocation, then
  apply `j*k*w0` to the Fourier coefficients of `q`. The analytic Jacobian
  includes nonlinear mixing of both storage and static residuals.

`NonlinearHBProblem` defaults to `8H+1` collocation samples, requiring at least
`4H+1`. `solve_hb` requires an explicit DC operating point or full Fourier
initial guess. A previous same-shape HB state may be supplied explicitly;
there is no inferred pump, automatic continuation or linear fallback.

TD integrates the charge form `dq(x)/dt + f(x) = b(t)` with trapezoidal
(default), backward Euler, variable-step BDF2 or TR-BDF2
([integrators](../src/analysis/transient/integrators.jl)). By default steps are
**adaptive**: a local-truncation-error estimate (divided differences of `dq/dt`
mapped to the unknowns through the Newton matrix) is held below
`trtol*(reltol*max|x| + vntol/abstol/chgtol)` with SPICE defaults
`reltol=1e-3`, `trtol=7`, a polynomial predictor starts each corrector Newton,
source breakpoints (PULSE/PWL/EXP corners) are never stepped over, and outputs
at requested times come from dense output. This is per-step control: tighten
`reltol` (or use `trtol=1`) for accuracy and verify by refinement. The specialized
corrector reuses one sparse `LinearSolveCache` pattern for the whole run and
uses SPICE residual/update convergence. `adaptive=false` keeps the previous
fixed-step behaviour (steps land on every output; failed Newton steps are
halved until `minstep`), with `atol`/`rtol` as scaled residual tolerances.
Residual scaling defaults to `1e-6 A` for current rows and `1e-3 V` for
voltage rows, with named units retained per equation. Sources may be
constants, `SinusoidalSource`, `PulseSource` (also netlist PULSE), `PWLSource`,
`ExpSource`, `SFFMSource` or callables `t -> value`.
There is no inversion of singular circuit storage or arbitrary DAE index
reduction: the supported topology is fixed-storage-range, regular index-1 MNA.

### Tolerances for mixed signal magnitudes

The default unit-wide absolute tolerances remain `vntol=1e-6` V,
`abstol=1e-12` A and `chgtol=1e-14` C. DC and adaptive transient solves also
accept partial, case-insensitive `xtol_abs` dictionaries keyed by
`circuit.unknown_names`, or full vectors in that order. Unspecified unknowns
keep their unit defaults. For example:

```julia
op = solve_dc(circuit; xtol_abs=Dict("v:sense" => 1e-9, "i:v1" => 1e-15))
td = solve_transient(circuit, times;
    xtol_abs=Dict("v:sense" => 1e-9, "i:v1" => 1e-15),
    residual_abstol=Dict("kcl:sense" => 1e-15),
    reltol=1e-5, trtol=1)
```

DC uses `xtol_abs` for Newton updates. Adaptive TD uses it for both Newton
updates and local-error control, including the denominator of the modified
Newton contraction estimate. Its initialization Newton updates use the same
unknown tolerances; constrained initialization residual checks still use
`atol`/`rtol`. `residual_abstol` independently sets adaptive TD Newton
equation-residual floors, by `circuit.row_names` or a full vector in that
order. A node-voltage unknown uses volts, but its KCL equation uses amperes;
the two tolerances must not be confused. Residual overrides do not change
the DC/initialization scaled-residual `atol`/`rtol` test.
For ideal transmission lines, configured unknown floors propagate to each
delayed voltage wave `v_p-v_n+Z0*i` as `atol_p+atol_n+Z0*atol_i` (ground
contributes zero); without overrides the existing `vntol` wave floor remains.

For a more convenient opt-in configuration, declare the expected magnitude
of the signals you care about:

```julia
td = solve_transient(circuit, times;
    signal_magnitudes=Dict("v:sense" => 1e-6, "i:v1" => 1e-9),
    tolerance_fraction=1e-3,  # derive 1 nV and 1 pA absolute floors
    xtol_abs=Dict("v:sense" => 1e-10),  # explicit entries take precedence
    reltol=1e-5, trtol=1)
```

The same `signal_magnitudes` and `tolerance_fraction` keywords work for DC.
Magnitudes must be positive; the fraction must be in `(0,1]`. Derived
tolerances are `magnitude*fraction`, not automatically clamped to the
unit-wide defaults. All values are in base SI; `SIValue(value, unit)` may
add a unit check. Unknown names, duplicate names after case normalization,
wrong unit tags and invalid/nonfinite values raise errors. TD absolute
overrides must be positive; DC retains support for zero update floors.
These TD options require `adaptive=true` rather than silently doing nothing
in the legacy fixed-step path. The unified linear TD wrapper and nonlinear
`run_netlist` keyword overrides forward them to the same solver.

There is deliberately no guess based on the simulated peak: a zero initial
state, an unexcited node or a large DC offset cannot establish the size of a
small signal that matters. Declared magnitudes establish sensible absolute
floors near zero, while `reltol` still controls the relative contribution.
Neither the fraction nor local-error tolerances are a global waveform-error
guarantee; verify the observables of interest by tightening tolerances and
time-step limits.

### Solver scaling is separate from accuracy

The compiler currently assigns fixed characteristic scales (`1e-3` V and
`1e-6` A), used in residual norms and some continuation/initialization
operations. Separately, the shared
[`LinearSolveCache`](../src/core/linsolve.jl) already performs automatic
matrix equilibration at factorization: row maxima first, then column maxima
of the row-scaled matrix. It scales the right-hand side and transforms the
solution back, so the physical linear system is unchanged. Dense and sparse
direct solves use this path; sparse KLU adds its own internal row scaling.
The tolerance options above do **not** alter either scaling mechanism or
rescale physical results.

General row/column scaling would write `x = Sx*z` and
`r_scaled(z) = Sr^-1*r(Sx*z)`, where `Sx` contains positive unknown scales
and `Sr` positive equation scales. Newton then solves the equivalent system
`(Sr^-1*J*Sx)*delta_z = -Sr^-1*r`, recovering `delta_x = Sx*delta_z`.
This can improve conditioning when voltage/current equations have very
different numerical magnitudes. It is not unit conversion, an accuracy
setting, or a cure for a physically singular circuit.

Additional, physical circuit-specific scales would require separate unknown and equation
scales, consistent use in DC, TD, AC and HB, and physical-unit convergence
checks that do not loosen when the scales change. Expected signal magnitudes
can inform unknown scales, but do not determine KCL/voltage residual scales
or time/frequency-dependent storage terms. Unlike the existing matrix
equilibration, such physical-coordinate rescaling is not introduced by this
tolerance feature; it should be justified by demonstrated convergence or
conditioning problems rather than mixed SI prefixes alone.

Results retain original voltages, currents, phase, derivatives and source
histories. TD energy balance is change in physical storage minus integrated
source work less dissipated power; it is a numerical diagnostic, not exact
discrete energy conservation.

### Authoring and diagnostics

`BranchConstitutive` is the bounded shared authoring IR, with
`ConstitutiveQuantity` coordinate/equation units, declared storage indices,
a deterministic `q/f/dq/df` kernel, energy/loss callbacks and validity metadata.
Register a trusted factory through the same `ModelDefinition`/`ModelRegistry`
interfaces as the linear catalog.

The IR validates quantities, units, array shapes, finite values, declared
storage dependence and fixed storage range. Analytical derivatives and energy
contracts supplied by a custom author are **not automatically proved**;
verify them as the built-in tests do. This is trusted Julia authoring, not a
new symbolic DSL or a ModelingToolkit implementation.
TD on this path requires a declared energy/loss contract; unverified energy
bookkeeping is rejected rather than reported as zero physical loss.

Kernels receive local coordinates `y` (an `SVector` in the solver hot path) and
may return `StaticArrays` (`SVector` q/f, `SMatrix` Jacobians) for
allocation-free evaluation; ordinary `Vector`/`Matrix` returns remain
supported. `BranchConstitutive` is parametric on its kernel types, so solver
calls specialize. The optional `limit_kernel=(y_new, y_old) -> y_limited`
keyword supplies Newton step limiting; `DiodeModel` uses SPICE `pnjlim`.

Useful inspection APIs:

- `constitutive_values(model, y)` and
  `constitutive_energy`/`constitutive_dissipation` for a local branch.
- `nonlinear_values(circuit, x; check_index=false)` for assembled `q, f, dq, df`
  (validating; `check_index=true` re-checks every algebraic row).
- `NonlinearEvaluator(circuit)`, `evaluate!`, `jacobian_prototype`,
  `combine_jacobian!` and `limit_step!` for the unchecked, allocation-free
  sparse solver hot path.
- `nonlinear_residual(circuit, x, xdot, rhs)` for the original physical residual.
- `hb_residual(problem, spectrum)` and `hb_jacobian(problem, spectrum)`.
- `unknown_names/quantities/units`, `row_names/quantities/units` and
  `storage_row_names/units` on the compiled circuit.

Physical MNA diagnostics accept one finite, non-Boolean real state vector in the
compiled ordering, not a batch matrix or complex AC phasors. Derivative and
forcing vectors must have the same circuit size and their declared physical
units. `nonlinear_residual` evaluates the constitutive laws once; malformed
inputs and arithmetic overflow fail explicitly. See the
[solver contracts](solvers.md) for error types and backend capability differences.

Domain, singular-Jacobian, line-search, iteration-budget, step-budget and
initialization failures are explicit. `NonlinearConvergenceError` reports
analysis, reason, residual norm and iteration information.

## Validation and remaining boundaries

At the original nonlinear checkpoint, **2219/2219 default core assertions passed**,
including **186 new nonlinear
assertions** and all previous 2033 assertions. The pinned optional linear
Symbolics/SciML suite passed **240 assertions** (238 in the testset plus two
extension checks). Only Julia 1.11.1 was executed.

[Nonlinear tests](../test/cross_domain/nonlinear_models.jl) independently finite-difference
the local/global storage/static Jacobians and the real-coordinate HB Jacobian.
They check bias-dependent AC, physical energy/current signs, original
residuals, nonlinear charge and phase, zero-nonlinearity parity, supported
composition, failure-triggered step halving and required rejection cases.

Measured kinetic-current TD/HB errors at 160/320/640 maximum steps per period
were `5.949e-8`, `1.629e-8`, `4.400e-9 A`: more than threefold improvement
per refinement. Comparing H5 and H9 waveforms to H13 reduced the maximum
full-MNA waveform error from `8.660e-7` to `9.678e-9` in the test fixture.
Refinement remains necessary for each application; an HB residual alone does
not establish harmonic truncation accuracy or dynamical stability.

Not included at this checkpoint (status after waves 1–2 in brackets):

- General input-dependent storage, state-dependent storage range, arbitrary
  DAE index reduction, sparse large circuits or automatic derivative generation.
  [Sparse fixed-pattern assembly and evaluation scale to 10⁵ unknowns;
  N-terminal devices get ForwardDiff Jacobians; storage loops through ideal
  sources initialize. Arbitrary index reduction is still out of scope.]
- Hybrid events/PULSE, opaque source callables, callbacks and nanowire
  attachments on this nonlinear path. [PULSE/PWL/EXP/SFFM and callables
  `t -> value` are accepted by adaptive nonlinear TD.]
- Running-phase/winding-aware HB, periodic stability certification, pumped
  sideband AC, quasiperiodic HB or complete JPA/KTWPA composites.
  [Multi-tone (quasi-periodic) HB exists: `MultiToneHBProblem`.]
- Nonlinear RF wave-block mixing, automatic noise, thermal feedback or
  hardware calibration. [S-parameter / rational N-ports enter AC and HB as
  `LinearBlock`s.]
- Symbolics/SciML lowering of these nonlinear circuits; the existing optional
  adapters still support their original linear-netlist path. [`sciml_circuit`
  lowers `CompiledNonlinearCircuit`s to SciML problems; see
  [sciml-nonlinear](sciml-nonlinear.md).]

The hierarchy/parser and mandatory dependencies were not changed by this
increment. The broader roadmap and research references remain in the
[architecture document](model-language-architecture.md).

N-terminal devices with internal states (SPICE diode/BJT/MOSFET/JFET, smooth
switches, behavioral sources and user `@device` models) are described in the
[device authoring guide](devices.md).
