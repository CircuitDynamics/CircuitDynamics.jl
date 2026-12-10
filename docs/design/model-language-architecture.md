# A joint model language for time, AC, and harmonic-balance simulation

> **Design record.** This document records a design investigation for
> contributors (December 2026). It describes the code and the options considered at
> that time; where it differs from the
> [user manual](https://circuitdynamics.github.io/CircuitDynamics.jl/), the
> manual describes the current behaviour. See [the index](README.md) for the
> other design records.

**Status:** layered structural migration implemented, with optional linear adapters,
shared linear models and a first nonlinear charge/phase/flux foundation; full
parametric-amplifier, sideband and MTK stages remain proposals.  
**Date:** 2026-12-05.  
**Target:** CircuitDynamics.jl, retaining its current Julia 1.10+ compatibility unless
a separate dependency decision changes it.

## Executive recommendation

Create a top-level `models/` library of **physical and behavioral device
definitions**. For supported smooth electrical models, use **ModelingToolkit
equations and connectors as the authoring language**, with a thin RF-specific
layer rather than a new standalone DSL or symbolic algebra engine. Preserve the
original unsimplified equations, storage roles, ports, and provenance alongside
a small, versioned numerical/metadata intermediate representation (IR).
Compile their **same constitutive equations**, ports, and states into:

1. transient time-domain (TD) equations;
2. stationary small-signal frequency-domain AC equations;
3. nonlinear periodic frequency-domain harmonic balance (HB);
4. eventually, small-signal sideband analysis around a pumped HB solution.

Keep model authoring, circuit assembly, and numerical solvers separate.
Do not give every device independent `td()`, `ac()`, and `hb()` implementations:
that would recreate the inconsistency this reorganization is intended to fix.

The cross-backend contract should be a circuit descriptor/DAE residual with
explicit charge, flux, internal states, and constraints. ModelingToolkit may
own the authoring equation representation; CircuitDynamics owns its RF metadata,
capability checks, and analysis-specific lowerings. Do not discard the original
model after compiling an integration-friendly TD view. Retain the existing
linear `K/E` compiler and nodal HB solver as optimized backends for the subsets
they already support. Add a general residual backend incrementally rather than
replacing the whole package at once.

Use optional ModelingToolkit/SciML adapters initially, preserving the
lightweight numerical core (stdlib-only when written; it now also depends on
FFTW, ForwardDiff, KLU, Krylov, PrecompileTools and StaticArrays). This is a research-backed direction, **not approval
to rewrite every model in MTK**. A concrete residual/variable-mapping prototype,
dependency resolution, and compile/runtime measurements are release gates.
The comparisons and source limitations are in Section 14.

**First approved implementation scope:** an optional Symbolics/SciML adapter for
the existing validated linear netlists, with selected symbolic responses and
physical-state-preserving TD problem generation. A mandatory MTK migration,
new nonlinear authoring frontend, and full `models/` reorganization were not
approved by that narrower decision; the subsequent approvals below expanded
the scope. MTK remains the recommended long-term
authoring foundation; numerical SciML integration does not itself require it.

**Subsequent approved scope:** a V1 shared `models/` catalog with linear
TD/AC/harmonic solving, RLC/meta-component reuse, a causal amplifier, and
ideal/causal circulator realizations. The implemented API and review plots
are documented in the [V1 model guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/); final regression
validation passed on Julia 1.11.1: 2033 core assertions, including 430 new
model assertions, plus 240 optional-backend assertions.
Its initial authoring substrate is trusted Julia linear definitions plus
catalog/schema metadata and the existing hierarchy frontend. It intentionally
does not add mandatory MTK, nonlinear parametric amplifiers, or a general
symbolic constitutive language. This is a staged architecture slice, not a
claim that all later phases are complete.

**Next approved scope:** shared nonlinear TD/DC/stationary-AC/periodic-HB
foundations with diode, Josephson-junction and nonlinear kinetic-inductance
primitives. The [implemented nonlinear guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/#Nonlinear-primitives) and
review gallery (`examples/plots/nonlinear_model_review.html`) cover the
delivered scope. On Julia 1.11.1, 2219 core assertions passed, including 186
new nonlinear assertions, plus 240 optional-backend assertions.
This extends the storage/static
residual contract rather than introducing independent simulation routines for
each device. A nonlinear charge primitive may be included to validate the
charge-storage lowering. Full JPA/KTWPA systems, pumped sideband analysis,
automatic noise and a mandatory MTK migration are not included in this
increment. Josephson phase-state HB initially covers periodic/librating
solutions, not running-phase solutions with nonzero winding.

**Subsequent approved structural migration:** real device definitions now live
under model-family directories, and authoring/IR/compilation, analyses and I/O
have separate source layers. The migration baseline consolidated the original
twelve entries; the nonlinear loader retains its four-entry view.
Section 3.1 records the shipped organization, compatibility boundaries and
validation checkpoint. The equation-authored current/charge capacitor frontend
has since landed, with an authorized thirteenth parallel-leakage entry; the
polynomial syntax is also publicly integrated. The final combined shared suite
passed 3168 core assertions, with 240 optional-backend assertions.
Neither increment is evidence that a mandatory MTK
frontend or the entire target model catalog has been implemented.

**A common language is not a promise that every model works in every analysis.**
A measured S-parameter table, a switching hotspot, a periodically pumped JPA,
and a physical delay line have different mathematical requirements. A model
must declare its realizations and validity envelope; compilation must reject
unsupported analyses rather than silently inventing missing physics.

The remaining sections propose the broader reorganization. Their illustrative
APIs are not implemented unless explicitly identified in the
[V1 guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/), [nonlinear guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/#Nonlinear-primitives) or
[optional-backend guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/integrations/).
The delivered slices do not complete the later parametric-amplifier and
general symbolic-authoring phases.

## 1. Define the analysis names before defining the language

| Analysis | Meaning | What it does not imply |
| --- | --- | --- |
| **TD transient** | Integrate a circuit from consistent physical initial conditions with arbitrary supported inputs. | An HB waveform synthesized on a time grid is not a transient simulation. |
| **Stationary AC** | Linearize around a time-independent operating point and solve at each probe frequency. | It does not include pump-induced signal/idler conversion. |
| **Periodic HB** | Find a nonlinear steady solution whose tones are integer multiples of a declared fundamental. | Newton convergence does not prove dynamical stability or successful startup. |
| **Pumped sideband AC** | Linearize around a periodic pumped solution, retaining conversion between probe-offset sidebands. | It is not a stationary S-parameter sweep or merely the existing HB Jacobian inverse. |
| **Quasiperiodic HB** | Solve a multi-index frequency lattice for genuinely incommensurate tones. | It is not achieved by rounding pump and probe frequencies onto an arbitrary common grid. |
| **Envelope TD** | Evolve slow complex amplitudes under an explicitly declared carrier/envelope approximation. | It is not interchangeable with broadband real-waveform TD. |

Use these distinct names in capabilities, documentation, and result types.
In particular, the phrase "AC gain of a JPA" needs an operating point:
unpumped stationary AC and gain around a strong pump are different questions.

### Repository conventions to preserve

- User-facing frequencies are in Hz; equation operators use
  `omega = 2*pi*frequency_hz`.
- A real periodic signal is
  `x(t) = X0 + 2*real(sum(Xk*exp(i*k*omega0*t)))`.
  Positive-frequency HB coefficients are **half peak phasors**; DC is real.
- Existing AC excitations are peak phasors. Conversion to HB must be explicit.
- Preserve `Network.s[output_port, input_port, frequency]`, 1-based ports,
  declared reference impedances, and wave definitions.
- A circuit branch current is positive from its positive to negative terminal.
  The existing HB forcing convention is positive current injected into a node.
- An RF reference impedance is coordinate metadata, **not automatically a
  physical termination** in a TD or AC circuit.
- Noise PSD units and conventions must travel with the data; never silently
  substitute W/Hz, A^2/Hz, V^2/Hz, or dimensionless photon occupancy.

## 2. What can be reused from this repository

This inventory is based on source inspection, not on historical capability
statements in older documentation.

| Existing surface | Keep/reuse | Required extension |
| --- | --- | --- |
| [Linear netlist compiler](../../src/modeling/compilation/netlist.jl) | R/L/C and independent-source stamps, `E*xdot + K*x = source`, DC/AC/harmonic solves, physical branch orientations. | Dependent sources and broader primitive constraints. |
| [Linear/hotspot TD](../../src/analysis/transient/linear.jl) and [nonlinear TD](../../src/analysis/transient/nonlinear.jl) | Shared descriptors, consistent storage initialization, original nonlinear charge/flux laws and energy diagnostics. | General DAE index reduction and a reusable hybrid-event interface instead of device-specific integration machinery. |
| [Nodal HB](../../src/analysis/harmonic_balance/nodal.jl) and [general MNA HB](../../src/analysis/harmonic_balance/general_mna.jl) | Real Fourier packing, nonlinear storage/static collocation, branch-current/phase unknowns, analytic derivatives, damped Newton and convergence checks. | Winding-aware phase states, general sparse HB and arbitrary offset sidebands. |
| [Network-to-HB bridge](../../models/rf/network_embedding.jl) | Existing FD-only sampled-network embedding. | Preserve its FD-only identity; it cannot establish a TD realization. |
| [Compact nanowire definitions](../../lib/SuperconductingDevices/src/compact_nanowire.jl) and [integration](../../lib/SuperconductingDevices/src/nanowire_simulation.jl) | Constitutive laws, thermal states, topology distinctions, and existing validation. | Adapt to the shared IR without changing their equations or claiming a different physical model. |
| [Hotspot definition](../../lib/SuperconductingDevices/src/hotspot.jl) | Moving-boundary law, explicit trigger semantics, and switching/retrapping events. | General hybrid-model capabilities; event-aware HB is a separate future backend. |
| [Transmission-line constructions](../../models/rf/transmission_line.jl) and [resonators](../../models/rf/resonators.jl) | Established analytical RF constructions and immutable parameter objects. | Distinct causal realizations where available; arbitrary frequency callbacks remain FD-only. |
| [Noise](../../src/analysis/noise.jl) | Correlated power-wave covariance, passive thermal relation, and scale-aware validation. | Internal-state noise, TD colored-noise realizations, pump-dependent correlations, and separately specified quantum noise. |
| [Network reduction](../../src/reduction.jl) | Exact loaded port reduction and compiled boundary responses. | Do not confuse port reduction with dynamic state reduction. |

The current `hb_small_signal` solves perturbations in the already retained,
commensurate Fourier coordinates. It does **not** implement an arbitrary-offset
pump-linearized frequency sweep. The current HB device interface primarily
describes two-terminal voltage-controlled current and charge. The separate
general-MNA backend supplies the delivered phase/flux models. A Josephson
phase state or nonlinear inductive flux cannot be added correctly by merely
subtyping that interface and supplying a voltage polynomial.

The current runtime dependency policy is deliberately small:
[Project.toml](../../Project.toml) retains standard-library runtime dependencies.
Symbolic compilation, general AD, FFTs, fitting, and external integrators therefore
need explicit dependency and minimum-Julia-version decisions.

## 3. Proposed repository organization

```text
models/
  catalog.toml                  # versioned, explicit model registry
  primitives/
    resistor.jl
    capacitor.jl
    inductor.jl
    mutual_inductor.jl
    sources.jl
    controlled_sources.jl
    transformer.jl
    gyrator.jl
  rf/
    attenuator.jl
    transmission_line.jl       # distinct ladder, delay, and fitted variants
    state_space_multiport.jl
    circulator.jl
    amplifier.jl
    fitted_network.jl
  nonlinear/
    diode.jl
    nonlinear_capacitor.jl
    nonlinear_inductor.jl
    josephson_junction.jl
    squid.jl
  superconducting/
    compact_nanowire.jl
    moving_boundary_nanowire.jl
    jpa.jl                    # composite circuit, not a gain constant
    ktwpa.jl                  # parameterized ladder/unit-cell circuit
  data/
    README.md                 # provenance/licensing and import rules

src/
  CircuitDynamics.jl
  modeling/
    definitions.jl            # immutable definitions and instances
    ports.jl                  # electrical, thermal, RF-wave, signal ports
    frontend.jl               # supported equation subset and annotations
    ir.jl                     # numerical/metadata contract, not a new CAS
    validation.jl             # units, topology, capabilities, validity
    derivatives.jl            # adapters to analytic/Symbolics/AD kernels
    compilation.jl            # model expansion and assembly
  analysis/
    dc.jl
    ac.jl
    transient.jl
    harmonic_balance.jl
    periodic_linearization.jl
    noise.jl
  io/
    netlist.jl                # existing subset becomes an IR frontend
    model_catalog.jl
    touchstone.jl
    realization.jl            # load/save fit artifact and diagnostics
  network.jl                  # retain RF result/container APIs
  connections.jl
  reduction.jl

ext/
  CircuitDynamicsModelingToolkitExt.jl
  CircuitDynamicsSciMLExt.jl
  CircuitDynamicsVectorFittingExt.jl

test/
  models/
  analysis/
  cross_domain/
  fixtures/

examples/
  circuits/                   # topology, physical loads, and sources
  experiments/                # requested analyses, sweeps, measurements
  plots/                      # generated visualizations, not model truth
```

This is a target layout, **not the first migration commit**. Only introduce
directories when their contents exist. Preserve public exports and runnable
legacy example entry points during the transition; do not add empty future
implementations or blanket compatibility files for private source includes.

### 3.1 Shipped structural migration

The implemented structure follows the layer boundaries above, but splits
larger frontend/IR/analysis surfaces into directories rather than single
monolithic files. Existing model names are retained: for example,
`charge.jl`, `josephson.jl`, `kinetic_inductor.jl` and `state_space.jl`.

```text
models/
  catalog.toml
  primitives/       # R, L, C, sources and series RLC definitions
  rf/               # attenuator, amplifier, circulator, state-space and RF constructions
  nonlinear/        # diode, charge, Josephson, kinetic flux and legacy HB devices
  superconducting/  # compact, moving-boundary and hotspot nanowire definitions
  data/README.md
src/
  CircuitDynamics.jl
  network.jl
  connections.jl
  reduction.jl
  modeling/
    definitions.jl, instances.jl, ports.jl, assembly.jl, derivatives.jl
    frontend/
    ir/
    compilation/
    validation/
    derivatives/assembled.jl
  analysis/
    dc/
    ac/
    transient/
    harmonic_balance/
    observables/
    noise.jl, newton.jl, optional_linear.jl, hierarchy_adapters.jl
  io/
    catalog.jl, netlist.jl, touchstone.jl
ext/
  CircuitDynamicsSymbolicsExt.jl
  CircuitDynamicsSciMLBaseExt.jl
test/
  models/
  analysis/
  cross_domain/
  fixtures/
  optional/
examples/
  circuits/
  experiments/
  plots/
```

The [explicit package loader](../../src/CircuitDynamics.jl) preserves prerequisite order
and uses source-relative includes. The
[structural tests](../../test/models/structure.jl) check layer ownership,
consolidated catalog behavior and compatibility. The flat netlist/public
analysis APIs and existing optional extension names remain available.
The primitive R/L/C factories still bridge through existing MNA stamps;
relocating them is not the same as implementing general equation authoring.
The follow-on [current/charge frontend](../../src/modeling/frontend/current_charge.jl)
provides bounded equation authoring for capacitor branches; it does not replace
the primitive R/L/C catalog factories or supply arbitrary symbolic equations.

Twenty-one canonical experiment scripts retain twenty-one thin root
compatibility entry points; twelve real circuit-factory modules contain
reusable topology and physical loading. The actively edited telegraph example,
its root test and related documentation remain untouched at their original
paths. The former standalone polynomial staging runner remains a compatibility
entry point; the public package and normal tests need no injected frontend
includes. Its production-integration checklist is complete.

At the migration checkpoint on Julia 1.11.1, targeted source/catalog/parser
checks passed **400/400**, including **38 structural checks**; example migration
passed **189 checks**, and the pinned optional backends passed **240 checks**.
The complete shared runner recorded **2615 passes and one error**, in a
concurrent sparse-TD pulse/nonlinear Newton test outside the migration.
All relocated tests passed, but this is **not a green full-suite certification**.
No test was skipped or solver failure suppressed to conceal that error.

The subsequent final integrated run passed **3168/3168 core assertions**,
including all current/charge and polynomial checks and the concurrent/protected
suites. The optional backends passed **240 assertions**. Integration errors
reported by earlier runs were resolved before this run; the migration counts
above are not a release gate.
Fourteen ordered authoring-guide blocks also passed fresh source loading, and
the public RC/RLC workflows preserve all sixteen physical CSVs across macro
migration.

No SQUID/JPA/KTWPA, fitted-delay model, mandatory MTK extension or vector-fitting
extension was created merely to resemble the target tree. Those remain
functional implementation stages rather than empty structural placeholders.

The top-level `models/` tree contains reusable model definitions and composite
devices, not solver algorithms or copies of vendor libraries. Include them
explicitly through the package loader using paths relative to the package
source; do not depend on the shell working directory or auto-load arbitrary
files discovered by globbing.

Each layer has one responsibility:

- **Model definition:** ports, constitutive equations, storage, parameters,
  validity, observables, events, and noise contracts.
- **Instance:** a definition plus parameter overrides and named connections.
- **Circuit:** composition, physical loads, bias networks, and pump connections.
- **Experiment:** source waveforms, operating-point choice, frequency lattice,
  requested solver, tolerances, and measurements.
- **Result:** owned data with model/experiment fingerprints and conventions.

Parameters must not be duplicated between `catalog.toml` and Julia equations.
The catalog identifies definitions, versions, files, and declared realizations.
The definition owns parameter defaults, dimensions, bounds, and formulas.

## 4. Authoring language and IR

### 4.1 Recommended first language

Use a **thin electrical/RF layer over ModelingToolkit's equation and component
syntax**, supporting a deliberately bounded subset. Reuse its symbolic
expressions, acausal connections, derivative generation, and compilation
instead of designing a second parser, CAS, or index-reduction framework.
The project-specific layer adds storage annotations, RF-wave conventions,
analysis capabilities, provenance, and supported circuit compositions.

For already implemented primitive models, retain numerical `K/E` stamps and
compatibility constructors without requiring the symbolic frontend at runtime.
An optional authoring/compiler environment may generate numerical kernels or
descriptor artifacts for those backends. Using MTK as the language therefore
does not require making it mandatory for every existing `Network` user.

Support:

- named parameters with units, bounds, and derived values;
- oriented electrical terminals and paired RF ports;
- internal continuous unknowns, algebraic variables, and discrete modes;
- instantaneous conduction, stored charge, stored flux, and state equations;
- explicit input/source dependencies and observables;
- event guards and declared state-reset maps;
- composite models using the same typed connections;
- analytic derivative hooks or generated derivatives;
- named realizations and their error/validity metadata.

Do not initially support arbitrary mutation, I/O, hidden random draws, `eval`,
or solver calls inside a constitutive equation. Ordinary Julia may construct a
model graph; evaluated constitutive kernels must remain deterministic. Unit-cell
replication and parameterized compositions can be explicit compiler features.
Advanced models may use a **trusted plain-Julia kernel** with a declared
signature, dimensions, sparsity, and derivative contract. This is an escape
hatch, not an excuse to write three unrelated domain implementations.

Julia model files are executable trusted source. A future external text/data
frontend should parse a whitelist of expressions into the same IR, not execute
untrusted Julia. TOML is appropriate for catalog entries and experiment
configuration, not as the main mathematical language.

Validate dimensions at authoring/compilation time, then use SI numerical arrays
in tight kernels. Unit packages can be optional frontends. Kernels should
preserve generic numeric types for AD; do not force every intermediate to
`Float64`, discard dual numbers, or store mutable history inside a definition.

### 4.2 Canonical equation contract

Prefer the storage/residual form

```text
d/dt q(x, u, p, t, mode) + f(x, u, p, t, mode) = 0
```

with a lower-level escape hatch

```text
F(xdot, x, u, p, t, mode) = 0.
```

Here `x` includes node voltages, auxiliary branch currents, physical internal
states, and algebraic unknowns; `u` contains declared inputs; `p` is the
instance parameter set. Charge-like entries of `q` belong to KCL rows;
flux-like entries belong to voltage-constraint rows. Entries do **not** all
have the same units.

Store in the IR:

```text
ModelDefinition
  id, version, provenance
  parameter_schema, port_schema
  unknown_schema, residual_schema
  storage_expressions, static_residual_expressions
  input_dependencies, observables
  derivative_contract, structural_sparsity
  event_guards, reset_maps
  noise_contracts, energy_contract
  realizations, validity_rules
```

Keep the source location for every expression and assembled residual row.
An error should identify the model instance, equation, units, analysis, and
frequency/time point. Scaling must respect mixed-unit rows and states.

**Important:** when storage depends directly on an input, input derivatives
also matter. Either retain `q_u` explicitly or augment the source model with
states. Never silently omit `d q/du * udot`. Prefer expressions that expose
stored quantities rather than prematurely expanding every derivative.

### 4.3 Ports and conservation

- Electrical terminal: voltage is an across variable; current is a through
  variable. Connections impose equal node voltage and sum currents to zero.
- Thermal terminal: temperature and heat flow, with explicit bath connection.
- RF-wave port: a paired electrical port plus a fixed real positive reference
  for the first shared TD/FD implementation.
- Signal/control port: explicit input with units and stated power semantics.
  It is not automatically an electrical terminal or a noiseless energy source.

For real references and real instantaneous wave amplitudes:

```text
a = (v + R0*i)/(2*sqrt(R0))
b = (v - R0*i)/(2*sqrt(R0))
v = sqrt(R0)*(a + b)
i = (a - b)/sqrt(R0)
v*i = a^2 - b^2
```

The current enters the device. For AC peak phasors, average power has the
corresponding factor of one half. Preserve existing `Network` wave conventions
in adapters; do not apply these instantaneous formulas to arbitrary complex,
frequency-dependent reference impedances.

### 4.4 Constitutive declaration sketch

The following is **pseudocode, not runnable CircuitDynamics.jl or ModelingToolkit
syntax**. An implemented frontend should express these declarations with the
chosen, version-tested MTK component APIs rather than inventing these macros:

```julia
@model JosephsonJunction begin
    @parameters begin
        Ic::Current
        R::Resistance
        C::Capacitance
    end
    @electrical_ports p n
    @branch p n voltage=v current=i
    @state phase::Dimensionless
    @equations begin
        i == Ic*sin(phase) + v/R + ddt(C*v)
        v == ddt(reduced_flux_quantum*phase)
    end
    @observable josephson_energy =
        reduced_flux_quantum*Ic*(1 - cos(phase))
end
```

The compiler lowers this into storage/residual expressions, stamps branch
incidence, and generates the analysis-specific equations. `R`, `C`, and `Ic`
are defined once. A lossless or zero-capacitance variant should have an explicit
validated schema rather than inserting an invalid infinite/zero parameter into
a constructor that forbids it.

## 5. Derive all analyses from the same equations

### 5.1 DC and stationary AC

First solve an explicitly chosen stationary operating point `x0`, with
constant inputs `u0`, fixed modes, and no active periodic modulation.

For the storage/residual form, the linearized AC system is

```text
(f_x + j*omega*q_x) * delta_x
    = -(f_u + j*omega*q_u) * delta_u
```

evaluated at the same operating point. Output derivatives provide voltage,
current, and RF-wave responses. For the lower-level residual form, use
`F_x + j*omega*F_xdot` when its stationary linearization is applicable.

The existing `K/E` descriptor is the constant-coefficient specialization.
This recovers `(K + j*omega*E)` without maintaining independent AC equations.
Extract homogeneous S parameters with zero independent perturbation sources
except the declared port probes; do not fold a pump or DC source contribution
into an ordinary stationary S matrix.

An event model can have a valid **fixed-mode** AC linearization away from
guards. Label that result accordingly. It does not characterize switching
statistics, retrapping, or relaxation oscillations.

### 5.2 TD integration

Compile the same storage and static residual into an implicit DAE problem.
Use consistent initialization for algebraic constraints and requested storage
states. Do not invert a singular mass matrix.

Retain the current linear implicit path for linear/index-1 circuits. For general
nonlinear circuits, add Newton-based implicit stepping or an optional supported
DAE-integrator adapter. Stiff superconducting/electrothermal models need error
control, step rejection, Jacobian reuse, and explicit event localization.

For switching devices, continuous states, discrete modes, event guards,
reset maps, and initialization are separate IR objects. No hidden integrator
history is stored in a reusable model instance. Ordinary AD applies within
smooth modes; it does not define a derivative through a discontinuous switch.

Delay lines require history functions and a delay-aware TD backend, or an
explicit finite-dimensional approximation. A "delay" metadata flag cannot make
an ordinary DAE integrator solve a delay equation.

### 5.3 Periodic HB

Represent all retained continuous unknowns on a Fourier grid. For storage form:

```text
R_k(X) = j*k*omega0 * Fourier[q(x(t), u(t))]
         + Fourier[f(x(t), u(t))] = 0
```

Static linear portions can be evaluated directly in FD. Nonlinear conduction
and storage are evaluated on a dealiased collocation grid, then projected.
This extends the existing current/charge implementation to flux and internal
states without duplicating physical laws.

For general `F`, synthesize both `x(t)` and its spectral derivative and project
`F`; derivative-dependent nonlinearities need consistent Jacobians and
adequate sampling. Prefer storage form where possible.

HB must retain MNA auxiliary currents and constraints when elimination is
invalid. Do not approximate an ideal voltage source by a huge conductance.
Use validated reduction only when it preserves source mappings, outputs, and
dynamic state.

Generate sparse Jacobians or Jacobian-vector products. Keep the dense existing
nodal HB path for small eligible circuits. Add continuation in pump amplitude,
bias, or frequency and verify residuals on an independent denser grid.

A hybrid switching model is **not smooth HB-capable by default**. Start with
TD and fixed-mode AC. Later offer either event-aware periodic shooting/HB or
a separately named smooth approximation with disclosed approximation error.
Periodic shooting may establish a periodic solution using TD, but it is not
the requested FD HB backend.

### 5.4 Pumped small-signal and multi-tone analyses

For a pump period `2*pi/omega_p`, a probe offset `Omega` produces sidebands
`Omega + k*omega_p`. Periodic coefficient matrices couple them.

If `q_x(t)` and `f_x(t)` have Fourier coefficients `Q_r` and `G_r`, the
linearized storage-form operator has blocks

```text
L[k,l](Omega) = G[k-l] + j*(Omega + k*omega_p)*Q[k-l].
```

The frequency factor belongs to the **output sideband row** because the
derivative acts on the product `q_x(t)*delta_x(t)`. Assemble input and output
maps with the same periodic linearization. This is the required basis for
signal/idler gain, conversion, and pump-linearized noise.

Do not reuse only a zero-offset HB Jacobian for arbitrary `Omega`. Check that
the new sideband operator agrees with the existing packed Jacobian for the
overlapping zero-offset, commensurate subset.

For genuinely incommensurate large tones, use an explicit multi-index lattice:

```text
frequency(k) = dot(k, fundamental_frequencies), k in Z^m.
```

Define truncation, symmetry, collocation, and collision handling. Commensurate
tones should be canonicalized to avoid duplicate frequency coordinates.
Near-commensurate tones must not be rounded silently. Multi-pump lattices grow
rapidly; support them after the single-pump sparse path is validated.

## 6. Model families and honest support contracts

The table describes **proposed** realizations, not current shipped support.

| Family / realization | TD | Stationary AC | Periodic HB | Pumped sidebands |
| --- | --- | --- | --- | --- |
| R/L/C, transformer, mutual inductance, controlled sources | Yes, with valid descriptor topology | Yes | Yes; linear harmonic solve suffices when entirely linear | Trivial unless modulation is present |
| Smooth nonlinear conduction/charge/flux/internal-state device | Yes, supported DAE class | Around a stationary point | Yes after general residual HB | Around a periodic solution |
| Real LTI state-space amplifier or passive multiport | Yes | Yes | Independent linear blocks at retained harmonics | No mixing from the LTI block itself |
| Sampled S-parameter data / arbitrary frequency callback | Not without a realization | In its declared FD band | FD embedding only when every required frequency is covered | Only as an FD embedding, with sideband-band coverage |
| Ideal real instantaneous circulator/gyrator | Algebraic constraints, if well posed | Yes | Yes | No mixing unless modulated |
| Physical delayed/dispersive circulator or transmission line | Delay backend or disclosed state/ladder approximation | Yes | FD delay/realization blocks | If embedded in a pumped network |
| JPA/SQUID resonator circuit | Yes | Unpumped/fixed-bias response | Pumped nonlinear periodic state | Required for useful small-signal gain |
| KTWPA nonlinear distributed ladder | Yes, with sufficient spatial/time resolution | Unpumped/DC-biased line response | Sparse nonlinear pump/mixing solve | Required for weak signal/idler propagation |
| Hybrid nanowire/hotspot | Event-aware TD | Fixed-mode, away from guards | Not with ordinary smooth HB | Only with a separately validated periodic hybrid backend |
| Narrowband envelope model | Envelope TD only | Envelope-band response | Envelope HB only | Declared carrier/sideband approximation |

### 6.1 Linear elements and sources

Canonical laws:

```text
resistor:   i = v/R
capacitor:  i = d q(v)/dt, q(v) = C*v
inductor:   v = d lambda(i)/dt, lambda(i) = L*i
```

For coupled inductors, use a flux vector `lambda = Lmatrix*i`; reciprocity and
positive-semidefinite stored energy are properties to validate where promised.
An ideal transformer/gyrator is a constraint model, not a fictitious large/small
resistance. An electrical resistor can optionally expose a thermal port:
`heat = v*i`; a thermal bath is then a circuit connection, not a hidden constant.

Independent and controlled sources should expose explicit waveform/spectrum
contracts. A DC card and AC phasor do not uniquely specify an arbitrary TD
experiment. A source law may provide TD and Fourier adapters, with checks that
they describe the same intended excitation.

### 6.2 Amplifiers

Offer distinct, named levels of fidelity:

1. **Measured linear RF amplifier:** S data and a measured/supplied noise-wave
   covariance at declared bias, temperature, reference plane, and frequency.
   FD-only until a realization is selected.
2. **Causal LTI amplifier:** real stable state-space dynamics with gain and
   matching; usable jointly in TD/AC/HB over the declared validity range.
3. **Nonlinear behavioral amplifier:** smooth compression and memory dynamics
   in shared equations; HB predicts harmonics and intermodulation, TD predicts
   startup/transients within the fit's limits.
4. **Envelope amplifier:** an explicitly narrowband complex-amplitude model,
   not advertised as broadband real-waveform TD.

A small-signal S fit does not determine saturation, recovery, supply current,
or nonlinear memory. Those need additional measurements/assumptions.
For an active behavioral block, either model supply/bias power explicitly or
declare an external energy reservoir. Do not make a false passive energy claim.

An amplifier must not be forced passive. Validate pole/closed-loop stability,
causality, and noise covariance separately from gain. Feedback through other
devices can destabilize an otherwise stable open-loop block.

### 6.3 JPAs and Josephson devices

Start from an RCSJ-type junction:

```text
i = Ic*sin(delta) + v/R + C*vdot
v = reduced_flux_quantum*deltadot
reduced_flux_quantum = Phi0/(2*pi)
Josephson energy = reduced_flux_quantum*Ic*(1 - cos(delta))
```

Build the JPA as a composite junction/SQUID, resonator, coupling network,
losses, bias, pump, and signal/idler ports. It is often a reflection amplifier;
external routing/circulation belongs to the circuit, not an invented matched
two-port gain block.

A flux-pumped effective SQUID may be a useful first approximation, but disclose
loop inductance, junction asymmetry, screening, and effective-junction assumptions.
The pump is an explicit drive and energy source. Three-wave and four-wave
mixing have different pump/idler relations; do not enforce one universally.

Use HB to solve the strong pumped state, then pumped sideband analysis for
weak signal/idler gain. Use full nonlinear HB for appreciable signals, pump
depletion, compression, and intermodulation. Validate against TD and independent
Josephson-circuit examples.

The phase state can wind. A junction with nonzero average voltage does not
necessarily have a periodic unwrapped `delta(t)`. Initially restrict direct
phase-state HB to periodic/librating states. Running-phase models require
winding-aware boundary conditions or another explicitly validated formulation.

### 6.4 KTWPAs and nonlinear kinetic inductance

Use a parameterized distributed ladder/unit-cell composite with nonlinear
series flux, shunt capacitance, loss, and dispersion/phase-matching structures.
Choose an electrical length and unit-cell spacing that resolve the highest
retained physical frequency. More cells are not automatically a better model
without a spatial-convergence check. Original KIT experiments/modeling support
this architecture and its bias/dispersion requirements [17-19].

**Define what "L(I)" means.** If the quoted law is differential inductance:

```text
Ldiff(i) = d lambda/di = L0*(1 + (i/Istar)^2)
lambda(i) = L0*(i + i^3/(3*Istar^2))
magnetic energy = L0*(i^2/2 + i^4/(4*Istar^2))
```

The energy is `integral(i*d lambda)`, not generally `integral(lambda*di)`.
If the quoted law is secant inductance `lambda/i`, its flux coefficient is
different. Confusing them produces a factor-of-three nonlinear coefficient
error and inconsistent TD/AC/HB behavior. Malnou et al.'s telegrapher equations
explicitly use `L(i)*di/dt`, supporting the differential interpretation [19].
The integrated flux/energy formulas above are derived from that interpretation,
not claimed as verbatim formulas from the paper.

Keep kinetic and geometric inductance separate:
`Ltotal(i) = Lgeometric + Lkinetic(i)`. Eom et al. explicitly use a kinetic
inductance fraction when relating nonlinearity to total propagation velocity
[17]; a measured kinetic coefficient must not silently become a total-line
coefficient.

Without DC bias, an even differential-inductance law naturally supports
four-wave mixing. DC bias creates effective quadratic terms and enables
three-wave mixing **in addition to**, not instead of, four-wave mixing [18-19].
For the common degenerate cases, `fp = fs + fi` in 3WM and `2*fp = fs + fi`
in 4WM. Explicitly model the actual bias, pump, dispersion, phase matching,
losses, and terminations.

A reduced coupled-mode/envelope model can be valuable for long devices, but
must be a named approximation with a derivation, bandwidth, pump-depletion
assumptions, and comparison to a resolved ladder. Do not claim it reproduces
arbitrary high-frequency TD waveforms.

The existing dense nodal HB solver is not a credible scalability promise for
thousands of cells. Sparse assembly, structured harmonic blocks, continuation,
and possibly Jacobian-vector methods are implementation gates.

### 6.5 Circulators and nonreciprocal devices

For the orientation `1 -> 2 -> 3 -> 1`, an ideal matched circulator has

```text
b = S*a
S = [0 0 1;
     1 0 0;
     0 1 0]
```

This **real constant** permutation is an ideal memoryless, lossless scattering
constraint. It can have TD, AC, and HB representations without fabricated
internal states. Such an idealization is not a measured finite-band ferrite
circulator.

An ideal gyrator can use oriented port equations
`v1 = Rg*i2`, `v2 = -Rg*i1`, giving `v1*i1 + v2*i2 = 0`.
A physical circulator needs insertion loss, isolation, matching, bandwidth,
delay, bias, and temperature metadata. Use a fitted real state-space/delay
multiport or an explicit physical equivalent circuit.

Do not symmetrize nonreciprocal fits. Do not require reciprocity as a universal
passivity test. Some ideal networks have singular S/Y/Z conversions; retain
wave or general descriptor constraints when a conversion is undefined.

A constant **complex** phase assigned only over positive frequencies is not
automatically a causal real broadband TD law. Negative-frequency conjugacy,
DC, and finite-band validity must be handled explicitly.

## 7. RF data needs a realization pipeline

Keep a distinction between a frequency response and a dynamical model.
Cartesian S interpolation, sampled passivity checks, and inverse FFTs of a
band-limited file do not identify a unique causal physical device.

For a real descriptor state-space wave model:

```text
E*zdot = A*z + B*a
b = C*z + D*a
S(s) = D + C*(s*E - A)^(-1)*B
```

This gives one TD/AC/HB realization. Preserve descriptor structure if needed;
do not assume `E` is invertible. Fit complex poles/residues in conjugate pairs
and store an equivalent real realization for real TD.

Recommended import pipeline:

1. Validate the original data, references, orientation, units, and license.
2. State whether the response is passive, active, reciprocal, or nonreciprocal.
3. Declare the intended band, bias/temperature, and DC/high-frequency policies.
4. Remove/represent known propagation delays where appropriate.
5. Fit a proper rational response or an explicit descriptor equivalent circuit.
6. Validate stability and causality; ideal lossless modes need a distinct
   marginal-stability policy rather than being treated as dissipative poles.
7. For passive devices, verify/enforce passivity with a documented error budget.
   For active amplifiers, **do not** passivity-enforce away their gain.
8. Check held-out complex response and impulse/time behavior.
9. Save poles/residues or `E/A/B/C/D`, fit settings, checksums, band,
   reference normalization, error metrics, and software/model versions.

The fit artifact is not an undocumented replacement for the measured data.
Keep source data and realization provenance separately.

An exact delay `exp(-s*tau)` is not a finite rational state-space system.
Use a delay-aware backend or disclose the finite-order delay/ladder approximation
and its band/error. Measured data above DC do not justify a guessed physical
DC path. A band-limited fit may need a separate validated bias/DC network.

For HB, every retained frequency must lie within an explicit embedding or
realization policy. For pumped sidebands, this includes converted/idler bands,
not just the signal band. The compiler cannot infer that out-of-band terms are
zero. For TD, validity cannot be checked by a frequency-grid bounds test alone:
inputs and generated spectral content must be assessed against the model band.

## 8. Noise and energy are model contracts, not solver afterthoughts

### Classical stationary noise

Retain the existing proper complex outgoing-wave covariance contract where
applicable. For passive networks at uniform classical temperature:

```text
C_b(f) = kB*T*(I - S(f)*S(f)')
```

This applies under the stated power-wave/reference conventions. It is not an
active-amplifier noise law or a quantum zero-temperature model.

A causal deterministic realization does not uniquely determine an active
device's stochastic realization. Require measured/specified noise spectra and
correlations. TD colored noise needs shaping states or another explicit
stochastic process with bandwidth, seeds, and integration convention.
An independent random draw at every evaluation of a constitutive kernel is
not a well-defined noise model.

### Pumped and quantum noise

Specify signal/idler channels, signed frequencies, quadratures, reference planes,
and normalization. Parametric amplification can produce correlated and improper
complex noise; covariance alone may not suffice without pseudo-covariance or
a full real-quadrature representation.

Quantum claims require a separate quantum-compatible input/output layer:
annihilation/creation channels, commutation/symplectic constraints, baths, and
a declared ordered or symmetrized PSD. A classical sinusoidal Josephson/kinetic
inductance simulation does not by itself predict quantum-limited added noise.

For a phase-preserving amplifier, finite gain and high-gain added-noise limits
must be quoted with their input-referred convention. A phase-sensitive amplifier
has different quadrature limits. Do not use the phrase "half a photon" without
specifying the measurement and gain regime.

### Energy and physical bookkeeping

Definitions may provide storage and dissipation observables. The compiler
assembles power through oriented electrical/thermal ports and declared external
reservoirs. Explicitly account for pump work, bias/supply power, thermal loss,
and time-varying parameter work where present.

A synthetic SNSPD trigger is not an absorbed optical-energy model. A behavioral
gain block without a supply model is not energy-conserving as a closed system.
These limitations should appear in result metadata, not only in a paper citation.

## 9. Capability and validity checking

Prefer structured capability records over booleans:

```text
realization = constitutive | state_space | delay | sampled_fd | envelope
equation_class = linear | smooth_nonlinear | hybrid
analysis_support:
  transient = supported_index_class + integration/history requirements
  stationary_ac = operating_point/mode requirements
  periodic_hb = smoothness + periodic-state restrictions
  pumped_ac = periodic_linearization + sideband support
  quasiperiodic_hb = frequency-lattice support
validity:
  frequency/bias/temperature/power/geometry range
  parameter bounds and approximation assumptions
  noise representation and normalization
  fit/measurement provenance
```

A circuit's capabilities are composed from its instances **and the selected
backend**, not from the fact that each model has an `ac` field.
Examples of required failures:

- TD requested for a sampled FD-only amplifier with no realization.
- Pumped gain requested from stationary AC.
- Smooth HB requested for a hard-switching hotspot.
- A delay model passed to a backend with no delay/history support.
- A fit used outside its declared sideband band.
- A singular ideal constraint replaced by a tiny resistance without approval.
- An active amplifier passed to a passive thermal-noise law.
- A state omitted during a supposed port-only dynamic reduction.

If an approximation is intentionally selected, record its name, order,
bandwidth, error evidence, and changed capabilities in the compiled artifact.
Never automatically select a lower-fidelity model to make a solver succeed.

## 10. Proposed API boundaries

The following names are **illustrative future APIs**:

```julia
definition = model_definition("superconducting.jpa", version="1")
circuit = Circuit()
amp = instantiate(definition; Ic=..., C=..., coupling=...)
connect!(circuit, amp.signal, readout_network.input)
connect!(circuit, amp.pump, explicit_pump_source.output)

compiled = compile_circuit(circuit)
dc = solve_dc(compiled; initialization=...)
ac = solve_ac(compiled, frequencies; operating_point=dc)
td = solve_transient(compiled, times; sources=..., initial=...)
pump = solve_hb(compiled; sources=..., lattice=PeriodicLattice(fp, H))
gain = solve_pumped_ac(compiled, pump, probe_frequencies; sidebands=...)
```

Do not overload `solve_ac` to silently decide whether a pump is present.
Require an explicit stationary or periodic operating-point type.
Keep existing signatures operational through adapters; existing `LinearCircuit`
and `HBProblem` users should not have to adopt the new DSL immediately.

Use solver-owned workspaces for Jacobians, Fourier buffers, state histories,
factorizations, and event logs. Definitions should be immutable; compiled
artifacts should snapshot numerical parameters and identify the originating
definition/experiment. Parameter sweeps reinstantiate/recompile or use a
documented parameter-update path, not undocumented array mutation.

## 11. Migration plan and release gates

### Phase 0: contracts and baseline

- Freeze the present Fourier, wave, source-sign, initialization, and noise
  conventions in cross-domain tests.
- Inventory current models and mark domain limitations from source.
- Add the registry/schema and provenance/version policy.
- Document which examples are calibrated, illustrative, or imported.

**Gate:** no numerical behavior changes; the existing tests and examples still
run through unchanged public APIs.

### Phase 1: shared linear models

- Introduce ports, parameters, instance composition, and the minimal IR.
- Move R/L/C laws into definitions and adapt existing netlist stamps.
- Expand controlled sources, transformer/gyrator, and real LTI multiports.
- Keep exact linear TD/AC/harmonic paths and existing network adapters.
- Introduce `models/` with a small explicit catalog.

**Gate:** the same RLC circuit reproduces existing AC, HB, ringdown, source
power, load power, and stored-energy tests. Include ideal constraints and
nonreciprocal algebraic multiports, not only scalar impedances.

### Phase 2: smooth nonlinear state/flux models

- Adapt existing current/charge HB devices to the shared law interface.
- Add nonlinear flux and internal continuous-state residuals.
- Add general implicit nonlinear TD and nonlinear DC/AC linearization.
- Add general MNA HB while retaining the small dense nodal path.
- Introduce analytic/AD derivatives, sparsity, scaling, and continuation.

**Gate:** a nonlinear capacitor, nonlinear inductor, and junction resonator
agree across independently refined TD, AC, and HB where their operating
conditions overlap.

### Phase 3: causal RF blocks and classical amplifiers

- Add realization artifact loading and validation.
- Add optional rational fitting, explicit delays/approximations, and
  multiport state-space models.
- Add active LTI and nonlinear behavioral amplifiers with separate noise
  contracts.
- Preserve FD-only measured networks as supported first-class inputs.

**Gate:** held-out FD fits and causal TD checks pass; active gain is preserved;
passive models satisfy their passivity policy; out-of-band behavior is explicit.

### Phase 4: JPA and pump-linearized sidebands

- Add junction/SQUID composites, pump sources, and JPA examples.
- Add arbitrary-offset periodic linearization and signal/idler response.
- Distinguish periodic convergence from dynamical stability.
- Add classical sideband covariance propagation before quantum claims.

**Gate:** gain/phase/idler response from periodic linearization matches a
weak-probe TD experiment, with pump/harmonic/sideband refinement and an
independent reference. Compression requires full nonlinear validation.

### Phase 5: distributed KTWPAs and multi-pump work

- Add parameterized kinetic-inductance ladders and dispersion structures.
- Add sparse/structured HB and scalable continuation.
- Validate spatial refinement, pump depletion, phase matching, and DC-biased
  three-wave versus unbiased four-wave behavior.
- Add quasiperiodic lattices or envelope backends only as separately scoped
  extensions.

**Gate:** converged gain/idler/phase versus cell count and frequency lattice,
plus memory/runtime measurements on representative device sizes.

### Phase 6: hybrids and advanced noise/interchange

- Unify nanowire/hotspot TD states and events without changing physics.
- Consider periodic hybrid methods, quantum-compatible noise, and interchange
  adapters as independent projects with explicit support matrices.

Do not bundle all phases into a directory-renaming refactor. Deliver one
validated vertical slice at a time.

## 12. Validation matrix

The thresholds below are **proposed initial acceptance targets**, not measured
claims about the current or future implementation. Adjust them only with a
documented physical/numerical error budget.

| Test | Required evidence / proposed target |
| --- | --- |
| Dimensions and connections | Reject incompatible units, invalid terminals, unbound parameters, and inconsistent ideal constraints with source locations. |
| Derivatives | Compare generated/analytic Jacobians to independent finite-difference or complex-step checks where valid; initial normalized relative target `1e-6`, with scale-aware absolute tolerances. Never complex-step through nonanalytic guards. |
| Linear cross-domain equivalence | AC versus exact descriptor and linear HB within `1e-10` normalized error for well-conditioned fixtures. |
| TD convergence | Demonstrate the expected order under timestep refinement; settled Fourier coefficients agree with AC/HB within an explicit target, initially `1e-4` relative for selected smooth fixtures. |
| Nonlinear storage | Check `dq/dv` and `d lambda/di`, DC limits, differential versus secant inductance, and appropriate stored-energy derivatives. |
| HB convergence | Scaled residual target initially `1e-8`; verify on a denser independent collocation grid and refine retained harmonics. A small Newton step alone does not pass. |
| Pumped response | Match weak-probe TD gain/phase/idler response; initial targets `0.1 dB` and `1 degree` after refinement, within the declared regime. |
| Stability | Report stationary generalized eigenvalues or periodic Floquet/stability evidence as appropriate; HB convergence alone is insufficient. |
| Circulation | Check orientation, matching, isolation, nonreciprocity, and passive/lossless power accounting; preserve full off-diagonal response. |
| RF realizations | Held-out complex FD errors, stable/proper realization policy, negative-frequency conjugacy, and impulse-response causality. Fit tolerances depend on measurement uncertainty. |
| KTWPA resolution | Refine cells, harmonics/sidebands, and timestep; initial target less than `0.1 dB` change in selected converged gain bands, with phase/idler checks too. |
| Noise | PSD/quantum validity in the declared coordinates; classical equilibrium and known amplifier benchmarks; never use unit-sized absolute tolerances at tiny PSD scales. |
| Invalid requests | All capability failures above raise explicit errors; no automatic fitting, smoothing, clipping of gain, or invented termination. |
| Reproducibility | Model version, parameter snapshot, source data/fit hashes, solver settings, reference planes, and randomness seeds stored with results. |

Compare like experiments: the same physical terminations, pump/bias, reference
planes, output variables, and source amplitude convention. TD/HB agreement
is only meaningful for a stable settled periodic state; explicitly report
nonsettling or multistable cases instead of choosing a convenient time window.

## 13. Decisions that should remain explicit

1. **Dependency policy:** preserve a lightweight executable core, or adopt
   symbolic/SciML packages as mandatory dependencies? Recommended first step:
   optional adapters, with tested Julia-version constraints.
2. **Equation ownership:** use MTK as the supported authoring equation
   representation, while CircuitDynamics owns RF metadata and cross-domain lowering.
   Validate access to original storage/residual expressions before committing
   to arbitrary MTK model import.
3. **First IR subset:** smooth index-1 storage DAEs plus explicit constraints;
   do not promise arbitrary higher-index physical models in the initial compiler.
4. **Authoring trust:** shipped Julia definitions are trusted source;
   an external declarative frontend has a separate parsing/trust boundary.
5. **Delay policy:** support exact delays with a dedicated backend, or require
   named approximations for shared finite-state models.
6. **Initial parametric target:** one pumped JPA plus a small resolved KTWPA
   ladder before large-device or multi-pump scalability claims.
7. **Noise scope:** classical stationary/periodic covariance first; quantum
   normalization and physical realizability as an explicit extension.
8. **Model fidelity:** measured FD, causal fitted, physical constitutive, and
   envelope variants stay separate and named.

The best first deliverable is **not** a comprehensive new language specification.
It is a working shared RLC/nonlinear-inductor/junction vertical slice, an honest
capability checker, and one JPA experiment demonstrating TD, pump HB, and
sideband gain from the same device equations.

## 14. Research comparison and references

### 14.1 What the literature and implementations establish

Research covered public primary documentation, original papers, and public
implementations. The citations below distinguish stable documentation from
development branches; public branch compatibility declarations are not a
resolved/tested dependency environment.

| Approach | Evidence and suitability | Decision for this repository |
| --- | --- | --- |
| **ModelingToolkit-native equations, thin RF layer** | Acausal electrical connectors, symbolic transformations, index reduction, generated functions, events, and stationary linearization exist [1-3]. No general RF HB backend was verified. | Recommended authoring foundation for the supported smooth subset. Keep original storage equations and add project-owned HB/sideband lowerings. |
| **Custom standalone DSL and symbolic IR** | A project can own all semantics, but also inherits parser, derivative, simplification, sparsity, and index-reduction maintenance. | Do not start here. A bespoke language needs demonstrated limitations of the MTK approach, not just a preference for new syntax. |
| **Numerical residual plus optional SciML** | `DAEFunction` accepts a numerical residual, Jacobian, sparse prototype, and derivative products; MTK authoring is not required [3]. | Safe incremental integration boundary for already compiled descriptors, independently of the long-term authoring language. |
| **Modelica** | Acausal composition and flattening yield hybrid DAEs with explicit event semantics [5]. | Strong semantic precedent; implementing a full Modelica compiler is outside scope. |
| **Verilog-A / established circuit simulator** | Xyce demonstrates shared `Q/F` device stamps and an HB loader, but its compiler has documented supported-subset restrictions [6-7]. CedarSim demonstrates Julia-based transient/stationary AC, not verified HB [8-9]. | Useful interchange/reference path. Do not promise arbitrary vendor-model portability. |
| **JosephsonCircuits.jl** | Its inspected development branch shares assembly and flux-domain equations across native TD, HB, unpumped linear response, and pumped sidebands [10]. It explicitly limits TD components and periodic stability analysis. | Closest domain-specific prior art and a valuable independent reference. Evaluate reuse/interop before rebuilding specialized Josephson functionality. |
| **FMI** | Model Exchange exposes hybrid-ODE evaluation and capability-dependent derivatives, not a standard symbolic charge/flux model export [16]. | Future interchange/TD adapter, not the core joint model language or an automatic HB import path. |

The shared `Q/F` model contract is not speculative: Xyce's capacitor and HB
loader implement storage/static separation [7]. JosephsonCircuits offers a
different but equally useful flux-coordinate formulation and explicitly reuses
its circuit assembly for TD [10]. A general CircuitDynamics model layer should retain
both the storage-form path and an explicitly bounded general residual path.

TWPA publications demonstrate why signal/pump/idler truncation and quantum
noise validation need care [11-13]. Vector-fitting documentation explicitly
separates stable rational fitting from passivity enforcement [14]. Quantum
amplification theory requires bath and conjugate-mode channels, not just
deterministic gain [15].

### 14.2 Symbolic compilation is feasible, but has two different meanings

**Selected symbolic expressions:** derive a small circuit's impedance,
transfer function, Jacobian, or parameter dependence. Use linear solves or
selected elimination, not a global symbolic inverse or fully expanded rational
formula for a large TWPA. Nonlinear circuits generally do not have useful
closed-form trajectories.

**Generated numerical simulation:** use symbolic structure to select states,
reduce supported constraints, identify sparse derivatives, and generate an
ODE/DAE kernel. SciML then integrates it numerically. This is the promising
large-circuit path; it does not require obtaining a closed-form circuit solution.

Official MTK tutorials inspected during research use `System`,
`mtkcompile`/`@mtkcompile`, and SciML problem constructors. Its stationary
linearization API includes `linearize`, `linearize_symbolic`,
`linearization_function`, and `LinearizationProblem`. The documented
`linearize` workflow expects an **unsimplified** system [1]. Do not copy
older `ODESystem`/`structural_simplify` examples without pinning and testing
their version-specific APIs.

Maintain distinct views of one model:

```text
Original equation graph + storage/port annotations
  -> numerical K/E descriptor, when linear
  -> unsimplified stationary linearization view
  -> integration-oriented MTK-compiled TD view + reconstruction map
  -> original supported Q/F expressions -> HB Fourier lift
```

Exact structural elimination, tearing, and supported index reduction are
**not the same as adding artificial resistors or smoothing switches**.
Do not reject legitimate symbolic transformations merely because they change
coordinates. Instead, require consistent initialization, preserved source/
storage semantics, explicit input-derivative treatment, and reconstruction of
requested physical outputs. Test each supported transformation against the
original descriptor/residual. No verified evidence in this review establishes
that MTK automatically inserts a fictitious resistance.

Likewise, lack of an MTK-native HB solver does **not** prevent MTK equations
from being the canonical authoring representation. It means CircuitDynamics must
implement and validate the RF/HB lowering, or interoperate with a specialized
backend. Arbitrary simplified TD output is not automatically a valid HB model.

### 14.3 Exact boundary of optional backends

The following contracts are proposals, not present package methods:

| Adapter | Input | Output / responsibility | Explicit exclusion |
| --- | --- | --- | --- |
| **Symbolics view** | Existing linear `K/E`, declared parameters, source/output maps | Symbolic descriptor, selected response/transfer expressions, and symbolic parameter derivatives | No dense global inverse; no universal closed-form nonlinear solve |
| **SciML TD adapter** | Existing supported index-1 descriptor and initialization contract | `ODEProblem` after validated exact reduction, or `DAEProblem` with a residual, consistent initial derivative, and sparse Jacobian metadata | No mass-matrix inverse when singular; no unsupported hybrid/delay model silently accepted |
| **MTK authoring/compiler** | Supported original electrical equations plus RF/storage metadata | Model graph, generated numerical TD kernels, derivative kernels, and preserved physical-variable mapping | No claim that arbitrary MTK components compile to every RF analysis |
| **MTK stationary analysis** | Original/open-input stationary model and explicit bias point | State/descriptor linearization and mapped physical port outputs | No pumped gain from a single instantaneous Jacobian |
| **HB lowering** | Original supported storage/residual expressions and Fourier lattice | Real-coordinate periodic residual/Jacobian for the existing or general HB solver | No automatic event/delay/quasiperiodic support |

Keep the existing descriptor splitting as the validated path for the current
linear subset. An MTK-derived reduction may coexist as an opt-in alternative
after equivalence tests; it does not silently supersede that implementation.
Generation and integration are separate: compile cost, code size, allocations,
and warmed solve cost must be measured separately.

### 14.4 Compatibility and implementation qualification

Public branch manifests inspected during this review declared Julia 1.10
support for ModelingToolkit 11.48.0, ModelingToolkitStandardLibrary 2.29.10,
SciMLBase 3.59.1, OrdinaryDiffEq 7.8.2, DifferentialEquations 8.1.1, and
Symbolics 7.51.0 [1-3]. These are **inspected branch declarations**, not a
claim that they are all registered releases or a mutually compatible tested
environment. Resolve and pin a concrete extension/test environment before
implementing against any API.

Prefer the specific SciML problem/solver packages needed by the adapter over
automatically making the broad DifferentialEquations umbrella mandatory.
Package extensions and optional compiler environments preserve current users'
lightweight runtime. No package was installed as part of the literature review.

Before choosing a wholesale MTK migration, require:

1. symbolic selected-output and generated TD prototypes for an existing RLC;
2. exact ideal-constraint and physical-initialization equivalence;
3. one nonlinear charge/flux law lowered consistently to TD and HB;
4. measured compile/code-size behavior on a modest replicated ladder;
5. explicit reconstructed port/observable mappings after simplification;
6. a resolved dependency matrix compatible with the supported Julia floor.

If these gates expose a major footprint/API/representation trade-off, pause
for a maintainer decision. A narrow optional linear adapter is a separate, lower-risk
deliverable; it must not be presented as completion of the whole joint language.

### 14.5 Executed local feasibility review

A feasibility check used an existing Julia 1.11.1 installation and its
installed Julia 1.11 environment. It made no production source/dependency edits
and installed no packages. This experiment is evidence for a bounded prototype,
not qualification of a shipped backend.

Observed usable versions included ModelingToolkit **11.26.8**, Symbolics
**7.39.0**, SciMLBase **2.155.2**, and OrdinaryDiffEqRosenbrock **1.31.1**.
These differ from the public branch versions in Section 14.4. They were visible
in the existing user environment, not in the package's stdlib-only project.
The available older ModelingToolkitStandardLibrary was incompatible with this
MTK/Symbolics combination; component-connector authoring was not demonstrated.

The prototype used the existing linear compiler's five-unknown series RLC
descriptor, with `R=20 ohm`, `L=1 mH`, `C=1 uF`, a 1 V source, and zero initial
capacitor voltage/inductor current. It derived the selected transfer

```text
Vcap(s)/Vin(s) = 1/(1 + R*C*s + L*C*s^2)
```

and expressed the full descriptor as an MTK system. MTK reduced it to two
integrated states, retaining algebraic voltages/source current as observables.

| Executed result | Observation |
| --- | --- |
| Symbolic capacitor response versus existing AC | Maximum absolute error `4.45e-16 V` over the tested frequency grid |
| MTK/Rodas5P capacitor startup versus analytic RLC | Maximum absolute error `9.57e-12 V` over 1,001 saved samples |
| MTK inductor current versus analytic RLC | Maximum absolute error `2.10e-13 A` |
| Symbolic expression/function first compilation | Approximately `5.06 s` |
| MTK structural compilation | Approximately `26.27 s` |
| Initial ODE problem construction/code generation | Approximately `20.52 s` |
| First stiff solve | Approximately `3.03 s`, successful termination |
| Existing targeted netlist/transient tests | 230 assertions passed |

The selected scalar symbolic FD evaluation was timed, but the comparison
produced fewer outputs than the existing full-state AC solve. It is therefore
**not a fair universal speedup measurement**. The TD accuracy comparison also
used different numerical methods/tolerances; it does not demonstrate a TD
speed advantage.

**Incomplete gates:** the script failed when requesting an eliminated
derivative as an observable. Its corrected full-residual/reconstruction check
and warmed TD benchmark were not completed: a retry stalled during MTK import
for approximately 649 seconds and was stopped. The cause was not established.
Do not describe the corrected script as fully validated.

No local Julia 1.10 execution was available. A transitive compatibility-metadata
audit is not a resolver run or runtime certification, and the existing 1.11
manifest should not be copied into a 1.10 test environment.

**Decision supported by the review:** symbolic selected-output compilation and
generated TD are feasible; preserve optional dependencies and start with
existing validated linear netlists. A production backend still requires full
physical-output/residual verification, explicit source/initialization support,
dependency resolution, and bounded compile/runtime evidence. Pause for a scope/
dependency decision before a mandatory MTK migration or a broad model rewrite.

The user selected the **optional linear backend**. Implement Symbolics views
and a SciML numerical descriptor adapter without imposing MTK or the broad
DifferentialEquations umbrella on existing users. Reuse validated topology/
initialization machinery. Keep MTK model authoring as a follow-up: the successful
MTK export prototype establishes feasibility, not that its heavy symbolic
pipeline is necessary for every already-numerical `K/E` circuit.

#### Delivered optional linear slice

The approved bounded backend is now implemented; see
[usage and limits](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/integrations/) and the
[runnable RLC example](../../examples/experiments/optional_linear_backends.jl).
It provides independent Symbolics and SciMLBase extensions, selected symbolic
source-to-voltage/current expressions, reduced ODE/equivalent DAE problems,
and original physical state/current/energy reconstruction. It reuses the
existing checked index-1 decomposition and initialization.

Final validation resolved a fresh isolated pinned environment on Julia 1.11.1
and passed **243 targeted core assertions plus 240 optional assertions**.
The example's symbolic AC error was `8.88e-16 V`; its full reconstructed
descriptor residual was `1.67e-16`. Thus the full-residual gate left incomplete
by the earlier MTK prototype was completed for the delivered numerical adapter,
not retroactively for that prototype.

The delivered scope supports constant sources, not PULSE/callables/callbacks,
nonlinear TD/HB, MTK component authoring, or arbitrary model imports.
No `models/` reorganization or parametric-amplifier implementation is implied.
Julia 1.10/1.12 execution and the broader version/CI matrix remain untested.
Core runtime dependencies and the root/global manifests remain unchanged;
optional weak dependencies are declared separately.

### 14.6 Bibliography and primary implementation references

**[1] ModelingToolkit.** Official
[overview](https://docs.sciml.ai/ModelingToolkit/stable/),
[model-building API](https://docs.sciml.ai/ModelingToolkit/stable/API/model_building/),
[linearization](https://docs.sciml.ai/ModelingToolkit/stable/basics/Linearization/),
[events](https://docs.sciml.ai/ModelingToolkit/stable/basics/Events/), and
[code generation](https://docs.sciml.ai/ModelingToolkit/stable/API/codegen/).
Related paper: Ma et al., *ModelingToolkit: A Composable Graph Transformation
System for Equation-Based Modeling*, 2021,
[arXiv:2103.05244](https://arxiv.org/abs/2103.05244).

**[2] ModelingToolkitStandardLibrary.** Concrete
[electrical connector implementation](https://github.com/SciML/ModelingToolkitStandardLibrary.jl/blob/main/src/Electrical/utils.jl)
and [ideal electrical components](https://github.com/SciML/ModelingToolkitStandardLibrary.jl/blob/main/src/Electrical/Analog/ideal_components.jl).
These demonstrate flow-current connections and capacitor/inductor equations;
they do not establish general RF HB support.

**[3] SciML.** Official
[DAE problem/function interface](https://docs.sciml.ai/DiffEqDocs/stable/types/dae_types/)
and [DDE/history interface](https://docs.sciml.ai/DiffEqDocs/stable/types/dde_types/).
The DAE step Jacobian combines `R_x + gamma*R_xdot`; numerical residual
authoring does not require MTK.

**[4] SciMLSensitivity.**
[Hybrid differential-equation sensitivities](https://docs.sciml.ai/SciMLSensitivity/stable/examples/hybrid_jump/hybrid_diffeq/).
Compatibility depends on the method and event/equation class.

**[5] Modelica Association.** *Modelica Language Specification 3.6*,
[Appendix B: Modelica DAE representation](https://specification.modelica.org/maint/3.6/modelica-dae-representation.html).
Primary reference for flattened hybrid equations and event iteration.

**[6] Accellera.** *Verilog-AMS Language Reference Manual, 2023 edition*,
released February 2024:
[official downloads](https://accellera.org/downloads/standards/v-ams).
The current PDF was retrieved but not text-parsed in this investigation;
specific compiler-subset claims below rely on readable Sandia documentation.

**[7] Sandia National Laboratories, Xyce.**
[ADMS/Verilog-A guide](https://xyce.sandia.gov/documentation-tutorials/xyce-adms-users-guide/),
[device-model tutorial](https://xyce.sandia.gov/documentation-tutorials/tutorial-adding-a-device-to-xyce/),
[capacitor implementation](https://github.com/Xyce/Xyce/blob/master/src/DeviceModelPKG/OpenModels/N_DEV_Capacitor.C),
and [HB loader](https://github.com/Xyce/Xyce/blob/master/src/LoaderServicesPKG/N_LOA_HBLoader.C).
Primary common-storage/static-stamp and HB precedent; Verilog-A support is
not universal across operators or simulators.

**[8] CedarEDA, CedarSim.jl.**
[Project](https://github.com/CedarEDA/CedarSim.jl),
[custom-device documentation](https://github.com/CedarEDA/CedarSim.jl/blob/main/docs/src/devices.md),
and [AC implementation](https://github.com/CedarEDA/CedarSim.jl/blob/main/src/ac.jl).
Verified public TD/stationary-AC route; no HB backend verified.

**[9] JuliaComputing, DAECompiler.jl.**
[Compiler contract](https://github.com/JuliaComputing/DAECompiler.jl).
Restricted Julia compiler machinery, not an integration solver. Review its
current license and documented standalone/API constraints before adoption.

**[10] Kevin P. O'Brien et al., JosephsonCircuits.jl.**
[Stable manual](https://josephsoncircuits.org/stable/) and
[development manual](https://josephsoncircuits.org/dev/).
Implementation inspected at commit
`0e7bb92f174f82b434e6834dd24fedda407c3f54`:
[component support table](https://github.com/kpobrien/JosephsonCircuits.jl/blob/0e7bb92f174f82b434e6834dd24fedda407c3f54/docs/src/circuits.md),
[shared TD equations](https://github.com/kpobrien/JosephsonCircuits.jl/blob/0e7bb92f174f82b434e6834dd24fedda407c3f54/src/transient/system.jl),
[HB](https://github.com/kpobrien/JosephsonCircuits.jl/blob/0e7bb92f174f82b434e6834dd24fedda407c3f54/docs/src/harmonicbalance.md),
[scattering realizations](https://github.com/kpobrien/JosephsonCircuits.jl/blob/0e7bb92f174f82b434e6834dd24fedda407c3f54/docs/src/scattering.md),
and [stability limitations](https://github.com/kpobrien/JosephsonCircuits.jl/blob/0e7bb92f174f82b434e6834dd24fedda407c3f54/docs/src/stability.md).
Development features were source-inspected, not independently executed or
qualified against the registered release in this research.

**[11] Peng et al.** *X-parameter based design and simulation of Josephson
traveling-wave parametric amplifiers for quantum computing applications*,
IEEE QCE 2022, [arXiv:2211.05328](https://arxiv.org/abs/2211.05328).
Original HB/X-parameter and photon-normalized response/noise treatment.

**[12] Peng et al.** *Floquet-Mode Traveling-Wave Parametric Amplifiers*,
PRX Quantum **3**, 020306 (2022),
[DOI:10.1103/PRXQuantum.3.020306](https://doi.org/10.1103/PRXQuantum.3.020306).
Multimode propagation, distributed baths, and Floquet-mode matching;
not a general device-language compiler.

**[13] Dixon et al.** *Capturing Complex Behavior in Josephson Traveling-Wave
Parametric Amplifiers*, Physical Review Applied **14**, 034058 (2020),
[DOI:10.1103/PhysRevApplied.14.034058](https://doi.org/10.1103/PhysRevApplied.14.034058).
TD/FFT and enlarged coupled-mode comparisons illustrate missing mixing modes.

**[14] SINTEF, Bjorn Gustavsen.**
[Vector fitting](https://www.sintef.no/en/software/vector-fitting/) and
[matrix fitting/passivity toolbox](https://www.sintef.no/en/software/vector-fitting/downloads/mft-nnls/).
Foundational paper: Gustavsen and Semlyen, *Rational approximation of frequency
domain responses by vector fitting*, IEEE Transactions on Power Delivery
**14**(3), 1052-1061 (1999). Developer documentation was read; the foundational
paper is bibliographic context, not claimed fully parsed here.

**[15] Clerk et al.** *Introduction to Quantum Noise, Measurement, and
Amplification*, Reviews of Modern Physics **82**, 1155-1208 (2010),
[arXiv:0810.4729](https://arxiv.org/abs/0810.4729).
Readable full-text preprint was inspected for scattering amplification,
noise limits, and bath-channel requirements.

**[16] Modelica Association.** *FMI 3.0.2 Specification*,
[published specification](https://fmi-standard.org/docs/3.0.2/).
Model Exchange supplies a hybrid-ODE evaluation interface and
capability-dependent derivatives, not standardized symbolic HB equations.

**[17] Eom, Day, LeDuc, and Zmuidzinas.** *A wideband, low-noise
superconducting amplifier with high dynamic range*, Nature Physics **8**,
623-627 (2012),
[DOI:10.1038/nphys2356](https://doi.org/10.1038/nphys2356),
[arXiv:1201.2392](https://arxiv.org/abs/1201.2392).
Original kinetic-inductance TWPA: current-dependent kinetic inductance,
kinetic fraction, four-wave mixing, harmonic suppression, and dispersion
engineering. Readable full-text preprint was inspected.

**[18] Vissers et al.** *Low-noise kinetic inductance traveling-wave
amplifier using three-wave mixing*, Applied Physics Letters **108**,
012601 (2016),
[DOI:10.1063/1.4937922](https://doi.org/10.1063/1.4937922),
[arXiv:1509.09280](https://arxiv.org/abs/1509.09280).
Equations (1)-(2) expand the same nonlinear inductance around DC bias.
The authors report 3WM as well as 4WM; bias does not replace the latter.
Readable full-text preprint was inspected.

**[19] Malnou et al.** *Three-Wave Mixing Kinetic Inductance
Traveling-Wave Amplifier with Near-Quantum-Limited Noise Performance*,
PRX Quantum **2**, 010302 (2021),
[DOI:10.1103/PRXQuantum.2.010302](https://doi.org/10.1103/PRXQuantum.2.010302),
[arXiv:2007.00638](https://arxiv.org/abs/2007.00638).
Section II and Appendix A establish the operative differential-inductance
law, DC-biased quadratic/cubic coefficients, and phase matching. Appendix A
uses a pump/signal/idler harmonic-balance truncation to derive coupled-mode
equations, not an unrestricted circuit-level HB compiler. Readable full-text
preprint was inspected.
