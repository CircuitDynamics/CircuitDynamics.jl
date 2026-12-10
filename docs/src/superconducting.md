# SuperconductingDevices.jl

```@meta
Description = "SuperconductingDevices.jl: Josephson junction (RCSJ), kinetic inductor, SNSPD, nTron and hotspot models for CircuitDynamics.jl, and the model-package API they are written against."
```

SuperconductingDevices.jl provides the superconducting device models of
CircuitDynamics.jl as a separate package in the same repository
(`lib/SuperconductingDevices`). It depends on CircuitDynamics.jl and uses only
its public model API, so it is also the reference example of an external model
library. Source: `lib/SuperconductingDevices` in CircuitDynamics.jl; home page:
[CircuitDynamics/SuperconductingDevices.jl](https://github.com/CircuitDynamics/SuperconductingDevices.jl);
documentation site: [circuitdynamics.github.io/SuperconductingDevices.jl](https://circuitdynamics.github.io/SuperconductingDevices.jl/).
The full API is documented in this manual.

| Model | Entry points |
|---|---|
| RCSJ Josephson junction | [`JosephsonJunction`](@ref), [`REDUCED_FLUX_QUANTUM`](@ref), catalog model `nonlinear.josephson_rcsj` |
| Kinetic inductor | [`KineticInductor`](@ref), catalog model `nonlinear.kinetic_inductor`, nonlinear LC sections ([`compile_lc_section`](@ref)) |
| Lumped electrothermal nanowires | [`Nanowire`](@ref), [`SNSPD`](@ref), [`NTron`](@ref), [`GalvanicNTron`](@ref), [`simulate_snspd`](@ref), [`simulate_ntron`](@ref) |
| Hotspots in netlists | [`HotspotModel`](@ref), [`HotspotAttachment`](@ref), `solve_transient(...; nanowires=...)`, [`hotspot_resistance`](@ref) |
| Moving-boundary equations | [`MovingBoundaryNanowire`](@ref), [`moving_boundary_rate`](@ref), [`moving_boundary_transition`](@ref) |

The physics and usage of the junction and the kinetic inductor are described in
the [model catalog](catalog.md), and the nanowire models in
[Superconducting nanowires](nanowires.md). The complete list of functions and
types is in the [SuperconductingDevices API](api/nanowires.md).

## Installation

The package requires Julia 1.11 or newer. The packages are not yet
registered, and Pkg does not follow a dependency's `[sources]` when a package is
added by URL, so add them in dependency order: RFNetworks.jl and
CircuitDynamics.jl first, then SuperconductingDevices.jl from the
`lib/SuperconductingDevices` directory of the same repository:

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/SuperconductingDevices")
```

Adding SuperconductingDevices.jl alone by URL fails to resolve the
unregistered CircuitDynamics.jl. To install a branch or a local clone, pass
`rev="<branch>"` to both calls, or a `file://` URL or path as `url`.

In a checkout of the repository, `julia --project=lib/SuperconductingDevices`
uses the package directly: the `[sources]` section of its `Project.toml`
resolves CircuitDynamics.jl to the same checkout.
`Pkg.develop(path="lib/SuperconductingDevices")` adds it to another environment
(and also develops the checkout's CircuitDynamics.jl).

## Migration from earlier versions

Earlier versions of CircuitDynamics.jl exported these models directly. They
now require `using SuperconductingDevices`:

- `JosephsonJunction`, `REDUCED_FLUX_QUANTUM`, `KineticInductor`;
- `Nanowire`, `SNSPD`, `NTron`, `GalvanicNTron`, `EnergyPulse`, `CurrentPulse`,
  `NanowireTrace`, `NanowireIntegrationError`, `simulate_snspd`,
  `simulate_ntron`, `critical_current`, `nanowire_resistance`,
  `nanowire_impedance`, `nanowire_network`, `pulse_energy`;
- `HotspotModel`, `HotspotAttachment`, `HotspotEvent`, `hotspot_parameters`,
  `hotspot_rate`, `hotspot_resistance`, and `MovingBoundaryNanowire`,
  `MovingBoundaryState`, `moving_boundary_scales`, `moving_boundary_rate`,
  `moving_boundary_derivative`, `moving_boundary_transition`,
  `moving_boundary_correct`.

Code that used them needs one extra line:

```julia
using CircuitDynamics
using SuperconductingDevices
```

The catalog IDs (`nonlinear.josephson_rcsj`, `nonlinear.kinetic_inductor`),
their trusted definitions (`rcsj`, `kinetic_inductor`), parameter names and
numerical results are unchanged. Without the package these IDs are not in
[`load_model_catalog`](@ref)`()`, and a SPICE deck, [`instantiate_model`](@ref)
call or TOML catalog that refers to them fails with an `ArgumentError` that
names SuperconductingDevices.jl; `solve_transient(...; nanowires=...)` does
the same. `TransientResult.events` is now a `Vector{AbstractTransientEvent}`
(the records are still `HotspotEvent`s), and the internal
`CircuitDynamics._hb_model_descriptor` is replaced by the public
[`CircuitDynamics.hb_backend_descriptor`](@ref).

## Catalog models

Loading the package registers its catalog, `:superconducting`, with
[`register_catalog_model!`](@ref) from the module's `__init__` (registrations
made while a package precompiles are not saved, so registration happens at
load time). From then on the two models are part of
[`load_model_catalog`](@ref)`()`, [`load_nonlinear_catalog`](@ref)`()`, the
default registry of [`run_netlist`](@ref) and [`spice_compile`](@ref), and
`BUILTIN_MODEL_FACTORIES`:

```julia
using CircuitDynamics, SuperconductingDevices

run_netlist("""junction
I1 0 a DC 0.3u
X1 a 0 nonlinear.josephson_rcsj critical_current=1u
.op
.end
""")
```

The package's checked-in `models/catalog.toml` is generated with
[`write_model_catalog`](@ref)`(path, :superconducting)` and kept in sync by a
test, like the catalogs of CircuitDynamics.jl. A registry built from it with
`load_model_catalog(path)` resolves the same trusted definitions.

## Writing a model package

SuperconductingDevices.jl uses the public CircuitDynamics model API and is a
template for other model libraries:

- **Constitutive models** are [`BranchConstitutive`](@ref) values built from
  [`ConstitutiveQuantity`](@ref) coordinates (the junction phase is a `:phase`
  coordinate with `validity=:librating_phase`, which enables the generic
  stationary and harmonic-balance phase checks). Parameters are declared once
  in a table read by [`CircuitDynamics.declared_values`](@ref) in the
  constructor and by [`CircuitDynamics.parameter_table`](@ref) in the catalog
  entry; scalar options use [`CircuitDynamics.check_real`](@ref).
- **Devices with internal states and events** are [`TerminalDevice`](@ref)s
  whose kernels implement the event-device interface ([`event_count`](@ref),
  [`event_guards!`](@ref), [`event_apply!`](@ref), …). Kernels evaluated with
  dual numbers branch on [`CircuitDynamics.primal_value`](@ref).
- **Catalog entries** are registered with [`register_catalog_model!`](@ref) in
  the package's `__init__`.
- **Extension points** let analyses use package models without naming them:
  [`CircuitDynamics.hb_backend_descriptor`](@ref) (backend-neutral description
  for external HB backends), [`CircuitDynamics.lc_section_descriptor`](@ref)
  (flux law of a nonlinear LC-section inductor) and
  [`CircuitDynamics.solve_inductor_attachments`](@ref) (event devices attached
  to netlist inductors through `solve_transient(...; nanowires)`), whose
  results list [`AbstractTransientEvent`](@ref) records.

The hotspot attachment builds its `TransientResult` with the energy bookkeeping
of the linear transient engine, the one place where the package uses
CircuitDynamics internals (`_transient_branches`, `_branch_terms`,
`_transient_power`, `_transient_energy`, `_reports_current`).

## Tests

The package has its own test suite (`lib/SuperconductingDevices/test`):

```sh
julia --project=lib/SuperconductingDevices -e 'using Pkg; Pkg.test()'
```

The CircuitDynamics.jl test suite loads the package as a test-only dependency,
so harmonic-balance, reduced-unknown, nonlinear-section and transient-event
regression tests that use Josephson junctions, kinetic inductors and nanowires
keep running in the core suite.
