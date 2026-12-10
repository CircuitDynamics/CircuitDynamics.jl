# SuperconductingDevices.jl

Superconducting device models for
[CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl):

- `JosephsonJunction`: RCSJ junction with a physical radian phase coordinate
  (`REDUCED_FLUX_QUANTUM`), for DC, AC, transient and librating harmonic balance,
  including the JosephsonCircuits HB backend;
- `KineticInductor`: cubic kinetic flux law with separate geometric and kinetic
  inductance, also usable as a nonlinear LC-section inductor;
- lumped electrothermal nanowires: `Nanowire`, `SNSPD`, `NTron`, `GalvanicNTron`,
  `EnergyPulse`, `CurrentPulse`, `simulate_snspd`, `simulate_ntron`,
  `NanowireTrace`, `nanowire_impedance`, `nanowire_network`;
- moving-boundary hotspots in netlists: `HotspotModel`, `HotspotAttachment`,
  `HotspotEvent`, `hotspot_resistance`, and the `MovingBoundaryNanowire`
  source equations.

The package lives in the CircuitDynamics.jl repository (`lib/SuperconductingDevices`)
and is written only against the public CircuitDynamics model API
(`BranchConstitutive`, `TerminalDevice`, the event-device interface and package
catalogs). It doubles as the reference example of an external model library.

Source: `lib/SuperconductingDevices` in [CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl); home page: [CircuitDynamics/SuperconductingDevices.jl](https://github.com/CircuitDynamics/SuperconductingDevices.jl); docs: [circuitdynamics.github.io/SuperconductingDevices.jl](https://circuitdynamics.github.io/SuperconductingDevices.jl/).

## Installation

Julia 1.11 or newer is required. The packages are not yet registered, and Pkg
does not follow a dependency's `[sources]` when a package is added by URL, so
add them in dependency order (RFNetworks, CircuitDynamics, then this package):

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/SuperconductingDevices")
```

In a checkout, `julia --project=lib/SuperconductingDevices` uses the package
directly: its `Project.toml` resolves CircuitDynamics to the same checkout
through `[sources]` (`Pkg.develop(path="lib/SuperconductingDevices")` adds it
to another environment).

## Usage

```julia
using CircuitDynamics, SuperconductingDevices

# Catalog models (also available to SPICE decks: `X1 a 0 nonlinear.josephson_rcsj`).
registry = load_model_catalog()
jj = instantiate_model(registry, "nonlinear.josephson_rcsj", "xjj";
    parameters=Dict("critical_current" => 2e-6), ports=Dict("branch" => ("a", "0")))
circuit = compile_models(ModelAssembly(registry, parse_netlist("I1 0 a DC 1u"); instances=[jj]))
op = solve_dc(circuit)

# Lumped SNSPD with a deposited photon pulse.
wire = Nanowire(; inductance=80e-9, heat_capacity=2e-18, thermal_conductance=2e-9,
    bath_temperature=2, critical_temperature=8, critical_current=25e-6, normal_resistance=1000)
trace = simulate_snspd(SNSPD(wire; bias_current=22.6e-6), range(0, 30e-9; length=301);
    photons=[EnergyPulse(2e-9, 5e-12, 1.28e-19)])
```

## Catalog registration

Loading the package registers its catalog (`:superconducting`, with the models
`nonlinear.josephson_rcsj` and `nonlinear.kinetic_inductor`) through
`CircuitDynamics.register_catalog_model!` in the module's `__init__`. The models
then appear in `load_model_catalog()`, `load_nonlinear_catalog()`, the default
registry of `run_netlist`/`spice_compile`, and `BUILTIN_MODEL_FACTORIES`. The
checked-in [`models/catalog.toml`](models/catalog.toml) is generated with
`write_model_catalog(path, :superconducting)`; a test keeps it in sync.

## CircuitDynamics extension points used

- `CircuitDynamics.hb_backend_descriptor`: backend-neutral RCSJ description;
- `CircuitDynamics.lc_section_descriptor`: kinetic flux law for nonlinear LC sections;
- `CircuitDynamics.solve_inductor_attachments`: hotspot attachments behind
  `solve_transient(circuit, times; nanowires)`;
- `AbstractTransientEvent`: supertype of `HotspotEvent`;
- the event-device interface (`event_count`, `event_guards!`, `event_apply!`, …)
  for the hotspot and nanowire terminal devices.

## Documentation

The models are documented in the
[CircuitDynamics.jl manual](https://circuitdynamics.github.io/CircuitDynamics.jl/),
section "SuperconductingDevices.jl"; the
[SuperconductingDevices.jl site](https://circuitdynamics.github.io/SuperconductingDevices.jl/)
is a short overview that links to it.

## License

BSD 3-Clause (see [LICENSE](LICENSE)); attribution notices are in [NOTICE](NOTICE).
