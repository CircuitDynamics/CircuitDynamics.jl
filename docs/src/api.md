# API reference

The public API is grouped by topic below. Each entry retains its full docstring,
including all documented overloads, and existing API links are unchanged.
Start with [Defining models](models.md) or [Analyses](analyses.md) for worked usage;
the hand-written overview with links to repository guides is in `docs/api.md`.

```@contents
Pages = ["api.md"]
Depth = 2
```

## SPICE decks and waveform files

Read, elaborate, execute and export SPICE decks and waveform data.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :spice
```

## Netlists and hierarchy

Construct Julia netlists, reusable components and compiled linear circuits.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :netlists
```

## Models, devices and assembly

Define constitutive laws, instantiate catalog models and lower assemblies into
the shared circuit DAE. See [Defining models](models.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :models
```

## Source waveforms

Time-dependent source values and their integration breakpoints.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :sources
```

## DC and AC analyses

Operating points and linear or biased small-signal frequency responses.
See [DC](analyses.md#DC) and [AC](analyses.md#AC).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :dc_ac
```

## Transient analyses and events

Initialization, time-domain integration, results and event-device hooks.
See [Transient](analyses.md#Transient).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :transient
```

## Harmonic balance

Periodic steady-state problems, spectra, waveforms and small-signal mixing.
See [Harmonic balance](analyses.md#Harmonic-balance).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :hb
```

## Observables and sweeps

Extract physical quantities from results and run parameter sweeps.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :observables
```

## Numerical core

Linear solves, nonlinear evaluation, Jacobians and Newton step limiting.
Additional public interfaces not assigned to a topic remain visible here.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :core
```

## Reduction and compiled ports

Exact topology simplification, projection, reduced time-domain models and
nonlinear LC sections. See [Reduction](analyses.md#Reduction).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :reduction
```

## RF networks and linear blocks

Network data, conversions, interconnections, media and rational models.
See [RF networks](analyses.md#RF-networks).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :rf
```

## Noise

Noise models, covariance propagation and spectral integration.
See [Noise](analyses.md#Noise).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :noise
```

## Superconducting nanowires

Nanowire models, hotspot dynamics and device-level simulations.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :nanowires
```

## Optional integrations

Symbolics and SciML interfaces; backend methods become available when the
corresponding optional package is loaded.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :extensions
```

## Errors

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :errors
```
