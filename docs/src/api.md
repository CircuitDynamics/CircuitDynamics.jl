# API reference

```@meta
Description = "Browse the CircuitDynamics.jl Julia API by topic: SPICE, netlists, device models, circuit solvers, RF networks, noise and model-order reduction."
```

The public API is grouped into focused reference pages below. Each entry retains
its full docstring, including all documented overloads. Symbol links point to
their topic page; the headings on this index preserve existing topic backlinks.
For worked usage start with [Getting started](getting-started.md),
[Defining models](models.md) or [Analyses](analyses.md).

```@contents
Pages = ["api.md"]
Depth = 2
```

## SPICE decks and waveform files

Read, elaborate, execute and export SPICE decks and waveform data.
See [SPICE decks](spice.md).

[SPICE decks and waveform files API](api/spice.md).

## Netlists and hierarchy

Construct Julia netlists, reusable components and compiled linear circuits.

[Netlists and hierarchy API](api/netlists.md).

## Models, devices and assembly

Define constitutive laws, instantiate catalog models and lower assemblies into
the shared circuit DAE. See [Defining models](models.md).

[Models, devices and assembly API](api/models.md).

## Source waveforms

Time-dependent source values and their integration breakpoints.

[Source waveforms API](api/source-waveforms.md).

## DC and AC analyses

Operating points and linear or biased small-signal frequency responses.
See [DC](analyses.md#DC) and [AC](analyses.md#AC).

[DC and AC analyses API](api/dc-ac.md).

## Transient analyses and events

Initialization, time-domain integration, results and event-device hooks.
See [Transient analysis](transient.md).

[Transient analyses and events API](api/transient.md).

## Harmonic balance

Periodic steady-state problems, spectra, waveforms and small-signal mixing.
See [Harmonic balance](harmonic-balance.md).

[Harmonic balance API](api/harmonic-balance.md).

## Observables and sweeps

Extract physical quantities from results and run parameter sweeps.

[Observables and sweeps API](api/observables.md).

## Numerical core

Linear solves, nonlinear evaluation, Jacobians and Newton step limiting.
Additional public interfaces not assigned to a topic remain visible here.

[Numerical core API](api/numerical-core.md).

## Reduction and compiled ports

Exact topology simplification, projection, reduced time-domain models and
nonlinear LC sections. See [Model reduction](reduction.md).

[Reduction and compiled ports API](api/reduction.md).

## RF networks and linear blocks

Network data, conversions, interconnections, media and rational models.
See [RF networks](rf-networks.md).

[RF networks and linear blocks API](api/rf-networks.md).

## Noise

Noise models, covariance propagation and spectral integration.
See [Noise analysis](noise.md).

[Noise API](api/noise.md).

## SuperconductingDevices.jl

Josephson junctions, kinetic inductors, nanowire models, hotspot dynamics and
device-level simulations, provided by the SuperconductingDevices.jl package
(`using SuperconductingDevices`). See [SuperconductingDevices.jl](superconducting.md)
and [Superconducting nanowires](nanowires.md).

[SuperconductingDevices API](api/nanowires.md).

## Optional integrations

Symbolics and SciML interfaces; backend methods become available when the
corresponding optional package is loaded. See
[Optional integrations](integrations.md).

[Optional integrations API](api/integrations.md).

## Errors

[Errors API](api/errors.md).
