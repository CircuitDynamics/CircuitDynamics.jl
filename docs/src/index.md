# [CircuitDynamics.jl: Julia circuit simulation and RF analysis](@id CircuitDynamics.jl)

```@meta
Description = "Simulate circuits in Julia with SPICE netlists, DC, AC, transient, harmonic balance, noise analysis, RF networks and model-order reduction."
```

CircuitDynamics.jl is a circuit simulator written in Julia. It runs SPICE
decks, Julia-defined circuits and user-written device models through one sparse
equation form, and provides DC operating points and sweeps, small-signal AC,
adaptive transient (TD), single- and multi-tone harmonic balance (HB) and
noise analysis. An RF layer handles S/Z/Y/T network parameters, Touchstone
files and vector fitting, and model-order reduction (PRIMA/SPRIM and
output-driven pruning) shrinks large circuits.

[![Julia tests](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/ci.yml)
[![Docs](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/CircuitDynamics/CircuitDynamics.jl/actions/workflows/docs.yml)
[![Documentation: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/)

## A first simulation

This executed example computes the AC response of an RC low-pass filter:

```@example index
using CircuitDynamics

run = run_netlist("""RC low-pass
V1 in 0 DC 0 AC 1
R1 in out 1k
C1 out 0 1u
.ac dec 10 10 100k
.end""")
run
```

[Getting started](getting-started.md) installs the package and walks through
SPICE decks and the Julia interface.

![CircuitDynamics.jl logo](assets/logo-wordmark.svg)

!!! warning "Under active development"
    CircuitDynamics.jl is at version 0.1 and is not yet registered in Julia's
    General registry. Its interfaces, file formats and numerical coverage may
    change between releases. The companion packages
    [`CircuitDynamicsGPU`, `NetlistSchematics` and `PortEmbedCertificates`](companions.md)
    are at the same stage. All packages, with their home pages and
    documentation sites, are listed under [Companion packages](companions.md)
    and in the [CircuitDynamics](https://github.com/CircuitDynamics) GitHub
    organization.

## One circuit model, many analyses

Circuits from SPICE decks, Julia netlists, the versioned model catalog or
user-written devices are elaborated into one sparse modified-nodal DAE

```math
\frac{d\,q(x)}{dt} + f(x) = b(t),
```

where ``q`` is the stored charge and flux, ``f`` the static currents and
constraints, and ``b`` the independent sources. Every analysis reads this
compiled circuit, so a device is defined once and used in all of them.

| Analysis | Entry point | Guide |
|---|---|---|
| DC operating point and sweeps | [`solve_dc`](@ref) | [Analyses](analyses.md#DC) |
| Small-signal AC | [`solve_ac`](@ref) | [Analyses](analyses.md#AC) |
| Transient (TD) | [`solve_transient`](@ref) | [Transient analysis](transient.md) |
| Harmonic balance (HB) | [`solve_hb`](@ref) | [Harmonic balance](harmonic-balance.md) |
| Noise and noise figure | [`noise_figure`](@ref) | [Noise analysis](noise.md) |
| Model reduction | [`reduce_linear`](@ref), `optimize=:exact` | [Model reduction](reduction.md) |
| RF networks | [`Network`](@ref), [`vector_fit`](@ref) | [RF networks](rf-networks.md) |

## Documentation

- **[Getting started](getting-started.md)** and the
  **[tutorials](examples.md)**: installation and executed examples.
- **Analyses**: [overview](analyses.md), [transient](transient.md),
  [harmonic balance](harmonic-balance.md), [noise](noise.md),
  [RF networks](rf-networks.md) and [model reduction](reduction.md).
- **Defining models**: [overview](models.md), [architecture](architecture.md),
  [SPICE decks](spice.md), [Julia netlists](netlists.md),
  [devices](devices.md), the [model catalog](catalog.md) and
  [optional integrations](integrations.md).
- **SuperconductingDevices.jl**: [overview](superconducting.md) (Josephson
  junction, kinetic inductor; installation and migration) and
  [superconducting nanowires](nanowires.md).
- **Performance**: [measurements](performance.md),
  [comparison with LTspice](benchmarks.md) and
  [speeding up simulations](optimization.md).
- **[API reference](api.md)**: every exported name with its docstring.
- **[References](references.md)**: how to cite the package and the work it
  builds on.

## Citation

If you use CircuitDynamics.jl in research, please cite the software and
identify the commit used. See [How to cite](references.md#How-to-cite).

## Acknowledgments

CircuitDynamics.jl is an independent implementation that builds on ideas from
[scikit-rf](https://github.com/scikit-rf/scikit-rf),
[JosephsonCircuits.jl](https://github.com/kpobrien/JosephsonCircuits.jl) (K. P.
O'Brien) and the superconducting-nanowire modeling work of the Berggren group
at MIT, including T. El Dandachi's thesis on simulating superconducting
nanowire circuits. See [References](references.md) for the full list.
