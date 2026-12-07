# CircuitDynamics.jl

[![Julia tests](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/ci.yml)
[![Docs](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/itstorque/CircuitDynamics.jl/actions/workflows/docs.yml)
[![Documentation: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://www.itstorque.com/CircuitDynamics.jl/dev/)

![CircuitDynamics.jl logo](assets/logo-wordmark.svg)

!!! warning "Under active development"
    CircuitDynamics.jl (version 0.1, unregistered) and its companion packages
    [`CircuitDynamicsGPU` and `NetlistSchematics`](companions.md) are under active
    development. APIs, file formats and numerical coverage may change.

CircuitDynamics.jl is a native Julia circuit and RF simulator built around one
shared equation form. Circuits from SPICE decks, Julia netlists, a versioned model
catalog or user-written devices are elaborated into a single sparse
modified-nodal DAE

```math
\frac{d\,q(x)}{dt} + f(x) = b(t)
```

where ``q`` is stored charge/flux, ``f`` the static currents and constraints, and
``b`` the independent sources. Every analysis reads that one compiled circuit:

| Analysis | Entry point |
|---|---|
| DC operating point, `.dc` sweeps | [`solve_dc`](@ref) |
| Small-signal AC | [`solve_ac`](@ref) |
| Adaptive transient | [`solve_transient`](@ref) |
| Single- and multi-tone harmonic balance | [`solve_hb`](@ref) |
| Noise and noise figure | [`noise_figure`](@ref) |
| Model-order reduction (PRIMA/SPRIM) | [`reduce_linear`](@ref) |

Because devices are defined once as constitutive equations, not once per
analysis, a model cannot behave differently in transient, AC and harmonic balance.
An RF network layer (S/Z/Y/T parameters, Touchstone, vector fitting) sits on the
same core.

## Citation

If you use CircuitDynamics.jl in research, please cite the software and identify
the commit used. See [How to cite](references.md) for the recommended citation
and instructions for obtaining APA and BibTeX exports.

## Where to go next

- [Architecture](architecture.md): the pipeline from model definitions through the
  IR to the solvers, in detail.
- [Defining models](models.md): SPICE decks, `@device`, the model catalog and
  hierarchy.
- [Analyses](analyses.md): what each solver does and when it fails.
- [Speeding up simulations](optimization.md): the pipeline, the levels of
  optimization from always-on to approximate reduction, and floating-point accuracy.
- [Examples](examples.md): runnable, executed examples.
- [Companion packages](companions.md): GPU execution and schematic drawing.
- [API reference](api.md): every exported name with its docstring.

## Installation

The package is not registered. From a checkout (Julia 1.11 or newer):

```julia
using Pkg
Pkg.develop(path="/path/to/CircuitDynamics.jl")
```

Precompilation takes 1 to 1.5 minutes; afterwards `using CircuitDynamics` takes
about 1.5 s.

## A first simulation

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

## Acknowledgments

CircuitDynamics.jl is an independent implementation inspired by
[scikit-rf](https://github.com/scikit-rf/scikit-rf),
[JosephsonCircuits.jl](https://github.com/kpobrien/JosephsonCircuits.jl) (K. P.
O'Brien) and the nanowire modeling work of the Berggren group, including Torque
Dandachi's thesis on simulating superconducting nanowires. See
[References](references.md) for the full list (some entries are still marked
TODO).
