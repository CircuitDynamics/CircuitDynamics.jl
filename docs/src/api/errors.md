# Errors

```@meta
Description = "CircuitDynamics.jl exception API for circuit solves, nonlinear and harmonic-balance convergence, passivity, reduction, nanowire integration and sweeps."
```

Exceptions raised by circuit solvers, model reduction, network validation,
nanowire integration and parameter sweeps.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :errors
```
