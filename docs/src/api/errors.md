# Errors

```@meta
Description = "CircuitDynamics.jl exception API for circuit solves, nonlinear and harmonic-balance convergence, passivity, reduction and sweeps."
```

Exceptions raised by circuit solvers, model reduction, network validation and
parameter sweeps. Nanowire simulations of SuperconductingDevices.jl raise
[`NanowireIntegrationError`](@ref) (see the [SuperconductingDevices API](nanowires.md)).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :errors
```
