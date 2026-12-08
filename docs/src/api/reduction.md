# Reduction and compiled ports

```@meta
Description = "Julia API for circuit topology simplification, PRIMA/SPRIM model-order reduction, compiled port networks, reduced time-domain models and LC sections."
```

Exact topology simplification, projection, reduced time-domain models and
nonlinear LC sections. See [Model reduction](../reduction.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :reduction
```
