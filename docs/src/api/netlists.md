# Netlists and hierarchy

```@meta
Description = "Julia API for circuit netlists, elements, ports, reusable hierarchical components, flattening and compilation in CircuitDynamics.jl."
```

Construct Julia netlists, reusable components and compiled linear circuits.
See [Defining models](../models.md) for the modeling workflow.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :netlists
```
