# Optional integrations

```@meta
Description = "Julia API for optional Symbolics and SciML circuit integrations, symbolic responses, SciML problems, circuit states and result types."
```

Symbolics and SciML interfaces; backend methods become available when the
corresponding optional package is loaded. See
[Optional integrations](../integrations.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :extensions
```
