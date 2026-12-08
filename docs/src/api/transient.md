# Transient analyses and events

```@meta
Description = "Julia API for transient circuit simulation, nonlinear initialization, time-domain results and event-device integration hooks."
```

Initialization, time-domain integration, results and event-device hooks.
See [Transient analysis](../transient.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :transient
```
