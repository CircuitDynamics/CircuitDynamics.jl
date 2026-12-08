# Superconducting nanowires

```@meta
Description = "Julia API for superconducting nanowires, SNSPDs, nTrons, hotspot dynamics, moving-boundary models, current pulses and energy pulses."
```

Nanowire models, hotspot dynamics and device-level simulations.
See [Superconducting nanowires](../nanowires.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :nanowires
```
