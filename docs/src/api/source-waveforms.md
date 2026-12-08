# Source waveforms

```@meta
Description = "Julia API for sinusoidal, pulse, piecewise-linear, exponential and frequency-modulated circuit sources, source values and integration breakpoints."
```

Time-dependent source values and their integration breakpoints.
See [Transient analysis](../transient.md#Sources,-breakpoints-and-initial-conditions).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :sources
```
