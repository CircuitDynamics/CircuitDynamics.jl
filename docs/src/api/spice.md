# SPICE decks and waveform files

```@meta
Description = "Julia API for parsing, compiling and running SPICE circuit decks, reading and writing waveform files, and extracting analysis measurements."
```

Read, elaborate, execute and export SPICE decks and waveform data.
See [SPICE decks](../spice.md) and the [RC SPICE tutorial](../examples/rc-lowpass.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :spice
```
