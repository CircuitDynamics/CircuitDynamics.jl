# Harmonic balance

```@meta
Description = "Julia API for single- and multi-tone harmonic-balance circuit solvers, mixing products, periodic waveforms, spectra and small-signal responses."
```

Periodic steady-state problems, spectra, waveforms and small-signal mixing.
See [Harmonic balance](../harmonic-balance.md) and the
[pumped-diode example](../examples/diode-harmonic-balance.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :hb
```
