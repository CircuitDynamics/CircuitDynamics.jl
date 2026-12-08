# Noise

```@meta
Description = "Julia API for circuit and RF noise models, covariance propagation, output spectral density, noise factor, noise figure and spectral integration."
```

Noise models, covariance propagation and spectral integration.
See [Noise analysis](../noise.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :noise
```
