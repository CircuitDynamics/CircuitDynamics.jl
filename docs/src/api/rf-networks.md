# RF networks and linear blocks

```@meta
Description = "Julia RF API for S/Z/Y/T network parameters, Touchstone files, network connections, transmission lines, vector fitting and linear circuit blocks."
```

Network data, conversions, interconnections, media and rational models.
See [RF networks](../rf-networks.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :rf
```
