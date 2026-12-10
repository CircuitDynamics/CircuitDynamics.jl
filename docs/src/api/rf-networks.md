# RF networks and linear blocks

```@meta
Description = "Julia RF API for S/Z/Y/T network parameters, Touchstone files, network connections, transmission lines, vector fitting and linear circuit blocks."
```

Network data, conversions, interconnections, media and rational models.
See [RF networks](../rf-networks.md).

The network functions are defined in the RFNetworks package (`lib/RFNetworks`)
and re-exported by CircuitDynamics.jl; the linear-block entries are part of
CircuitDynamics.jl.

```@docs
RFNetworks
```

```@autodocs
Modules = [CircuitDynamics, RFNetworks]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :rf
```
