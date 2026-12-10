# Numerical core

```@meta
Description = "CircuitDynamics.jl numerical core API: linear solves, nonlinear circuit evaluation, Jacobians, Newton step limiting and additional public interfaces."
```

Linear solves, nonlinear evaluation, Jacobians and Newton step limiting.
Additional public interfaces not assigned to a topic remain visible here.
See [Architecture](../architecture.md) for the shared circuit representation.

```@autodocs
Modules = [CircuitDynamics, RFNetworks]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :core
```
