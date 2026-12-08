# Models, devices and assembly

```@meta
Description = "Julia API for circuit model catalogs, @device definitions, constitutive laws, semiconductor devices, nonlinear assemblies and shared DAE compilation."
```

Define constitutive laws, instantiate catalog models and lower assemblies into
the shared circuit DAE. See [Defining models](../models.md) and the
[custom-device example](../examples/custom-device.md).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :models
```
