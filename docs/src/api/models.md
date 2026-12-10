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

## Model package API

Public, unexported functions for packages that define models outside
CircuitDynamics.jl (see [Writing a model package](../superconducting.md#Writing-a-model-package)):
parameter validation, declared parameter tables and the extension points that
analyses consult instead of naming particular models. Package catalogs are
registered with [`register_catalog_model!`](@ref).

```@docs
CircuitDynamics.check_real
CircuitDynamics.check_integer
CircuitDynamics.declared_values
CircuitDynamics.parameter_table
CircuitDynamics.primal_value
CircuitDynamics.hb_backend_descriptor
CircuitDynamics.lc_section_descriptor
CircuitDynamics.solve_inductor_attachments
```
