# Observables and sweeps

```@meta
Description = "Julia API for circuit parameter sweeps, node voltages, branch and device currents, model power, internal states, RF waves and noise observables."
```

Extract physical quantities from results and run parameter sweeps.
See [Analyses](../analyses.md) for the solver workflow.

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :observables
```
