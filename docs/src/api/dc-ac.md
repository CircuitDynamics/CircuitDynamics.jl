# DC and AC analyses

```@meta
Description = "Julia API for DC circuit operating points, linear AC frequency responses, biased small-signal analyses and their result types."
```

Operating points and linear or biased small-signal frequency responses.
See [DC](../analyses.md#DC) and [AC](../analyses.md#AC).

```@autodocs
Modules = [CircuitDynamics]
Order = [:macro, :type, :function, :constant]
Private = false
Filter = object -> api_reference_group(object) == :dc_ac
```
