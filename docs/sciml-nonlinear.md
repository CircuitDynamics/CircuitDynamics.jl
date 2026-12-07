# SciML backend for compiled nonlinear circuits

With `using SciMLBase` (and any OrdinaryDiffEq solver package),
`sciml_circuit` accepts a `CompiledNonlinearCircuit` in addition to linear
netlists/circuits:

```julia
using CircuitDynamics, SciMLBase, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF
model = sciml_circuit(c, (0.0, 3e-3); waveforms=Dict("v1" => SinusoidalSource(0.3, 1e3; offset=0.2)))
ode = sciml_problem(model)                 # mass-matrix ODEProblem (default form=:mass_matrix)
sol = solve(ode, Rodas5P(); reltol=1e-9, abstol=1e-12)
dae = sciml_problem(model; form=:dae)      # implicit DAEProblem
sol2 = solve(dae, DFBDF())
res = sciml_state(model, sol)              # SciMLNonlinearResult: time, state, charge
node_voltage(res, "a")
```

Formulation (`SciMLNonlinearCircuit`): the circuit DAE `d q(x)/dt + f(x) = b(t)`
is charge-augmented with the `r` projected charges `y = D q(x)`, where `D`
(`c.differential`) and `A` (`c.algebraic`) are the left range / left null bases
of `dq` used by nonlinear TD. Unknowns `u = [x; y]`:

    0 = A (b(t) − f(x))      0 = y − D q(x)      ẏ = D (b(t) − f(x))

The mass matrix is `Diagonal([zeros(n); ones(r)])`; the analytic Jacobian
`[−A·df 0; −D·dq I; −D·df 0]` is exact (charge Jacobians enter without second
derivatives) and is supplied with a sparse `jac_prototype` built from the
evaluator's `jacobian_prototype`; Rosenbrock methods also get the analytic
time gradient `[A·ḃ; 0; D·ḃ]`. The implicit DAE form uses
`F(u̇, u) = M u̇ − g(u)` with Jacobian `−∂g/∂u + γM` and
`differential_vars = mass .== 1`.

Sources follow nonlinear `solve_transient` (netlist DC/PULSE, or `waveforms`
constants, source laws or callables `law(t)`). The initial state defaults to the
DC operating point with the sources at `t0`; an explicit `initial` must satisfy
the algebraic equations at `t0` (`initial_atol`). State-dependent storage
ranges are unsupported by this adapter (native nonlinear TD initializes storage
loops through ideal sources). Validation (`test/optional/
nonlinear_sciml.jl`): the Jacobian and time gradient match finite differences,
Rodas5P/FBDF/DFBDF agree to <1e-6 and with native adaptive TD to <2e-5 on a
diode–RL circuit, and the charge relation holds along the solution.
