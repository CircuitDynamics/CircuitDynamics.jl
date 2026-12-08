# Optional integrations

```@meta
Description = "Optional Julia integrations: Symbolics transfer functions, SciML ODE/DAE transient solutions and a JosephsonCircuits harmonic-balance backend."
```

Three package extensions connect CircuitDynamics.jl to other Julia packages.
They load automatically when the corresponding package is loaded; the core
package does not depend on them.

| Load | Extension | Provides |
|---|---|---|
| `using Symbolics` | `CircuitDynamicsSymbolicsExt` | symbolic descriptors and selected transfer functions of linear netlists |
| `using SciMLBase` | `CircuitDynamicsSciMLBaseExt` | `ODEProblem` and `DAEProblem` formulations of linear netlists and compiled nonlinear circuits |
| `using JosephsonCircuits` | `CircuitDynamicsJosephsonCircuitsExt` | automatic lowering of supported single-tone HB problems to the optional JosephsonCircuits solver |

The [JosephsonCircuits HB backend](josephson-backend.md) uses a separately
pinned upstream revision and an isolated test environment. Follow that guide
for installation; the following instructions cover Symbolics and SciML.

Install the optional packages in a separate environment, together with a
development copy of CircuitDynamics.jl:

```julia
using Pkg
Pkg.develop(path="/path/to/CircuitDynamics.jl")
Pkg.add(["Symbolics", "SciMLBase", "OrdinaryDiffEqRosenbrock", "OrdinaryDiffEqBDF"])
```

The extensions are tested with Symbolics 7.39, SciMLBase 2.155,
OrdinaryDiffEqRosenbrock 1.31 and OrdinaryDiffEqBDF 1.26 on Julia 1.11 (the
`test/optional` environment of the repository).

## Symbolic transfer functions

```julia
using CircuitDynamics, Symbolics

netlist = parse_netlist("""
V1 input 0 DC 1 AC 1
R1 input middle 20
L1 middle cap 1m
C1 cap 0 1u
""")
@variables R L C s
model = symbolic_circuit(netlist; parameters=Dict("R1" => R, "L1" => L, "C1" => C))
response = symbolic_response(model;
    outputs=[(:voltage, "cap"), (:current, "l1")], inputs=["v1"], s=s)
response.expressions                       # output × input transfer expressions
transfer = evaluate_symbolic(response, Frequency(0, 10, 101; unit=:kHz))
changed = evaluate_symbolic(response, Frequency(0, 10, 101; unit=:kHz);
    parameters=Dict("R1" => 25.0))
```

[`symbolic_circuit`](@ref) maps selected R, L and C elements to symbolic
variables (one variable per element; unmapped elements keep their values) and
exposes the symbolic `K`, `E` and `B` matrices. [`symbolic_response`](@ref)
computes transfer functions from unit source excitations to the requested
outputs, `(:voltage, node[, node2])` or `(:current, element)`. For this circuit
the capacitor-voltage transfer is equivalent to ``1/(1 + RCs + LCs^2)``.
[`evaluate_symbolic`](@ref) returns `output × input × frequency` for a
frequency grid (``s = j 2\pi f``), or `output × input` at a Laplace value.

Responses are computed by bounded Gaussian elimination of the selected
columns, not a global symbolic inverse. The bounds `max_unknowns=12`,
`max_operations=10_000` and `max_expression_chars=50_000` limit the work;
exceeding them raises an error. `response.pivot_conditions` lists the
nonzero-pivot assumptions of the elimination. For large circuits use the
numerical AC solver.

## SciML transient problems

[`sciml_circuit`](@ref) builds a SciML model from a linear netlist or circuit,
or from a compiled nonlinear circuit; [`sciml_problem`](@ref) returns an
`ODEProblem` (`form=:ode`, linear; `form=:mass_matrix`, nonlinear) or a
`DAEProblem` (`form=:dae`); [`sciml_state`](@ref) reconstructs physical
quantities from a solution:

```julia
using CircuitDynamics, SciMLBase, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF

model = sciml_circuit(netlist, (0.0, 1e-3); initial=Dict("c1" => 0.0, "l1" => 0.0))
solution = solve(sciml_problem(model), Rodas5P();
    saveat=range(0, 1e-3; length=201), reltol=1e-10, abstol=1e-12)
physical = sciml_state(model, solution)
node_voltage(physical, "cap"); branch_current(physical, "l1")

dae = sciml_problem(model; form=:dae)
solution = solve(dae, DFBDF(); saveat=range(0, 1e-3; length=201))
```

**Linear circuits.** The ODE form is ``\dot z = A z + b`` in reduced storage
coordinates obtained from the checked index-1 decomposition; the singular MNA
mass matrix is never inverted and no elements are added. `solution.u` holds
reduced coordinates; always use `sciml_state` for node voltages, branch
currents, derivatives and stored energy. Sources default to their DC values
(`sources=Dict(...)` overrides them with constants); `initial=nothing` starts
from equilibrium, and an `initial` dictionary sets capacitor voltages and
inductor currents (omitted ones are zero). Purely algebraic circuits require
`form=:dae`.

**Nonlinear circuits.** For a compiled circuit the DAE
``d\,q(x)/dt + f(x) = b(t)`` is augmented with the projected charges
``y = D\,q(x)``:

```math
0 = A\,(b(t) - f(x)), \qquad 0 = y - D\,q(x), \qquad \dot y = D\,(b(t) - f(x)),
```

where ``D`` and ``A`` are the left range and left null-space bases of
``\partial q/\partial x`` used by the native transient engine. The mass-matrix
form has `Diagonal([zeros(n); ones(r)])` and an exact sparse analytic
Jacobian; Rosenbrock methods also receive the analytic time gradient.

```julia
model = sciml_circuit(c, (0.0, 3e-3);
    waveforms=Dict("v1" => SinusoidalSource(0.3, 1e3; offset=0.2)))
sol = solve(sciml_problem(model), Rodas5P(); reltol=1e-9, abstol=1e-12)
node_voltage(sciml_state(model, sol), "a")
```

Sources follow [`solve_transient`](@ref) (netlist DC and PULSE, or `waveforms`
constants, source laws and callables). The initial state defaults to the DC
operating point at the start time; an explicit `initial` must satisfy the
algebraic equations. State-dependent storage ranges are not supported by
this adapter. In the tests, Rodas5P, FBDF and DFBDF agree to better than 10⁻⁶
and with the native adaptive engine to 2·10⁻⁵ on a diode–RL circuit.
