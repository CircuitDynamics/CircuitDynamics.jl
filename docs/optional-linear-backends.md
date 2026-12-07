# Optional symbolic and SciML linear backends

These backends compile the **existing linear R/L/C/V/I netlists**, not a new
model language. They preserve the same topology and source signs used by the
[native MNA compiler](netlists.md). The numerical core still requires only
Julia standard libraries.

- `using Symbolics` activates `CircuitDynamicsSymbolicsExt`: symbolic descriptors and
  bounded selected transfer expressions.
- `using SciMLBase` activates `CircuitDynamicsSciMLBaseExt`: reduced ODE or equivalent
  DAE problems, with reconstruction of original physical variables.
- ModelingToolkit and the DifferentialEquations umbrella are **not required**.
  A restricted MTK authoring frontend remains a
  [separate architecture proposal](model-language-architecture.md).

## Environment setup

Use a separate project rather than adding optional packages to the core
environment. The locally validated package versions were Symbolics 7.39.0,
SciMLBase 2.155.2, OrdinaryDiffEqRosenbrock 1.31.1, and OrdinaryDiffEqBDF 1.26.0
on Julia 1.11.1. The package declares Julia 1.10+ support; the optional backend
has not been executed locally on Julia 1.10 or 1.12.

An example setup command, replacing the paths with your own:

```sh
julia --project=/path/to/rf-optional-env -e '
using Pkg
Pkg.develop(path="/path/to/CircuitDynamics.jl")
Pkg.add([
    PackageSpec(name="Symbolics", version="7.39.0"),
    PackageSpec(name="SciMLBase", version="2.155.2"),
    PackageSpec(name="OrdinaryDiffEqRosenbrock", version="1.31.1"),
    PackageSpec(name="OrdinaryDiffEqBDF", version="1.26.0"),
])
'
```

Only install the packages you need. SciML TD works without Symbolics; symbolic
AC expressions work without a TD solver. Core calls made before loading the
required optional dependency raise an explicit error with setup instructions.
Do not copy a Julia 1.11 manifest into a different Julia-version environment.

Run the [end-to-end example](../examples/experiments/optional_linear_backends.jl):

```sh
julia --project=/path/to/rf-optional-env examples/experiments/optional_linear_backends.jl
```

## Symbolic descriptors and selected responses

```julia
using CircuitDynamics, Symbolics

netlist = parse_netlist("""
V1 input 0 DC 1 AC 1
R1 input middle 20
L1 middle cap 1m
C1 cap 0 1u
""")

@variables R L C s
model = symbolic_circuit(netlist;
    parameters=Dict("R1" => R, "L1" => L, "C1" => C))

response = symbolic_response(model;
    outputs=[(:voltage, "cap"), (:current, "l1")],
    inputs=["v1"], s=s)

response.expressions       # output x input transfer expressions
model.K, model.E, model.B  # E*dx/dt + K*x = B*u
model.source_names        # B column order

frequency = Frequency(0, 10, 101; unit=:kHz)
transfer = evaluate_symbolic(response, frequency)
changed = evaluate_symbolic(response, frequency;
    parameters=Dict("R1" => 25.0))
```

Each mapped R/L/C element must have its own scalar symbolic variable. Unmapped
elements keep their original numerical values. Parameter defaults and overrides
are positive finite real values in the element's SI units. Overrides use element
names, not symbolic variable names.

Outputs are:

- `(:voltage, positive)` or `(:voltage, positive, negative)`;
- `(:current, element_name)`, for any supported R/L/C/V/I element.

Each input column is a **unit independent-source excitation**. The expression
does not include the source's DC or AC magnitude. Voltage-source inputs are
volts; current-source inputs are amperes. Thus voltage/current transfer units
depend on the selected input and output.

For this circuit, the capacitor-voltage transfer is equivalent to
`1/(1 + R*C*s + L*C*s^2)`. The implementation obtains it from generic topology
stamps and elimination, not a handwritten RLC special case.

`evaluate_symbolic(response, frequency)` returns
`output x input x frequency`, substituting `s = j*2*pi*frequency_hz`.
`evaluate_symbolic(response, laplace_number)` instead returns
`output x input` at a finite **Laplace value**, not a scalar frequency in Hz.

### Symbolic bounds and assumptions

Selected excitation columns are solved by bounded Gaussian elimination, not a
global symbolic inverse. Defaults are:

```julia
symbolic_response(model; outputs=...,
    max_unknowns=12,
    max_operations=10_000,
    max_expression_chars=50_000)
```

These are explicit expression-size/work bounds, not a wall-clock guarantee.
Symbolic simplification and code generation can still be expensive. Exceeding
a bound raises an error; no numerical fallback silently replaces the requested
expression.

`response.pivot_conditions` records nonzero elimination assumptions. Numerical
evaluation checks the complete descriptor for singularity and rejects nonfinite
expressions or invalid parameters. That factorization is a validity check, not
a replacement response solve. A special parameter/frequency point can violate
an elimination condition even when another symbolic pivoting scheme could work.

For large circuits, use native numerical AC or `solve_harmonics` instead of
forcing enormous closed-form expressions.

## SciML TD: ODE or DAE from the same descriptor

```julia
using CircuitDynamics, SciMLBase, OrdinaryDiffEqRosenbrock

model = sciml_circuit(netlist, (0.0, 1e-3);
    initial=Dict("c1" => 0.0, "l1" => 0.0))
problem = sciml_problem(model)  # form=:ode
solution = solve(problem, Rodas5P();
    saveat=range(0, 1e-3; length=201),
    reltol=1e-10, abstol=1e-12)

physical = sciml_state(model, solution)
vc = node_voltage(physical, "cap")
il = branch_current(physical, "l1")
iv = branch_current(physical, "v1")
```

The ODE is `zdot = A*z + b` in reduced storage coordinates. The backend reuses
the existing checked index-1 decomposition and initialization helpers. It does
not invert the singular MNA mass matrix or introduce artificial circuit elements.
The generated RHS and constant Jacobian are in-place.

`solution.u` contains **reduced coordinates**, not necessarily capacitor
voltages or named inductor currents. Always use `sciml_state` for physical
measurements. It reconstructs original node voltages, inductor and voltage-source
currents, resistor/capacitor currents, state derivatives, and stored energy.

`SciMLCircuitResult.state` and `.derivative` are `original_unknown x time`,
with node voltages followed by L/V branch currents. It also owns `.time`,
`.currents`, `.sources`, and `.stored_energy`. This result does not currently
provide integrated source/load energy or a cumulative energy-balance field.

For DAE integration:

```julia
using OrdinaryDiffEqBDF

dae = sciml_problem(model; form=:dae)
solution = solve(dae, DFBDF();
    saveat=range(0, 1e-3; length=201),
    reltol=1e-10, abstol=1e-12)
physical = sciml_state(model, solution)
```

DAE coordinates use an orthogonal differential/algebraic basis and consistent
initial state/rate. Purely algebraic circuits explicitly require `form=:dae`.
Solutions passed to reconstruction must have a successful retcode and originate
from that exact model. One coordinate vector or one-column matrix can also be
reconstructed using `sciml_state(model, coordinates; form=:ode)`; the sample is
assigned the model's initial time.

### Source and initialization policy

- Sources default to netlist **DC**, never AC phasors. An AC card does not
  implicitly create a TD sinusoid.
- `sources=Dict("v1" => 2.0)` overrides a source with a finite real constant.
- `initial=nothing` uses equilibrium under those actual constant inputs.
- Initial dictionaries specify C branch voltages and L branch currents in
  their declared positive-to-negative direction; omitted storage values are zero.
- Case normalization, incompatible capacitor-loop rejection, and unsupported
  floating/redundant/higher-index topology rejection match the native solver.
- **PULSE elements are rejected, even with a constant override.** Callables,
  waveform options, and callbacks are not supported by this first backend.
  Use the native transient solver for its supported PULSE/hotspot experiments.

Factories own snapshots. Modified or stale descriptor stamps are rejected:
recompile an altered netlist rather than changing `K/E` by hand. Treat owned
model/response arrays as read-only.

## Validation and limits

The dedicated [optional tests](../test/optional/linear_backends.jl) cover
descriptor substitution, selected responses, parameter changes, source signs,
RC/RL/RLC and ideal constraints, ODE/DAE reconstruction, physical residuals,
stored energy, initialization, invalid topologies, and capability errors.
The [core-only tests](../test/analysis/optional_linear_core.jl) verify snapshots and
explicit missing-dependency errors without optional packages.

Initial implementation testing used ordinary package loading from an isolated
Julia package-directory environment assembled from already installed sources;
it verified actual extension activation, not hand-included extension modules.
Final validation then **resolved and instantiated a fresh isolated pinned
environment on Julia 1.11.1**, without changing the core or global environment
manifests. It passed 243 targeted core/netlist/transient assertions and 240
optional assertions (238 inside the testset plus two extension-activation
checks). The documented end-to-end example also passed.

The example's symbolic/native AC maximum error was `8.88e-16 V`, and its
reconstructed full descriptor residual was `1.67e-16`. It reduced five physical
MNA unknowns to two integrated states. Native/SciML TD used different methods
and tolerances, so their `5.95e-6` maximum state difference is an agreement
check, not a speed or equal-accuracy comparison.

The warmed in-place ODE RHS was measured at zero heap allocations. The final
run's best of three warmed RLC solves was approximately 1.74 ms, excluding
physical reconstruction and without a matched native-solver comparison.
Symbolic imports/compilation and first numerical calls have substantial startup
costs. **No general speedup is claimed.** The broader Julia/package-version
matrix and optional CI execution remain qualification gaps.

This is not nonlinear TD, nonlinear HB, MTK component authoring, sparse
large-circuit compilation, quantum/stochastic noise, exact delays, or arbitrary
frequency-data realization. Existing AC/HB/native TD remain available; the
[architecture draft](model-language-architecture.md) describes the later stages.
