# JosephsonCircuits HB backend

The optional JosephsonCircuits backend solves compatible
[`NonlinearHBProblem`](@ref)s using a node-flux formulation rather than the
native general-MNA Newton solve. Define the circuit and source spectra once:
the extension checks compatibility, lowers supported components and sources,
and reconstructs the original CircuitDynamics state and observables.
The native backend remains the default.

## Installation and upstream revision

The supported upstream revision is
[`0e7bb92f174f82b434e6834dd24fedda407c3f54`](https://github.com/kpobrien/JosephsonCircuits.jl/commit/0e7bb92f174f82b434e6834dd24fedda407c3f54),
dated 29 October 2026. Its typed circuit API supports current-source ports
without adding termination resistors. The older registered/tagged v0.5.4
does not provide this API, although both revisions declare the same package
version. Install the revision, not just a version constraint:

```julia
using Pkg
Pkg.activate("josephson-hb"; shared=true)
Pkg.develop(path="/path/to/CircuitDynamics.jl")
Pkg.add(PackageSpec(
    url="https://github.com/kpobrien/JosephsonCircuits.jl",
    rev="0e7bb92f174f82b434e6834dd24fedda407c3f54"))
```

Use an environment separate from the SciML integration: this JC revision
requires SciMLBase 3 when SciMLBase is installed, whereas CircuitDynamics'
SciML extension currently supports SciMLBase 2.155. Merely not importing
SciMLBase does not remove that dependency-resolution conflict. The JC HB
backend itself does not require SciMLBase.

## Define once, select the backend

```julia
using CircuitDynamics, SuperconductingDevices
using JosephsonCircuits

registry = load_model_catalog()
junction = instantiate_model(registry, "nonlinear.josephson_rcsj", "xjj";
    parameters=Dict("critical_current" => 1e-6,
                    "resistance" => 50.0, "capacitance" => 1e-12),
    ports=Dict("branch" => ("a", "0")))
circuit = compile_models(ModelAssembly(registry,
    parse_netlist("I1 0 a DC 0.1u"); instances=[junction]))
spectrum = zeros(ComplexF64, 8)
spectrum[1:2] .= [0.1e-6, 0.05e-6]  # 0.1 microampere peak at 5 GHz
problem = NonlinearHBProblem(circuit, 5e9, 7;
    source_spectra=Dict("i1" => spectrum))

result = solve_hb(problem; backend=:josephson, operating_point=:auto,
    backend_options=(approximate=false,))
node_voltage(result, "a")
branch_current(result, "xjj")
model_state(result, "xjj.phase")
```

Source spectra and returned state use CircuitDynamics' ordinary Fourier
convention: real DC followed by positive-frequency half-peak coefficients.
Source orientation is preserved; no artificial loads are introduced to
create JC drive ports. The reconstructed solution must satisfy the original
CircuitDynamics residual and Josephson phase-domain checks.

## Supported circuits and controls

Automatic lowering supports single-tone `NonlinearHBProblem`s containing:

- Primitive R, L and C elements and independent current-source spectra.
- Mutual inductance K elements with a positive-definite inductance matrix.
- `JosephsonJunction` RCSJ models of [SuperconductingDevices.jl](superconducting.md),
  including catalog instances and user-registered instances built with that
  constructor. All junctions in a
  problem must share the same `phi_bar`.
- Compatible user-defined constitutive equations: linear R/C admittances,
  phase-current laws with linear shunt resistance/capacitance, and implicit
  flux-current inductors. Polynomial phase-current laws and sinusoidal
  Josephson relations lower exactly; nonlinear flux-current inversion
  generally requires a finite approximation.

The adapter traces arithmetic in the existing constitutive kernels, not a
model-ID string or a fit to sampled callback values. Defining another model,
restating its equation, or supplying polynomial coefficients is unnecessary.
The kernel must be generic in its number type for tracing. Supported traced
operations include arithmetic, integer powers, `sin`, `cos`, `exp` and
`expm1`. Expansions are bounded to degree/depth 64 and 4096 expression
terms/nodes; exceeding those budgets is an explicit error. State-dependent
control flow, conversions to `Float64`, unsupported operations and equation
structures outside JC's circuit formulation produce compatibility errors.
Internal flux-unit conversion preserves the original `phi_bar`, voltages
and currents even when JC uses a different reduced-flux-quantum constant.

The initial backend does not lower ideal voltage sources, controlled
sources, arbitrary additional device dynamics, RF multiports or
frequency-domain linear blocks. Inductive/Josephson loops with independent
trapped-flux states and floating DC voltage gauges are also rejected: every
node needs a DC R/L/Josephson path to ground. These limitations are explicit
compatibility errors; selecting `backend=:josephson` never silently falls
back to the native solver.

Full-MNA Fourier initial states and nonlinear operating points are mapped
into JC coordinates. Initial AC junction phase and voltage must satisfy
the Josephson relation. `operating_point=:auto` is supported.

`atol`, `rtol` and `maxiter` control acceptance and iteration limits. JC's
collocation grid is checked against the original problem's residual rather
than treating a small JC residual as proof that the original discretization
is solved. JC uses an odd time-grid size at least as large as `problem.samples`.
If nonlinear projection on the two grids disagrees beyond tolerance, the
adapter rejects the result; use a compatible odd `samples` value or refine
the harmonic count and sampling rather than only tightening Newton controls.
With `continuation=:auto`, a failed initial JC solve can retry
with its staged method; `continuation=:none` disables that retry.

Backend-specific settings belong in `backend_options`, a named tuple with
supported keys `method`, `atol`, `rtol`, `approximate`,
`model_approximations` and `approximation_order`. The method may be a JC `Newton`
or `NewtonKrylov` configuration. Backend tolerances do not replace the
outer CircuitDynamics acceptance check. Non-default native-only solver,
threading and harmonic-continuation tuning is rejected rather than ignored.

## Generic lowering and finite approximations

Approximation permission defaults to **enabled for the JC backend**. Omitting
`backend_options.approximate` emits a warning explaining how to acknowledge
that policy. Pass `approximate=true` to suppress the warning, or
`approximate=false` to require exact lowering. Native solves are unchanged.
Permission does not force an approximation: an exactly representable law
remains exact.

```julia
# Permit finite approximations throughout this solve and acknowledge the policy.
result = solve_hb(problem; backend=:josephson, operating_point=:auto,
    backend_options=(approximate=true,))

# Require exact lowering except for this named instance.
result = solve_hb(problem; backend=:josephson, operating_point=:auto,
    backend_options=(approximate=false,
        model_approximations=Dict("xki" => true), approximation_order=9))
```

`model_approximations` maps existing instance names to Boolean overrides of
the solve-wide permission. Names are case-insensitive; unknown or duplicate
names are errors. These are solve options, not additions to model definitions.

The compiler recognizes an inductive branch written as
`dQ(i)/dt - v = 0`, or a phase branch written as
`C*dv/dt + G*v + J(phase) - i = 0`,
`phi_bar*dphase/dt - v = 0`. Linear R/C admittance equations are also
supported. Inductive relations need zero current at zero flux/phase and a
positive small-signal inductance; shunt conductance/capacitance must be
nonnegative. A polynomial in voltage or charge is not a phase-current law:
nonlinear resistors/capacitors and extra internal dynamics are rejected,
not approximated away.

For a nonpolynomial current-phase relation or an inverse flux-current law,
the compiler generates a Taylor series about zero. `approximation_order`
is the retained degree, defaults to 5, and must be an integer from 1 to 64.
Exact finite current-phase polynomials retain their full degree, independent
of this approximation setting. Recognized sinusoidal Josephson relations
use JC's exact sine rather than its Taylor expansion.

A finite polynomial is a local approximation, not an exact re-expression
of the device or a global error guarantee. Every result must still satisfy
the original unapproximated CircuitDynamics equations on the original HB
grid, at the requested outer tolerances. An insufficient expansion is an
error, never a successful fallback. Increase `approximation_order`, refine
harmonics/sampling, or use `backend=:native` if necessary. A larger order
does not guarantee convergence outside the series' domain.

### (a) Direct translation: an exact current-phase law

Consider a model whose existing constitutive equations are

```math
i = Gv + C\frac{dv}{dt} + J(\delta), \qquad
v = \bar{\phi}\frac{d\delta}{dt}, \qquad
J(\delta) = a_1\delta + a_2\delta^2 + a_3\delta^3,
```

with reduced phase ``\delta``, positive ``a_1`` and ``\bar{\phi}``, and
nonnegative shunt conductance ``G`` and capacitance ``C``. This is already
the kind of nonlinear inductive relation JC represents. The compiler
derives the small-signal inductance ``L_0 = \bar{\phi}/a_1`` and normalized
polynomial coefficients `[1, a2/a1, a3/a1]` from the existing equations.
No Taylor truncation, fitted coefficients or second model definition is
needed. This example works with `approximate=false`; a lower
`approximation_order` does not discard terms from an exact polynomial.

The sinusoidal Josephson relation ``J(\delta) = I_c\sin\delta`` also
translates exactly, using JC's sine implementation rather than a polynomial
approximation. Likewise, a linear flux-current law ``\Phi = Li`` is exact.
These are statements about translation of the declared model, not guarantees
that a polynomial is physically valid at arbitrarily large phase.

### (b) Lowering with approximation: a nonlinear flux-current law

Consider an inductor defined by

```math
\Phi(i) = Li + \beta i^3, \qquad
v = \frac{d\Phi(i)}{dt}, \qquad L > 0,\quad \beta > 0.
```

These equations completely specify the device, but JC needs current as a
function of flux/phase, not flux as a function of current. The inverse
is generally not a finite polynomial. Generic series inversion gives

```math
i(\Phi) = \frac{\Phi}{L}
    - \frac{\beta}{L^4}\Phi^3
    + \frac{3\beta^2}{L^7}\Phi^5
    + O(\Phi^7).
```

The `KineticInductor` of SuperconductingDevices.jl is an example, with
`L = Lgeo + Lkin` and `beta = Lkin/(3*Istar^2)`. Its fifth-degree
approximation automatically gives JC's normalized coefficients
`[1, 0, -a/3, 0, a^2/3]`, where
`a = (Lkin/(Lgeo+Lkin))*(phi_bar/((Lgeo+Lkin)*Istar))^2`.
Here `phi_bar` denotes the backend's flux-per-phase normalization, not
an additional kinetic-inductor parameter.
No kinetic-inductor-specific descriptor or extra model parameter is needed.
An analytic phase law such as ``J(\delta) = I_0(e^\delta-1)``, with
``I_0 > 0``, similarly needs a finite Taylor approximation in this path.

These examples require approximation permission: `approximate=false`
rejects them unless the instance is explicitly permitted through
`model_approximations`. JC's default permission allows the attempt, but
omitting `approximate` still emits the acknowledgment warning.
`approximation_order` controls the truncation, and acceptance still requires
the original unapproximated residual to pass. Too little order, too much
drive, or a trajectory outside the series' useful domain can cause rejection.

### (c) Unsupported even with approximation permission: different device physics

Consider a nonlinear capacitor defined by

```math
Q(v) = Cv + \gamma v^3, \qquad
i = \frac{dQ(v)}{dt}
  = (C + 3\gamma v^2)\frac{dv}{dt}, \qquad C > 0,\quad \gamma > 0.
```

Although its charge is already a finite polynomial, this is nonlinear
**voltage-dependent charge storage**, not a nonlinear current-phase
relation. The current JC lowering path supports linear capacitance and
polynomial inductive CPRs; changing the degree of the latter cannot
represent this capacitor without changing its constitutive equations.
It is rejected even with `approximate=true`, rather than silently
linearizing the capacitance or dropping its nonlinear storage.

Similarly, a model with an independent thermal state that changes its
conductance cannot have that state discarded and be treated as a
memoryless CPR. Extra dynamics, unsupported sources and the circuit-level
limitations listed above remain compatibility errors regardless of
approximation permission. Use the native backend for these models.

Here, "unsupported" means **not lowerable by the current JC translation
path**, not mathematically impossible to approximate by any method.
A compatible physical law may also fail because its kernel uses
state-dependent control flow, converts state-dependent values to a concrete
numeric type, or uses an operation the tracer does not implement.
Those are implementation limits, distinct
from the capacitor's incompatible equation form; `approximate=true` does
not bypass either kind of restriction.

## Lazy Jacobians

HB results use a matrix-like lazy Jacobian by default. Reading voltages,
currents, phases or reconstructed waveforms does not request materialization.
Matrix operations on `result.jacobian` materialize and cache it;
[`hb_jacobian`](@ref) returns an owned materialized copy. Use
`store_jacobian=:auto`, `:dense` or `:sparse` to request eager storage.

The Jacobian is always that of the original full real-coordinate MNA
equations. It is not JC's smaller node-flux Jacobian. Lazy storage does not
make an unconverged solution successful or bypass physical acceptance checks.
Native direct-sized singularity checks can still require an assembled
Jacobian during the solve; that matrix is reused rather than assembled
again. Large native Krylov results can defer full matrix assembly.

## Validation

The isolated `test/josephson` environment pins the upstream revision. With
Julia 1.11 or newer:

```sh
julia --project=test/josephson --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=test/josephson --startup-file=no test/josephson/runtests.jl
```

The entry point includes fresh-process checks for both package import orders.
CI separately verifies that the older registered JC release is rejected
with installation instructions, using the benchmark's isolated legacy
environment.

The
[comparison record](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/docs/benchmarks/josephson-circuits-comparison.md)
times this backend, with the pinned revision, against the native solver and
against the registered JC 0.5.4 called directly, on the same Josephson
fixtures and in separate processes. There the backend reproduces the native
solution to within Newton tolerance and is currently 3.7–8.6× slower than the
direct 0.5.4 call and, on most fixtures, slower than the native solver. Most
of the difference is the pinned revision's own solve, which takes 2.7–5.5×
as long as 0.5.4 on the same circuit, and, for problems with at most 2000 real
coordinates, the nonsingularity check's factorization of the full
CircuitDynamics Jacobian.
