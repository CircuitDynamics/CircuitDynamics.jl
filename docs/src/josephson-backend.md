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
using CircuitDynamics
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
- Built-in `JosephsonJunction` RCSJ models, including catalog instances and
  user-registered instances built with that constructor. All junctions in a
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

For example, the existing `KineticInductor` defines
`Q(i) = (Lgeo + Lkin)*i + Lkin*i^3/(3*Istar^2)`. Generic series inversion
automatically gives JC's normalized coefficients
`[1, 0, -a/3, 0, a^2/3, ...]`, where
`a = (Lkin/(Lgeo+Lkin))*(phi_bar/((Lgeo+Lkin)*Istar))^2`.
No kinetic-inductor-specific descriptor or extra model parameter is needed.

A finite polynomial is a local approximation, not an exact re-expression
of the device or a global error guarantee. Every result must still satisfy
the original unapproximated CircuitDynamics equations on the original HB
grid, at the requested outer tolerances. An insufficient expansion is an
error, never a successful fallback. Increase `approximation_order`, refine
harmonics/sampling, or use `backend=:native` if necessary. A larger order
does not guarantee convergence outside the series' domain.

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

The historical
[comparison record](https://github.com/itstorque/CircuitDynamics.jl/blob/main/docs/benchmarks/josephson-circuits-comparison.md)
measures the older tagged JC implementation using fixture-specific adapters
in separate processes. Its timing ratios are not measurements of this
extension or of the pinned newer upstream revision.
