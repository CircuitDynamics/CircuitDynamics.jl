# Architecture

```@meta
Description = "How CircuitDynamics.jl compiles SPICE netlists and device equations into a sparse modified-nodal DAE shared by DC, AC, transient, and harmonic-balance solvers."
```

CircuitDynamics.jl separates three concerns: **authoring** (how a device or circuit
is described), the **intermediate representation** (IR: one compiled,
solver-neutral circuit) and the **solvers**. Keeping them apart lets a device be
written once and used in every analysis.

![Pipeline from authoring through the IR to the solvers](assets/pipeline.svg)

## Model definitions

A [`ModelDefinition`](@ref) is a versioned, trusted Julia description of a device:

- named parameters with SI units, bounds and defaults ([`ModelParameter`](@ref));
- named, oriented ports ([`ModelPort`](@ref));
- the constitutive equations or realization;
- explicit capability flags (validity range, energy, noise).

[`instantiate_model`](@ref) binds parameter overrides and terminal connections into
an owned, validated [`ModelInstance`](@ref). Instances plus the actual topology,
loads and independent sources form a [`ModelAssembly`](@ref).

A definition is **not** a generic `.model` parser: it carries a trusted Julia
factory, a version and explicit capabilities.

## The intermediate representation

The shared IR is not a symbolic expression tree. It is the compiled circuit object
([`CompiledModelCircuit`](@ref) for linear/catalog models,
[`CompiledNonlinearCircuit`](@ref) for the general nonlinear case) holding:

- the stored charge/flux ``q`` and static equations ``f``;
- named physical coordinates: node voltages, branch currents, charge, flux, phase;
- analytic Jacobians ``\partial q/\partial x`` and ``\partial f/\partial x``;
- metadata used by validation, observables and reduction.

Linear circuits keep the cheaper descriptor form

```math
E\dot x + Kx = b(t)
```

with sparse ``E`` and ``K``. Some rows are storage equations; others enforce KCL,
an ideal source voltage or another instantaneous constraint, so ``E`` can be
singular without the circuit being defective. Nonlinear circuits are DAEs; a
bounded **index-1** class is checked when the circuit is built, and higher-index
topologies (for example inductor/current-source cutsets) are rejected instead of
silently regularized.

### Two meanings of "compile"

1. **Elaboration and lowering** resolve electrical structure and build numerical
   data. [`compile_models`](@ref) and [`compile_nonlinear`](@ref) do this; the
   result is a circuit object, not generated code.
2. **Julia compilation** specializes and JIT-compiles methods the first time they
   run. The package ships precompile workloads for common analyses so first-solve
   latency is well under a second for SPICE decks, DC/AC/TD, harmonic balance and
   PRIMA.

Changing a parameter or a wire means building a new instance or assembly and
lowering again; changing a source amplitude through a supported solve-time
override need not change topology.

## Solvers

All solvers consume the same compiled circuit.

![Solvers sharing the compiled circuit](assets/solvers.svg)

**DC** ([`solve_dc`](@ref)). Damped Newton with junction limiting and a
residual-only line search (convergence on the update norm). Fallbacks: gmin
stepping, source stepping and pseudo-transient continuation.

**AC** ([`solve_ac`](@ref)). Small-signal sweeps solving
``[J_f(x_0) + j\omega J_q(x_0)]\,\delta x = \delta b`` around an explicit
operating point, threaded over frequency. AC amplitudes are peak values.

**Transient** ([`solve_transient`](@ref)). Implicit stepping on the original
``q`` (not a re-derived capacitance), with trapezoidal, backward Euler, BDF2,
TR-BDF2 and variable-order BDF, adaptive local-truncation-error control,
predictors, breakpoints from source edges, event location, `.ic` consistency
and Jacobian reuse. Purely linear decks use exact fixed-step linear engines.
See [Transient analysis](transient.md).

**Harmonic balance** ([`solve_hb`](@ref)). Periodic steady state with the time
derivative taken in the Fourier domain: the residual is the Fourier derivative of
the evaluated ``q`` plus the evaluated ``f``. Single-tone
([`NonlinearHBProblem`](@ref)) and multi-tone ([`MultiToneHBProblem`](@ref)),
solved with GMRES and a block preconditioner or sparse direct factorization, with
continuation. Positive-frequency coefficients are half-peak. See
[Harmonic balance](harmonic-balance.md).

**Noise and reduction.** Thermal, shot and flicker network noise with covariance
propagation and noise figure ([Noise analysis](noise.md)); output-driven
pruning, exact topology simplification and PRIMA/SPRIM reduction with
passivity checks ([Model reduction](reduction.md)).

### Linear algebra and failure policy

Sparse systems use KLU with equilibration; small dense systems use LAPACK; large
harmonic-balance systems use Krylov methods. Singularity is detected from the
factorization. Failures raise typed errors ([`CircuitSolveError`](@ref),
[`NonlinearConvergenceError`](@ref), [`HBConvergenceError`](@ref),
[`PassivityError`](@ref)); no result is silently regularized.

## Source layout

| Directory | Contents |
|---|---|
| `src/modeling` | authoring frontends, IR types, assembly, compilation, validation |
| `src/analysis` | DC, AC, transient, harmonic balance, noise, sweeps |
| `src/core` | sparse linear solves, evaluators, precompile workloads |
| `src/io` | Touchstone, netlists, SPICE decks, LTspice `.raw` files |
| `src/reduction` | simplification and PRIMA/SPRIM |
| `src/rf` | RF linear blocks, vector fitting |
| `models/` | device implementations and versioned catalogs |

[Speeding up simulations](optimization.md#From-input-to-solver:-the-pipeline-and-its-IR)
follows the same pipeline in terms of the data each stage produces. The design
records behind this architecture are kept in the repository under
[`docs/design/`](https://github.com/CircuitDynamics/CircuitDynamics.jl/tree/main/docs/design).
