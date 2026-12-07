# Solver contracts and numerical backends

CircuitDynamics separates device laws, circuit compilation and numerical algorithms.
A generic solver operates on the declared equations and topology, not on a
particular example's source names, probe names or component values. This does
not mean that every backend supports every mathematical model.

Reusable optimized backends remain useful: linear descriptor integration,
general nonlinear MNA, sparse projection and source-free LC-section integration
have different admissibility conditions. Unsupported combinations must fail
explicitly rather than introduce a hidden load, infer a pump or substitute an
unrelated simulation.

## Choose the mathematical problem

| Problem | Equations | Required interpretation |
| --- | --- | --- |
| DC | `f(x0) = rhs_dc` | A stationary operating point, not a periodic pump solution |
| Stationary AC | `(df(x0) + im*2pi*f*dq(x0))*delta_x = delta_rhs` | Peak phasors about an explicitly supplied nonlinear DC point |
| Linear harmonics | Solve the linear descriptor at DC and each harmonic | An exact LTI frequency solve, not nonlinear Newton HB |
| Periodic HB | Project instantaneous `q` and `f`, then differentiate the charge/flux coefficients | Integer harmonics of one fundamental; convergence does not establish stability |
| Transient | `d(q(x))/dt + f(x) = rhs(t)` | Independent integration from consistent physical storage conditions |

Positive-frequency HB coefficients are **half peak**:
`x(t) = X0 + 2real(sum(Xk*exp(im*k*2pi*f0*t)))`.
Frequencies are in Hz; equation angular rates are in radians per second.
Branch current is positive from the bound positive terminal to the negative
terminal. RF reference impedances are wave-coordinate metadata, not physical
terminations.

## Supported backend families

| Input / backend | Shared numerical representation | Scope and entry points |
| --- | --- | --- |
| Native linear netlist | Sparse `E*xdot + K*x = rhs` (`SparseMatrixCSC` K/E) | R/L/C, E/G/F/H/K and independent sources; `solve_dc`, `solve_ac`, `solve_harmonics`, fixed-step `solve_transient`; `reduce_linear` (PRIMA/SPRIM) and `simplify_netlist` |
| `CompiledModelCircuit` | Owned linear/RF descriptor | Linear catalog primitives and causal RF realizations; stationary AC, exact harmonics and TD |
| `CompiledNonlinearCircuit` | Original `q/f/dq/df` MNA, fixed-pattern sparse `NonlinearEvaluator` | Smooth index-1 branch laws and N-terminal `TerminalDevice`s (SPICE diode/BJT/MOS/JFET/switch, behavioral sources, `@device`); DC with homotopy, biased AC, adaptive LTE-controlled TD, single- and multi-tone HB, `LinearBlock` N-ports in AC/HB, `sciml_circuit` |
| SPICE decks | `parse_spice` → `spice_circuit` → `spice_compile` | Linear decks on the linear engines, decks with devices on `CompiledNonlinearCircuit`; `run_netlist` executes `.op/.dc/.ac/.tran/.step/.meas` |
| `CompiledTDModel` | Explicit sparse full or projected TD compilation | Select probes and compilation policy with `compile_td` or `compile_reduced_td`; sampled reduction accuracy and TD accuracy are separate |
| LC sections | Source-free nodal-flux storage and declared inductor kernels | Explicit LC/kinetic model subset and section boundaries; not arbitrary device inference or a universal circuit compiler |
| Nanowire adapters | Declared electrothermal/hybrid device equations | Compatibility device simulators and hotspot attachments; not arbitrary switching laws in the smooth MNA backend |

The compiler and algorithms may specialize on a mathematical property or a
declared kernel type. For example, folding an exactly affine current/charge law
into `E/K` is legitimate; checking an example's component identifier to choose
a precomputed answer is not.

Detailed contracts are in [netlists](netlists.md),
[linear catalog models](models-v1.md),
[nonlinear models](nonlinear-models.md),
[explicit/reduced TD](reduced-td.md),
[nonlinear sections](nonlinear-section-reduction.md), and
[hybrid nanowire attachments](transient-netlists.md).

## Source and initialization policy is explicit

The native linear path supports its declared source laws and breakpoints.
The `CompiledModelCircuit` (linear catalog model) TD method supports constants and
`SinusoidalSource`; PULSE, opaque callbacks and events are rejected there.
Nonlinear TD (`CompiledNonlinearCircuit`) accepts constants,
`SinusoidalSource`, `PulseSource` (and netlist PULSE), `PWLSource`,
`ExpSource`, `SFFMSource` and callables `t -> value`, scheduling their
breakpoints. The separately compiled TD backend has its own declared
source and breakpoint support. Do not assume that a waveform accepted by one
backend is accepted by every overloaded method.

An AC card does not implicitly create a transient waveform.
`SinusoidalSource(amplitude, frequency; phase, offset)` uses cosine, a peak
amplitude and a phase in radians; netlist AC phase is in degrees.

For smooth nonlinear TD:

- `initial=nothing` solves consistency at the actual instantaneous first source
  value, which can differ from its DC bias.
- A storage dictionary naming exactly every storage key gives the exact
  storage initialization; any other subset of storage keys and/or node
  voltages (`"v(node)"`) uses SPICE `.ic` semantics (held during the DC solve,
  the rest from DC; see `initialize_nonlinear`).
- A physical state vector must satisfy the initial algebraic constraints.
- An HB initial spectrum is a Fourier Newton guess, not a TD storage condition.

Native/compiled linear and reduced TD initialization policies differ; consult
their method-specific documentation. Existing concrete result types and legacy
return conventions are retained rather than silently wrapped or type-erased.
Use the documented voltage/current accessors and inspect the result's metadata
instead of assuming that every `solve_dc` overload returns the same container.

## A public example using one shared law

```julia
using CircuitDynamics, LinearAlgebra

registry = load_model_catalog()
capacitor = instantiate_model(registry, "nonlinear.capacitor", "xstorage";
    parameters=Dict("capacitance" => 1e-6, "cubic" => 2e-5),
    ports=Dict("branch" => ("out", "0")))
base = parse_netlist("Vexcitation feed 0 DC 0.1 AC 0.05\nRfeed feed out 100")
circuit = compile_models(ModelAssembly(registry, base; instances=[capacitor]))

op = solve_dc(circuit)
ac = solve_ac(circuit, Frequency([1000.0]); operating_point=op)
problem = NonlinearHBProblem(circuit, 1000.0, 3;
    source_spectra=Dict("vexcitation" => ComplexF64[0.1, 0.025, 0, 0]))
hb = solve_hb(problem; operating_point=op)
times = collect(range(0, 0.004; length=257))
td = solve_transient(circuit, times;
    waveforms=Dict("vexcitation" => SinusoidalSource(0.05, 1000; offset=0.1)),
    initial=nothing, maxstep=1 / (256 * 1000))

rhs = circuit.source_stamps["vexcitation"] * 0.1
residual = nonlinear_residual(circuit, op.state, zeros(length(op.state)), rhs)
@assert norm(residual, Inf) < 1e-12
@assert hb.converged && hb.residual_norm <= hb.tolerance
@assert all(isfinite, node_voltage(ac, "out"))
@assert all(isfinite, node_voltage(td, "out"))
```

The resistor, source and load are supplied by the circuit, not hidden in the
capacitor model. Arbitrary registered model IDs, named ports and terminal
orientations are supported within the branch IR contract. The model instance
name retains the documented SPICE-like `X` prefix.

## Physical residual and error contracts

`nonlinear_values(circuit, state)` evaluates one physical state and returns owned
`q`, `f`, `dq`, `df` arrays. It is not a matrix-of-trajectories or complex-phasor
interface. Solvers use `NonlinearEvaluator` instead: `compile_nonlinear`
assembles sparse `K`/`E`, a fixed union Jacobian pattern (including the full
diagonal) and per-device stamp indices once, so `evaluate!` overwrites sparse
`dq`/`df` without allocating or validating. The index-1 storage-range property
is proven at compile time for every algebraic row that does not touch a
state-dependent device storage row; `nonlinear_values` re-checks only the
remaining rows (all rows with `check_index=true`). `nonlinear_residual(circuit, state, derivative, rhs)` evaluates the
constitutive laws once and returns `dq*derivative + f - rhs`.

All three physical vectors use circuit ordering and declared SI units.
Derivative units are state units per second; forcing units are equation units.
Wrong lengths raise `DimensionMismatch`; non-vector, non-real or Boolean
inputs raise `ArgumentError`; nonfinite values and arithmetic overflow raise
`DomainError`. This avoids success-shaped residuals containing NaN or infinity.

Nonlinear convergence failures report their analysis, reason, iteration count
and scaled residual through `NonlinearConvergenceError`. Domain-invalid Newton
trials can be backtracked, but they are never accepted as successful steps.
Singular Jacobians, exhausted iteration/step budgets and failed minimum steps
remain explicit failures.

Nonlinear TD is adaptive by default: LTE-controlled steps (`reltol`, `trtol`,
`vntol`, `abstol`, `chgtol`; SPICE semantics, per-step error control) with a
predictor, breakpoints, dense output and trapezoidal/BE/BDF2/TR-BDF2 methods.
Its corrector uses SPICE residual/update convergence on one sparse
`LinearSolveCache` pattern. `adaptive=false` gives the legacy fixed-step mode
where `atol/rtol` control scaled residuals and Newton-failure step halving is
**not adaptive truncation-error control**; converge `maxstep` independently there. Likewise, converge HB harmonics and collocation
samples independently of its Newton residual.

## Allocation cleanup without changing the equations

The general MNA HB Jacobian now accumulates scalar entries into its owned dense
matrix rather than creating indexed matrix blocks for every collocation sample
and harmonic pair. Collocation states use views. Newton backtracking on this
path can evaluate a residual without constructing an unused Jacobian; the
converged Jacobian is still evaluated, checked and retained.

An independent allocating collocation reference, finite-difference derivatives,
DC-only and multiple-harmonic cases, reversed terminals and a user-authored
quintic model are covered by
[generic nonlinear regressions](../test/analysis/generic_nonlinear.jl).
On Julia 1.11.1, the four-unknown, five-harmonic fixture reduced one full
residual/Jacobian evaluation from **4,335,888 to 204,400 allocated bytes**:
about **21.2 times less allocation traffic**. This is not a 21.2x whole-circuit
speedup, a peak-memory measurement or a claim about the reduced-line benchmark.

For circuit-level measurements and their correctness gates, see
[representative circuit benchmarks](circuit-benchmarks.md).

## Linear solves, Newton convergence and DC homotopy

Newton-type solvers factor Jacobians through `LinearSolveCache`: row/column
equilibration, KLU for sparse (and large, sparse-valued dense) matrices with
symbolic-analysis and pivot-order reuse while the pattern is unchanged, and
LAPACK for small dense matrices. Singularity is detected from KLU/LAPACK
status and the pivot ratio `min|U_kk|/max|U_kk| <= 64*eps*n`; no SVD runs inside
Newton or DC iterations, and nothing is regularized.

`solve_dc` on a `CompiledNonlinearCircuit` converges only when the scaled
residual test holds **and** the SPICE update test
`|dx_i| <= reltol*|x_i| + xtol_i` holds (`vntol=1e-6 V`, `abstol=1e-12 A`,
`reltol=1e-3` by default), and the last step was not device-limited. If plain
Newton fails, `homotopy=:auto` tries gmin stepping, source stepping and
pseudo-transient continuation in turn. Each strategy ends with a Newton solve of
the *unperturbed* circuit; perturbed intermediate states are never returned.
`op.strategy` and `op.stages` record what succeeded; if all fail,
`NonlinearConvergenceError(:dc, :homotopy, ...)` lists every strategy's reason.
Use `homotopy=:none` to obtain the plain Newton failure. Hard cases (series
diode chains, anti-parallel pairs, diode bridges at high bias) are covered by
[Newton/DC regressions](../test/analysis/newton_dc.jl).
