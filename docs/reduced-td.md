# Explicit and reduced time-domain compilation

The ordinary TD solver remains available. Reduction is a separate opt-in
compilation request; selecting fewer probes alone does not truncate dynamics.

```julia
using CircuitDynamics

probes = [("voltage", "load", "0")]
full = compile_td(netlist; probes, mode=TD())
reduced = compile_reduced_td(netlist; probes,
    options=ReductionOptions(rtol=1e-3, atol=1e-6,
        bandwidth=500e6, max_order=64))

result = solve_transient(reduced, times;
    waveforms=Dict("vdrive" => pulse), breakpoints=pulse_corners,
    initial=:zero, maxstep=dt, save_state=false)
voltage = result.outputs
```

`outputs` is probe-by-saved-time, in the requested order. `node_voltage` and
`branch_current` access compiled probes; unrequested observables are not
silently reconstructed. Compilation metadata includes full and reduced state
counts, selected order, and sampled transfer-validation status.

## What is approximated

The generic compiler uses sparse Krylov projection of supported passive linear
storage coordinates. Algebraic elimination and source treatment are distinct
from approximate dynamic truncation. Nonlinear constitutive laws, internal
states and their connection terminals remain explicit in this path.

`ReductionOptions.rtol/atol` control sampled transfer matching over the selected
band. They are **not** integration tolerances, a continuous-frequency
certificate, or a bound on every possible transient. Compilation fails with
`ReductionToleranceError` rather than silently accepting an insufficient order.
Specify a band covering the important source spectrum and compare actual
waveforms against a full reference. `maxstep` must be converged separately.

The first implementation has initialization and topology restrictions; it
rejects unsupported inputs rather than inserting artificial grounds or loads.
Elements of kinds other than R/L/C/V/I and model instances other than meta
components and constitutive branches are rejected explicitly.

## Sparse corrector

Compilation and stepping are sparse end to end. The passive descriptor is
assembled from sparse incidence entries (no dense `n`-vectors per element),
zero-storage interior nodes are eliminated into a sparse transformation, and
with retained devices the full (`TD()`) or reduced (`ReducedTD()`) passive block
and the device rows are assembled into one sparse matrix; device maps are
sparse. The former 512-coordinate limit of the nonlinear embedding is gone.

Each implicit step is solved by damped Newton on a fixed sparse pattern: an
internal evaluator in the style of `NonlinearEvaluator` scatters `M` and `K`
once into the union pattern of `M`, `K`, every device footprint and the
diagonal, and adds device Jacobians through precomputed stamp indices;
line-search trials evaluate residuals only. One KLU `LinearSolveCache` is
reused for the whole run, so every step costs a numeric refactorization with
the symbolic analysis computed once; there is no dense factorization or SVD
of the full system per step. Steps stay on the nominal grid (output samples,
breakpoints, `maxstep`) and are halved down to `minstep` when Newton fails,
exactly as before. Results report `metadata.corrector`
(`:sparse_newton_klu` or `:linear_factor_reuse` for purely passive models),
`device_evaluations` and `jacobian_factorizations`.

For linear circuits with many ports, `reduce_linear` (PRIMA/SPRIM, see
[network reduction](network-reduction.md#prima-and-sprim-for-linear-circuits-with-ports))
returns a `ReducedLinearCircuit` whose `solve_transient` uses this same solver
on the reduced descriptor.

For trained approximation of the nonlinear distributed device itself, see
[reusable nonlinear sections](nonlinear-section-reduction.md). That explicitly
trained POD/empirical-cubature path is not enabled by ordinary
`compile_reduced_td`.

## Eligibility and instance controls

`MetaComponent(...; reducible=false)` or
`ModelDefinition(...; reducible=false)` prohibits reduction of that definition.
`ComponentInstance(...; reduction=false)` and
`instantiate_model(...; reduction=false)` retain a particular instance.
An instance cannot force an ineligible definition to become eligible.
The existing `reduce` spelling is an alias for instance `reduction`.
`NetlistElement(...; reducible=false)` protects primitive coordinates.

Full `TD()` compilation ignores reduction policy because it does not perform
approximate projection. An eligible definition does not mean every solver will
reduce it: ordinary Krylov TD still retains nonlinear constitutive models.
Explicitly eligible lossless kinetic models can be trained separately through
the section API.

## Thousand-cell matching and speed benchmark

Run:

```sh
julia --project=. examples/reduced_transmission_line.jl
```

The [dashboard](../examples/plots/reduced_transmission_line.html) compares the
same parsed 1,000-cell symmetric-pi LC netlist, raised-cosine source, resistors,
initial state and three probes in:

- An exact full-order banded ladder solver retaining all 2,001 LC energy
  coordinates.
- The generic reduced-TD compiler, not a ladder-specific reduced algorithm.
- The independently solved continuous
  [telegrapher equations](telegraph-ladder.md).

The dashboard explicitly labels the reduced method **Krylov** in its heading,
table and orange-marker legends. It uses sparse real rational Krylov projection,
not the snapshot POD or POD/ECSW methods in the nonlinear-section example.

The reference integrates interleaved energy coordinates with a tridiagonal
trapezoidal solve. Its output agrees with the ordinary MNA TD implementation
in the smaller regression fixtures. Thus the benchmark does not inflate a
speedup by comparing only against a dense cubic-time full solver.

The example checks the maximum observed reduction error against
`atol + rtol * maximum(abs, full_probe_voltages)` before writing a successful
comparison. The default waveform tolerance is 0.5%, with a 1 microvolt floor.
The continuum mismatch is a separate spatial/time-discretization measurement.
A 250 MHz fitting band failed this pulse check during development; the
default was widened to 500 MHz rather than relaxing the requested tolerance.

Compilation is measured separately. Solve times are medians of warmed runs,
with identical saved outputs; allocation traffic is not peak resident memory.
Timings are machine- and workload-dependent. The report includes setup cost,
which should be amortized over repeated solves before claiming a net benefit.

FD/HB projection and unification of solver/time-step policy remain deferred.
