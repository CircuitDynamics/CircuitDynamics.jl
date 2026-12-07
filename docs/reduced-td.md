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

## Local error control (wave 3)

`solve_transient(model, times; adaptive=true, reltol=1e-3, vntol=1e-6,
abstol=1e-12, initial_step=maxstep/16)` replaces the fixed nominal grid by
local-truncation-error control for `CompiledTDModel`s (full `TD()`, `ReducedTD()`
and `ReducedLinearCircuit` models). Steps still land exactly on every output
sample and breakpoint; inside each interval the step follows a divided-difference
LTE estimate of the accepted history (trapezoidal `h³|x⁽³⁾|/12`, backward Euler
and the second step after a restart `h²|x⁽²⁾|/2`), checked per probe
(`reltol*max(|y_new|,|y_old|) + vntol|abstol`, on the state part `C*x`) and on
the state vector (normwise, `reltol` relative). Rejected steps shrink by
`max(0.2, 0.9*err^(-1/(p+1)))`, accepted steps grow at most 2×, and the
history restarts at `t0` and at every breakpoint. Planned steps are quantized to
half-octaves of `maxstep` so device-free models reuse their factorizations;
`maxsteps` bounds accepted plus rejected steps. `metadata.rejected_steps`
reports rejections. `adaptive=false` (default) is unchanged.

The control is local (per step); the global error follows the tolerance but is
not bounded by it. Compare against a tight fixed-step reference when claiming a
waveform accuracy.

## Latency: device bypass and partitioned corrector (wave 3)

Two opt-in keywords of the same solver target circuits whose activity is
localized (a long line driven at one end, a mesh with one active corner):

- `bypass=true` (`bypass_reltol=1e-3`, `bypass_vntol=1e-6`,
  `bypass_abstol=1e-12`, `bypass_chgtol=1e-14`): SPICE `BYPASS` for retained
  devices. A device whose local coordinates and linearly predicted outputs
  moved less than the tolerances since its last Jacobian evaluation is not
  re-evaluated; its cached Jacobian is stamped *bitwise unchanged* and its values
  are the cached linearization at the new coordinates. Results agree with the
  unbypassed run to these tolerances.
- `partition=:domains|:btf|:auto`, `domain_size`, `latency_tol`: passed to the
  corrector's `LinearSolveCache` (below). Because bypassed devices restamp
  identical Jacobian values, the blocks around latent devices keep their
  factorizations (partial refactorization).

`metadata` reports `device_kernel_evaluations`, `device_bypassed` and the
`partition` statistics.

## Partitioned, latency-aware linear solves

`LinearSolveCache(; partition=false|true|:auto|:btf|:domains, domain_size=256,
latency_tol=0.0)` (contract 1 unchanged; `partition=false` is the default and
the monolithic path bit for bit):

- The partition is computed on the **value pattern**: stored entries that were
  nonzero in at least one factorization since the sparse pattern was set. Fixed
  superset Jacobian patterns store explicit zeros (gmin slots, charge slots at
  `α = 0`, unused device footprints); structural BTF on the stored pattern is
  why KLU's own BTF had to be disabled. A maximum transversal (MC21) is found on
  the value pattern; a stored zero that later becomes nonzero across blocks
  triggers a new partition (`partition_updates`).
- `:btf`: block-triangular form (Tarjan strongly connected components), forward
  block substitution, scalar 1×1 blocks. Effective for one-way coupling
  (controlled sources; DC Jacobians whose charge slots are stored zeros).
  Irreducible matrices (typical TD Jacobians) stay monolithic.
- `:domains`: bordered block-diagonal form from nested BFS-level bisection of
  the matched, symmetrized value graph (domains of at most `domain_size`
  unknowns plus separator border), solved through the Schur complement on the
  border (KLU). The first solve after a factorization checks the residual
  (iterative refinement / monolithic fallback if the bordered solve is not
  backward stable).
- `:auto` (`true`): BTF when it splits into several blocks none larger than
  `n/2`; otherwise domains from `n >= 2*domain_size`; otherwise monolithic.
- **Partial refactorization**: only blocks whose equilibrated values changed are
  refactored (with their Schur contributions). With `latency_tol > 0`, blocks
  whose entries moved by at most `latency_tol` keep their factors (latent
  blocks); every solve is then refined against the current matrix, and stale
  blocks are refactored exactly if refinement stalls. Blocks with an exactly
  zero right-hand side are not solved.
- **Singularity**: every block / Schur complement is checked with the same
  pivot-ratio screen and condition estimate; if any is singular or deficient the
  factorization falls back to the monolithic path, which decides (singular input
  still raises `CircuitSolveError`; a backoff avoids retrying every call).
- Warm partitioned `factorize!`/`solve!` allocate nothing.
  `partition_statistics(cache)` reports blocks, border size and counters.
- `with_linear_solve_options(f; partition=..., domain_size=..., latency_tol=...)`
  sets these defaults (task-local dynamic scope) for every cache created inside
  `f`, e.g. the nonlinear TD/DC Newton caches, until the integrator plumbs an
  explicit keyword.

### Measurements (`benchmark/latency_mor.jl`)

M1 Max, Julia 1.11, one thread (other jobs were running; ratios are more
reliable than absolute times).

Refactorization when the values change in one corner only (alternating `A` and
`A′`), `partition=:domains`:

| Matrix | Monolithic KLU refactor | Partitioned | Speedup | Blocks / border |
|---|---:|---:|---:|---:|
| line, n = 20 000 (`domain_size` 1000) | 738 µs | 349 µs | 2.1× | 35 / 34 |
| line, n = 200 000 | 9.12 ms | 3.28 ms | 2.8× | 335 / 334 |
| mesh 100×100 (`domain_size` 1024) | 9.50 ms | 4.18 ms | 2.3× | 14 / 428 |
| mesh 200×200 | 88.4 ms | 38.6 ms | 2.3× | 62 / 2 031 |

Solutions agree to 1e-13 relative. The bookkeeping (equilibration, one scan
for changed blocks) is `O(nnz)` per factorization and the Schur border is
refactored whenever any domain changes, which bounds the gain; a partitioned
solve costs 1.1–2× a monolithic one.

Full sparse TD (`compile_td(…; mode=TD())`, fixed grid, 101 samples) of a 60×60
RC mesh with diodes in one 4×4 corner: default 898 ms; `bypass=true` 868 ms
(4 914 instead of 13 696 kernel calls, max deviation 4e-13 V);
`partition=:domains` 726 ms (6 411 block refactorizations skipped, 1e-16);
both 723 ms (**1.24×**). Per-step `O(n)` work (sparse products, residuals,
recording) remains.

Nonlinear TD of a 4 000-node diode ladder (a diode at every node: activity is
global, no bypass in that integrator) inside
`with_linear_solve_options(partition=:domains, domain_size=512)`: identical
results (6e-16) but 476 ms instead of 323 ms: every Newton iteration changes
every block, so partitioning only adds overhead. Use it where activity is
localized.

Local error control on a 200-section RC line reduced to order 21 (41 samples
5 ms apart, 0.1 ms pulse edges, error against a 2 µs fixed-step reference):

| Run | Steps | Rejected | Max error (V) |
|---|---:|---:|---:|
| fixed, on the samples | 79 | 0 | 3.4e-1 |
| fixed, `maxstep = 0.5 ms` | 429 | 0 | 1.9e-3 |
| fixed, `maxstep = 50 µs` | 4 029 | 0 | 2.7e-6 |
| `adaptive=true, reltol=1e-3` | 124 | 6 | 2.3e-4 |
| `adaptive=true, reltol=1e-4` | 210 | 8 | 5.6e-5 |
