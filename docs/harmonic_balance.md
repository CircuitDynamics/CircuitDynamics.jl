# Native nodal harmonic balance

CircuitDynamics's native Julia solver finds a periodic operating point in a circuit
described by linear nodal admittances and nonlinear two-terminal branches.
The nodal `HBProblem` is a frontend onto the same FFT/Krylov
engine as the general MNA HB below: the nodal admittance `Y(kf0)` is an exact
per-harmonic linear term and the `HBBranch` devices are evaluated per time
sample through the evaluator contract. The public API, conventions and results
are unchanged.

## Fourier convention and problem construction

For a positive fundamental frequency `f0` in Hz and `H` retained harmonics:

```math
v_n(t) = V_{n,0} + 2\,\mathrm{Re}\sum_{k=1}^{H}V_{n,k}e^{i2\pi k f_0t}.
```

`V[:, 1]` is DC; `V[:, k+1]` is the complex positive-frequency coefficient,
**half the peak phasor**, not an RMS phasor. Negative-frequency coefficients
are implicit complex conjugates. DC coefficients must be exactly real.
Sources use the same convention and are currents injected into nodes.
Different commensurate source tones are placed in different harmonic columns.

```julia
using CircuitDynamics

f0, H = 1e6, 5
Y = zeros(ComplexF64, 1, 1, H+1)
for k in 0:H
    Y[1, 1, k+1] = 1/100 + im*(2π*k*f0)*100e-12
end
source = zeros(ComplexF64, 1, H+1)
source[1, 1] = 0.002
source[1, 2] = 0.0005 # 1 mA peak sinusoidal drive
source[1, 3] = 0.0001im # a second, commensurate tone
problem = HBProblem(f0, H, Y, source;
    devices=[HBBranch(Diode(; saturation_current=1e-8), 1)])
workspace = HBWorkspace(problem)
result = solve_hb(problem; workspace, atol=1e-12, rtol=1e-9)
voltages = result.voltage
waveform = hb_waveform(result, collect(range(0, 1/f0; length=201)))
```

`Y` must have shape `(nodes, nodes, H+1)` and source shape `(nodes, H+1)`.
Alternatively pass a callable `Y(frequency_hz)` returning a square nodal matrix.
It is sampled **once** at construction, including `Y(0.0)`. DC admittance
must be real; positive-frequency admittances may be complex, nonsymmetric,
or active. No negative-frequency matrices are supplied. Arrays are copied.
`H=0` is supported for DC-only problems; `f0` must still be finite and positive.

Unknown nodes are numbered `1:n`; node `0` is ground. A branch
`HBBranch(device, positive, negative=0)` carries current from the positive node
to the negative node, evaluated at their voltage difference. Either end may
be ground; identical endpoints and out-of-range nodes are rejected. Stamp all
linear branches into `Y` yourself. Ideal voltage sources and MNA auxiliary
unknowns are not built in; a large shunt conductance can approximate an imposed
voltage, but affects conditioning.

## Extending nonlinear devices

Devices implement analytic instantaneous current and differential conductance.
For charge-storage devices, implement **both** instantaneous charge and its
analytic voltage derivative, capacitance:

```julia
struct SmoothDevice <: AbstractNonlinearDevice
    conductance::Float64
    charge_scale::Float64
end
CircuitDynamics.device_current(d::SmoothDevice, v::Real) = d.conductance*tanh(v)
CircuitDynamics.device_conductance(d::SmoothDevice, v::Real) = d.conductance/cosh(v)^2
CircuitDynamics.device_charge(d::SmoothDevice, v::Real) = d.charge_scale*tanh(v)
CircuitDynamics.device_capacitance(d::SmoothDevice, v::Real) = d.charge_scale/cosh(v)^2
```

Default `device_charge` and `device_capacitance` return zero. Current and
conductance have no defaults. Methods must return finite real values, be
deterministic, and be consistent derivatives. Charge is in coulombs and
capacitance in farads. The solver Fourier-projects charge and adds displacement
current `i*k*2π*f0*Qk`. DC displacement current is exactly zero. This correctly
includes the full analytic derivative of nonlinear charge, not a frozen
capacitance approximation. Stateful/hysteretic devices need a different model.

Built-in devices:

* `PolynomialDevice([a0, a1, a2, ...]; charge_coefficients=[b0, b1, ...])`
  models ascending-power current and charge polynomials with Horner evaluation
  and analytic derivatives. Default charge is zero.
* `Diode(; saturation_current=1e-12, thermal_voltage=0.02585, ideality=1.0)`
  uses the Shockley equation. All parameters are finite and positive.
  Near zero, `expm1` preserves accuracy; log scaling avoids intermediate
  exponential overflow. There is **no artificial exponential/voltage clamp**.
  Unrepresentable current or conductance raises `DomainError`.
  It does not include junction/diffusion charge, series resistance or breakdown.

## Newton solver and failures

```julia
result = solve_hb(problem;
    initial=nothing,        # zero voltage, or Fourier matrix / previous HBResult
    workspace=workspace,
    atol=1e-10, rtol=1e-8,
    maxiter=80, max_backtracks=40, armijo=1e-4,
    solver=:auto,           # :direct (sparse LU) | :krylov (preconditioned GMRES)
    continuation=:none,     # :auto/:always enable source-amplitude continuation
    threads=:auto)          # threaded per-sample device evaluation
```

`solve_hb(problem, workspace; ...)` is also supported. Newton operates in
real harmonic coordinates:

```text
[Vdc(all nodes); real(V1)(all nodes); imag(V1)(all nodes); ...]
```

`hb_coordinates(V)` packs them; `hb_coefficients(x, nodes, H)` reverses the
packing. The nodal residual is `Y*V + Idevice + ikω*Qdevice - source`.
The analytic Jacobian includes both branch incidence signs and harmonic
mixing; it is assembled sparse for the direct solver (or applied matrix-free
for `solver=:krylov`, `:auto` choosing direct when `nodes*(2H+1) ≤ 2000`) and
returned dense in `result.jacobian`. Backtracking halves the step until the residual infinity norm satisfies
Armijo sufficient decrease or reaches tolerance. Nonfinite/domain-invalid trial
evaluations are rejected rather than clamped. Custom implementation errors
other than `DomainError` propagate.

Convergence requires **residual**, not step-size, acceptance:

```text
norm(real_coordinate_residual, Inf) <= atol + rtol*norm(source_coordinates, Inf)
```

This is a current tolerance, in the above coefficient coordinates. No relative
voltage tolerance or implicit per-node rescaling is applied. Both tolerances
must be finite and nonnegative; zero tolerances demand exact arithmetic
residual zero and are generally impractical. `maxiter=0` only checks the
initial operating point. `max_backtracks=0` tries only a full step.

The result owns `voltage`, `residual`, `residual_norm`, `iterations`,
`converged`, `tolerance`, `samples`, `f0` and `jacobian`.
`iterations` counts accepted Newton steps. `converged` is true for returned
solver results; failures never return an apparently converged result.
`HBConvergenceError` exposes `reason`, `iterations`, `residual_norm` and a
message. Reasons are `:maxiter`, `:line_search`, `:singular_jacobian`, or
`:nonfinite` at the current iterate. Bad source/admittance data, nonreal DC,
invalid parameters and incompatible dimensions fail before iteration with
`ArgumentError` or `DimensionMismatch`.

Newton is local: difficult circuits may need a better initial guess, additional
backtracks or source-amplitude continuation using successive problems/results.
A singular Jacobian may indicate an ungrounded circuit, a bifurcation, or a
bad initial point. Convergence is not a guarantee of uniqueness or dynamical
stability. A consistent analytic device derivative is the extension author's
responsibility.

## Sampling, accuracy and reuse

`HBWorkspace(problem; samples=8H+1)` holds the time grid, the direct
synthesis/analysis bases (`ws.synthesis`, `ws.analysis`, kept for inspection),
coordinate buffers and the FFT engine built for the current problem (FFTW
plans for any `samples`, including odd and prime sizes). Reuse it for problems
with the same node/harmonic counts. Admittances, sources, frequency and devices
may change; the engine is rebuilt on each public evaluation/solve. Result
arrays are copies, so subsequent workspace reuse cannot modify old operating
points. Workspaces are **not thread-safe**.

The minimum sample count is `2H+1`, but undersampling aliases nonlinear
products. At least `4H+1` samples are sufficient to project cubic products of
an `H`-harmonic voltage without aliasing into the retained harmonics. The
default `8H+1` is more conservative. Arbitrary exponentials and high-degree
polynomials have no fixed alias-free count; increase samples **and** harmonics
until both waveform and independently evaluated residuals are satisfactory.
For example:

```julia
check_workspace = HBWorkspace(problem; samples=32H+1)
check_residual = hb_residual(problem, result.voltage; workspace=check_workspace)
J = hb_jacobian(problem, result.voltage; workspace=workspace)
```

`hb_residual` and `hb_jacobian` evaluate without solving. The retained result
Jacobian belongs to the solver's sample grid, while a Jacobian evaluated with
a different grid may differ through aliasing.

Fourier synthesis/projection is a batched real FFT, O(nodes·N log N); device
Jacobians are stored per sample on one fixed sparse pattern; the linear
admittance is applied exactly per harmonic (dense `Y` costs O(nodes²) per
harmonic). The returned `result.jacobian` is dense, O((nodes·H)²) storage. The
pre-unification direct-DFT evaluation is kept as the independent reference
`CircuitDynamics._hb_reference_evaluate(problem, x; samples)` (parity tests in
`test/analysis/hb_rf_blocks.jl`: residual and Jacobian agree to ≤1e-12
relative, solutions to ≤1e-9, for 1–4 nodes, H = 0…6 and 2H+1…8H+1 samples).

## Small-signal response and real-coordinate covariance mixing

```julia
delta_voltage = hb_small_signal(result, delta_source_fourier_matrix)
delta_x = hb_small_signal(result, real_coordinate_forcing_vector)
J = hb_jacobian(result) # owned copy; result.jacobian is already available
voltage_covariance = hb_covariance(result, forcing_covariance)
```

Small-signal response solves `J*δx = δsource`, retaining inter-harmonic
conversion about the periodic operating point. Fourier forcing has the same
shape and real DC convention as the original source. A real-coordinate vector
returns a vector; a Fourier matrix returns a Fourier matrix. Perturbations
must be commensurate with `f0` and inside the retained harmonics. This is not
an arbitrary-offset Floquet/sideband conversion analysis.

`result.jacobian` is a retained **real** matrix of shape
`(nodes*(2H+1), nodes*(2H+1))`. Its rows are nodal current-residual coordinates
and its columns are nodal voltage coordinates, **both in the same order**:
`[DC(all nodes); real(harmonic 1)(all nodes); imag(harmonic 1)(all nodes); ...]`.
For node `a` in `1:n`, DC has index `a`, harmonic `k`'s real coordinate has
index `(2k-1)*n+a`, and its imaginary coordinate has index `2k*n+a`.
The exported `hb_coordinates` and `hb_coefficients` functions implement this
layout; the exported `hb_jacobian(result)` returns an owned copy for consumers
such as a separate noise module. There is no implicit quadrature scaling.

`hb_covariance` accepts a **real-coordinate current covariance** of shape
`(nodes*(2H+1), nodes*(2H+1))` and returns `J⁻¹ C J⁻ᵀ`. Inputs must be finite,
symmetric and positive semidefinite (up to scale-relative roundoff).
Forcing covariance is **not** an RF one-sided power-wave spectral density in
W/Hz. Current-coordinate covariance in A² gives voltage-coordinate covariance
in V²; spectral densities may also be propagated only if their real-coordinate
normalization is explicitly consistent. DC, cosine and sine quadrature factors
must be handled by the caller when converting conventions.

This operation provides deterministic linearized covariance mixing, **not a
stochastic periodic nonlinear-device noise model**. It does not synthesize
cyclostationary diode noise, infer device noise sources, or replace RF noise
wave conversion. A singular operating-point Jacobian prevents both linearized
response and covariance propagation.

## Scope

The nodal `HBProblem` module above solves single-fundamental nodal harmonic
balance, including multiple **commensurate** source tones, on the shared FFT
engine. Incommensurate multitone and MNA auxiliary unknowns exist for compiled
MNA circuits in the general frontend below; there, arbitrary S-parameter /
state-space N-ports enter as `LinearBlock`s.
See `examples/harmonic_balance.jl` for a runnable nonlinear circuit and tests for
analytic cubic spectra, nonlinear charge and independent dense Fourier checks.

# General MNA harmonic balance (`NonlinearHBProblem`)

Compiled nonlinear circuits (`compile_models`) use a separate, scalable HB
engine on the MNA DAE `dq(x)/dt + f(x) = B u(t)`. Unknowns are all MNA
coordinates (node voltages, branch currents, phases); the Fourier convention,
`hb_coordinates` layout and half-peak coefficients are the same as above.

```julia
c = compile_models(ModelAssembly(registry, netlist; instances))
problem = NonlinearHBProblem(c, f0, H; source_spectra=Dict("v1" => [0.5, 0.1, 0, ...]),
                             oversample=2)          # or samples=N (N ≥ 4H+1)
result = solve_hb(problem; operating_point=:auto,  # or solve_dc(c) / initial=...
                  solver=:auto, continuation=:auto, atol=1e-10, rtol=1e-8)
result.state          # n × (H+1) Fourier matrix (all MNA unknowns)
hb_waveform(result, times); node_voltage(result, "a"); branch_current(result, "r1")
```

## Sampling

The default collocation grid is the smallest FFT-friendly (2·3·5-smooth)
`N ≥ oversample·(2H+1)`. `oversample=2` (default) projects products of up to
three retained harmonics without aliasing; `oversample=1` gives minimal
sampling `N ≥ 2H+1` (aliasing of strong nonlinearities is then the caller's
responsibility). An explicit `samples=N` must satisfy `N ≥ 4H+1` (arbitrary,
not necessarily FFT-friendly, sizes are allowed). Exponential devices have no
alias-free count: refine `H` and `samples` independently and compare.

## Residual, Jacobian and solvers

* **Residual**: FFTW real plans (built once per solve, batched over all `n`
  unknowns) synthesize the samples `x(tₛ)`; the circuit's
  `NonlinearEvaluator` evaluates `q`, `f` per sample; a forward real FFT
  projects `f` and `q` and applies `iωₖ` to the charge. Cost
  O(N·device + n·N log N). The original dense collocation formula remains
  available as `CircuitDynamics._nl_hb_evaluate(problem, x; jacobian)` (reference /
  debugging path, dense `(n(2H+1))²` Jacobian) and backs `hb_residual` /
  `hb_jacobian(problem, X)`.
* **Device Jacobians** are stored per sample as values on one fixed sparse
  pattern (`jacobian_prototype` of a sparse evaluator, or the circuit's
  structural stamp/block pattern for the dense baseline evaluator).
* **Matrix-free `J*v`**: synthesize `v`, apply `dq(tₛ)`, `df(tₛ)` (sparse),
  project back, apply `iωₖ` to the charge part: O(nnz·N + n·N log N), no
  allocation.
* `solver=:direct`: assembles the **sparse** real-coordinate HB Jacobian
  (time-invariant pattern entries contribute exact block-diagonal `G`, `iωC`
  terms; time-varying entries carry full harmonic conversion blocks from the
  FFT of their sample series) and factors it with `LinearSolveCache`.
* `solver=:krylov`: inexact Newton with restarted GMRES (Krylov.jl,
  `gmres_memory=50`, `gmres_itmax=500`) on the row-scaled system, with
  Eisenstat–Walker forcing terms. The right preconditioner is block diagonal
  in harmonics: `Ḡ + iωₖC̄` with the time-averaged `Ḡ = mean df(tₛ)`,
  `C̄ = mean dq(tₛ)` (complex sparse `LinearSolveCache` per harmonic, real
  DC block), refactored every Newton iteration. A stalled GMRES falls back to
  the direct solver when `n(2H+1) ≤ 4·direct_limit`, otherwise raises
  `NonlinearConvergenceError(:hb, :singular, …)`.
* `solver=:auto` (default) uses direct when `n(2H+1) ≤ direct_limit` (2000).
* Newton acceptance is the same as before: scaled residual infinity norm
  `≤ atol + rtol·max(1, ‖source/row_scales‖∞)`, Armijo backtracking,
  domain-invalid trials rejected; failures raise `NonlinearConvergenceError`
  with reasons `:domain`, `:maxiter`, `:line_search`, `:singular`,
  `:continuation`.

`result.jacobian` is the converged real-coordinate HB Jacobian: a dense
`Matrix{Float64}` when `n(2H+1) ≤ dense_jacobian_limit` (2000), otherwise a
`SparseMatrixCSC` (`store_jacobian=:auto|:dense|:sparse`). The converged
Jacobian is always checked for singularity: direct-sized problems
(`n(2H+1) ≤ 4·direct_limit`) factor the sparse matrix; larger Krylov problems
use a cheap check — every harmonic preconditioner block must factor without a
singular pivot and a preconditioned GMRES probe `J z = b` must reach
`rtol=1e-8` without stagnation (else `NonlinearConvergenceError(:hb,
:singular, …)`). The GMRES workspace is reused across Newton iterations. `result.solver`, `result.linear_iterations` and
`result.continuation_steps` report what was used.

## Continuation and initial guesses

`operating_point=:auto` runs `solve_dc` with the DC values of the source
spectra; an explicit `NonlinearOperatingPoint` or `initial` Fourier matrix /
previous result is still accepted, and omitting all of them is an error.

With `continuation=:auto` (default) a failed Newton solve is retried by
amplitude continuation `rhs(λ) = rhs_DC + λ·rhs_AC`: the λ=0 (DC drive) stage
is solved from the DC part of the guess, then λ is increased with adaptive
steps, secant predictors and warm starts. When the λ step collapses (fold in
λ), pseudo-arclength continuation with a bordered Newton corrector follows the
path until it crosses λ=1, followed by a full-tolerance Newton solve at λ=1.
Only a solution converged at λ=1 is returned. `continuation=:always` skips the
plain attempt, `:none` disables continuation, and `maxiter=0` never continues.

**Harmonic-count continuation**: `solve_hb(p; harmonic_steps=[2, 6])` (or
`:auto` = `[⌈H/4⌉, ⌈H/2⌉]`) first solves truncated problems (same circuit,
source spectra, linear blocks and oversampling) and warm-starts each larger
stage from the zero-extended previous spectrum. `initial` may also be a
`NonlinearHBResult` or spectrum with fewer harmonics (zero-padded).

## Frequency-domain linear blocks (`LinearBlock`)

```julia
filt = read_touchstone("filter.s2p")                       # S-parameters, z0, s_def
blk = LinearBlock(filt, ["a", "out"])                      # port i: terminal i to ground
# or LinearBlock(model::RationalModel, ...), LinearBlock(m::RealMultiport, ...),
#    LinearBlock(f -> Y(f), [("p", "n")]), with dc=Y0 or dc=:constant if f=0 is missing
p = NonlinearHBProblem(c, f0, H; source_spectra, linear_blocks=[blk])
r = solve_hb(p; operating_point=:auto)                     # DC includes Re Y(0)
ac = solve_ac(c, Frequency(f); operating_point=solve_dc(c, [blk]), linear_blocks=[blk])
```

A block adds the port admittance `A·Y(f)·Aᵀ` (incidence `A` from its terminal
pairs; port current enters the positive terminal) exactly at every retained
frequency, in the residual, matrix-free `J*v`, the per-harmonic preconditioner
blocks and the direct sparse assembly; multi-tone problems evaluate `Y` at
every mixing frequency. `Network`s are converted with `s2y` (their own `z0`,
`s_def`) after Cartesian linear interpolation of `S` inside the sampled band;
`RealMultiport`s and `RationalModel`s are evaluated exactly. Assumptions, all
explicit:

* **DC**: `Y(0)` is required (DC operating point, HB DC column, AC
  stationarity) and must be real. A `Network` without an `f = 0` sample is an
  error unless `dc=Y0` (exact real matrix) or `dc=:constant` (hold the
  conductance of the lowest sample) is passed. No other extrapolation.
* **Band**: frequencies outside the network band are errors.
* **Finite Y**: an ideal DC short between ports (series L without loss) has no
  admittance; keep it in the netlist or include its ESR.
* **Passivity/causality**: not assumed or enforced by the block. Interpolated
  tables are acausal between samples (first-order accurate); for a causal,
  passive model use `vector_fit` (see [vector fitting](vector-fitting.md)).

`solve_dc(c, linear_blocks)` finds the DC operating point with the blocks
(Newton with device limiting, source stepping fallback). `solve_ac(...;
linear_blocks)` checks stationarity including `Re Y(0)` and refactors
`df + iωdq + Σ A Y(f) Aᵀ` per frequency (`operating_point=:auto` also works).
Blocks can instead be owned by the circuit: list them among the `instances`
of the `ModelAssembly` (`instances=[diode, blk]`); `solve_dc(c)`, `solve_ac`
and `NonlinearHBProblem` then embed them without the keyword.

Validated (tests in `test/analysis/hb_rf_blocks.jl`): a callable block equal to
an R–L–C subnetwork reproduces the netlist-element results in DC, AC (≤1e-12)
and single-/multi-tone HB (≤1e-9, direct and Krylov); a two-port S-parameter
filter (`netlist_network` sampled on the harmonic grid) and a power-wave
`RealMultiport` shunt reproduce the netlist rectifier to ≤1e-8; a two-tone
diode mixer into the filter agrees with the full netlist output to 2e-7
relative (vector-fitted 6-pole passive model) and 1.7e-4 (interpolated
397-point table, mixing products between samples).

## Threading

`solve_hb(...; threads=:auto|true|false|k)` splits the time samples into fixed
contiguous chunks, each evaluated by its own evaluator copy (`NonlinearEvaluator(c)`
per chunk), and factors the per-harmonic preconditioner blocks concurrently
(each harmonic owns its cache; value buffers per slot). Results are bitwise
identical to the serial path. `:auto` threads when Julia runs with several
threads and `n·samples ≥ 4096`. Device errors in worker chunks are rethrown
unwrapped (the lowest failing chunk first), so Newton still sees `DomainError`.

## Multi-tone (quasi-periodic) HB

```julia
p = MultiToneHBProblem(c, [f1, f2], DiamondTruncation(5);   # or BoxTruncation(H1, H2)
    source_spectra=Dict("v1" => Dict((0, 0) => 0.2, (1, 0) => A/2),
                        "v2" => Dict((0, 1) => A/2)))
r = solve_hb(p; operating_point=:auto)
im3 = node_voltage(r, "a")[mixing_index(p, (2, -1))]   # at 2f1 - f2
mixing_frequencies(p)                                   # Hz per state column
```

Retained mixing vectors `m` give frequencies `m⋅f`; each frequency appears
once with its positive-frequency representative (columns sorted by
frequency, DC first; `mixing_index` also accepts `-m`). Devices are evaluated
on an `N₁×N₂×…` torus grid with a multidimensional real FFT
(`Nᵢ ≥ oversample·(2Hᵢ+1)`, or `samples=[N₁, N₂, …]`). The same solvers,
continuation and keywords apply; results are `MultiToneHBResult`
(`hb_waveform`, `node_voltage`, `hb_jacobian`). Commensurate tones are allowed
(the torus solution then contains the periodic one); phase (Josephson) blocks
are rejected.

## Performance (Apple M1 Max)

RC ladder with a catalog diode per node (402 MNA unknowns), `H=15`, 64 samples:
the solve takes ≈0.02 s with the sparse evaluator (4 Newton iterations, 6 GMRES
iterations; ≈2 s with the earlier dense baseline evaluator). One `J*v` costs
≈0.2 ms and allocates nothing. The stored sparse Jacobian has 4.3·10⁵ nonzeros
(≈5 MB) where the dense HB Jacobian would need 1.24 GB.

Threads (`julia -t 4`, `OPENBLAS_NUM_THREADS=1`), results identical to serial:

| Unknowns | residual + device Jacobians | 15 preconditioner factorizations | full solve |
|---:|---:|---:|---:|
| 402 | 1.19 → 0.50 ms | 0.56 → 0.27 ms | 22 → 16 ms |
| 4 002 | 12.5 → 4.9 ms | 5.8 → 2.4 ms | 294 → 241 ms |

The full solve is limited by serial parts (sparse assembly of the returned
Jacobian, engine construction, FFTs, GMRES products).
