# Harmonic balance

```@meta
Description = "Periodic and quasi-periodic steady state of nonlinear circuits in Julia with harmonic balance (HB): FFT residuals, GMRES and direct solvers, continuation, multi-tone mixing and S-parameter blocks."
```

Harmonic balance (HB) computes the periodic steady state of a circuit driven at
a fundamental frequency, or the quasi-periodic steady state of a circuit
driven by several tones, without integrating through the transient. The time
derivative is taken in the Fourier domain: the residual is the Fourier
derivative of the evaluated charges ``q`` plus the evaluated currents ``f``.

## Fourier convention

For a fundamental ``f_0`` (Hz) and ``H`` retained harmonics,

```math
x(t) = X_0 + 2\,\mathrm{Re}\sum_{k=1}^{H} X_k\, e^{\,i 2\pi k f_0 t}.
```

`X[:, 1]` is the DC coefficient (real) and `X[:, k+1]` the complex
positive-frequency coefficient, which is **half the peak phasor** (not an RMS
value). Negative-frequency coefficients are implicit complex conjugates.
Source spectra use the same convention.

## Single-tone HB of a compiled circuit

[`NonlinearHBProblem`](@ref) works on any compiled circuit (all MNA unknowns:
node voltages, branch currents, phases and device states):

```julia
c = compile_models(ModelAssembly(registry, netlist; instances))
problem = NonlinearHBProblem(c, f0, H;
    source_spectra=Dict("v1" => [0.5, 0.1, 0, 0]), oversample=2)
result = solve_hb(problem; operating_point=:auto, solver=:auto,
    continuation=:auto, atol=1e-10, rtol=1e-8)
result.state                         # unknowns × (H + 1) Fourier coefficients
node_voltage(result, "a"); branch_current(result, "r1")
hb_waveform(result, times)
```

[Analyses](analyses.md#Harmonic-balance) has an executed example with a
SPICE diode.

### Sampling

The default collocation grid is the smallest FFT-friendly (2·3·5-smooth)
``N \ge \text{oversample}\cdot(2H+1)``. `oversample=2` (default) projects
products of up to three retained harmonics without aliasing; `oversample=1`
gives the minimal ``N \ge 2H + 1``. An explicit `samples=N` must satisfy
``N \ge 4H + 1``. Exponential devices have no alias-free sample count: refine
`H` and `samples` independently and compare the results.

### Solvers

- **Residual.** Real FFTs synthesize the unknowns at the samples, the circuit's
  evaluator computes ``q`` and ``f`` per sample, and a forward FFT projects them
  and applies ``i\omega_k`` to the charge. Cost ``O(N\cdot\text{devices} + n N \log N)``.
- `solver=:direct` assembles the sparse real-coordinate HB Jacobian and
  factors it with KLU. The sparsity pattern is built once per solve (again only
  if more device entries become time varying) and the values are refilled in
  place each Newton iteration, so later iterations (and
  continuation steps) only refactor numerically, reusing the symbolic analysis.
- `solver=:krylov` uses inexact Newton with restarted GMRES and a right
  preconditioner that is block diagonal in the harmonics
  (``\bar G + i\omega_k \bar C`` with time-averaged device Jacobians). A stalled
  GMRES falls back to the direct solver when the problem is small enough,
  otherwise it raises [`NonlinearConvergenceError`](@ref).
- `solver=:auto` (default) uses the direct solver when
  ``n(2H + 1) \le 2000`` (`direct_limit`).

Newton accepts a solution when the scaled residual infinity norm is at most
`atol + rtol·max(1, ‖source‖)`, with Armijo backtracking; domain-invalid trial
points are rejected. Failures raise [`NonlinearConvergenceError`](@ref) with
the reason (`:domain`, `:maxiter`, `:line_search`, `:singular`,
`:continuation`). The converged Jacobian is checked for singularity even when
its result storage is lazy.

### Reduced unknowns

By default (`reduce=:auto`) every Newton linear system is solved in a reduced
set of Fourier unknowns, an exact reformulation of the same equations:

- **Explicit branch currents** are eliminated at every harmonic. A branch row of
  the form ``\dot q(y) + a\,i + h(y) = 0`` with constant ``a`` (``q`` and ``h``
  independent of ``i``), whose current enters other rows only through constant
  coefficients, is added into those (KCL) rows; ``\Delta i`` is recovered from
  its own row. Josephson junctions, diodes, current–charge laws and
  `@device` elements with such a current state qualify.
- **Integral states** keep only their DC component. Rows
  ``C\,\dot z + F_{zz} z + F x = 0`` with constant coefficients give the other
  harmonics in closed form, ``z_k = -(i\omega_k C + F_{zz})^{-1} F x_k``: the
  Josephson phase (``\delta_k = V_k/(i k\omega\bar\varphi)``), inductor currents
  (``I_k = V_k/(i k \omega L)``), coupled inductors through the inverse inductance
  matrix, and linear flux or charge states of `@device` elements.

Eligibility is detected from the structure of the compiled circuit (constant
stamps and a trace of every device kernel), not from device names. V, E and H
branches, nonlinear inductors and states that steer the kernel's control flow
keep their unknowns. The reduced Jacobian is the exact Schur complement of the
full one, so it is singular exactly when the full Jacobian is (floating DC
gauges and superconducting loops are still rejected), and the DC rows are
unchanged. Newton iterates, residuals, line search and convergence are those
of the full formulation: `result.state`, `residual`, `residual_norm` and
`jacobian` cover all unknowns with the same layout and meaning, and iteration
counts match. On a 16-junction ladder at ``H = 15`` the factored Jacobian has
574 instead of 1550 real coordinates. `reduce=:none` solves the full
formulation; `solver=:auto` decides with the full size ``n(2H+1)`` in both
cases. Multi-tone HB and the nodal `HBProblem` are not reduced.

### Result Jacobians

All native HB frontends (general MNA, nodal and multi-tone) default to
`store_jacobian=:lazy`. `result.jacobian` remains an
`AbstractMatrix{Float64}` in the real Fourier coordinates below. Reading the
property, its `size` or its `eltype` does not materialize it. Entry access,
matrix operations, `lu`, `factorize`, `Matrix`, `copy` or `sparse` materialize
and cache the Jacobian on first use. `hb_jacobian(result)` always returns an
**owned materialized copy**: modifying that copy does not modify the result.
`copy(result.jacobian)` and `sparse(result.jacobian)` also return owned matrices.

Lazy storage snapshots the converged derivative data, including nonlinear
storage and linear blocks. Later changes to `result.state`, nodal
`result.voltage`, problem arrays, or a reused nodal workspace do not change
the stored linearization. Re-solve to obtain a new linearization.
Materialization is dense up to `dense_jacobian_limit=2000` real coordinates,
sparse above. To request eager storage explicitly, use
`store_jacobian=:auto` (the same threshold), `:dense` or `:sparse`.

Lazy storage does **not** make Newton or its safety checks lazy. The direct
solver still assembles and factors sparse Jacobians for Newton steps. Direct
general MNA and multi-tone solves also refactor the converged Jacobian
numerically in the Newton factorization; this singularity check is reused by
the lazy result, with dense conversion deferred. A factorization already valid
at exactly the converged iterate is not repeated. With `reduce=:auto` these
checks factor (or probe) the reduced Jacobian, which is singular exactly when
the full one is, and the lazy result keeps derivative snapshots of the full
Jacobian. Krylov solves instead check
preconditioner pivots and a deterministic GMRES probe, without assembling the
full converged matrix; only when that check fails on a direct-sized problem
(``n(2H + 1) \le 4 \cdot`` `direct_limit`) does a sparse factorization decide.
Their lazy results retain per-sample derivative snapshots until matrix access.

### Initial guesses and continuation

`operating_point=:auto` solves the DC operating point with the DC values of the
source spectra; an explicit [`NonlinearOperatingPoint`](@ref), an `initial`
Fourier matrix or a previous result are also accepted.

With `continuation=:auto` (default) a failed Newton solve is retried by
amplitude continuation ``b(\lambda) = b_\text{DC} + \lambda\, b_\text{AC}`` with
adaptive steps, secant predictors and, at folds, pseudo-arclength
continuation. Only a solution converged at ``\lambda = 1`` is returned.
`continuation=:always` skips the plain attempt and `:none` disables
continuation. `harmonic_steps=[2, 6]` (or `:auto`) first solves truncated
problems and warm-starts each larger one from the previous spectrum.

## Multi-tone (quasi-periodic) HB

```julia
p = MultiToneHBProblem(c, [f1, f2], DiamondTruncation(5);   # or BoxTruncation(H1, H2)
    source_spectra=Dict("v1" => Dict((0, 0) => 0.2, (1, 0) => A/2),
                        "v2" => Dict((0, 1) => A/2)))
r = solve_hb(p; operating_point=:auto)
im3 = node_voltage(r, "a")[mixing_index(p, (2, -1))]   # at 2f1 − f2
mixing_frequencies(p)                                   # Hz per state column
```

Each retained mixing vector ``m`` gives the frequency ``m \cdot f``, represented
once by its positive-frequency representative (columns sorted by frequency,
DC first). Devices are evaluated on an ``N_1 \times N_2 \times \dots`` torus grid with
a multidimensional real FFT. The solvers, continuation and keywords are those
of the single-tone problem; results are [`MultiToneHBResult`](@ref)s.
Commensurate tones are allowed; Josephson phase unknowns are not.

## Frequency-domain linear blocks

S-parameter data, rational models and arbitrary admittance functions enter
DC, AC and HB analyses as [`LinearBlock`](@ref)s:

```julia
filt = read_touchstone("filter.s2p")
blk = LinearBlock(filt, ["a", "out"])   # port i: terminal i to ground
# also LinearBlock(model::RationalModel, ...), LinearBlock(f -> Y(f), [("p", "n")]);
# dc=Y0 or dc=:constant when the data have no f = 0 sample
p = NonlinearHBProblem(c, f0, H; source_spectra, linear_blocks=[blk])
r = solve_hb(p; operating_point=:auto)
ac = solve_ac(c, Frequency(f); operating_point=solve_dc(c, [blk]), linear_blocks=[blk])
```

A block adds its port admittance exactly at every retained frequency (all
mixing frequencies for multi-tone problems). A [`Network`](@ref) is converted
to admittances after linear interpolation of S inside its sampled band;
rational models are evaluated exactly. Blocks can also be listed among the
`instances` of a [`ModelAssembly`](@ref), so that the analyses include them
without the keyword. The following are required, not inferred:

- **DC:** a real `Y(0)`. A network without an `f = 0` sample is rejected
  unless `dc=Y0` or `dc=:constant` (hold the lowest sample's conductance) is
  given.
- **Band:** frequencies outside the sampled band are errors.
- **Finite admittance:** an ideal DC short between ports has no admittance;
  keep it in the netlist or include its series resistance.
- **Causality and passivity** are not enforced; interpolated tables are
  acausal between samples. For a causal, passive model use
  [`vector_fit`](@ref) (see [RF networks](rf-networks.md#Vector-fitting)).

A block has no transient meaning. For transient analysis, use a
[`LinearStateSpaceBlock`](@ref) built from a rational model (see
[Devices](devices.md#Linear-state-space-blocks)).

## Small-signal response and covariance mixing

```julia
delta = hb_small_signal(result, delta_source)       # J δx = δsource
J = hb_jacobian(result)                             # owned copy
voltage_covariance = hb_covariance(result, forcing_covariance)
```

[`hb_small_signal`](@ref) solves the linearized HB equations about the periodic
operating point, including conversion between harmonics. Perturbations must be
commensurate with ``f_0`` and inside the retained harmonics; this is not a
general sideband (Floquet) analysis.

The real-coordinate layout of the Jacobian, used by both rows (current
residuals) and columns (voltages), is
`[DC(all nodes); Re(harmonic 1)(all nodes); Im(harmonic 1)(all nodes); …]`;
[`hb_coordinates`](@ref) and [`hb_coefficients`](@ref) convert between it and
Fourier matrices. [`hb_covariance`](@ref) propagates a real-coordinate current
covariance ``C`` as ``J^{-1} C J^{-T}`` (equivalently
`linearized_covariance(hb_jacobian(result), C)`). The result is in V²/Hz only
if ``C`` is in A²/Hz in exactly these coordinates. This is deterministic
covariance mixing: it does not generate cyclostationary device noise or convert
power-wave densities into nodal current forcing. For a proper complex
covariance ``C_b = E[b b^H]`` the packed real covariance is
``\tfrac12\begin{bmatrix}\mathrm{Re}\,C_b & -\mathrm{Im}\,C_b\\ \mathrm{Im}\,C_b & \mathrm{Re}\,C_b\end{bmatrix}``,
permuted into HB order. `examples/experiments/hb_noise.jl` in the repository
shows a complete mapping.

## Threading

`solve_hb(...; threads=:auto|true|false|k)` splits the time samples into
fixed chunks, each evaluated by its own evaluator, and factors the
per-harmonic preconditioner blocks concurrently. Results are bitwise identical
to the serial path. `:auto` uses threads when Julia has several and
``n \cdot N \ge 4096``.

## Nodal HB for programmatic circuits

[`HBProblem`](@ref) is a nodal formulation for circuits given directly as
nodal admittances `Y(k f₀)` and nonlinear two-terminal branches; it uses the
same FFT/Krylov engine:

```julia
f0, H = 1e6, 5
Y = zeros(ComplexF64, 1, 1, H + 1)
for k in 0:H
    Y[1, 1, k+1] = 1/100 + im * (2π * k * f0) * 100e-12
end
source = zeros(ComplexF64, 1, H + 1)
source[1, 1] = 0.002
source[1, 2] = 0.0005                     # 1 mA peak sinusoidal drive
problem = HBProblem(f0, H, Y, source;
    devices=[HBBranch(Diode(; saturation_current=1e-8), 1)])
result = solve_hb(problem; workspace=HBWorkspace(problem), atol=1e-12, rtol=1e-9)
waveform = hb_waveform(result, collect(range(0, 1/f0; length=201)))
```

`Y` has shape `(nodes, nodes, H+1)` (or is a callable `Y(frequency_hz)`,
sampled once at construction), and `source` holds nodal current injections of
shape `(nodes, H+1)`. Node `0` is ground; `HBBranch(device, positive, negative=0)`
carries current from the positive to the negative node. All linear branches
must be stamped into `Y`; ideal voltage sources and other auxiliary unknowns
need the compiled-circuit formulation above. `HBProblem(f0, H, network::Network, source)`
uses the ports of a sampled network, which must cover DC and every retained
harmonic, and `HBProblem(f0, H, circuit; nodes=...)` reduces a linear netlist to
the retained nodes.

[`HBWorkspace`](@ref)`(problem; samples=8H+1)` holds the time grid and FFT
plans and can be reused for problems of the same size (workspaces are not
thread-safe). The default `8H + 1` samples is conservative; at least `4H + 1`
avoid aliasing of cubic products. [`hb_residual`](@ref) and
[`hb_jacobian`](@ref) evaluate without solving, for example on a finer grid to
check a solution.

Nonlinear branches implement analytic current and conductance, and for charge
storage both charge and capacitance:

```julia
struct SmoothDevice <: AbstractNonlinearDevice
    conductance::Float64
    charge_scale::Float64
end
CircuitDynamics.device_current(d::SmoothDevice, v::Real) = d.conductance * tanh(v)
CircuitDynamics.device_conductance(d::SmoothDevice, v::Real) = d.conductance / cosh(v)^2
CircuitDynamics.device_charge(d::SmoothDevice, v::Real) = d.charge_scale * tanh(v)
CircuitDynamics.device_capacitance(d::SmoothDevice, v::Real) = d.charge_scale / cosh(v)^2
```

Charge and capacitance default to zero. Methods must return finite values
and consistent derivatives. Built-in branches are
[`PolynomialDevice`](@ref) (ascending-power current and charge polynomials)
and [`Diode`](@ref) (Shockley equation without junction charge, series
resistance or breakdown; overflow raises `DomainError` instead of clamping).
For general devices use the compiled-circuit formulation with
[`@device`](@ref) or the SPICE models.

## Performance

On an RC ladder with a catalog diode at every node (402 unknowns, ``H = 15``,
64 samples) a solve takes about 0.02 s (4 Newton and 6 GMRES iterations); one
matrix-free Jacobian product takes about 0.2 ms and allocates nothing. The
stored sparse Jacobian has 4.3·10⁵ nonzeros (about 5 MB), where a dense one would
need 1.24 GB. With four threads the full solve takes 16 ms instead of 22 ms at
402 unknowns and 241 ms instead of 294 ms at 4002 unknowns; serial parts
(Jacobian assembly, FFTs, GMRES products) limit the gain. Measurement
conditions are listed on [Performance](performance.md).

## Limitations

- No autonomous (oscillator) HB: the fundamental must be imposed by a source.
- Convergence does not establish uniqueness or dynamical stability of the
  periodic solution.
- No cyclostationary device-noise models.
- Time-dependent behavioral sources (`time` in a `B` source) are not
  periodic and are rejected.
- The nodal `HBProblem` supports two-terminal branches only.
