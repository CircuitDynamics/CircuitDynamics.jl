# Transient simulation with shared component models: feasibility

> **Design record.** This document records a design investigation for
> contributors (December 2026; it predates the adaptive nonlinear transient engine). It describes the code and the options considered at
> that time; where it differs from the
> [user manual](https://circuitdynamics.github.io/CircuitDynamics.jl/), the
> manual describes the current behaviour. See [the index](README.md) for the
> other design records.

**Decision: feasible for explicit lumped constitutive models, but not by simply
inverse-transforming the existing arbitrary `Y(f)` or measured `Network`.**
Build one component-law layer and generate DC, frequency-domain, harmonic-balance
(HB), and transient equations from it. A circuit modified nodal analysis (MNA)
descriptor DAE is the appropriate extension. The investigation itself did not
implement a transient solver; the follow-up adapters below now do.

**Follow-up implementation:** [netlist support](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/netlists/) now provides
linear R/L/C and independent-source MNA stamps, shared `K,E` descriptors,
DC/AC/harmonic solves, RF port extraction and retained-node HB reduction.
The [linear transient adapter](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/netlists/#Linear-transient-analysis) now uses
the same descriptor for trapezoidal/backward Euler integration, index-1 topology
checks, explicit storage initialization, source breakpoints and energy balance.
The resonator example persistently tests settled TD/AC/HB convergence.
The capability inventory below records the original investigation, before that
implementation. A [moving-boundary adapter](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/nanowires/#Hotspots-in-netlists) additionally
integrates internal hotspot resistance with adaptive implicit steps and
localized events; standalone thermal SNSPD and galvanic n-tron models are
described in [nanowires](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/nanowires/).
The later [nonlinear foundation](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/#Nonlinear-primitives) now supplies smooth
charge/flux-law MNA for a declared index-1 subset. General higher-index
reduction and shared hybrid-event authoring remain future work; historical
statements below about missing transient integration describe the original
investigation, not the current delivered capability.

Investigation date: 2026-12-05. Scope was limited to
[network containers](../../src/network.jl), the original
[nodal HB implementation](../../src/analysis/harmonic_balance/nodal.jl),
[noise](../../src/analysis/noise.jl),
[network embedding](../../models/rf/network_embedding.jl),
[extension documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/harmonic-balance/), [HB documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/harmonic-balance/)
and [package metadata](../../Project.toml).
No media, connection, benchmark, or other implementation files were inspected.
The runtime experiment below used Julia 1.11.1, standard libraries, and selected
inspected source files; no packages were installed or production code changed.
The concurrently added [series-RLC contract](../../models/primitives/series_rlc.jl)
discussed below was added in
parallel with this investigation; that file and its benchmarks were not
inspected or independently tested here. Links now point to the
structurally migrated implementations; obsolete source line anchors were
removed rather than presented as current evidence.

## 1. What exists, and what is missing

| Current evidence | Reusable capability | Transient gap |
| --- | --- | --- |
| [`Network`](../../src/network.jl) stores finite S samples, frequency grid, references, and wave definition. | Frequency-domain port representation and S/Y conversion. | No internal states, energy/initial conditions, impulse-response history, or causal realization is stored. Construction does not require passivity or causality. |
| [`interpolate`](../../src/network.jl) is Cartesian linear interpolation of S and references, rejecting extrapolation. [`ispassive`](../../src/network.jl) checks singular values at sampled frequencies. | In-band frequency resampling and a sampled power-wave passivity check. | Neither operation establishes causal continuation, global passivity, or a unique time-domain model. |
| [`HBProblem`](../../src/analysis/harmonic_balance/nodal.jl) accepts finite sampled nodal Y or a callback sampled once at `0:f0:H*f0`; DC is exactly real. | Linear nodal embeddings can be supplied by a future circuit compiler. Active/nonsymmetric Y is allowed intentionally. | It discards any knowledge of underlying dynamics. No MNA current unknowns or ideal-voltage-source constraints are represented by this interface. |
| [`AbstractNonlinearDevice`](../../models/nonlinear/legacy_devices.jl) supplies `device_current`, `device_conductance`, optional `device_charge`, and `device_capacitance`. | Already nearly the desired shared voltage-controlled constitutive API. Branch orientation and derivatives are explicit. | No flux/current-controlled inductive law, internal device states, temperature evolution, hysteresis, or solver-owned history in this legacy interface. |
| [`PolynomialDevice`](../../models/nonlinear/legacy_devices.jl) shares Horner evaluation between each law and its derivative. [`Diode`](../../models/nonlinear/diode.jl) supplies Shockley current/conductance. | Existing devices can be evaluated at instantaneous transient voltages without inventing new current formulas. | The legacy `Diode` has **zero charge**; the later catalog diode/diffusion-charge model is a separate constitutive implementation. |
| [`_hb_evaluate!`](../../src/analysis/harmonic_balance/nodal.jl) evaluates current and charge in collocation time, projects them, and adds `ikω Qk` with the full capacitance contribution to the Jacobian. | Existing HB already uses time-domain laws to construct frequency-domain nonlinear equations. | Those time samples are a periodic collocation grid, not integration steps, and do not model startup or arbitrary initial conditions. |
| [`solve_hb`](../../src/analysis/harmonic_balance/nodal.jl) is dense damped Newton; [`hb_waveform`](../../src/analysis/harmonic_balance/nodal.jl) synthesizes a periodic solution. | Nonlinear residual/Jacobian techniques, signs, and coefficient conventions. | `initial` is a Fourier Newton guess, not physical capacitor charge or inductor flux. HB convergence does not establish dynamical stability. |
| [Network embedding](../../models/rf/network_embedding.jl) adds the `Network`-to-HB constructor using interpolation and S/Y conversion. | A useful frequency-domain bridge. | No causal model fit or time stepping; coverage must include DC and all harmonics. Ideal shorts can make conversion singular. |
| [Package metadata](../../Project.toml) declared only `LinearAlgebra` and `Printf` runtime dependencies, Julia compatibility `1.10`, at this investigation checkpoint. | A small standard-library foundation. | External ODE/DAE, delay, stochastic, FFT and fitting backends were not part of that runtime environment. |

The legacy [HB scope](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/harmonic-balance/) excludes transient integration
by that solver. The [embedding contract](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/harmonic-balance/) explicitly excludes
guessed DC behavior, extrapolation, and causal fitting. This is a model/solver
extension, not an overlooked switch in the present HB solver.

### Series RLC model added in parallel

A parallel change added an immutable `SeriesRLC(resistance, inductance,
capacitance)` model, now in [primitive definitions](../../models/primitives/series_rlc.jl),
with Float64 fields, `R>=0`, and
`L,C>0`. Its reported frequency-domain API includes:

* `rlc_impedance(model, hz) = R + iωL + 1/(iωC)`, rejecting DC;
* `rlc_admittance(model, hz)`, with the physical series-branch limit zero at DC;
* `resonance_frequency` and `quality_factor`, including extra series resistance;
* `series_rlc` producing a two-port frequency response via a combined formula
  finite at DC and at lossless resonance.

This is a useful **existing single-source parameter object**, not a transient
state model. A future adapter should consume its same R/L/C values to generate
resistive conduction, capacitor charge `q=C*vC`, and inductor flux `phi=L*i`,
rather than introducing an unrelated transient RLC definition. The frequency
impedance expression itself does not supply capacitor voltage or inductor
current initial conditions.

The series-RLC example uses `R=5 ohm`, `L=1 uH`, `C=1 pF`, with 50-ohm source
and load resistances: `f0=159.154943 MHz` and loaded `Q≈9.524`.
Its capacitor-voltage HB embedding uses

```math
Y_C(\omega)=i\omega C+\frac{1}{R+100+i\omega L},\qquad
j_C(\omega)=\frac{V_{\mathrm{drive}}(\omega)}{R+100+i\omega L}.
```

These are different coordinates from the total series-branch admittance:
`Y_C(0)=1/(R+100)` is finite and nonzero even though the **total series branch**
is open at DC. A future transient cross-check must retain the same 100-ohm
external loading and compare the capacitor voltage, not confuse it with a
two-port power-wave amplitude. Both embeddings can arise from the same
component/MNA representation by eliminating different internal variables.

No transient states, time solver, or causal measured-S realization were added
under that reported contract. Its frequency-domain parity/performance
results therefore do not establish transient accuracy or solver performance;
the independent descriptor probe below remains the evidence for this report's
transient feasibility conclusion.

## 2. One constitutive model, several equation generators

Use volts, amperes, coulombs, webers, seconds, and hertz consistently. For a
two-terminal voltage-controlled branch, positive current goes from its positive
terminal to its negative terminal, with voltage `v = vp - vn`:

```math
i_{\mathrm{branch}}(t)=i(v(t))+\frac{d}{dt}q(v(t))
                     =i(v(t))+q'(v(t))\dot v(t).
```

For a current-controlled inductive branch:

```math
v_{\mathrm{branch}}(t)=\frac{d}{dt}\phi(i(t))
                     =\phi'(i(t))\dot i(t).
```

Here `phi` is flux linkage, not a separate independently specified voltage law.
Conductance, capacitance, and differential inductance must be derivatives of
these **same** functions. A nonlinear `C(v)` definition without an integrated
`q(v)` is insufficient for conservative charge accounting. Likewise do not
freeze `C(v)` or `L(i)` while independently defining the nonlinear storage law.

### Proposed API sketch — not implemented

Preserve the existing device methods and dispatch; add shared branch/topology
containers and a flux-law capability without renaming the existing public API.
The names `Branch`, `Circuit`, `device_flux`, `device_inductance`, `compile_mna`,
and the solver adapters below are proposals, not available functions:

```julia
# Existing constitutive hooks, usable by both future transient and current HB:
device_current(device, v)       # i(v), A
device_conductance(device, v)   # derivative di/dv, S
device_charge(device, v)        # q(v), C
device_capacitance(device, v)   # derivative dq/dv, F

# Proposed current-controlled storage hooks:
device_flux(device, i)          # phi(i), Wb
device_inductance(device, i)    # derivative dphi/di, H

# Proposed topology and equation generation, not solver-specific formulas:
circuit = Circuit([
    Branch(Resistor(20.0), :source, :a),
    Branch(Inductor(1e-3), :a, :b),
    Branch(Capacitor(1e-6), :b, :ground),
    Branch(VoltageSource(drive), :source, :ground),
])
model = compile_mna(circuit)
dc_problem(model)
frequency_problem(model, frequencies)
hb_problem(model, f0, H)
transient_problem(model, tspan; initial_charge, initial_flux, initialization)
```

Sources also need one shared representation: DC values, analytic waveforms,
and explicitly normalized periodic Fourier coefficients. A nonperiodic pulse
has a transient waveform but need not have a finite single-fundamental HB
representation. Unsupported capabilities should be explicit, not approximated
silently. An existing `AbstractNonlinearDevice` can be adapted into `Branch`
without changing its constitutive methods.

The compiler, not a device, owns states, node indices, incidence signs, sparse
structure, integration history, and source constraints. Do not make constitutive
evaluation mutate state: HB repeatedly evaluates arbitrary trial waveforms.
For genuinely stateful devices, extend to equations for internal state and its
charge/flux; a hysteretic device cannot be represented by `i(v), q(v)` alone.
Validate derivatives against independent finite differences; optional automatic
differentiation could generate derivatives later, but is not a present dependency.

### Linear stamps derived from these laws

For a voltage branch incidence column `a`, let `vbranch = a' * vnodes`.
Let `s = iω` for frequency evaluation, with the existing positive exponential
convention. The following are consequences of the constitutive laws, not
independent device formulas:

| Component | Shared law | Transient contribution | Frequency contribution |
| --- | --- | --- | --- |
| R | `i(v)=v/R`, `q=0` | KCL `a*(a'v)/R` | Nodal Y stamp `a*a'/R`. |
| C | `i=0`, `q(v)=C*v` | KCL `a*C*a' * vdot` | Nodal Y stamp `s*C*a*a'`; zero at DC. |
| L | `phi(i)=L*i` | Extra branch current `iL`; KCL `a*iL`, branch row `a'v-L*idotL=0`. | Same MNA rows with `a'v-s*L*iL=0`. Only for nonzero s may this be eliminated to `a*a'/(s*L)`. |
| Ideal V source | Prescribed terminal voltage `e(t)` | Extra current `iV`; KCL `a*iV`, constraint `a'v=e(t)`. | Same constraint with the source Fourier coefficient. No huge-conductance substitute is required. |

**Inductors cannot be memoryless `device_current(v)` branches.** Their current
is an auxiliary unknown. At DC, `1/(sL)` is undefined, but the actual ideal
inductor equation is the finite constraint `a'v=0`. This is the key reason to
retain MNA instead of insisting that every component be a finite nodal Y.

## 3. Circuit descriptor DAE, initialization, and DC constraints

For incidence matrices `AR, AC, AL, AV`, linear branch diagonals `G, C, L`,
and `x = [v; iL; iV]`, one consistent sign convention is:

```math
E\dot x+Kx=b(t),\qquad
E=\begin{bmatrix}A_CCA_C^T&0&0\\0&-L&0\\0&0&0\end{bmatrix},\quad
K=\begin{bmatrix}A_RGA_R^T&A_L&A_V\\A_L^T&0&0\\A_V^T&0&0\end{bmatrix},
\quad b=\begin{bmatrix}j(t)\\0\\e(t)\end{bmatrix}.
```

`E` is normally singular; its signed blocks are equation coefficients, **not**
the energy metric. Do not invert it to manufacture an ODE. The linear problem
requires a regular descriptor pencil `K+sE` and a suitable DAE index, not an
invertible mass matrix or an invertible DC `K` in every physically valid circuit.

For nonlinear voltage charge and inductive flux, generate instead:

```math
\frac{d}{dt}Q(x)+F(x,t)=0,
```

where the nodal block of `Q` contains signed branch charges, the inductor block
contains `-phi(iL)`, and the voltage-source block is zero. `F` contains
conduction currents, branch-current KCL, voltage constraints, and sources.
This preserves discrete charge/flux conservation when implicit steps use
differences of `Q`, rather than an independently approximated capacitance.

Two implementation options must not be confused:

* A charge-discretized implicit step has Jacobian
  `sigma*Qx + Fx` for its chosen step coefficients.
* A fully implicit continuous residual `Qx(x)*xdot + F(x,t)` has derivatives
  that also include `Qxx(x)` contracted with `xdot`. For example a nonlinear
  capacitor contributes `q''(v)*vdot` to its state Jacobian. Supplying only a
  frozen capacitance would be wrong. Alternatively introduce explicit charge
  and flux state variables with algebraic constraints `zq=q(v)`, `zphi=phi(i)`;
  this yields constant derivative coefficients at the cost of more unknowns.
  Do not assume nonlinear charge is safely invertible everywhere.

### Structural failures and initialization policy

At DC, capacitor currents vanish and inductors impose ideal short constraints.
Purely capacitive floating nodes can have undetermined DC voltages; ideal
inductor loops can have undetermined currents; redundant voltage constraints
can be rank deficient; parallel unequal ideal voltage sources are inconsistent.
These are different from merely having singular `E`. Capacitor/voltage-source
loops and inductor/current-source cutsets can create higher-index DAEs.
Start with documented index-1 topologies and diagnose unsupported cases;
index reduction or physically specified parasitics is a later extension.
Do not silently insert guessed DC admittances or enormous shunts.

Initial conditions belong to independent storage variables: charge/capacitor
voltage and flux/inductor current. Solve algebraic node/source constraints and
consistent derivatives so `F_DAE(xdot0,x0,t0)=0`, including any necessary
constraint derivatives. Some requested storage values conflict with ideal
sources; reject or explicitly report the values an initialization policy changes.
A DC operating point is a useful default guess, not a substitute for arbitrary
physical initial conditions. Lossless rings can have valid nonzero stored energy
even when a DC solve does not uniquely determine it.

Offer distinct future policies: checked supplied conditions; DC equilibrium;
and a constrained consistency solve preserving specified storage variables.
Switches and source breakpoints need event handling and reinitialization.
Capacitor voltage/charge and inductor current/flux are continuous across finite
nonimpulsive excitation; ideal incompatible jumps can require impulses and
should not be hidden by an integrator.

## 4. Reusing the compiler in frequency-domain and HB analysis

For linear components, use **the same** `K+sE` stamps for AC and `E,K` for
transients. Eliminate auxiliary variables through a Schur complement only
where its block is nonsingular. This can feed the existing `HBProblem(Y, source)`
for compatible networks. Both admittance and the equivalent current source
must be reduced; reducing Y alone loses the effect of an ideal voltage drive.
For general ideal constraints or singular reductions, implement an MNA HB
problem with current unknowns and voltage-equation rows, rather than forcing
the current nodal API to accept them.

For nonlinear devices with Fourier convention `exp(+ikωt)`:

```math
I_{\mathrm{branch},k}=\mathcal F_k[i(v)]+ik\omega\,\mathcal F_k[q(v)],
\qquad V_{L,k}=ik\omega\,\mathcal F_k[\phi(i_L)].
```

The first formula is already used by
[`_hb_evaluate!`](../../src/analysis/harmonic_balance/nodal.jl).
The second is the analogous proposed inductive extension. Project the
**nonlinear charge/flux waveform**, not `C(Vk)*Vk` or `L(Ik)*Ik`.
Use the same `di/dv`, `dq/dv`, and `dphi/di` for each solver's Jacobian.
DC storage-derivative contributions are exactly zero, while ideal inductor
voltage constraints remain. Future MNA HB rows have different units (A versus
V); add row/unknown scaling rather than applying the existing all-current
residual tolerance unchanged.

A fixed operating-point small-signal response uses differential
conductance/capacitance/inductance. The existing
[`hb_small_signal`](../../src/analysis/harmonic_balance/commensurate_small_signal.jl) is instead the
linearization of a retained periodic HB solution, including inter-harmonic
mixing in its packed coordinates. It is not arbitrary-offset Floquet analysis
or a transient propagator. HB is most useful for a stable settled periodic
response; startup, switching, initial energy, or unstable periodic branches
require a dynamical interpretation.

## 5. Why arbitrary Y and measured S are not enough

A finite array of complex samples is compatible with many extrapolations,
impulse responses, and internal realizations. It does not specify DC if DC was
not measured, unmeasured high-frequency behavior, initial stored energy,
causality, or port delay history. Merely requiring exactly real DC and
conjugate symmetry for negative frequencies does not resolve this.

Even causal stable rational interpolation is nonunique: a real, strictly proper
perturbation proportional to
`prod(s^2 + omega_j^2)/(s+a)^(2m+1)`, `a>0`, vanishes at all m measured
positive/negative frequency pairs but changes the response elsewhere.
This example establishes nonuniqueness, not passivity of that perturbation.
An arbitrary Y callback can also describe an active or noncausal response.

The runtime experiment accepted `S(f)=exp(+i*2π*f*tau)` as a `Network`,
reported sampled `ispassive=true`, and accepted the HB embedding. Under the
documented positive-exponential convention this S represents a **time advance**,
not a causal delay. Thus a sampled unit-magnitude check is not a causality test.
The callback test also accepted negative real conductance and invoked the
callback only at the four retained frequencies.

An inverse DFT of measured samples gives a band-limited, finite-window,
periodically wrapped response under chosen extensions; it does not uniquely
recover a physical transient model. Missing DC, frequency spacing, negative
frequency symmetry, bandwidth, feedthrough, delay, windowing, and prehistory
must be addressed explicitly. Group delay estimation in
[`group_delay`](../../src/network.jl) does not provide those guarantees.

### Proposed causal linear-embedding path

Support an explicit state-space/descriptor embedding, for example:

```math
\dot z=Az+Bv,\qquad i=C_o z+Dv+E_\infty\dot v,
\qquad Y(s)=D+sE_\infty+C_o(sI-A)^{-1}B.
```

The same realization evaluates frequency response and stamps transient state
equations; it also gives meaningful initial states. `sEinf` accommodates an
explicit capacitive asymptote instead of pretending every admittance is proper.
Stable rational fits need real coefficients/conjugate poles, fit residual
reports, justified DC/asymptotic assumptions, and passivity enforcement for
models claimed passive. Explicit lossless marginal modes require special care
rather than forcing them into a strictly decaying fit.

[SINTEF's official Vector Fitting description][vf] verifies that measured or
computed multiport responses can be fitted into state-space models and that
rational fitting and passivity enforcement are separate steps. This is a
recommended future technique, **not an existing fitter in this project**.
Stable poles alone do not establish passivity. Verify a fitted Y as positive
real, or an S realization as bounded real with fixed positive-real power-wave
references, using appropriate global tests/enforcement rather than just the
current sampled checker.

Normalize measured wave definitions and references explicitly, preferably to
fixed real port references before a time-domain wave embedding. Frequency-varying
complex reference impedances are not an instantaneous real physical resistor.
S-to-Y conversion can be singular for ideal constraints; a wave/state-space
embedding plus voltage/current port constraints may avoid that conversion, but
its instantaneous algebraic loops must still be well posed. Validate fit error
both on held-out frequency points and with independent time/energy checks.
The fitted model is an explicit approximation with a declared bandwidth, not
the uniquely recovered physical circuit.

### Delays and distributed lines

An ideal delay contributes `exp(-s*tau)` and requires previous values/history;
it is not exactly a finite rational lumped realization. Distributed, dispersive,
or frequency-dependent-loss lines may require convolution kernels, recursive
convolution/rational state approximations, explicit delay states/history, or a
spatially discretized model. HB can evaluate their periodic frequency responses,
but that does not supply startup prehistory.

Extract long propagation delays before fitting residual dynamics where
appropriate; otherwise rational order can grow greatly. Specify prehistory and
initial line energy, track delay-induced discontinuities, and test passivity
of approximations. A `DelayDiffEq` method-of-steps adapter is one possible
future route for an appropriate delay formulation [official solver guide][dde];
it is not a universal automatic solver for every distributed network.

## 6. Noise: stationary, periodic, and transient are distinct

* **Current stationary RF noise:** [`AbstractNoiseModel`](../../src/analysis/noise.jl)
  returns one-sided outgoing-wave covariance in W/Hz.
  [`ThermalNoise`](../../src/analysis/noise.jl) uses `kT*(I-S*S')` for passive
  networks with positive real power-wave references. White, shot, and flicker
  models define spectral densities, not time trajectories.
  [`ShotNoise`](../../src/analysis/noise.jl) requires an explicit
  current-to-wave transfer; it does not infer the circuit impedance.
  [`flicker_noise_psd`](../../src/analysis/noise.jl) rejects DC.
* **Current periodic HB linearization:** [`hb_covariance`](../../src/analysis/harmonic_balance/commensurate_small_signal.jl)
  and [`linearized_covariance`](../../src/analysis/noise.jl) propagate a supplied
  covariance with inverse Jacobians. The
  [extension contract](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/harmonic-balance/) requires correct real-coordinate
  current forcing, quadrature factors, units, and wave/current transfer.
  It does not generate cyclostationary device noise or arbitrary-offset
  sidebands. Periodically modulated noise requires two-time correlations or
  harmonic/sideband correlation data, not one scalar PSD per time.
* **Future transient noise:** requires stochastic source/process definitions,
  correlation/filter states or histories, sample-path interpretation,
  initialization, and stochastic integration consistent with the DAE. A
  time-dependent Shockley current might motivate locally modulated shot noise,
  but that physical approximation is not specified by the present `ShotNoise`.
  Gaussian diffusion, Poisson events, and colored noise are different models.
  Bias dependence, stochastic calculus conventions where relevant, and
  bandwidth must be explicit.

Ideal white noise is distribution-valued, not an ordinary finite value held
constant at each adaptive step. With one-sided constant density `S1` and a
two-sided convention `S2=S1/2`, the variance of a time-averaged source over
`dt` is `S1/(2dt)`; this follows from integrating its delta correlation.
It is not a license to redraw independent values whenever an adaptive solver
evaluates its residual or retries a step. Colored and 1/f sources need specified
low/high cutoffs or causal shaping models, with corresponding memory.
An ideal `1/f` spectrum cannot simply be extended to DC.

For stationary conditions, [`integrate_noise_psd`](../../src/analysis/noise.jl)
integrates a supplied one-sided density over its frequency grid; W/Hz becomes
watts, not automatically a voltage sample variance. For a future linear
transient state model, covariance evolution and ensemble/time-PSD validation
are additional capabilities. Keep them out of the first deterministic
transient milestone.

## 7. Optional future Julia solver dependencies

At the time of this report the dependency contract was standard-library-only.
(Update: the runtime dependencies are FFTW, ForwardDiff, KLU,
Krylov, PrecompileTools and StaticArrays besides standard libraries; SciML and
Symbolics remain weak dependencies loaded as package extensions.) Add solver adapters
as opt-in extensions or a separate environment after choosing supported Julia
and solver versions; this report changes no dependencies.

According to the official SciML [DAE solver guide][dae]:

* Constant-mass, index-1 formulations can use stiff Rosenbrock methods such as
  `Rodas5P`/`Rosenbrock23` from `OrdinaryDiffEqRosenbrock`, or suitable BDF
  methods from `OrdinaryDiffEqBDF`.
* A fully implicit residual can use `Sundials.IDA` for Float64, or the Julia
  implicit `DFBDF` path. Choose based on formulation, scale, types, and actual
  benchmarks; neither is proof that an unreduced high-index circuit is supported.
* The guide cautions that nonconstant mass matrices are not directly supported
  by its mass-matrix path. Nonlinear q/flux therefore needs a fully implicit
  formulation or an explicit charge/flux-state reformulation, not blindly
  `ODEProblem` with a voltage-dependent C matrix.

The [official initialization guide][init] distinguishes checking consistent
conditions from solving an initialization problem. `CheckInit` should not be
confused with a consistency solver; `NoInit` deliberately skips safeguards.
Index-1 consistency algorithms and eventual ModelingToolkit-assisted
structural/index reduction are options to evaluate, not present features.
Package subdivisions and reexports evolve; pin versions compatible with this
project's Julia floor instead of assuming current documentation's imports work
unchanged on every Julia 1.10 environment.

Use implicit stiff integration with error control and source breakpoints.
Trapezoidal integration is useful for conservative smooth RLC checks, but
can show numerical ringing for stiff/discontinuous excitation; compare BDF
or other suitably damping methods. Explicit RK is not a general circuit-DAE
solution. FFT acceleration, delay support, stochastic solvers, and fitting
should be separate dependency/feature decisions.

## 8. In-memory runtime evidence

The experiment executed `/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia`
with `--startup-file=no --project=. -`, sending code through stdin. It included
only `network.jl`, `harmonic_balance.jl`, and `simulation.jl` in an isolated
module with `LinearAlgebra`; it did not import the full package.

### Descriptor RLC validation

Topology: ideal voltage source → R → L → C → ground.
Parameters: `R=20 ohm`, `L=1e-3 H`, `C=1e-6 F`.
Unknowns: `[vC, vA, vSource, iL, iVSource]`.
The same linear descriptor was used for integration and frequency/HB reduction:

```julia
using LinearAlgebra

function rlc_descriptor(R, L, C)
    g = 1/R
    E = diagm([C, 0.0, 0.0, -L, 0.0])
    K = [0.0 0  0 -1 0;
         0   g -g  1 0;
         0  -g  g  0 1;
        -1   1  0  0 0;
         0   0  1  0 0]
    return E, K
end

E, K = rlc_descriptor(20.0, 1e-3, 1e-6)
function unforced_probe(E, K; dt=2.5e-7, steps=4000)
    x = [1.0, 0, 0, 0, 0] # consistent initial capacitor voltage/current
    A, B = lu(E/dt + K/2), E/dt - K/2
    for _ in 1:steps
        x = A \ (B*x)      # trapezoidal descriptor step, no E inversion
    end
    return x
end
x = unforced_probe(E, K)
@assert abs(x[3]) < 1e-12

# Frequency port reduction from that SAME descriptor:
function reduced_port(E, K, f, b)
    M, aux = K + im*2pi*f*E, 2:5
    Y = M[1:1,1:1] - M[1:1,aux]*(M[aux,aux] \ M[aux,1:1])
    j = b[1:1] - M[1:1,aux]*(M[aux,aux] \ b[aux])
    return Y, j
end
```

This executable illustration is a numerical feasibility probe, **not a
production solver**, adaptive algorithm, or complete component compiler.
Its hand-assembled descriptor is single-source across the two numerical
domains; it does not prove the proposed public component API is implemented.

For unforced ringdown, with `vC(0)=1 V`, `iL(0)=0`, define
`alpha=R/(2L)=10000 s^-1`, `wd=sqrt(1/(LC)-alpha^2)=30000 rad/s`:

```math
v_C(t)=e^{-\alpha t}\left(\cos(\omega_dt)+
             \frac{\alpha}{\omega_d}\sin(\omega_dt)\right),\qquad
i_L(t)=-\frac{e^{-\alpha t}\sin(\omega_dt)}{L\omega_d}.
```

Errors were maximum absolute errors over 1 ms, measured against these
independent analytic expressions:

| Step, s | Voltage error, V | Current error, A |
| --- | --- | --- |
| `1e-6` | `9.74066556e-5` | `3.10527509e-6` |
| `5e-7` | `2.43514989e-5` | `7.76331816e-7` |
| `2.5e-7` | `6.08786436e-6` | `1.94083768e-7` |

Each halving reduced voltage error by approximately four, as expected for
second-order trapezoidal integration. At the finest step, maximum midpoint
KCL residual was `1.01e-15 A` and branch/source constraint residual was
`1.34e-14 V`. For stored energy `W=(C*vC^2+L*iL^2)/2`, the per-step defect in
`Wnew-Wold+dt*R*((inew+iold)/2)^2` was at most `2.01e-22 J` across these
runs. Initial stored energy was `5e-7 J`.

An initial exploratory assertion demanded current error below `2e-6 A` even
at the coarsest step and failed (`3.105e-6 A`). The complete rerun used an
appropriate coarse bound and explicitly asserted error reduction above 3.9
per refinement, alongside the energy bound; all final assertions passed.
This was a test-threshold adjustment, not a change of circuit equations.

### Settled Fourier cross-check and existing HB reuse

With a `1 V` peak sine source at `f0=5000 Hz`, integrate for 20 periods,
800 samples per period, then compute the positive-frequency coefficient
over the last period. The independent voltage transfer is:

```math
V_{C,1}=\frac{-i/2}{1-LC\omega^2+i\omega RC}.
```

Runtime results:

```text
last-period DFT:   -0.7954285771274243 - 0.01649468172445201im V
analytic V1:      -0.7954321297369721 - 0.016507685812051528im V
relative error:    1.69439043e-5
shared-descriptor reduced HB vs analytic error: 2.82e-16 V
```

Both the HB admittance and source were obtained from `reduced_port`, not
independent RLC admittance formulas. The source coefficient is `-0.5im`,
matching HB's **half-peak**, not RMS, convention. The experiment used a
direct DFT sum to keep dependencies at standard libraries; it did **not**
test an FFT implementation. A future FFT must use the same `1/N`
normalization and sample times, without a duplicated period endpoint.

### Constitutive and capability probes

* An existing `PolynomialDevice` with
  `i(v)=0.01v`, `q(v)=2e-6v+1e-6v^3` was reused directly in
  `i(v)+device_capacitance(v)*vdot`. At `v=0.2 V`, `vdot=3 V/s`, current was
  `0.00200636 A`; an independent centered time-difference of `q` agreed to
  `1.56e-17 A`. This verifies shared nonlinear-charge evaluation locally,
  **not** full nonlinear diode time integration.
* The acausal time-advance S probe passed sampled `ispassive` and the
  `Network`-to-HB constructor on `[0,1000,2000,3000] Hz`.
* An active `Y(f)=-0.01+i*2πf*1e-6` callback was accepted and was evaluated
  only at `[0,1000,2000,3000] Hz`.

These checks support lumped descriptor feasibility and existing-law reuse.
They do not establish production robustness, stiffness performance, high-index
initialization, arbitrary measured-data realization, delays, stochastic
simulation, or performance benchmarks.

## 9. Practical implementation phases and acceptance criteria

1. **Shared constitutive/topology layer and equation compiler.**
   Adapt existing current/charge devices; add linear R/C laws, flux-law L,
   ideal sources, incidence matrices, unit/orientation conventions, and
   capability declarations. Generate DC and `K+sE` from the same stamps.
   Adapt the `SeriesRLC` parameter object into those stamps
   without creating a second transient-only RLC parameter/model definition.
   Validate derivatives and branch signs; reject floating/inconsistent ideal
   constraints with actionable diagnostics. Preserve existing nodal HB APIs.
2. **Deterministic linear transient MVP with checked initialization.**
   Support documented regular index-1 lumped RLC circuits and arbitrary
   consistent stored energy. Add solver adapters rather than a second set
   of device equations. Reproduce analytic underdamped, critical, and overdamped
   RLC ringdown, source steps, DC limits, and constraint residuals. Check
   energy loss and input-work balance with refinement; test invalid initial
   conditions and ideal-source conflicts.
3. **Dual-domain validation and MNA HB compatibility.**
   Cross-check AC response, transient FFT after settling, and existing HB
   when Schur reduction is valid. Use integer periods, explicit startup
   rejection, half-peak Fourier coefficients, uniform resampling, no duplicate
   endpoint, and time-step/harmonic convergence. Extend HB unknowns for
   ideal constraints only where nodal reduction cannot work. Test high-Q and
   stiff time-scale-separated circuits using implicit methods; HB convergence
   alone must not be interpreted as a stable transient attractor.
4. **Nonlinear charge and flux.**
   Reuse `i,q,phi` and verified derivatives, with Newton/domain control and
   solver-consistent Jacobians. Introduce a charged-diode model by composing
   the existing Shockley current law with one continuous physical q law,
   not duplicating current formulas in a transient diode.
   Ensure q and its derivative join continuously across piecewise junction
   charge regions; test reverse/forward transitions, capacitor-charge
   continuity under finite drives, KCL, charge conservation, and pulse-to-HB
   agreement after settling. Junction/diffusion charge, series resistance,
   and physical validity limits must be stated. Test nonlinear inductive
   energy using `integral(i*dphi/di, di)` and capacitive energy using
   `integral(v*dq/dv, dv)`, not blindly `Li^2/2` or `Cv^2/2`.
5. **Optional causal measured-network and distributed embeddings.**
   Add explicit state-space imports and rational fitting with declared DC,
   bandwidth, asymptote, stability, passivity, and fit-error policy. Validate
   held-out data and transient energy before integrating into circuits.
   Add delays/convolution/history as separate supported model classes;
   do not claim exact time behavior for arbitrary S samples.
6. **Noise only after deterministic dynamics are validated.**
   Define stationary process normalization, causal colored-noise filters,
   periodic device-noise mappings, and stochastic DAE semantics separately.
   Validate ensemble covariances/PSDs against linear stationary theory and
   supplied periodic linearizations before nonlinear transient-noise claims.

**Recommended immediate milestone:** a shared R/L/C + ideal-source descriptor
compiler and deterministic index-1 transient adapter, validated by ringdown,
energy balance, and settled AC/HB Fourier agreement. Existing nonlinear
current/charge methods provide a strong reuse foundation. Arbitrary Y callbacks
and finite-band measured S remain explicitly frequency-only until the user
provides, or deliberately accepts, a causal dynamical realization.

## Official external references

Only public official sources were used for external solver/fitting
recommendations; no project source was sent to external services.

* [SciML: Mass Matrix and Fully Implicit DAE Solvers][dae] — formulation-specific
  solver families, mass-matrix limitations, and initialization choices.
* [SciML: DAE Initialization][init] — checking versus solving consistency and
  the hazards of skipping initialization.
* [SciML: DDE Solvers][dde] — method of steps, history/lag handling, and stiff
  delay formulations.
* [SINTEF: Vector Fitting][vf] — rational multiport state-space modeling and
  separate passivity enforcement.

[dae]: https://docs.sciml.ai/DiffEqDocs/stable/solvers/dae_solve/
[init]: https://docs.sciml.ai/DiffEqDocs/stable/features/dae_initialization/
[dde]: https://docs.sciml.ai/DiffEqDocs/stable/solvers/dde_solve/
[vf]: https://www.sintef.no/en/software/vector-fitting/
