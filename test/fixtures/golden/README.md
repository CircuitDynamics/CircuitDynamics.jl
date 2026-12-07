# Independent circuit golden gate

These eight small fixtures are **not simulator snapshots**. Six are closed-form
circuit solutions. Two use an independent explicit scalar voltage ODE, classical
RK4, and direct Fourier quadrature. Neither regeneration nor the ordinary gate
uses LTspice, Python, optional packages, or network access. The regeneration
program does not import CircuitDynamics. Only the gate constructs/solves package circuits.

Run from any directory (replace the absolute worktree path if necessary):

```sh
OPENBLAS_NUM_THREADS=1 julia \
  --startup-file=no --project=. \
  test/regression/run.jl
```

Regenerate the committed TOML data with the same invocation, replacing `run.jl`
with `regenerate.jl`. Regeneration explicitly rejects unconverged nonlinear
references. References were generated with Julia 1.11, Float64 arithmetic.
The reference equations below, exact netlists, model parameters, source
coefficients, initial conditions, sampling grids, solver accuracy caps, and
per-probe physical tolerances are all committed. There are 121 TD points per
circuit, six AC frequencies, and at most 12 nonnegative-frequency HB coefficients.

## Circuits and analytical provenance

Write `s = j 2πf`. Voltages are positive-to-negative terminal differences; branch
currents run from the netlist's positive terminal to its negative terminal.
AC uses **peak** phasors. HB uses
`v(t) = V₀ + 2 Re Σ(k≥1) Vₖ exp(j 2π k f₀ t)`, so `Vₖ` is half-peak.
Every linear HB reference is the analytical transfer evaluated at each harmonic,
times its independently specified complex source coefficient. DC is solved
separately; it never divides by `s` at zero.

| Fixture | Distinct topology / experiment | Independent reference |
| --- | --- | --- |
| 01_bridge | Loaded, unbalanced five-resistor Wheatstone bridge | Exact two-node KCL, including the finite bridge resistor. Differential voltage, bridge current, and signed voltage-source current; DC/AC/constant TD/complex multitone coefficients. |
| 02_rc | Series R, shunt C low-pass driven from an ideal voltage source | `H=1/(1+sRC)`; zero-charge step `v=Vs(1−exp(−t/RC))`. Voltage-source current is `−Vs exp(−t/RC)/R`. |
| 03_rl | Series R, shunt L, initially zero inductor current | `Hᵥ=sL/(R+sL)`, `Hᵢ=1/(R+sL)`; `vL=Vs exp(−tR/L)`, `iL=Vs(1−exp(−tR/L))/R`. |
| 04_series_rlc | Voltage-driven series RLC, free ringdown from C=1 V, L=0 A | `Hc=1/(1+sRC+s²LC)`, `Hi=sC Hc`; `α=R/(2L)`, `ωd=√(1/(LC)−α²)`, `vc=exp(−αt)(cos ωdt+α sin ωdt/ωd)`, `iL=−exp(−αt) sin ωdt/(Lωd)`. |
| 05_rc_ladder | Two unequal, mutually loaded RC sections | `D=C1 C2 s² + [C1 g2+C2(g1+g2)]s+g1g2`; `Hnear=g1(g2+sC2)/D`, `Hfar=g1g2/D`. If `p1,p2` are the two negative roots, `vfar=Vs[1+(p2 exp(p1t)−p1 exp(p2t))/(p1−p2)]`, `vnear=vfar+R2C2 dvfar/dt`. |
| 06_parallel_rlc | Current-driven parallel RLC, initially C=0 V, L=0 A | `Z=sL/(1+sL/R+s²LC)`, `Hi=1/(1+sL/R+s²LC)`; `α=1/(2RC)`, `v=Is exp(−αt) sin ωdt/(Cωd)`, `iL=Is−v/R−C dv/dt`. This has a DC inductor current and zero DC node voltage, unlike the series ringdown. |
| 07_diode | Shockley shunt diode with both junction and diffusion charge, fed through R | Independently bracketed DC root and scalar ODE below; linearized analytical AC; periodic scalar-ODE Fourier coefficients. |
| 08_nonlinear_charge | Cubic-charge shunt capacitor fed through R | Exact DC, analytical differential-capacitance AC, independent scalar ODE and periodic Fourier coefficients. |

The bridge uses `g1=1/R1, …, g4=1/R4, g=1/R5`,
`aa=g1+g2+g`, `bb=g3+g4+g`, `D=aa·bb−g²`.
Then `Va/Vs=(g1·bb+g·g3)/D`, `Vb/Vs=(aa·g3+g·g1)/D`.
The source current is `−g1(Vs−Va)−g3(Vs−Vb)`.
These expressions are evaluated directly, not by a package MNA solve.

## Nonlinear independent integration and convergence

For both nonlinear circuits the series feed current is
`iR=(u(t)−v)/R`, with `u(t)=bias+amplitude cos(2πf₀t)`.
Source current is `−iR`, including displacement current.

* Diode: `I(v)=Is expm1(v/Vt)`, `g(v)=Is exp(v/Vt)/Vt`,
  `Q(v)=Cj v+τ I(v)`. Integrate
  `dv/dt=[(u−v)/R−I(v)]/[Cj+τg(v)]`.
  DC uses 80 bracketed bisections of `v+R I(v)−bias=0`; it does not call Newton
  or device methods. The parameters are exactly the unclipped Shockley law,
  with no inferred breakdown, depletion charge, or temperature model.
* Capacitor: `Q(v)=C0 v+αv³/3`, `I(v)=0`. Integrate
  `dv/dt=(u−v)/[R(C0+αv²)]`. DC is exactly the source bias.

Both small-signal voltage gains are
`1/[1+R g(vdc)+sR Cdiff(vdc)]`;
source-current gain is
`−[g(vdc)+s Cdiff(vdc)]/[1+R g(vdc)+sR Cdiff(vdc)]`.
The AC drive amplitudes are explicitly those in the fixture netlists.

TD starts from the independently obtained DC voltage, **not** from the periodic
solution or the equilibrium of the cosine drive at `t=0`. RK4 independently
integrates to each saved point with maximum step `T/2048` and `T/4096`.
Periodic references settle for 60 periods, then sample one whole additional
period with 2048 and 4096 equally spaced points, omitting the duplicate endpoint.
Each coefficient is computed directly as
`Σ v(t_j) exp(−j 2π k j/N)/N`; no FFT/HB packing or solver reconstruction is used.
This quadrature converges rapidly for these smooth periodic signals.

In charge coordinates the diode contracts at at least 2000 s⁻¹; the capacitor,
whose voltage remains within the drive bounds −0.2…0.4 V, contracts at at least
2380 s⁻¹. Thus 60 periods suppress the initial-condition error by more than
`exp(−142)` in both cases. Each fixture records the coarse/fine voltage and
current-coefficient differences, final cycle-closure error, and discarded
harmonic amplitudes checked through harmonic 32. Generation requires voltage
refinement < 2e−10 V, current-coefficient refinement < 2e−12 A, and cycle closure
< 2e−12 V. Recorded differences are much smaller. The nonlinear HB voltage/current
floors (2 µV / 20 nA) additionally allow finite harmonic truncation; they do not
confuse a tiny Newton residual with physical accuracy.

## Gate accuracy, independence, and future solvers

Each probe uses the pointwise criterion
`|actual−reference| ≤ absolute_tolerance + relative_tolerance·|reference|`.
There is no array-norm tolerance that can hide a bad small harmonic. Static
voltage/current floors are 1 nV / 10 pA, with relative tolerance 1e−7.
AC separately checks complex phasors, magnitude, and wrapped phase (20 µrad)
where the amplitude is meaningful; zero DC/AC observables are protected by the
physical absolute floors.

TD voltage floors are 0.4 mV with 0.2% relative tolerance. Current floors are
2 µA with 0.2% relative tolerance, except the rapidly ringing series-RLC current,
which needs a 10 µA floor near zero crossings (~33 mA peak). The gate asks the
solver for 199 output samples, then **linearly interpolates onto the independent
121-point common grid**, with no extrapolation. These TD allowances cover
interpolation curvature and numerical integration, not just rounding.
The explicit `maxstep` accuracy caps do not assert a fixed-step algorithm.
Linear HB retains three harmonics with nonzero complex multitone input;
nonlinear HB retains nine/eleven harmonics with a single cosine input.

The gate imports public APIs only and never inspects matrix types, step counts,
Newton iteration counts, or internal MNA rows. Future sparse matrices and adaptive
TD may change freely. The small interpolation helper has explicit endpoint,
unequal-grid, duplicate-time, and extrapolation-rejection tests. The gate also
exercises `HBProblem`/`solve_hb`/`hb_waveform` on the RC circuit in addition to
`solve_harmonics` and the general nonlinear HB solver.

Validated against baseline `54a36b4` source via branch `cleanup/solver-contracts`
at `aa732ba` (the source/model/extension trees are identical); no root test
include is owned here.

Executed standalone evidence: **293/293 assertions passed**, 55.9 s test time,
58.14 s whole-process wall time (including Julia loading/JIT), with
`OPENBLAS_NUM_THREADS=1`, `--startup-file=no`, and the absolute worktree project.
The entire golden directory occupies 108 KiB on disk, well below 2 MB.
