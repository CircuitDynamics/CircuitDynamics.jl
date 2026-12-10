# Time-domain superconducting nanowires: executable models and literature

> **Design record.** This document records a design investigation for
> contributors (source review of 5 December 2026). It describes the code and the options considered at
> that time; where it differs from the
> [user manual](https://circuitdynamics.github.io/CircuitDynamics.jl/), the
> manual describes the current behaviour. See [the index](README.md) for the
> other design records.

Source review: 5 December 2026. Scope: SNSPD electrothermal transients,
nanocryotrons (nTrons), and an independently implemented Julia model using only
standard libraries. This is a model-selection and verification contract, **not**
a claim of fabrication validation, microscopic photon-detection prediction, or
exhaustive bibliographic coverage.

## 1. Implementation contract and principal conclusions

1. **The `nanowireDynamic` model in `qnngroup/snspd-spice` is a
   lumped, hybrid moving-normal-domain model.** Its continuous state is hotspot
   resistance; its discrete state is superconducting/normal. Material thermal
   parameters determine a boundary velocity. It does not solve a distributed
   temperature field, electron/phonon kinetic equations, or Maxwell propagation.
2. **Photon inputs in this model are synthetic current triggers.** A current
   pulse lowers the switching threshold. Neither pulse charge nor its energy
   has a calibrated optical interpretation. It is not a quantum efficiency,
   dark-count, absorption, or stochastic latency model.
3. **The latest root library, the bundled examples, the 2018 paper, and the
   newer thermal extension are different references.** Pin the exact variant
   when comparing traces. The latest root thermal extension has unresolved
   parameters and dangerous limiting behavior; it is not a sound default.
4. **A dependency-free Julia implementation is practical.** Constant-inductance
   circuit ODEs, moving-boundary resistance, event-driven switching, or a
   fixed-volume thermal network require no external packages. A finite-volume
   thermal field is also possible without packages, but is a separate,
   substantially stiffer model with spatial convergence requirements.
5. **An nTron is not an SNSPD with a renamed photon port.** A real nTron has
   galvanically connected gate/choke/channel branches, current redistribution,
   and local heat transfer. Initially superconducting gate and channel states,
   their own Joule powers, and a physically specified coupling are necessary.
   An electrically isolated thermal gate is hTron-like, not a complete nTron.
6. **Conserve power in any new thermal reduction.** Electrical resistance
   dissipates `I²R`; add that heat once. Reciprocal internal heat flows cancel
   in the total energy balance. Use fixed thermal volumes or explicitly account
   for enthalpy transported by moving boundaries.

Recommended implementations should expose at least two separately named
approximations: a **Berggren/Kerman moving-boundary SNSPD model**, and a
**lumped electrothermal surrogate** for residual heating/coupled devices.
Neither should be advertised as a verbatim implementation of all upstream
variants.

**Implementation follow-up:** the shared source-equation helpers are now used
by the [netlist hotspot adapter](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/nanowires/#Hotspots-in-netlists), including original
qualitative Figure 1-1 operating-regime traces. The independently formulated
[`GalvanicNTron`](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/nanowires/#nTron-models) adds conserved
gate/drain/source current summation and shared-path inductive energy/Joule heat,
alongside the preserved thermal-gate surrogate. These additions do not change
the reference distinctions or claim distributed/experimental validation.

## 2. Public source provenance, revisions, and permissions

The public repository was cloned to `upstream/snspd-spice`. The retained clone
includes its original `LICENSE`; no upstream source was installed into package
production code by this review.

| Reference | Exact revision / source |
|---|---|
| SNSPD repository reviewed | [`3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28`](https://github.com/qnngroup/snspd-spice/tree/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28), commit dated 2026-08-02, “add thermal parameters as default SpiceLine arguments” |
| Root model | [`snspd.lib`](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib) |
| Installation/numerics | [`README.md`](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/README.md) |
| Permissions | [MIT `LICENSE`](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/LICENSE), introduced in commit `32a76c1` on 2017-10-11 |
| Example-specific legacy model | [`examples/relaxation-oscillations/snspd.lib`](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/examples/relaxation-oscillations/snspd.lib); last modified by `67b997ac9a6c5aea62193bdc285287d16e367dd9`, 2018-01-30 |
| Later nTron compact reference, inspected read-only | [`qnngroup/ntron-spice`, `3a48c891ea16fc176c6c53a26a86463341d94c9f`](https://github.com/qnngroup/ntron-spice/tree/3a48c891ea16fc176c6c53a26a86463341d94c9f), particularly [`ntron/ntron.lib`](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/ntron/ntron.lib) |

The MIT SNSPD license permits adaptation, provided its permission notice and
any applicable copyright notice remain with copies/substantial portions. The
exact upstream license is also retained separately as
[`licenses/snspd-spice-MIT.txt`](../../licenses/snspd-spice-MIT.txt), copied
without added attribution headers or textual changes from
[`LICENSE` at `3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28`](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/LICENSE).
That file is 1040 bytes, ASCII with LF line endings, and has SHA-256
`e78f28382ac236a42dcbc16caaaaf2e76da55ddc67053a8bcb3aabdfc72df9cc`.
The notice originated in
[`32a76c1dee872ad55fa31c23abafd43ec1cd4763`](https://github.com/qnngroup/snspd-spice/commit/32a76c1dee872ad55fa31c23abafd43ec1cd4763).
It contains the MIT grant, notice-retention requirement, and disclaimer, but
**no explicit copyright-holder/year line**; none was invented in the exact
copy. Source attribution and revision provenance belong in documentation
alongside the preserved notice. Root `LICENSE` and `NOTICE` are not changed
by this review.

The
checked nTron repository tree has **no license file**; public visibility is not
a license to copy or adapt its implementation. Use it for inspection and
comparison, and independently implement equations from cited literature unless
permission is obtained. Papers have their own copyrights: link to author-hosted
full texts rather than redistributing their PDFs or copying their source code.

All five bundled example libraries have identical SHA-256
`feb70dddba0841ecd29f32efc49c1a08e5e04fac207f5623457211a307d9c538`.
The latest root library has SHA-256
`6e233a34c68e28f0b535fb889205626e57c21634a5d991034535fb83ca428710`.
These are not interchangeable reference fixtures.

Important [history](https://github.com/qnngroup/snspd-spice/commits/master/):

- 2017: original models and examples; 2018: BCF fixes.
- [`5e581595e210f24093cc03fa5cf09dbb1bf763e2`](https://github.com/qnngroup/snspd-spice/commit/5e581595e210f24093cc03fa5cf09dbb1bf763e2),
  2020-07-09: hotspot voltage uses current **through its behavioral resistor**
  instead of total inductor current. This matters when a parallel normal-state
  limiter carries significant current. Bundled examples still predate this fix.
- 2023: nonlinear-inductor convergence changes, including a parallel resistance.
- 2024: numerical regularization `delta` restored to `0.01`; timestep advice.
- 2025: capacitor/parallel-limiter integration replaced by `sdt` and a resistance
  guard; explicit `.machine` state tracking added.
- [`1fb618d79f821aaeecb3095ecf8fe86e95acc9c1`](https://github.com/qnngroup/snspd-spice/commit/1fb618d79f821aaeecb3095ecf8fe86e95acc9c1),
  2026-02-18: temperature-dependent critical current and a thermal extension.
  The commit itself describes the thermal model as “seems slightly broken.”
- 2026: constriction dependence and temperature-dependent inductance updates.

### 2.1 Exact source-line index

Every link below is pinned to the reviewed revision. Primary-paper equation
numbers are given in Section 4; these lines are the **implemented** formulas,
which need not be identical to a paper or to another repository revision.

| Implemented fact | Exact source lines |
|---|---|
| Root dynamic ports, geometry/material defaults | [`snspd.lib` 132–141](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L132-L141) |
| Root `Jc`, inductivity, resistance bound, `ψ`, `v0`, switching/retrapping currents | [146–168](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L146-L168) |
| Root trigger gain and numerical `δ` | [171–180](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L171-L180) |
| Root flux, hotspot branch-current voltage, auxiliary photon port | [194–202](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L194-L202) |
| Root SC/N state, both-polarity trigger, strict reset predicate | [211–218](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L211-L218) |
| Root regularized boundary ODE, upper guard, SC integral reset | [223–227](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L223-L227) |
| Root BCF declarations versus unresolved `Jc`/`Isw` | [34–62](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L34-L62) |
| BCF polarity switches, current hysteresis, voltage thresholds | [100–120](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L100-L120) |
| Legacy dynamic defaults, constants, and `δ=0.005` | [example library 131–175](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/examples/relaxation-oscillations/snspd.lib#L131-L175) |
| Legacy flux, inductor-current hotspot voltage, parallel limiter | [181–194](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/examples/relaxation-oscillations/snspd.lib#L181-L194) |
| Legacy current/voltage state predicate, capacitor integration and restoring switch | [201–221](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/examples/relaxation-oscillations/snspd.lib#L201-L221) |
| Thermal variant defaults and unresolved `Tsub`/`Jc_0K` references | [240–285](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L240-L285) |
| Thermal flux, total-current voltage source and parallel limiter | [319–326](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L319-L326) |
| Thermal state transitions, heating/cooling, heat-capacity fits and bath offset | [339–375](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L339-L375) |
| Thermal `Isw(T)`, retrapping, `ψ(T)` singularity and normal-volume dynamics | [383–402](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/snspd.lib#L383-L402) |
| nTron geometry/constants and suppression scale | [`ntron.lib` 4–79](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/ntron/ntron.lib#L4-L79) |
| nTron gate branch, common node, gate state and growth | [86–108](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/ntron/ntron.lib#L86-L108) |
| nTron empirical channel suppression, not a thermal-state equation | [113–117](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/ntron/ntron.lib#L113-L117) |
| nTron source/drain/channel topology and distinct state/growth predicates | [124–193](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/ntron/ntron.lib#L124-L193) |

## 3. Executable SNSPD model variants

### 3.1 Latest `nanowireDynamic`: equations, topology, and states

In the pinned root library, the subcircuit ports are
`gate, gatereturn, drain, source`. Gate is an auxiliary input current through
a 1 Ω sensing resistor; it is not galvanically connected to the detector.
The electrical detector branch is a kinetic inductor in series with a
behavioral hotspot resistor. Ancillary state/resistance nodes are mathematical
variables, not physical circuit branches or temperatures.

Use SI quantities: wire length `l`, width `w`, thickness `d`, normal sheet
resistance `Rsq`, substrate temperature `Tb` (upstream `Tsub`), critical
temperature `Tc`, volumetric heat capacity `cv`, wire thermal conductivity
`κ`, and areal thermal-boundary conductance `hc`. The constriction factor is
`C`; it is not a heat capacity.

The implemented material and switching definitions are:

```text
Jc   = C Jd0 [1 - (Tb/Tc)²]^(3/2)
Isw  = Jc w d
ρ    = Rsq d
Rmax = Rsq l/w
ψ    = Rsq (Jc d)² / [hc (Tc - Tb)]
v0   = sqrt(hc κ/d) / cv
Ihs  = sqrt(2/ψ) Isw
```

`ψ` is dimensionless; `v0` is m/s; `Ihs` is the current at stationary domain
boundaries. With `Jc` already containing `C`, this latest formula makes `Ihs`
independent of `C` after algebraic cancellation. The old model instead used
unconstricted `Jc` in `ψ` and included `C` in `Isw`; do not silently mix them.

Let `a = ψ(I/Isw)²`. While normal and the source's resistance guard is open:

```text
dRhs/dt = (2 Rsq v0/w) (a - 2) / [sqrt(max(a - 1, 0)) + δ].
```

This follows from `Rhs = Rsq lhs/w`, with **two** moving boundaries. The
unregularized Kerman/Berggren expression is meaningful for `a > 1`;
`a = 2` gives stationary boundaries; `a > 2` grows the normal region.
The real-part square root and `δ` continuation below the pole are numerical
choices, not new measured material physics.

The root state machine is initialized superconducting and evaluated at 1 ps:

```text
SC -> N : abs(I) - Isw + 10 abs(Iph) > 0
N  -> SC: abs(I) - Ihs < 0
SC      : reset the resistance integral to zero
```

The strict `>`/`<` inequalities are part of the source contract: at exactly
`Isw-10|Iph|` or `Ihs`, respectively, that rule does not fire and the prior
state is retained. Trigger and reset depend on **absolute** wire current.
For an otherwise symmetric circuit, reversing the bias and wire-current
sign reverses the output voltage, while leaving the resistance/temperature
trajectory and Joule heat invariant. Reversing this synthetic photon-current
polarity also leaves its threshold effect unchanged. Preserve these
properties in a two-polarity test; do not replace the rules by a positive-
current-only comparison or a sign-dependent optical-energy source.

The hotspot terminal voltage is `Vhs = max(Rhs,0) Ihs_branch`, with the
**branch current**, not the stationary-hotspot parameter also named `Ihs`
above. In the latest model there is no parallel `Rmax` limiter across the
hotspot, so its branch current and inductor current coincide.

Source behavior has important hybrid details:

- `sdt` evolves resistance only when `N` and `Rhs < Rmax`; this is a derivative
  guard, **not** an exact projection into `[0,Rmax]`. A timestep can overshoot.
- The guard suppresses negative derivatives as well when the bound is reached.
- On the first normal-to-SC state transition, `sdt` resets resistance to zero.
  Consequently the latest state machine imposes an abrupt collapse at `Ihs`,
  rather than allowing a long, continuously cooling domain below `Ihs`.
- The terminal `max(Rhs,0)` is continuous but not differentiable at zero.
  State transitions, strict inequalities, reset, and bounds are nonsmooth.
  The model is hysteretic if `ψ > 2`, so `Ihs < Isw`.
- Recommended Julia bound projection and event localization are explicit
  numerical improvements; they change edge-case behavior versus the source.
  A bounded moving-domain implementation should use
  `Rdot=max(f(I),0)` at `R=0`, `Rdot=min(f(I),0)` at `R=Rmax`,
  and `Rdot=f(I)` in the interior, plus the specified SC reset.
  This preserves inward motion instead of freezing both signs at the upper
  bound. It is **not** the source's literal guard.

The source's current-dependent inductor is defined by **flux**, not directly
by differential inductance:

```text
Δ0/kB      = 1.76 Tc
Δ(Tb)/kB   = (Δ0/kB) tanh[1.74 sqrt(Tc/Tb - 1)]
Lsq        = (1.38e-12 Rsq/Tc)
             Δ0 / {Δ(Tb) tanh[Δ(Tb)/(2 kB Tb)]}
L0         = Lsq l/w
Φ(I)       = L0 I / {2 cos[0.67 asin(C I/Isw)] - 1}
Vinductor  = dΦ/dt
```

The source stores the gap in kelvin-equivalent units, so its argument is
`orderParamT/(2*Tsub)`, without a separate numerical `kB`. The displayed
physical notation above makes that conversion explicit.
For an ODE in current, the actual coefficient is `dΦ/dI`, **not** just the
factor multiplying `I`. If temperature also changes, include
`(∂Φ/∂T) dT/dt` or explicitly choose constant inductance. The `asin` domain
requires `|C I/Isw| <= 1`; an overbiased resistive simulation can leave it.
The denominator has an additional pole at
`|C I/Isw| = sin[π/(3*0.67)]`, slightly **below** one, and becomes negative
before the `asin` endpoint. With the latest default `C=1`, at `I=Isw` its
factor is approximately **-110.10**, not a positive inductance. Thus the
default nonlinear flux is unsafe even immediately near the switching
threshold. The historical `0.6 I/Isw` argument avoids that endpoint in normal
operating currents. A positive-domain restriction, constant `L`, or a repaired
fit must be explicit; any saturation/clamp is an additional approximation.

The inductor also has `Rser=1e-12 Ω` and `Rpar=1e6 Ω`. These are convergence
helpers; they break an otherwise exact ideal superconducting circuit and must
be included or explicitly neglected in a comparison.

### 3.2 Parameters, usable domains, and default ambiguity

These are **source defaults**, not universal NbN constants:

| Parameter | Latest root `nanowireDynamic` | Units |
|---|---:|---|
| `length` | 1e-6 | m |
| `width` | 100e-9 | m |
| `thickness` | 4e-9 | m |
| `sheetRes` | 400 | Ω/square |
| `Tc` | 10.5 | K |
| `Tsub` | 2 | K |
| `Jd_0K` | 50e9 | A/m² |
| `C` | 1 | dimensionless |
| `kappa` | 0.108 | W/(m K) |
| `Cheat` | 4400 | J/(m³ K) |
| `hc` | 50000 | W/(m² K) |
| `gain` | 10 | synthetic-trigger gain |
| `delta` | 0.01 | dimensionless numerical continuation |

Require positive geometry/material coefficients, `0 < Tb < Tc`,
`0 < C <= 1`, and `δ > 0`; use `ψ > 2` for an ordinary hysteretic device.
These conditions make the formulas usable, but are **not empirical validation
ranges**. The critical-current temperature fit in Yang et al. was measured
from 2 K to `Tc`, but used exponent **2**, not the **3/2** of the new root
and Nguyen model; the boundary formula additionally assumes substrate
temperature well below `Tc`.

The latest root geometry gives only roughly 0.53 nH. In contrast, the
2018 legacy library defaults to **100 nH**, derives length from its
`1.38e-12 Rsq/Tc` inductivity, and uses `Isw=20 µA` at `C=1`.
Berggren et al. report verification of the boundary model for
**L=6–605 nH, loads 20–1000 Ω, switching currents approximately 20 µA**.
The new 1 µm root default is therefore outside that cited inductance range.
For reference examples, use the cited 100 nH/20 µA/50 Ω circuit instead of
claiming the latest root defaults are experimentally verified.

An arithmetic check of the latest root defaults gives
`Isw=18.9215 µA`, `ψ=33.6963`, `Ihs=4.60977 µA`,
`v0=264.067 m/s`, `L0=0.526624 nH`, and `Rmax=4000 Ω`.
With constant `cv` and the *entire* 1 µm wire as heated volume,
`Cth=1.76e-18 J/K`, `Gth=5e-9 W/K`, and `Cth/Gth=0.352 ns`.
These derived quantities were checked numerically in Julia; their arithmetic
is not experimental validation.

The `.asy` symbols add further ambiguity: they specify `Tsub=4 K` and
`Jc=46e9 A/m²`, but the new root dynamic model internally defines `Jc` from
`Jd_0K`. The no-photon symbol exposes only ports 3 and 4 of a four-port
subcircuit. Do not assume symbol parameters and subcircuit defaults describe
one uniquely defined device; generate an explicit netlist for comparisons.

### 3.3 Photon forcing and circuit boundary conditions

The source comments say “1 µA in 2 ps pulse = photon,” while actual examples
use, for example, `PULSE(0 1u 20n 10p 10p 100p 20n 1000)`.
This is a threshold forcing signal, not joules or watts. A 1 µA input with gain
10 lowers the trigger threshold by 10 µA only while that pulse exists.
Its timing and amplitude must be resolved; a forced event API is acceptable
only if explicitly called a deterministic post-absorption nucleation model.

For a constant-inductance detector, ideal current bias `Ib`, and a purely
resistive shunt `RL`, the independently derived electrical equations are:

```text
L dI/dt = RL (Ib - I) - Rhs I
Vout    = RL (Ib - I)
Pwire   = I² Rhs
```

At SC equilibrium, `I=Ib`, `Rhs=0`, `Vout=0`. After the resistance disappears,
the recovery time is `τe=L/RL`; during a fixed resistive interval it is
`L/(RL+Rhs)`. With a voltage source and finite bias resistor, derive bias
current from the node voltage rather than replacing it identically by `Ib`.

No bath, shunt, or optical geometry is hidden inside the dynamic subcircuit.
They belong to its surrounding circuit. Example boundary conditions include:

- [Relaxation oscillations](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/examples/relaxation-oscillations/relaxation-oscillations-fully-dynamic.asc):
  2.08 V through 100 kΩ, 50 Ω shunt, 70 nH detector, no photon forcing,
  `.tran ... 0.1p uic`; intentionally overbiased startup.
- [Bias drift](https://github.com/qnngroup/snspd-spice/blob/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28/examples/snspd-biasing-drift/snspd-biasing-drift.asc):
  1.8 V with 100 kΩ source resistance, 100 nH/20 µA detector,
  1.5 nF **series AC-coupling capacitor** into a 50 Ω readout, photons every
  20 ns, maximum step 1 ps. Omitting this capacitor removes the bias-drift
  mechanism and is not the same validation circuit.

The README targets LTspice XVII, recommends maximum timesteps of 10 ps or
less, and describes “timestep too small” failures from hotspot integration or
overbias without a shunt. A 1 kΩ shunt is suggested as one convergence aid.
The latest `.machine` and `sdt` syntax is LTspice-specific; the older paper's
LTspice/WRSPICE experiments do not establish portability of the current file
to ngspice, another SPICE dialect, or a Julia solver.

### 3.4 Legacy dynamic and BCF models

The bundled `nanowireDynamic` uses a capacitor as its resistance integrator:
`Caux=w/(2 Rsq v0)`; a behavioral current supplies the normalized boundary
velocity; the auxiliary capacitor voltage represents ohms. A restoring switch
discharges that state when superconductivity is restored. Its state predicate
uses current threshold **or hotspot voltage**, rather than the new explicit
SC/N machine. `delta=0.005`; the nonlinear-inductor argument is `0.6 I/Isw`.
A physical parallel `Rmax` branch limits hotspot behavior. Thus it has
different saturation, current sharing, reset, and regularization behavior.
Its pre-2020 hotspot voltage uses inductor current, the documented historical
bug for near-full-normal hotspots.

`nanowireBCF` is an I–V **curve-fit** circuit: two current-controlled and two
voltage-controlled switches provide switching and polarity symmetry; a
hotspot plateau current source and a limiting resistor reproduce the normal
branch. It has no explicit temperature or hotspot-length state.
Legacy defaults use 2 minimum and 10 maximum squares, `epsilon=0.01`,
current thresholds `Isw` and `Isw(sqrt(2/ψ)+epsilon)`, and voltage threshold
`2 Rsq Ihs`. Switch resistances are 0.01 Ω and 1e9 Ω; voltage hysteresis
is zero while the current switches are hysteretic.

**Latest root BCF is not self-contained:** it declares `Jd_0K`, but references
`Jc` and `Isw` without defining either in that subcircuit. It requires repairs
or externally supplied parameters before it is a reproducible executable
reference. This finding is static source inspection, not an LTspice run.

### 3.5 Latest `nanowireDynTherm`: what is implemented and what is unsafe

This extension adds a single wire temperature and normal-volume state to the
moving-boundary model. It is still **lumped**, not a spatial thermal solver.
It combines:

- `Isw(T)=Ic0 [1-(T/Tc)²]^(3/2)` for `T<Tc`, otherwise zero.
- Temperature-dependent retrapping, `min(sqrt(2/ψ(T)) Isw(T), Isw(T))`.
- Phonon heat capacity `volume α T³`, normal-electron heat capacity
  `γ T Vnormal`, and a piecewise fitted superconducting-electron capacity
  for the rest of the wire.
- A temperature rise node plus bath offset source; cooling
  `Gv (T^n - Tb^n)` with `n=1`.
- Synthetic heating `gain abs(Iph)` with `gain=1000`, Joule heating
  `beta Rhs I²` with `beta=100`, and the same hybrid resistance integrator.
- A parallel `Rmax` limiter across the hotspot.

The root declares `Lind=200 nH, w=100 nm, d=4 nm, Rsq=300 Ω/square`,
`Tb=2 K, Tc=10 K, Jc=50e9 A/m², Gv=1e-9, C=0.5`.
`κ=0.108`, `cv=4400`, and `hc=50000` are separately hard-coded.
Its Debye/Fermi parameter choices are `TD=174 K`,
`Nph=1.16121545e28 m^-3`, `Ne=4.66e29 m^-3`, `EF=5 eV`, and exact
`kB=1.380649e-23 J/K`.
Those source values derive `γ=547.187 J/(m³ K²)` and
`α=7.11474 J/(m³ K⁴)`, **not** the `64.7` and `2.38` used in the
Nguyen preprint. These coefficients were numerically checked, reinforcing
that the repository extension and paper are not identical parameter sets.

Do **not** treat it as a working calibrated default:

1. `inductivity` refers to `Tsub`, although the subcircuit declares `Tb`;
   `Ic_0K` refers to `Jc_0K`, although it declares `Jc`. Both are unresolved
   without extra caller parameters.
2. At `T=Tc`, `ψ(T)` divides by `Tc-T`; above `Tc` its sign/domain is
   problematic, while hotspot velocity and flux divide by zero `Isw(T)`.
3. Its literal hotspot source uses **total inductor current**:
   `V=Rhs I(Lk)`, while a parallel `Rnorm` branch draws `V/Rnorm`.
   Thus the behavioral branch current is
   `I(Lk)(1-Rhs/Rnorm)`. This does not implement a passive
   `Rhs || Rnorm` limiter and can make the behavioral branch supply power
   if resistance overshoots `Rnorm`. Unscaled `Rhs I(Lk)²` does equal
   the **combined hotspot-terminal** power for this literal expression;
   it is not solely the behavioral branch's power. Actual branch partition
   and the heating multiplier must therefore be audited, not inferred
   from a resistor label.
4. Gains of 100 and 1000 are phenomenological multipliers, not a conserved
   electrical-to-thermal or calibrated optical power conversion.
   Moreover, if the integrated `Rhs` becomes negative, the terminal voltage
   is clipped to zero but `abs(Rhs I² beta)` can still inject positive heat.
5. Its normal volume changes with hotspot squares, but capacitive terms
   only account for `C(T,Vnormal) dT/dt`; there is no explicit phase-boundary
   enthalpy/volume-derivative term.
6. No explicit temperature initial condition or verified startup prescription
   is provided in the subcircuit. The bath voltage offset alone is not a
   general initial-condition proof for a nonlinear behavioral capacitor.

Repairing these issues creates a modified model. Source inspection establishes
the concerns; no claim is made that LTspice execution was performed here.

**Validation distinction:** the experimentally supported reference is the
Kerman boundary model in the reported device/load regime and the particular
comparisons in the Berggren paper. This does not validate every legacy
example netlist, its known pre-2020 bug, or the new 2026 thermal extension.
The legacy dynamic model has a useful, documented physical pedigree, but
source-pinned trace reproduction still requires an actual simulator run.
The latest thermal extension is explicitly **unsafe as an unmodified default**
because of unresolved symbols and singularities, not merely less accurate.

## 4. Primary literature: what can actually be verified

### Yang et al., 2007: distributed single-temperature electrothermal model

**J. K. W. Yang et al., “Modeling the Electrical and Thermal Response of
Superconducting Nanowire Single-Photon Detectors,” IEEE Transactions on Applied
Superconductivity 17, 581–585.**
[DOI](https://doi.org/10.1109/TASC.2007.898660);
[author-hosted full text](https://qnn-rle.mit.edu/documents/yang-1-2007.pdf).
Full text, not only the abstract, was consulted.

Section II and Fig. 1 discretize a 100 nm wide, 4 nm thick NbN wire on
sapphire into longitudinal segments. A **15 nm initially normal segment**
seeds the post-absorption calculation. Each segment has its own temperature;
normal/superconducting classification depends on current and local critical
current. In SI form the thermal balance is

```text
cv(T,state) ∂T/∂t =
    J² ρ(T,state) + κ ∂²T/∂x² - [hc(T)/d] (T - Tb).
```

For a conservative implementation with variable conductivity use
`∂x[κ(T,state) ∂xT]`; this is a discretization/energy-balance clarification,
not an additional microscopic theory. Resistance is the sum of normal
segments, `Rd=Σ ρk Δx/(w d)`. The paper's measured critical-current fit,
Eq. (2), is **`Ic(T)=Ic(0)[1-(T/Tc)²]²`**, fitted over 2 K to `Tc`;
it specifies `Tc=10.5 K`, `Ic(0)=20 µA`, and bias
`0.9 Ic(Tsub)`. This is **not** the exponent 3/2 used in the latest root
and the 2025 preprint. These details were checked visually in the PDF because
text extraction loses the formula fonts.
It treats normal resistivity as fixed with `Rsq=600 Ω/square`, includes
normal-electron `cen=γT` and superconducting-electron
`ces=A exp[-Δ/(kB T)]` heat capacities with the normalization
`cs(Tc)=2.43 cn(Tc)`, and phonon heat capacity proportional to `T³`. It uses a
temperature-dependent boundary conductance proportional to `T³`, and normal
thermal conductivity from Wiedemann–Franz,
`κn=2.45e-8 T/ρ` W/(m K).

The visually verified Table I gives `ρ=2.4e-6 Ω m`,
`hc(10 K)=8e5 W/(m² K)`, `ce(10 K)=2400 J/(m³ K)`,
`cp(10 K)=9800 J/(m³ K)`, `d=4 nm`, and `Tb=2 K`.
Thus the stated normal-state temperature laws correspond to
`γ=240 J/(m³ K²)` and phonon coefficient `9.8 J/(m³ K⁴)`;
they must not be replaced by the unrelated fixed `cv=4400` source default.
The superconducting conductivity reduction is `κs/κn=T/Tc`.

The electrical environment includes kinetic inductance, DC current bias,
bias-tee capacitor, and a 50 Ω readout. Its Eq. (5), rather than the simpler
DC-shunt ODE, is
`Cbt [Lk d²I/dt² + d(I Rn)/dt + Z0 dI/dt] = Ibias-I`.
The example compared to experiment has `Lk=807.7 nH`.
The calculation explicitly concerns
the growth **after** a resistive barrier exists; it does not derive the quantum
probability of producing that barrier. Fig. 2 predicts temperature around
12 K and peak resistance approximately 5.5 kΩ for its particular slow
device. Reflections and amplifier high-pass distortion explain experimental
trace features absent from a bare lumped detector circuit.

**Applicability:** evidence that Joule heating and current diversion can explain
the macroscopic pulse, inductance-limited reset, and latching. It is an actual
distributed thermal model, unlike a scalar hotspot-resistance ODE. Its
temperature-dependent material choices and substrate should not be replaced
silently by constant coefficients from another paper. Explicit end boundary
conditions and full numerical initialization were not completely extracted
from this article; an independent finite-volume implementation must state them.

### Kerman et al., 2009: hotspot feedback, reset, and latching stability

**A. J. Kerman et al., “Electrothermal feedback in superconducting nanowire
single-photon detectors,” Physical Review B 79, 100509(R).**
[DOI](https://doi.org/10.1103/PhysRevB.79.100509);
[author-hosted full text](https://qnn-rle.mit.edu/documents/yang-5-2009-62.pdf).
Full text was consulted.

Its Eq. (1) is the moving-boundary velocity used by the later SPICE model.
The equation appears on printed page **100509-1**; the circuit combination
and stationary-hotspot discussion continue on **100509-2**.
Combine it with `dRn/dt=2 rn vNS` and
`I Rn + L dI/dt=RL(I0-I)`, where `rn=Rsq/w` is normal resistance per length.
The stationary solution is

```text
Isteady = Iss = sqrt[2 hc w² (Tc-Tb)/Rsq]
Rsteady = RL (I0/Iss - 1).
```

The electrical recovery time is `τe=L/RL`. This paper's boundary-growth
thermal timescale `τth=RL/(2 rn v0)` is **not** the same quantity as
the local film cooling time `cv d/hc` or an arbitrary thermal-network `C/G`.
Keep these definitions distinct.

Small kinetic inductance or large load resistance can stabilize a self-heated
normal domain before the current falls far enough to cool it. The intended
pulse/reset operation corresponds to failure to stabilize that finite-resistance
domain; “unstable electrothermal feedback” here does not mean the zero-voltage
operating point is globally unstable. The paper also observes relaxation
oscillations where the device can neither remain superconducting nor latch.

The simple boundary model is then extended by hotspot length, boundary
adaptation, and temperature deviations [Eqs. (2)–(8)] because fast electrical
feedback cannot be explained solely by instantaneous domain-wall velocity.
In the fast-response limit, a stable normal domain requires `Rn >= RL`,
equivalently `I0 >= 2 Iss`. This is not a universal latching threshold for
arbitrary loads, temperatures, or all model variants.

Measurements covered selected near-unconstricted devices with critical
currents 22–24 µA, loads approximately 20–1000 Ω, and inductances
6–600 nH. Material properties are approximated near the NS boundary
temperature; the moving-boundary result assumes `Tb << Tc`.

**Applicability:** use stationary hotspot current, current recovery, and
load/inductance-dependent reset versus latch as reference targets.
Do not call the scalar velocity model a reproduction of the paper's complete
fast-feedback stability model.

### Berggren et al., 2018: the SPICE compact-model foundation

**K. K. Berggren et al., “A superconducting nanowire can be modeled by using
SPICE,” Superconductor Science and Technology 31, 055010.**
[DOI](https://doi.org/10.1088/1361-6668/aab149);
[author-hosted manuscript and supplementary material](https://qnn-rle.mit.edu/wp-content/uploads/2020/02/A_Superconducting_Nanowire_can_be_Modeled_by_Using_SPICE.pdf).
The accessible manuscript is dated July 2017; the DOI publication is 2018.
Its full text and appended supplement were consulted.

- Main Eqs. (2)–(4) give hotspot resistance, two-boundary velocity, and `ψ`;
  material values `hc=50000`, `κ=0.108`, `cv=4400` are explicit.
- Section 4 gives the cited 6–605 nH / 20–1000 Ω verification range.
- Appendix B explicitly calls `δ` a numerical convergence convenience with no
  physical meaning; `δ=0.01` is the recommended reference continuation.
- The photon threshold gain is explicitly described as somewhat arbitrary.
- The curve-fit approximation assumes circuit response is slower than hotspot
  switching/growth; it is not a temperature solver.
- The full distributed model, scalar dynamic model, and curve-fit model are
  compared for output pulses. The nonlinear inductance contribution is modest;
  the authors report little change when its current dependence is neglected.
- Appendix A adds residual-temperature relaxation for afterpulsing, with
  phenomenological Joule-heating reduction by `β` in roughly 2–5 for the tested
  cases. The authors explicitly say rigorous experimental verification is
  lacking and the results are parameter-sensitive.
- Long wires can require transmission-line treatment; the paper estimates a
  warning scale around 1.2 mm using a roughly 200 ps hotspot lifetime and
  propagation speed around 2% of `c`. This is a device-specific estimate, not
  an exact universal lumped/distributed boundary.

**Applicability:** best source for the independently implementable scalar
moving-boundary model, its numerical caveats, and compact-model reference
circuits. It does not validate arbitrary reduced thermal coupling networks.

### McCaughan and Berggren, 2014: the nTron is a local, three-terminal device

**A. N. McCaughan and K. K. Berggren, “A superconducting-nanowire
three-terminal electrothermal device,” Nano Letters 14, 5748–5753.**
[DOI](https://doi.org/10.1021/nl502629x);
[full manuscript and supplement, arXiv:1403.6423](https://arxiv.org/pdf/1403.6423).
The manuscript title is “A superconducting-nanowire 3-terminal electronic
device.” Full text and supplement were consulted.

The narrow gate choke switches when local current density exceeds its critical
value, approximately `Icg=Jc d wchoke`. A local Joule-heated domain then
suppresses critical current in a nearby channel. The physical `d` in this
cross-sectional-current expression is **superconducting-film thickness**;
the manuscript's wording “substrate thickness” must not be followed literally.

Reported example: approximately 15 nm choke, operation at 4.2 K, gate
threshold 2.9 µA, channel critical-current suppression `30.5 ± 0.5%`.
The distributed two-temperature calculation predicts a 28% suppression and
gate hotspot resistance 823 Ω versus measured 832 Ω. The quoted hot-electron
diffusivity is 45 nm²/ps and the affected region is approximately 100 nm.
These are particular device/material observations, not universal compact
parameters.

The useful switching bias window is
`Ic_channel(Ig_high) < Ib < Ic_channel(0)`.
The authors report undesired noise/photon-induced behavior above approximately
`0.9 Ic0` for those devices. Their half-adder uses pulsed/pipelined bias;
the supplementary 10 MHz experiment likewise pulses the channel bias.
This is not evidence that an arbitrary DC-biased high-load nTron always
self-resets.

**Access limit:** the accessible manuscript describes the two-temperature
simulation and gives these parameters/results, but does not supply a complete
standalone mesh, full two-temperature coefficient set, or solver deck.
Use the later Simon paper below for explicit coupled thermal equations.

### Simon et al., 2024: distributed nTron electrothermal/geometry model

**A. Simon, R. Foster, O. Medeiros, M. Castellani, E. Batson, and
K. K. Berggren, “Characterizing and modeling the influence of geometry on the
performance of superconducting nanowire cryotrons.”**
[arXiv:2409.17366v1](https://arxiv.org/abs/2409.17366v1);
[full text](https://arxiv.org/pdf/2409.17366v1).
This review pins the accessible 25 September 2024 preprint, without assuming
that later versions or journal equations are identical.

Section II-C gives actual coupled electron/phonon field equations:

```text
Ce(Te) ∂Te/∂t =
    -[Ce(Te)/τeph](Te-Tph) + ∇·[κe(Te)∇Te] + j·E
Cph(Tph) ∂Tph/∂t =
    +[Cph(Tph)/τphe](Te-Tph)
    -[Cph(Tph)/τesc](Tph-Tb) + ∇·[κph(Tph)∇Tph]
Ce/τeph = Cph/τphe.
```

The last relation makes electron/phonon exchange reciprocal. Parameters
reported for the simulation are normal `Ce=γTe`, `Cph=αTph³`,
`γ=240 J/(m³ K²)`, `α=1.03 J/(m³ K⁴)`,
`τeph=τ0 Te^-3`, `τesc≈40 ps`, and `Dph=0.33 cm²/s`;
`κe` follows Wiedemann–Franz and `κph=α Dph Tph³`.
The printed `τ0≈10 ps` with a dimensional temperature power is ambiguous
unless temperature is understood as its numerical kelvin value or an
appropriate K³ factor is attached. Do not silently substitute it as an
unqualified time constant. Superconducting electron heat capacity uses a BCS
result rather than the normal-state linear law.

The devices use 10 nm NbN, measured room-temperature sheet resistance
260 Ω/square, `Tc=8 K`, choke widths 15–40 nm, a 300 nm channel constriction,
and varying choke placement. The equations are solved with COMSOL finite
elements for each geometry and external circuit. Channel and gate currents
**sum electrically**, and a wide choke can allow channel switching before
the choke switches. This is a key behavior missed by a purely thermal,
electrically isolated gate surrogate.

The model agrees qualitatively with measured threshold curves; the authors
attribute quantitative discrepancies to film parameters, defects, and
quantum/thermal fluctuations absent from the deterministic thermal model.
Its reported grey zone, jitter, and gain are measured device results, not
predictions available from deterministic ODEs alone.

### Nguyen et al., 2025: lumped thermal SNSPD extension, with transcription caveats

**H. Nguyen, A. Simon, R. Foster, and K. K. Berggren, “Modeling electrothermal
feedback of superconducting nanowire single photon detectors in SPICE.”**
[arXiv:2508.02791v1](https://arxiv.org/abs/2508.02791v1);
[full PDF](https://arxiv.org/pdf/2508.02791v1);
[HTML equations](https://arxiv.org/html/2508.02791v1).
The full 4 August 2025 preprint was consulted.

It extends the boundary model with uniform wire temperature, thermal RC
mapping, nonlinear heat capacity, temperature-dependent switching/retrapping,
and a photon-energy pulse in the thermal network. It explicitly reduces
spatial conduction to a phenomenological factor, so remains reduced-order.
Normal heat capacity is
`cn(T)=γT+αT³`, using `γ=64.7 J/(m³ K²)`,
`α=2.38 J/(m³ K⁴)`, which differ from the later nTron film parameters.
An adjustable absorbed-energy factor accounts phenomenologically for
unmodeled non-equilibrium effects.

Its example uses `L0=200 nH`, `w=100 nm`, `d=4 nm`,
`Tb=3 K`, `Tc=10 K`, `Isw(0)=9 µA`, `Ib=7.5 µA`;
loads 100, 130, and 200 Ω illustrate reset, afterpulse, and latch.
The stated conditions are close to the threshold:
`Isw(3 K)=9 µA (1-0.3²)^(3/2)`, not simply 9 µA.

**Do not transcribe every printed equation/default uncritically.**
The accessible v1 PDF and HTML both print a superconducting heat-capacity
fit with an exponent proportional to `-1.44 T/Tc` and a negative quadratic
coefficient `-2.775`. The root library instead uses `exp[-1.44/(T/Tc)]`
and **positive** `+2.775`, consistent with a small low-temperature
electronic heat capacity and positive near-`Tc` capacity. This discrepancy
must be resolved against an authoritative corrected fit before claiming
BCS agreement. The printed thermal RC resistance mapping is also
dimensionally unclear: with a normal volume `V`, the energy-consistent
linear-boundary resistance is `d/(hc V)`, not a product of `d/hc` and `V`.
The figure caption calls `200 nH/130 Ω` approximately “1.5 ps,” whereas
the arithmetic gives **1.54 ns**. These caveats are source comparisons,
not guessed replacements.

**Applicability:** useful justification for residual-temperature state,
energy-normalized photon forcing, and afterpulse/latch sweeps. Its exact
thermal/source implementation is not proven equivalent to the latest
repository extension, and its simulated traces are not fabrication validation
of an independent model.

## 5. Later executable nTron compact model: what it actually represents

The inspected [public nTron source](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/ntron/ntron.lib)
has a common internal `center` node and separate gate/source/drain/channel
inductors and hotspot-resistance integrators. Gate and source branches join
that node; drain and channel segments are in series on its other branch.
Thus its topology does provide galvanic current redistribution.
There is no explicit electron, phonon, gate-temperature, or channel-temperature
state in this variant.

This is the key separation: the **paper** solves spatial electron/phonon
heating and diffusion; the **repository compact model** uses galvanic
branches, resistance histories, and a fitted suppression factor; the
**proposed two-temperature-node Julia reduction** uses reciprocal thermal
conductance between fixed effective regions. None of these three is
automatically equivalent to another.

Gate current suppresses the channel threshold using an empirical factor:

```text
s(Ig) = 1                                    when |Ig| <= Isw_g
s(Ig) = A1 exp[-(|Ig|-Isw_g)/β]               when |Ig| > Isw_g
```

Here `A1=0.4`, `β=12.82e-6 A`; the factor jumps at the gate threshold.
Source/channel switching compare branch current against `Isw_c s(Ig)`,
plus a hotspot-voltage predicate. Gate/source/channel/drain growth uses the
same regularized boundary family but different widths and resistance limits.
The kinetic-flux expression is multiplied by the remaining superconducting
fraction plus a 0.001 floor. This is an empirical circuit compact model,
not the distributed two-temperature nTron theory.

Its defaults are `w_g=12 nm`, `w_s=w_d=200 nm`, `w_c=108 nm`,
22/200/22/10 gate/drain/source/channel squares, `d=4 nm`,
`Rsq=400 Ω/square`, `Tc=10.5 K`, `Tb=4 K`, `Jc=46e9 A/m²`,
`C=1`. Unlike the new SNSPD root, `Jc` here is specified **at bath
temperature**. It uses `κ=2.44e-8 Tc/(Rsq d)` and fixed `cv=4400`,
`hc=50000`, with `δ=0.01`.

The repository also contains `ntron_symm`, `ntron_r`, and a Verilog-A file;
those are separate models, not reviewed as interchangeable variants here.
The official [README](https://github.com/qnngroup/ntron-spice/blob/3a48c891ea16fc176c6c53a26a86463341d94c9f/README.md)
links theses for the ordinary offset-gate amplifier and wide-gate symmetric
current-summation comparator. **No code reuse is authorized by a license
in the checked tree.**

## 6. An energy-consistent Julia reduction

### 6.1 SNSPD electrical and thermal balance

For a fixed heated volume `Veff`, choose positive total heat capacity
`Cth(T)=cv(T)Veff` and bath conductance `Gth`; with a linear substrate boundary,
`Gth=hc Acontact`. The minimal conserved thermal balance is:

```text
Cth(T) dT/dt = I² Rhs + Pph(t) - Gth (T-Tb)
U(T)-U(Tb) = integral from Tb to T of Cth(θ) dθ.
```

Initialize `T=Tb`, `Rhs=0`, `state=SC`, and a bias satisfying
`|Ib| < Isw(Tb)`. In a hybrid thermal model, an SC-to-normal event must create
a specified positive normal-domain seed or resistance; otherwise `R=0`,
no Joule heating, and a switched label can be an unphysical absorbing state.
A deterministic photon can instead deposit heat and lower `Isw(T)` until the
same electrical instability criterion is met. A thermal recovery rule, normal
resistance law, seed domain, and any distinct retrapping threshold must be
documented: they are not determined by `Cth dT/dt` alone.

For constant `L`, the combined energy audit is:

```text
Ib Vout + Pph =
  d/dt [0.5 L I² + U(T)] + Vout²/RL + Gth(T-Tb).
```

For a flux-defined inductor the magnetic energy is
`W(I)=integral from 0 to I of i (dΦ/di) di`.
State-/temperature-dependent flux additionally exchanges energy with the
material; a constant `L` avoids inadvertently omitting that exchange.

An energy-normalized optical pulse has
`integral Pph dt = η h c/λ`, with `0 <= η <= 1` interpreted as the
phenomenological fraction deposited in the modeled thermal system.
At 1550 nm, `h c/λ≈1.28e-19 J`. A finite-width, normalized Gaussian or
compact pulse is preferable to an unresolved delta function; impose pulse
edges as solver events or integrate an exact energy jump in `U`.
Neither prescription adds photon-detection probability.

Selecting `Veff` is crucial. A photon initially heats a small local region,
not an entire long kinetic-inductance meander uniformly. Use the literature's
15 nm seed as a post-barrier geometry reference, or a clearly calibrated
effective heated length; **do not** infer a validated photon threshold from
whole-wire heat capacity and one global temperature. Whole-wire residual
heating and local nucleation may require separate thermal nodes.

If `Vnormal` changes with `Rhs`, then
`dU(T,Vnormal)/dt` includes a volume/phase derivative as well as `C dT/dt`.
Ignoring that term is a phenomenological approximation, not exact energy
conservation. Keep a fixed volume in a minimal thermal surrogate.

### 6.2 Gate/channel thermal network, and the nTron topology requirement

A useful explicitly **reduced** two-node thermal model is:

```text
Cg(Tg) dTg/dt =
    Ig² Rg + Pg(t) - Ggb(Tg-Tb) - Ggc(Tg-Tch)
Cch(Tch) dTch/dt =
    Ich² Rch + Pch(t) - Gchb(Tch-Tb) + Ggc(Tg-Tch).
```

Start both nodes at `Tb` with both branches superconducting and their currents
below their own `Isw(Tb)`. `Ggc >= 0` is reciprocal: its terms cancel from
`d(Ug+Uch)/dt`. It cannot create heat, and gate heating must not also be
added independently to the channel. A finite-energy gate input is electrical
current/voltage delivered through the real gate circuit; its deposited heat is
the actual `Ig²Rg`, not an arbitrary renaming of the SNSPD photon pulse.

For an nTron, additionally represent an internal junction and signed branch
KCL, e.g. `Id+Ig=Is` for specified port orientations, with branch
inductances/resistances and the external loads. A “channel current” must refer
to the correct constriction segment; it is generally not just the fixed drain
bias when gate current enters. Otherwise the result is a thermal-gate
surrogate that misses current summation, leakage, channel-before-gate
switching, and gate readout shunting.

These `Ggc`, effective volumes, and switching/retrapping laws have **no
universal values established by the reviewed papers**. Present illustrative
positive choices as model parameters to calibrate, not cited nTron defaults.
The 2014 30% threshold-suppression example and the later offset-dependent
curves are calibration targets, not a license to assert one coupling
constant reproduces all devices.

### 6.3 Solver, smoothness, and dependency-free feasibility

An ordinary Julia ODE stepper plus explicit event handling can evolve the
small model. Use SI internally; expose named quantities and report energy
units. Ensure:

- Event times, pulse boundaries, and SC/N transitions are located or stepped
  to explicitly, rather than being missed between large steps.
- Project or analytically limit resistance to `[0,Rmax]`; preserve current
  continuity through finite inductance, and initialize SC state consistently.
- Separate numerical `δ`, time tolerance, and optional smooth-transition
  widths from physical parameters.
- `Cth>0`, temperatures positive, no fractional power of a negative
  `1-(T/Tc)²`, no division by zero `Isw(T)`, and a defined normal-state law
  above `Tc`. Never hide a singularity by labeling a clipped result “exact.”
- Threshold hysteresis is intentional, not only a solver smoothing trick.
  Smoothing changes latching and recovery near bifurcations and needs a
  width-convergence study.
- A nonlinear thermal capacity can be handled in enthalpy coordinates,
  `dU/dt=Pnet`, avoiding negative temperature from a coarse explicit update.
- Very fast hotspot collapse and electron/phonon times require suitably small
  steps or an implicit/linearly implicit method. Thermal diffusion on a fine
  mesh is far more restrictive for explicit stepping.

No external dependency is a packaging constraint, not a reason to call an
unstable explicit stepper validated. Likewise, deterministic thermal ODEs
cannot predict measured switching grey zones or timing jitter without a
separately justified stochastic model.

## 7. Reference comparisons and validation targets

Keep **numerical equivalence**, **physical model plausibility**, and
**fabrication validation** separate.

| Test | Reference / expected behavior | Limit |
|---|---|---|
| SC equilibrium, both polarities | `R=0`, bias current in wire, no output; no unsolicited state change | Must initialize thermal/gate states correctly |
| Stationary domain | At `I=Ihs`, boundary derivative zero; above/below it, growth/shrink sign | Latest root resets below `Ihs`; legacy trajectory differs |
| Inductance recovery | After resistance vanishes, `I(t)=Ib-(Ib-Ireset)exp[-(t-treset)RL/L]` | Finite bias resistance/capacitor/nonlinear flux change this law |
| Power balance | Electrical + optical work equals stored-energy change plus load/bath loss | Include actual branch currents and any extra physical resistors |
| Resistance bounds | No negative resistance, no growth past total normal resistance | Source guard overshoot is not a physical reference to preserve |
| Single-photon macro pulse | Berggren 2018, 50 Ω, 15 µA bias, 20 µA threshold; specified `L0` | Synthetic pulse does not validate quantum efficiency |
| Reset/latch/oscillation sweep | Kerman 2009, vary `L`, `RL`, and bias; compare stationary hotspot and recovery | Scalar model does not reproduce every fast-feedback boundary |
| High-rate bias drift | Explicit upstream 1.5 nF / 50 Ω AC-coupled example | Bare resistor readout is not this circuit |
| Afterpulsing | Residual-temperature extension, rising recovered current exceeds `Isw(T)` | Requires calibrated thermal states; old dynamic model lacks residual heat |
| nTron no-trigger state | Gate and channel remain SC below thresholds | Hot/resistive gate initial conditions create false switching |
| nTron current summation | Correct common-node KCL and gate-readout loading | Isolated thermal gate cannot reproduce it |
| nTron local suppression | McCaughan 2014 example and Simon 2024 geometry-dependent curves | Requires geometry/material-specific calibration |
| Numerical convergence | Repeat with smaller max step and pulse/event tolerances; sweep `δ` and smoothing widths | Agreement at one timestep is insufficient |
| Distributed model | Mesh/time refinement, boundary flux and total `Σ I²Rk` checks | Distinct model; compare field/resistance, not only output voltage |

A useful first comparison fixture is the **legacy** 100 nH/20 µA device
under 15 µA current bias and 50 Ω shunt, using the precise synthetic pulse,
then a separately pinned current-root fixture with explicit geometry/material
inputs. Record the solver, pulse definition, initial conditions, current
orientation, branch topology, and source variant along with each result.
No LTspice execution, trace export, fitted fabrication data, or statistical
photon-detection validation was performed by this literature review.

## 8. What must not be claimed

- “Full distributed SNSPD simulation” for one temperature/resistance state.
- “Exact upstream model” for a smoothed switch, clamped flux, different
  resistance bound, altered reset, or thermal-power source.
- “nTron model” for an electrically isolated photon-like threshold gate unless
  that simplification is explicitly disclosed.
- “Quantum photon detection,” “efficiency,” “dark-count prediction,”
  “quantum coherence,” “fluxoid quantization,” or “fabrication validated”
  from this deterministic macroscopic model.
- “Universally valid NbN defaults” by mixing the 4 nm sapphire SNSPD constants,
  the 10 nm oxide/silicon nTron constants, and an unspecified effective volume.

The appropriate deliverable is a transparent, source-cited reduced-order
time-domain model with reproducible electrical/thermal budgets and explicit
scope, followed by source-pinned circuit comparisons and, separately,
experimental calibration if device prediction is needed.
