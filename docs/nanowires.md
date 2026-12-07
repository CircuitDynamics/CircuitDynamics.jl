# Compact superconducting nanowires: time and frequency domains

This module provides an **educational, reduced-order electrothermal model** for
an SNSPD-like current-biased wire, an n-tron-inspired gate/channel thermal-gate
surrogate, and a separately named shared-junction `GalvanicNTron`.
The original public `NTron` API does **not** model the internal
galvanic node of a physical n-tron; its electrical branches are independent,
and its mechanism is h-tron-like thermal gating. It is **not a faithful port of
`qnngroup/snspd-spice`**, a distributed
hotspot solver, or an experimentally calibrated detector model. Its deterministic
responses are conditional on the chosen constitutive laws and effective thermal
parameters; they are not predictions of detection probability, quantum
efficiency, jitter, or a validated photon-energy detection threshold.
It also provides an **independent source-equation moving-boundary helper** with
explicit SC/N events and resistance corrections. That helper is not wired into
the thermal solver and does not constitute a validated SPICE transient port.

## Verified relationship to upstream

The source comparison is against
[`qnngroup/snspd-spice`, commit `3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28`](https://github.com/qnngroup/snspd-spice/tree/3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28),
an MIT-licensed project. The following are **verified upstream source facts**,
not claims that this Julia implementation reproduces its solver or experiments:

* Its `nanowireDynamic` model has superconducting/normal switching states and a
  moving-boundary resistance ODE, rather than a resolved thermal PDE.
* Its bath-temperature switching current is
  `Isw=Ccorr*Jd0*w*d*[1-(Tb/Tcritical)^2]^(3/2)`. `Ccorr` is an upstream correction
  factor, not this module's thermal heat capacity. The Julia parameter
  `critical_current` is the corresponding zero-temperature **current scale**
  `Ic0`; it is supplied directly rather than derived from geometry.
* The upstream dynamic resistance law uses
  `psi=Rsq*(Jc*d)^2/[hc*(Tcritical-Tb)]`,
  `v0=sqrt(hc*kappa/d)/Cv` and a regularized domain-growth rate:

  ```text
  dR/dt = (2 Rsq v0/w) (psi (I/Isw)^2 - 2)
          / (sqrt(max(psi (I/Isw)^2 - 1, 0)) + delta).
  ```

  Recovery occurs when `abs(I)<Ihs`, with `Ihs=sqrt(2/psi)*Isw` and the
  superconducting transition resetting resistance to zero. `w` and `d` are wire
  width and thickness, `Rsq` is sheet resistance, `kappa`, `Cv` and `hc` are the
  upstream thermal parameters, and `delta` is its regularizer. Upstream also
  applies explicit corrections to keep its
  dynamic resistance between zero and its normal-wire resistance.
* Upstream's superconducting-to-normal test includes the synthetic forcing term
  `10*abs(Iph)` in `abs(I)-Isw+10*abs(Iph)>0`. That trigger is **not** an energy
  deposition equation and must not be equated to `h*c/lambda`.
* The current-biased shunt circuit's equations are the same basic relations
  used below: `L*dI/dt=RL*(Ib-I)-R*I`, `Vout=RL*(Ib-I)`, and Joule heat `I²*R`.

The thermal SNSPD/n-tron model deliberately differs:

| Upstream dynamic model | This compact Julia model |
|---|---|
| Bath-temperature switching current | Same curve shape evaluated at a local thermal-node temperature, a **phenomenological extension** |
| Explicit SC/N state and moving-boundary `R` state | Continuous local thermal state and memoryless bounded `R(I,T)` |
| Distinct `Isw`/`Ihs` switching and retrapping thresholds | Reversible smooth local transition; no separate retrapping threshold |
| Synthetic photon-current switching stimulus | User-supplied absorbed optical energy, deposited only as thermal power |
| Dynamic resistance corrections | Bounded constitutive fraction; no integration-state clamping |
| Source-specific material/geometry parameterization | Explicit effective lumped `L`, `C`, `G`, `Ic0`, resistances and transition widths |

Consequently, recovery and latching behavior need not agree with upstream.
The thermal and gate/channel equations here are a **separate reduced-order
model**, not a port of an upstream thermal extension. In particular, they do not
resolve its moving normal boundary. A memoryless resistance hook cannot reproduce
that ODE or its switching history; additional states would be needed.
Illustrative example constants and transition widths below are **not upstream
defaults and are not calibrated literature values**. Further source/literature
context is recorded in [the literature review](nanowire-literature.md).

### n-tron topology and primary-literature limitations

[Simon et al., arXiv:2409.17366v1, Section II-C](https://arxiv.org/abs/2409.17366v1)
describes a distributed **two-temperature** model (`Te`, `Tph`), with Joule
heating `j·E` and reciprocal electron/phonon exchange obeying
`Ce/tau_eph=Cph/tau_phe`. Its gate and channel/source currents are **galvanically
connected** and sum in the channel: a common electrical reference is not
sufficient to reproduce that internal node's KCL and current partition.

The original `NTron` instead has one local temperature for each independent
gate/channel branch and reciprocal gate/channel conductance `Ggc`. Those are
different thermal nodes and a different electrical topology; their conserved
heat link is **not** the paper's electron/phonon exchange model. The `NTron`
type name denotes the original educational API, not a claim that the thermal
surrogate is a faithful n-tron circuit. `GalvanicNTron` now separately provides
an explicit shared junction, current partition, shared-path dissipation and
energy accounting, but still does not implement the distributed two-temperature
model. The original surrogate's zero-coupling control remains
untriggered specifically because the branches are electrically independent;
that result must not be generalized to a galvanically connected n-tron.

The public `qnngroup/ntron-spice` source reviewed at revision
`3a48c891ea16fc176c6c53a26a86463341d94c9f` has no repository license. Its branch/
hotspot circuit is therefore not transplanted here. This implementation contains
independently formulated lumped models, not that source's compact code.

## Separate source-equation moving-boundary helper

The immutable `MovingBoundaryNanowire` and `MovingBoundaryState` types expose the
verified `nanowireDynamic` resistance and switching equations independently of
the lumped thermal model. The translation is attributed to the MIT-licensed
source commit linked above; it is **source-equation consistency, not ngspice
waveform or experimental validation**.

```julia
model = MovingBoundaryNanowire()
scales = moving_boundary_scales(model)  # Jc, Isw, psi, v0, Ihs, Rnormal
state = MovingBoundaryState()          # SC mode, R=0
event = moving_boundary_transition(model, state, 1.1scales.Isw)
rate = moving_boundary_derivative(model, event.state, 1.1scales.Isw) # Ω/s

# A caller's numerical update may require an explicit source-model correction:
trial = MovingBoundaryState(:normal, 1.2scales.Rnormal)
projection = moving_boundary_correct(model, trial)
projection.state.resistance           # Rnormal
projection.resistance_correction      # explicitly reported negative correction
```

These are **upstream-source defaults**, unlike the thermal demonstration
parameters:

| Parameter keyword | Default | Unit |
|---|---:|---|
| `length` | `1e-6` | m |
| `width` | `100e-9` | m |
| `thickness` | `4e-9` | m |
| `sheet_resistance` | `400` | Ω/square |
| `critical_temperature` | `10.5` | K |
| `bath_temperature` | `2` | K |
| `critical_current_density` | `50e9` | A/m² |
| `critical_current_correction` | `1` | dimensionless |
| `thermal_conductivity` | `0.108` | W/(m K) |
| `volumetric_heat_capacity` | `4400` | J/(m³ K) |
| `interface_conductance` | `50e3` | W/(m² K) |
| `regularizer` | `0.01` | dimensionless |

All must be finite and strictly positive, with bath temperature below the
critical temperature. Degenerate/overflowing derived scales are rejected,
including a zero representable switching current; the unsafe `Isw=0` division
of a temperature-at-Tc extension is not introduced. Uniform-wire normal
resistance is `sheet_resistance*length/width`.

`moving_boundary_rate(model,I)` returns the **raw normal-domain** derivative in
Ω/s. `moving_boundary_derivative(model,state,I)` returns zero in SC mode and that
raw rate in N mode. Neither automatically switches modes nor masks an outward
rate at a resistance boundary.

`moving_boundary_transition(model,state,I; photon_current=0)` applies **one**
strict source event and returns `(state,event,resistance_correction)`:

* SC -> N: `abs(I)-Isw+10abs(photon_current)>0`, preserving initial zero resistance.
* N -> SC: `abs(I)<Ihs`, resetting resistance to zero and reporting that reset.
* At equality, the corresponding strict event does not occur.

The synthetic photon-current stimulus belongs only to this source switching
condition. It is **not** an `EnergyPulse`, is not converted to absorbed energy,
and has no claimed relationship to photon wavelength or detection efficiency.
Repeated event evaluation at identical time/current can expose switching
conflicts for a synthetic trigger below the retrapping current; the helper does
not conceal that by inventing a refractory period or an event-ordering rule.
The newest upstream reset semantics collapse the normal state immediately below
`Ihs` and reset `R=0`; they do not model continuous hotspot cooling below that
threshold. An N-state flag alone is not a finite-resistance or thermal seed.
Starting with `R=0` requires a positive resistance growth rate or a separately
specified physical seed to produce Joule heating. This helper does not invent
one. In the independent thermal solver, optical power supplies actual heating
and can lower the local critical current instead of setting a hidden N flag.

`MovingBoundaryState(mode,resistance)` accepts `:superconducting` or `:normal`
and finite resistances. Raw trial resistance may lie outside physical bounds
solely so the caller can request `moving_boundary_correct(model,trial)`.
Derivative/event evaluation instead requires `0≤R≤Rnormal` and `R=0` in SC mode.
The explicit correction returns `(state,corrected,resistance_correction)`,
bounding normal-mode resistance to `[0,Rnormal]` or restoring SC resistance to
zero. Caller state is immutable and never silently altered. These resistance
projections follow the source model; they are not clamps on current or
temperature and do not represent a local thermal energy equation.

The separate [netlist adapter](transient-netlists.md) now supplies an electrical
circuit, constant kinetic inductance, adaptive implicit integration, localized
events and logged resistance-bound handling through `HotspotModel` and
`HotspotAttachment`. It reuses these source-equation functions. This is still
not a SPICE waveform validation or a port of the nonlinear flux law.
The thermal APIs below remain separate approximations; do not conflate their
memoryless thermal resistance with the moving-boundary resistance state.

## Shared immutable model

```julia
using CircuitDynamics

wire = Nanowire(
    inductance=80e-9, heat_capacity=2e-18, thermal_conductance=2e-9,
    bath_temperature=2, critical_temperature=8, critical_current=25e-6,
    normal_resistance=1000,
)
detector = SNSPD(wire; bias_current=22.6e-6, load_resistance=50)
time = collect(range(0, 30e-9; length=601))
photon = EnergyPulse(2e-9, 5e-12, 1.28e-19)
trace = simulate_snspd(detector, time; photons=[photon])

# Same immutable parameters, different operating-point snapshots:
f = Frequency(0, 10, 101; unit=:GHz)
sc_branch = nanowire_network(wire, f; current=detector.bias_current)
normal_branch = nanowire_network(wire, f; temperature=wire.critical_temperature)
```

**All values above are illustrative**, selected to demonstrate current diversion
and recovery, not copied material constants or fitted paper defaults. The local
heat capacity is an *effective heated-volume* heat capacity, not automatically the
heat capacity of the complete wire. In the example the chosen bias is close to
the model's local critical current; changing that margin or the effective thermal
volume can eliminate its optical response.

`nanowire_impedance(wire, f; current, temperature)` returns the frozen-state
series impedance

```text
Z(f; I0,T0) = R(I0,T0) + j 2π f L.
```

It accepts a scalar frequency in Hz or a `Frequency` grid.
`nanowire_network(wire, frequency; current, temperature, z0=50, name="nanowire")`
wraps this impedance with the existing `series_impedance` two-port constructor;
the result can be connected to other RF networks or used as a programmatic
netlist branch. The state is **frozen**, including resistance: this is not the
differential `d(IR)/dI` impedance in a transition, nor a linearization of thermal
feedback. Gate and channel can each be represented by such a branch, but this
does not reproduce their time-domain thermal coupling in an RF simulation.

## Circuit and thermal equations

An ideal current source `Ib` feeds a nanowire branch containing series kinetic
inductance `L` and resistance `R(I,T)`, in parallel with load resistance `RL`.
`I` is the current flowing through the wire toward the common return, and `V`
is the output-node voltage relative to that return:

```text
V = RL (Ib - I)
L dI/dt = V - I R(I,T)
C dT/dt = I² R(I,T) + Poptical - Qbath(T).
```

Thus the output/load current is `Ib-I`. Optical deposition heats the local node;
it does **not** overwrite wire current, force resistance normal, or inject a
hidden switching seed. The default constitutive model may switch after the
heated local critical current falls below the wire current, followed by
electrically supplied Joule heating. This is a model mechanism, not an
experimentally validated claim that a given absorbed photon must be detected.

An `NTron` **thermal-gate surrogate** has independent gate and channel electrical
branches and local thermal nodes, sharing a reference return but no internal
galvanic constriction. A `CurrentPulse` increments **only the gate
current source**. The channel is driven by its own bias, not by a prescribed
resistance switch:

```text
Lg dIg/dt = RLg (Ibg(t) - Ig) - Ig Rg(Ig,Tg)
Lc dIc/dt = RLc (Ibc - Ic)    - Ic Rc(Ic,Tc_local)

Cg dTg/dt       = Ig² Rg + Pg - Qg - K (Tg - Tc_local)
Cc dTc_local/dt = Ic² Rc + Pc - Qc + K (Tg - Tc_local).
```

`Tc_local` denotes channel temperature here, not the material critical
temperature. `K` is a nonnegative effective gate/channel thermal conductance in
W/K. The coupling terms are equal and opposite; they transfer heat internally
without creating it. This lumped link captures a qualitative route by which
gate Joule heating can reduce the channel's local critical current. It does not
resolve a choke hotspot, current crowding, spatial diffusion or quasiparticle
transport.

## Shared-junction galvanic n-tron

`GalvanicNTron(gate, channel; channel_bias_current, thermal_coupling=0, ...)`
preserves the old thermal-gate surrogate while adding a genuine three-terminal
**electrical topology**. Both types reuse `simulate_ntron`, `CurrentPulse` and
the configurable `Nanowire` laws. The galvanic state is `[Ig,Id,Tg,Tch]`.
Gate and drain currents enter the junction; source current is `Is=Ig+Id`.

`drain_inductance_fraction` (strictly between 0 and 1) splits the channel
inductance into `Ld` and `Ls`. `drain_resistance_fraction` (between 0 and 1)
splits resistance laws, evaluating the drain at `(Id,Tch)` and source at
`(Is,Tch)`. Defaults are one half; these fractions are explicit illustrative
geometry reductions, not literature fits.

```text
Vg = RLg (Ibg-Ig); Vd = RLd (Ibd-Id)

[Lg+Ls  Ls   ] [dIg/dt] = [Vg-Rg Ig-Rs Is]
[Ls     Ld+Ls] [dId/dt]   [Vd-Rd Id-Rs Is]

Cg  dTg/dt  = Rg Ig^2 + Pg - Qg - K(Tg-Tch)
Cch dTch/dt = Rd Id^2 + Rs Is^2 + Pch - Qch + K(Tg-Tch)
```

Magnetic energy is `(Lg Ig^2+Ld Id^2+Ls Is^2)/2`; the common-path term is
not counted twice. The reciprocal thermal exchange cancels globally.
`trace.metadata` exposes `source_current`, `junction_voltage`,
`drain_resistance` and `source_resistance`.
The trace's channel resistance is `Rd+Rs`, while its channel heat is
`Rd Id^2+Rs Is^2`, **not** simply `Id^2*(Rd+Rs)`.
Default initialization solves the bath-temperature electrical equilibrium;
it does not claim a thermal equilibrium. Supply `[Ig,Id,Tg,Tch]` when needed.

The [galvanic example](../examples/experiments/galvanic_ntron.jl) verifies gate-triggered
drain readout with `thermal_coupling=0`: removing thermal coupling does not
disconnect the electrical junction. [Tests](../test/cross_domain/galvanic_ntron.jl) compare
the constant-resistance electrical solution against a matrix exponential,
check terminal power and magnetic/thermal energy, and test refinement.

`nanowire_network(device, frequency; gate_current, drain_current,
gate_temperature, channel_temperature, z0=50)` provides the corresponding
**frozen-resistance** gate/drain/source three-port, excluding the external bias
loads. It uses the same segment laws and inductance split. It is not
`d(IR)/dI` or an electrothermal feedback linearization.
Distributed current crowding, choke geometry, electron/phonon temperatures and
experimentally calibrated trigger thresholds remain outside this model.

## Constitutive choices and replaceable laws

The built-in critical-current curve is

```text
Ic(T) = Ic0 [1 - (T/Tcritical)²]^(3/2),    0 < T < Tcritical
Ic(T) = 0,                               T ≥ Tcritical.
```

The curve shape matches the verified upstream `Isw` formula above, but replacing
its fixed bath temperature by this node's local temperature is an explicit
reduced-order approximation. It supplies a qualitative local-heating suppression
mechanism; the upstream moving-boundary model is not claimed to use this thermal
feedback law.

The resistance is a **phenomenological reversible local transition**, not a
calculated normal-domain length. Let `S(x)` be zero for `x≤0`, one for `x≥1`,
and `x²(3-2x)` between:

```text
thermal_fraction = S((T/Tcritical - 1 + temperature_width)/temperature_width)
current_fraction = S((|I|/Ic(T) - 1)/current_width)
normal_fraction  = max(thermal_fraction, current_fraction)
R(I,T) = Rresidual + (Rnormal-Rresidual) normal_fraction.
```

When `Ic(T)=0`, `current_fraction=1`, including at zero current. The superconducting
regime below both transitions has exactly `Rresidual` (zero by default); the
normal regime has exactly `Rnormal`. This avoids a small smooth-transition tail
that would continuously heat a nominally superconducting bias point.
`temperature_width=0.05` and `current_width=0.02` are numerical/phenomenological
transition widths, **not literature-fitted material parameters**. Saturating
the *constitutive fraction* is part of its definition; neither temperature nor
current is clamped by the integrator.

The built-in bath law is `Qbath(T)=G(T-Tbath)` and `C` and `L` are constant. This
assumes one local thermal node, a linear bath conductance and a fixed kinetic
inductance, rather than separate electron/phonon temperatures or temperature-
dependent energy/inductance relations.

An LTspice `Flux=F(i)` specification means `v=dF/dt`, so its differential
inductance is `dF/di`. A current-dependent coefficient inside that flux expression
must **not** simply be substituted as `L(i)` in `L(i)*di/dt`. If `F(i)=i*Lc(i)`,
the differential inductance is `Lc(i)+i*dLc/di`. Magnetic stored energy must then
be computed consistently as `integral(i*dF/di, di)`, not automatically
`0.5*Lc(i)*i^2`. This implementation intentionally uses constant `L` and the
corresponding `0.5*L*i^2`, not a partial port of the upstream flux expression.

Likewise, the thermal node has a **fixed effective volume and fixed heat
capacity** here. A model with temperature-dependent `C(T)` would need the
corresponding integrated thermal energy. Making heated volume vary with the
moving resistance and writing only `Vhot*C(T)*dT/dt` would omit moving-boundary/
enthalpy terms; it cannot be claimed energy-conserving using this module's
constant-C energy accounting. No printed temperature-dependent heat-capacity
fit from the newer thermal paper is adopted here.

Custom callable laws are accepted by the immutable `Nanowire` constructor:

| Keyword | Signature | Result and constraint |
|---|---|---|
| `critical_current_law` | `(wire,T)` | finite, nonnegative amperes |
| `resistance_law` | `(wire,I,T)` | finite, nonnegative ohms |
| `heat_loss_law` | `(wire,T)` | finite watts; transfers heat toward the bath |

The same laws are used by transient evaluation and frozen-state RF resistance.
Hooks must be deterministic functions of their arguments, without stateful
mutation between evaluations, for reproducible adaptive solutions.
Hooks replace a law, not the stored-energy definitions: `C` and `L` remain
constant. More detailed hotspot, heat-capacity or variable-inductance state
models require corresponding changes to the energy equations and are outside
this implementation.

## Public time-domain API and units

```julia
simulate_snspd(device, times; photons=EnergyPulse[], initial=nothing, options...)

simulate_ntron(device, times;
    gate_pulses=CurrentPulse[], gate_photons=EnergyPulse[],
    channel_photons=EnergyPulse[], initial=nothing, options...)
```

`SNSPD(wire; bias_current, load_resistance=50)` configures one electrical branch.
`NTron(gate, channel; channel_bias_current, thermal_coupling,
gate_bias_current=0, gate_load_resistance=50, channel_load_resistance=50)`
configures the two branches and thermal link.

`Nanowire` requires positive finite inductance (H), heat capacity (J/K), thermal
conductance (W/K), bath/critical temperatures (K), critical-current scale (A), and
normal resistance (Ω). Bath temperature must be below critical temperature.
Residual resistance must be finite and within `[0,Rnormal]`; transition widths
must lie in `(0,1)`. Bias currents may have either sign but must be finite. Loads
must be positive finite resistances. Gate/channel coupling must be finite and
nonnegative.

`EnergyPulse(start, duration, energy)` is a rectangular **absorbed/deposited**
optical pulse with start/duration in seconds and total energy in joules.
`CurrentPulse(start, duration, amplitude)` is a rectangular gate-source increment
in amperes. Pulse starts are nonnegative, durations strictly positive, and their
endpoints must be finite and representably later than their starts. Optical
energies are nonnegative; gate amplitudes may be signed. Overlapping pulses add.

`pulse_energy(pulse,t0,t1)` gives the exact rectangular overlap integral in
joules. Pulse power is normalized by the representable endpoint separation so
that the entire supplied pulse integrates to its specified energy. Partial
pulses deposit only their overlap with the simulated interval. Pulses before the
initial time do not implicitly preheat the initial state.

Requested `times` must contain at least two strictly increasing, finite,
nonnegative SI samples. Initial state layouts are:

* SNSPD: `[Iwire (A), Twire (K)]`.
* n-tron: `[Igate (A), Ichannel (A), Tgate (K), Tchannel (K)]`.

Initial currents must be finite and temperatures strictly positive. By default
temperatures equal their respective bath temperatures and currents use a
resistive current-divider estimate evaluated at the source bias. This is **not a
nonlinear DC equilibrium solver**; with a resistance floor, heating or different
gate/channel bath temperatures, supply an actual operating point explicitly if
quiescent initialization is required.
The demonstrations start both thermal nodes at the bath temperature with
subcritical bias currents and superconducting resistance. These defaults for
the examples should not be confused with a nonlinear DC-equilibrium guarantee
for arbitrary overcritical or finite-resistance initial conditions.

## Adaptive integration and failure handling

The models are `TerminalDevice`s (wire currents, work integrals) in a small
netlist (bias sources, loads, a deposited-energy source per thermal node),
integrated by the package's adaptive nonlinear TD engine with the
variable-order BDF method (`method=:gear`, orders 1–5, see
`docs/transient-events.md`). Thermal nodes carry the temperature rise above
the bath. The tolerances keep the accuracy they had with the former
fourth-order RK4 integrator: the engine uses `reltol = max(5e-6*rtol, 1e-12)`,
`vntol = 5e-6*atol_temperature`, `abstol = 1e-4*atol_current` and `trtol = 1`
(calibrated on the existing accuracy and energy-balance tests). The source,
load and bath energy counters are device states integrated with the same
formula as the physical states.

Timing and accuracy of the example pulses (`rtol=1e-6, atol_current=1e-12,
atol_temperature=1e-7`; errors against the former RK4 integrator at
`rtol=1e-10`; Apple M1 Max, 1 thread):

| Case | Former RK4 | Trapezoidal, tolerances ×3e-7 (wave 3) | Variable-order BDF |
|---|---|---|---|
| SNSPD optical pulse | 15.7 ms, 1 865 steps, 5.0e-11 A, 2.1e-5 K | 429 ms, 49 882 steps, 5.8e-14 A, 2.5e-8 K | 11.7 ms, 1 201 steps, 5.6e-14 A, 2.5e-8 K |
| NTron gate pulse | 366 ms, 27 668 steps, 2.9e-12 A, 2.4e-6 K | 1 108 ms, 74 718 steps, 1.7e-12 A, 1.4e-6 K | 32.6 ms, 1 984 steps, 1.8e-12 A, 1.5e-6 K |
| Galvanic n-tron gate pulse | 139 ms, 8 872 steps, 1.2e-12 A, 6.6e-8 K | 1 490 ms, 72 130 steps, 8.5e-13 A, 4.0e-7 K | 41.7 ms, 1 845 steps, 8.7e-13 A, 4.2e-7 K |

(The NTron/galvanic temperature differences of ~1e-6 K are common to both new
runs: the reference's own error or input sampling at the pulse edges.)

Options and defaults:

| Option | Default | Meaning |
|---|---:|---|
| `rtol` | `1e-5` | relative accuracy, strictly in `(0,1)` |
| `atol_current` | `1e-11` A | positive absolute current tolerance |
| `atol_temperature` | `1e-6` K | positive absolute temperature tolerance |
| `maxstep` | span/50 | positive maximum step in seconds |
| `minstep` | `0` | nonnegative minimum adaptive step (`0`: engine default) |
| `maxsteps` | `1_000_000` | positive limit on accepted + rejected attempts |

Custom laws must be generic in the number type (Jacobians use ForwardDiff);
stiff custom laws may need tighter tolerances. Inspect energy balance rather
than treating the local tolerance as a guaranteed global error bound.

Every stimulus start/end is a breakpoint (the engine restarts there with a
re-solve of the algebraic unknowns). Photon energy is deposited through the
thermal storage as the exact cumulative pulse energy, so a pulse shorter than a
step (even one floating-point ulp long) deposits exactly its energy.

Exhausted `maxsteps`, unrepresentable steps, domain/overflow failures that cannot
be resolved by subdivision, or unmet tolerance at `minstep` raise
`NanowireIntegrationError` (wrapping the engine's error). There is no
success trace after a failed solve and no silent clipping of currents,
temperatures or overflowing state/power values.
Invalid constitutive-hook results raise `ArgumentError` immediately rather than
being retried as numerical failures. Nonfinite device evaluations (e.g.
nonpositive temperatures) reject the Newton trial and shrink the step.

## Returned traces and conserved power

`NanowireTrace` owns its requested `time`, `state`, `current`, `temperature`,
`resistance`, `output_voltage`, `bias_current`, `joule_power`, `bath_power`,
`photon_power`, `coupling_power`, `source_power`, `load_power`, and
`deposited_energy` arrays. Rows are time samples, and branch columns are
`(:wire,)` or `(:gate,:channel)`. State columns follow the layouts above.
`coupling_power` is positive *into* a node; `bath_power` is positive *out to* its
bath; source/load powers are `Ib*V` and `V²/RL`. Values at a stimulus breakpoint
use right-sided forcing.

The stored energy includes the electrical inductance:

```text
Estored = sumbranches [½ L I² + C (T-Tbath)]
dEstored/dt = sumbranches [Ib V + Poptical - V²/RL - Qbath].
```

Wire Joule power cancels between electrical and thermal equations. The
gate/channel coupling cancels between thermal nodes. In particular, a large
thermal excursion can be powered by stored inductive and bias-source energy;
it need not equal `Ephoton/C`. `source_energy`, `load_energy` and `bath_energy`
are the summed integrated external powers (device states integrated with the
same formula as the physical states).
`energy_balance` is the stored-energy change minus source and deposited energy,
plus load and bath losses, in joules. It should approach zero under refinement,
not be made zero by subtracting an invented heat sink.

`metadata` reports the integration method, convergence flag, attempted/accepted/
rejected counts, minimum/maximum step, largest accepted normalized local error,
tolerances, state layout and SI units. It explicitly identifies the physical
model as `:lumped_phenomenological` and the photon model as
`:deposited_heat_only`.

## Executable demonstrations and checks

```sh
julia --project=. examples/experiments/snspd.jl
julia --project=. examples/experiments/ntron.jl
```

The SNSPD example uses the energy `h*c/1550 nm`, **assuming complete deposition**
in the illustrative thermal node, and prints the optical-pulse/load response,
recovery and a no-optical-pulse control. This assumption is not a calculated
absorption efficiency or a single-photon detection guarantee. It also creates
superconducting/normal frozen RF branches from the same immutable wire.

The n-tron-inspired **thermal-gate surrogate** example prints electrical gate
stimulation, thermally induced channel-current diversion and recovery. Its
no-gate and zero-thermal-coupling controls leave the channel superconducting,
which is conditional on its electrically independent branches, not a physical
n-tron guarantee. Both examples return their full traces for plotting or further
analysis without a plotting dependency.

[Nanowire model tests](../test/models/nanowire.jl) check the constitutive floor and normal regimes, local
critical-current suppression, custom hooks and RF consistency; DC quiescence,
normal-state RL decay and inductive energy; optical deposition without direct
electrical forcing; exact/partial/overlapping/sub-grid photon energy, including a
one-ULP pulse; SNSPD recovery; n-tron controls and opposite thermal fluxes;
Joule/source/load identities and energy closure; time-grid/tolerance
refinement; invalid inputs and explicit integration failures.
The separate moving-boundary checks compare the derived scales and raw rate
against the supplied source equations, test strict switching/retrapping and the
synthetic trigger, verify explicit resistance-bound corrections, and reject
degenerate scales or invalid states. They are not cross-simulator waveform tests.
