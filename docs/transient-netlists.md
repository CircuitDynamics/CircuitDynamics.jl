# Dynamic nanowires in shared netlist transients

`solve_transient` integrates the same R/L/C modified nodal descriptor used by
DC, AC, harmonic solves and RF extraction. Independent sources support explicit
time laws and seven-argument SPICE `PULSE` cards. An additional series hotspot
can be attached to any existing inductor without changing circuit wiring:

```julia
using CircuitDynamics

circuit = compile_netlist("examples/netlists/snspd_readout.cir")
wire = HotspotModel(kinetic_inductance=200e-9)
trace = solve_transient(circuit, range(0, 100e-9; length=2001);
    nanowires=Dict("lwire" => HotspotAttachment(wire;
                                              trigger_source="iphoton")),
    maxstep=0.1e-9)
voltage = node_voltage(trace, "readout")
wire_current = branch_current(trace, "lwire")
readout_current = branch_current(trace, "rreadoutshunt")
resistance = hotspot_resistance(trace, "lwire")
```

This example uses the upstream default switching scale, about 18.92 uA.
The [figure example](../examples/experiments/snspd_netlist.jl) explicitly changes the
depairing-current density to give the supplied caption's 21 uA switching scale.
Neither parameterization is an experimentally fitted detector.

## Shared laws and attachment contract

Default transient source laws are the parsed PULSE waveform when present,
otherwise the source's DC value. A PULSE-only card defaults DC to its `low`
value; explicit DC does not override its transient waveform. AC cards do not
implicitly create time-domain drives. The `waveforms` dictionary replaces the
selected law; `PulseSource` overrides retain automatic corner scheduling,
while custom callbacks require explicit equivalent `breakpoints`.
Initialization uses the actual selected source values at the first sample.

`HotspotModel` wraps the MIT-attributed `MovingBoundaryNanowire` equations
described in [the nanowire documentation](nanowires.md) and
[literature/source review](nanowire-literature.md). It reuses their scale and
resistance-rate functions, not another copy of the material equations.
The host's inductance must equal `kinetic_inductance`; constant inductance is
a disclosed reduction of the upstream nonlinear flux law.

The branch equation becomes

```text
vwire = Lwire * dIwire/dt + Rhotspot * Iwire.
```

Normal-mode resistance grows by the shared moving-boundary law. Switching uses
`abs(Iwire)-Isw+trigger_gain*abs(Iph)>0` (default gain 10); retrapping uses the
strict condition `abs(Iwire)<Ihs` and resets resistance to zero.
An equality holds the previous mode. Resistance is bounded to the normal-wire
resistance with explicitly logged bound events; current is never clamped.
`HotspotAttachment` accepts an initial normal flag and bounded initial
resistance, in addition to the ordinary capacitor-voltage/inductor-current
`initial` dictionary.

The trigger must name an independent current source. In the fixture it drives
a zero-volt probe, so it has **zero electrical power**. It is a synthetic
switching control, not absorbed photon energy, detection probability or a
stochastic source. For deposited optical heat, use the separate thermal
`SNSPD` API with `EnergyPulse`; do not equate these two inputs.

## Numerical and conservation scope

- Ordinary linear transients use fixed implicit trapezoidal/backward Euler
  steps, with caller-controlled output-spacing/`maxstep` refinement.
  With an empty `nanowires` dictionary, `rtol`, `atol`, `resistance_atol`,
  `minstep` and `maxiters` are accepted but unused; they do not control linear
  accuracy. `initial_atol`/`initial_rtol` check initialization compatibility
  only.
- Attached hotspots are event devices on the adaptive nonlinear TD engine
  (`docs/transient-events.md`): located switching/retrapping/bound events,
  local-error control with `reltol = rtol` (`trtol = 1`).
  `rtol`, `atol`, `resistance_atol`, `maxstep`, `minstep`, `maxiters` and
  `maxsteps` bound accuracy/work. `atol` applies to the descriptor storage
  coordinates, while `resistance_atol` is in ohms. Initialization compatibility
  separately uses `initial_atol`/`initial_rtol`; `maxstep` and `maxsteps` apply
  to both linear and hotspot branches.
- Pulse rise/flat/fall corners are automatically scheduled, including the
  picosecond trigger in the fixture. Custom callables must be deterministic
  and supply their discontinuities using `breakpoints`.
- Crossing guards are localized before changing modes. `trace.events` records
  time, branch, event kind, resistance before/after and current before/after.
  Shared inductor currents remain continuous across the events.
- Incompatible zero-time switching/retrapping chatter fails explicitly;
  no hidden refractory interval or arbitrary event priority is invented.
- Only supported index-1 storage topologies are accepted. Singular algebraic
  blocks, inconsistent capacitor initial voltages, failed Newton steps and
  unrepresentable pulse corners fail explicitly rather than regularizing.
- `energy_balance` audits **electrical** stored energy, source work, physical
  resistor loss and hotspot `Iwire^2*Rhotspot` loss. This resistance-state model
  does not track thermal enthalpy; its electrical audit is not a thermal PDE
  energy-conservation claim.

The [tests](../test/cross_domain/hotspot_transient.jl) verify reference-law parity, KCL,
current continuity, reset/bound events, unforced relaxation oscillations,
short-trigger scheduling, step refinement and failure paths.
The [linear tests](../test/analysis/transient.jl) separately compare analytic RC/RL/RLC
solutions, energy conservation and settled Fourier coefficients against AC/HB.

## Original thesis-regime illustration

Run:

```sh
julia --project=. examples/experiments/snspd_netlist.jl
```

This writes [an original two-panel SVG](../examples/plots/snspd_operating_regimes.svg)
from numerical traces of the [netlist](../examples/netlists/snspd_readout.cir).
It plots **readout-shunt current**, not wire current.

The supplied thesis Figure 1-1 caption (PDF page 25) specifies a 50-ohm readout,
21 uA switching current, 18/25 uA biases and the two operating regimes.
The synthetic control is `PULSE(0 1u 10n 1p 1p 1p 20n)`.
The example verifies five distinct triggered events below threshold and
self-sustained relaxation oscillation above threshold, including a control
with photon forcing removed.

The 200 nH constant inductance and latest-root material parameters are
**disclosed example choices**, not recovered thesis parameters. The root
retrapping scale is about 4.61 uA; this and inductance determine peak heights
and recovery times. The plot reproduces operating regimes qualitatively,
not the exact screenshot waveform or a validated SPICE/experimental trace.
No timestep overshoot is tuned to fit the picture.

## Frequency/time-domain boundaries

R/L/C share one descriptor and constitutive values across all linear solves.
Thermal wire snapshots and the galvanic n-tron's three-port snapshots reuse
the thermal resistance laws, but freeze their operating state and resistance;
they are not differential electrothermal small-signal linearizations.
General nonlinear charge/flux DAEs, distributed electron/phonon models,
stochastic transient noise and arbitrary sampled-S causal realizations are
not implemented.

Exact [FD port reduction](network-reduction.md) changes exposed ports and
termination boundary conditions, not hidden inductive, capacitive, hotspot or
thermal memory. Never discard those states simply because a port is not saved.
