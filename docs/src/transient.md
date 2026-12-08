# Transient analysis

```@meta
Description = "Transient (TD) circuit simulation in Julia: adaptive and fixed-step engines, integration methods, initial conditions, event location, hysteretic switches and ideal transmission lines."
```

[`solve_transient`](@ref) integrates the circuit equations
``d\,q(x)/dt + f(x) = b(t)`` on the original charges and fluxes ``q``, so charge
is conserved to the Newton tolerance. SPICE decks run transient analyses
through `.tran` in [`run_netlist`](@ref). This page describes the engines, the
integration methods, initial conditions, outputs and event handling. Tolerance
settings and their cost are covered in
[Speeding up simulations](optimization.md#Level-1:-engine,-method-and-tolerances).

## Engines

| Engine | Used for | Step control |
|---|---|---|
| Adaptive (general) | every [`CircuitDAE`](@ref) (circuits with devices, catalog models, state-space blocks); decks with devices, `.options` tolerances or `method=gear`/`trbdf2` | local truncation error (LTE) per step, breakpoints, event location |
| Linear fixed-step | [`LinearCircuit`](@ref) from [`compile_netlist`](@ref); decks without devices | none: `ceil(TSTEP/TMAX)` equal steps per output interval |
| Reduced / explicit TD | models from [`compile_td`](@ref) and [`compile_reduced_td`](@ref) | nominal grid, optional LTE control (see [Model reduction](reduction.md#Reduced-transient-models)) |

`solve_transient(lin, times; engine=:unified)` runs a `LinearCircuit` on the
adaptive engine with the same result type, and `engine=:nonlinear` in
`run_netlist` forces the adaptive engine for a linear deck. Circuits with ideal
transmission lines always use the adaptive engine.

```julia
using CircuitDynamics

c = compile_dae("""RC driven by a pulse
V1 in 0 PULSE(0 1 1n 1n 1n 5n 20n)
R1 in out 1k
C1 out 0 1p
.end""")
r = solve_transient(c, range(0, 20e-9; length=201); reltol=1e-4)
node_voltage(r, "out"); branch_current(r, "r1")
r.accepted_steps, r.rejected_steps
```

## Integration methods

`method=` (or `.options method=...` in a deck) selects the integrator:
`:trapezoidal` (default), `:backward_euler`, `:bdf2`, `:trbdf2` and `:gear`
(alias `:bdf`). The trade-offs are summarized in
[Speeding up simulations](optimization.md#Integration-methods).

### Variable-order BDF

`method=:gear` integrates with variable-order, variable-step BDF of orders 1
to `maxorder` (default 5) in Lagrange form, on the same charge-form corrector as
the other methods (Jacobian reuse, threaded evaluation, events, delays and
breakpoints all apply). SPICE `.options method=gear [maxord=k]` maps to it,
with ngspice's default `maxord = 2` unless given.

- **Error estimate.** For orders `k − 1`, `k` and `k + 1` the BDF defect is
  estimated from divided differences of the charges, mapped through the Newton
  matrix and weighted as for the other methods.
- **Order selection** (DASSL-like): the order is lowered when the order-`k − 1`
  estimate is not larger, and raised after `k + 1` steps at constant order when
  the order-`k + 1` estimate is smaller. Restarts (start, breakpoints, events)
  begin again at order 1.
- **Stability.** BDF3–5 are only A(α)-stable (86.0°, 73.4°, 51.8°). When an
  unknown oscillates, the modes of the linearized circuit near the step scale
  are estimated with shift-invert Arnoldi, and the order is capped at the
  highest order whose stability sector contains them (2 for a lightly damped
  resonance). At loose tolerances BDF damps high-Q oscillations, as SPICE's
  gear does; use `:trapezoidal` for resonators.

| Case | Result |
|---|---|
| Two-time-constant RC, `maxorder` 1 to 5 | error ∝ steps⁻ᵖ with p = 1.00, 2.01, 3.09, 4.41, 6.05; dense output as accurate as the step points |
| Same RC at `reltol=1e-9` | `:gear` 146 steps against 1745 for `:trapezoidal` (error 1·10⁻⁸ against 1.1·10⁻⁷) |
| Diode ladder (202 unknowns), `trtol=1` | `reltol=1e-6`: 312 against 1302 steps for the same error; `reltol=1e-8`: 654 against 6027 steps (error 1.1·10⁻⁷ against 4.9·10⁻⁷ V); default `reltol=1e-3`: the trapezoidal rule needs fewer steps (75 against 119) |
| RLC resonator, Q ≈ 1000, 60 periods | no amplitude growth for any `maxorder` (order capped at 2) |

## Error control

The adaptive engine accepts a step when the estimated local error of every
unknown satisfies `|err_i| ≤ trtol·(reltol·max|x_i| + atol_i)`, where
`max|x_i|` is the largest magnitude the unknown has reached and `atol_i` is
`vntol` (volts and dimensionless unknowns), `abstol` (amperes) or `chgtol`
(coulombs). This is per-step control with SPICE semantics: the global error is
not proportional to `reltol`. Unknowns without storage (source and branch
currents, resistive and source-driven nodes) have no truncation error at the
step points, but the step's polynomial also stands for them in between, for
the dense output and for the charge integrated from them. With the
second-order one-step methods the adaptive engine therefore also checks the
dense output at each step midpoint: its residual, mapped through the Newton
matrix, and the divided-difference estimate of the same interpolation error
must be within `reltol·max|x_i| + atol_i` on those unknowns. This
shortens steps across conduction pulses, junction turn-on/off and rail limits
(a rectifier's reservoir charge, a clipper's clamp current), where every
charge's divided differences can stay within tolerance; smooth stretches skip
the midpoint evaluation. It applies with consistent rates (not with event
devices, ideal lines or storage on source-determined nodes) and not to
`method=:gear`; `projection=:none` turns it off. Rejected steps shrink by at
most 8×; accepted
steps follow a PI controller and grow by at most 2×. Newton starts from a
polynomial predictor with at most `maxiter` (default 10) corrector iterations
per step; reaching `minstep` raises [`NonlinearConvergenceError`](@ref).
Per-unknown tolerances (`xtol_abs`, `signal_magnitudes`) and residual floors
(`residual_abstol`) are described in
[Speeding up simulations](optimization.md#Tolerances-and-what-they-mean).

The linear fixed-step engine has no local error control: its accuracy is set
by the step (`TMAX` in `.tran`, `maxstep` in `solve_transient`). Converge the
step separately, or use the adaptive engine.

## Sources, breakpoints and initial conditions

The adaptive engine accepts constants, [`SinusoidalSource`](@ref),
[`PulseSource`](@ref), [`PWLSource`](@ref), [`ExpSource`](@ref),
[`SFFMSource`](@ref) and callables `t -> value`. Source corners (PULSE, PWL,
EXP) and explicit `breakpoints` are never stepped over; integration restarts
there with a first-order step. An AC specification does not create a
transient waveform. [`SinusoidalSource`](@ref) uses a cosine with peak
amplitude and a phase in radians; netlist AC phases are in degrees. Other
backends (catalog linear models, reduced TD) support fewer source kinds and
reject the others explicitly.

Initial conditions follow SPICE where possible:

- `initial=nothing` (default) solves a consistent initial point at the first
  source values, which can differ from the DC bias.
- A dictionary naming every storage element gives an exact storage
  initialization; any other subset of storage keys or node voltages
  (`"v(node)"`) uses `.ic` semantics: the given values are held during the
  initial DC solve and the rest follows from it (see
  [`initialize_nonlinear`](@ref)).
- A full state vector must satisfy the algebraic constraints.
- A harmonic-balance spectrum is a Newton guess, not an initial condition.

## Outputs

Outputs at `times` come from the method's interpolating polynomial unless a
step lands on them. Dense outputs of fast or algebraic unknowns (nodes without
storage, or behind time constants far below the step) are projected onto
their quasi-static values when the interpolant misses them by more than the
step's local-error tolerance. Where the step control evaluated the midpoint
correction, the step's dense output carries it as a quadratic bump (zero at
the step points), which removes most of the interpolation error of algebraic
unknowns and keeps the output a polynomial with consistent rates; when the
midpoint correction is already within the projection's tolerance, the step's
outputs are not evaluated again.
`projection=:none` keeps the plain interpolant and the step control without
the midpoint check.
`force_output_steps=true` lands a step on every output time, and
`save_steps=true` also returns every accepted step (`step_times`).

Results are computed on demand: a run stores states and source values, and
`derivative`, `currents[name]`, `stored_energy` and `energy_balance` are
computed on first access and cached. Resistor, inductor and source currents
need only the states; capacitor and device currents need the rates.
`derivative=:consistent` (default) solves the index-1 rate system at each
sample, reusing its factorization while the matrix is unchanged;
`derivative=:interpolated` uses the integration polynomial's rates without a
solve. `save` ([`OutputSelection`](@ref)) limits the recorded currents and
the projection to the selected quantities; `optimize` also shrinks the
circuit (see [Output selection](reduction.md#Output-selection)).

## Energy bookkeeping

Every result carries `stored_energy` and `energy_balance`, and
[`energy_terms`](@ref) itemizes them. The accounting identity is

```math
E_\text{supplied}(t) = \Delta E_\text{stored}(t) + E_\text{dissipated}(t)
  + W_\text{nc}(t) + E_\text{absorbed}(t),
```

- **supplied:** ``\int -v\,i\,dt`` of independent and controlled sources
  (V, I, E, G, F, H) and of devices with an `:external` energy contract
  (behavioral sources);
- **stored:** a state function: ``Cv^2/2``, ``Li^2/2``, ``M i_1 i_2``,
  constitutive branch models, conservative device charges
  ([Energy of devices](devices.md#Energy-of-devices)), state-space blocks with a
  storage function ``x^TPx/2``, and the energy in flight on ideal lines;
- **dissipated:** ``\int`` of the static power of resistors, constitutive
  losses, device static currents ``y\cdot f(y)`` and block dissipation;
- **non-conservative work** ``W_\text{nc} = \int y\cdot dq`` of device charges
  without a stored-energy function (Meyer gate charges), integrated along the
  trajectory: energy put into (and possibly later returned from) charge
  storage that is not a function of the state;
- **absorbed:** port energy of state-space blocks without a storage function
  (stored and dissipated together).

`energy_balance = stored - stored[1] + dissipated + nonconservative +
absorbed - supplied` is zero up to integration error. With `energy=true` the
work terms are integrated over every accepted step (trapezoidal rule for
powers, chord rule ``(y_a + y_b)\cdot(q_b - q_a)/2`` for non-conservative
charges); otherwise (default in adaptive mode) over the reported samples, a
cheap diagnostic whose accuracy follows the sample spacing (`save_steps=true`
samples every step). [`energy_terms`](@ref) always integrates over the
reported samples. Energies are computed only when read; `energy=true`
evaluates the devices at every step and is off by default (legacy fixed-step
runs track per step when the circuit has no N-terminal devices or lines).

Ideal lines store the energy of the waves in flight: with incident waves
``w_k = v_k + Z_0 i_k`` from the method-of-characteristics history,
``E(t) = \sum_k \int_{t-T_D}^{t} w_k(s)^2\,ds / (4Z_0)``, so that
``dE/dt = v_1 i_1 + v_2 i_2`` (the wave arriving at one port left the other one
delay earlier); before the start the line holds its initial DC state.

Source currents of capacitor–source loops (storage directly across an ideal
voltage source) ring by one step under the trapezoidal rule (see
`solve_transient`), which limits the accuracy of the balance for such
circuits to first order in the step size.

## Events and event devices

An *event device* is a [`TerminalDevice`](@ref) whose kernel implements the
event interface; every other device is a non-event device. Modes live in a
mutable object inside the device parameters, and the kernel reads them.

| Function | Meaning |
|---|---|
| [`event_count`](@ref)`(kernel, p)` | number of guards (default `0`) |
| [`event_device`](@ref)`(kernel, p)` | whether the device takes part in event handling (default: it has guards) |
| [`event_guards!`](@ref)`(g, kernel, p, y, t)` | guard values for the current mode at local coordinates `y` and time `t`; `g ≤ 0` while the mode is consistent, an event occurs when a guard becomes positive |
| [`event_apply!`](@ref)`(kernel, p, k, y, t)` | transition of guard `k`; may reset internal states in place; returns a label |
| [`event_initialize!`](@ref)`(kernel, p, y, t)` | choose the mode consistent with the initial point; returns `true` if it changed |
| [`event_freeze!`](@ref)`(kernel, p, frozen)` | `true`: use only the stored mode (transient); `false`: static characteristic (DC, AC, HB) |
| [`event_state`](@ref) / [`event_state!`](@ref) | copy and restore the mode |
| [`event_guard_scale`](@ref)`(kernel, p, k)` | magnitude of guard `k`; events are located to `reltol·scale` |

Engine behaviour:

- **Private copy.** A run with event devices integrates a copy of the circuit
  with frozen modes, so DC, AC and HB analyses of the caller's circuit, and
  concurrent runs, never see transient modes.
- **Initial modes.** The initial point is solved with the current modes; each
  device then chooses its consistent mode, and the solve repeats until no mode
  changes (at most 32 rounds).
- **Location.** After a step passes its error test, guards are evaluated at
  the step end. A positive guard is located on the dense-output polynomial
  with the Illinois method to `|g| ≤ reltol·scale`, and the step is redone to
  end just past the crossing.
- **Transition.** The sample at the event is left-sided (pre-event state).
  Fired guards are applied, guards violated by the new modes cascade at the
  same time, and a guard that fires twice at one time raises
  [`CircuitSolveError`](@ref) (zero-time chatter).
- **Restart.** A short backward-Euler step re-solves the algebraic unknowns in
  the new modes, and integration restarts at order 1.
- **Results.** `result.events` lists [`TransientEvent`](@ref)s with `time`,
  `device`, `guard`, `kind` and the local coordinates before and after;
  [`event_times`](@ref) returns the times.

A sawtooth integrator with reset as a user event device:

```julia
struct SawKernel end
(::SawKernel)(y, p) = (typeof(y)((0, 0, y[3])),
    typeof(y)(((y[1] - y[2]) / p.r, -(y[1] - y[2]) / p.r, -(y[1] - y[2]) / p.tau)))
CircuitDynamics.event_count(::SawKernel, p) = 1
CircuitDynamics.event_guards!(g, ::SawKernel, p, y, t) = (g[1] = y[3] - 1; g)
CircuitDynamics.event_apply!(::SawKernel, p, k, y, t) = (y[3] = 0.0; :reset)
CircuitDynamics.event_initialize!(::SawKernel, p, y, t) = false
CircuitDynamics.event_freeze!(::SawKernel, p, frozen) = nothing
CircuitDynamics.event_state(::SawKernel, p) = nothing
CircuitDynamics.event_state!(::SawKernel, p, s) = nothing
device = TerminalDevice("Saw", ("p", "n"), SawKernel();
    states=(("z", :voltage),), parameters=(; r=1e6, tau=1e-6))
```

## Switches

The catalog switch `spice.vswitch` (SPICE `S` and `W` elements) behaves
according to its hysteresis voltage `vh`:

| `vh` | Transient | DC, AC, HB (static) |
|---|---|---|
| `< 0` | smooth switch: C¹ log-conductance transition over `vt ± |vh|` (as in LTspice) | same |
| `> 0` | hysteretic switch: exactly `1/ron` or `1/roff`; turns on when `V(cp,cn)` rises above `vt + vh` and off below `vt − vh` | smooth transition over `vt ± vh` |
| `= 0` (default) | hard switch at `vt` | smooth transition over `vt ± 0.1 V` |

Inside the hysteresis band the initial mode is off (SPICE default) unless the
device is built with `HystereticSwitch(; on=true)`. A self-controlled hard
switch without hysteresis in a feedback loop has no solution (zero-time
chatter) and raises [`CircuitSolveError`](@ref).

## Ideal transmission lines

The SPICE card `Tname p1 n1 p2 n2 Z0=z TD=t` (also `Zo=`, or `F=f [NL=0.25]`
with `TD = NL/F`) and the netlist kind `:T`
(`NetlistElement("T1", :T, p1, n1; control_positive=p2, control_negative=n2, value=Z0, delay=TD)`)
define an ideal lossless line. The line has two branch unknowns, the port
currents into the line, and the characteristic equations

```math
v_1(t) - Z_0 i_1(t) = w_2(t - T_D), \qquad v_2(t) - Z_0 i_2(t) = w_1(t - T_D)
```

with incident waves ``w_k = v_k + Z_0 i_k``.

- **DC:** the delayed waves are taken at the current time (`v1 = v2`, `i1 = -i2`).
- **Linear AC:** the delayed terms are multiplied by ``e^{-j\omega T_D}``
  (exact).
- **Transient (method of characteristics):** the delayed waves come from a
  history of accepted points. Steps never exceed the shortest delay, every
  restart schedules a delay breakpoint one delay later on every line, and the
  history waves take part in the local error control. The energy in flight
  is part of the stored energy ([Energy bookkeeping](#Energy-bookkeeping)).
- **Nonlinear AC and HB:** use [`transmission_line_block`](@ref), which
  returns the equivalent frequency-domain block (Branin's characteristic
  model) for [`LinearBlock`](@ref)-based analyses. PRIMA reduction and noise
  analysis do not model the delay.

## Validation

| Case | Result |
|---|---|
| Schmitt relaxation oscillator, period 0.856 µs | default tolerances: period error 4.4·10⁻³; `reltol=1e-6, trtol=1`: 5.1·10⁻⁵ |
| Buck converter, 12 V, D = 0.5, 100 kHz, hard switch and diode, 300 periods (`reltol=1e-4`) | 600 events; average output 5.5762 V against 5.5761 V analytic |
| Ideal line step responses (Rs = 25 Ω, Z0 = 50 Ω, TD = 1 ns; open, short, matched, 150 Ω) | equal to the lattice diagram within 4·10⁻¹⁵ V |
| Ideal line AC input impedance | relative error ≤ 10⁻¹² |
| RC-loaded line deck against a fine fixed-step reference | default: 1.2·10⁻² V (313 steps); `reltol=1e-5`: 1.4·10⁻³ V (719 steps); LTspice: 9.8·10⁻³ V (2437 steps) |

The tests are in `test/analysis/td_events.jl` and
`test/analysis/transmission_lines.jl`.

## Limitations

- Index-1 DAEs only; higher-index topologies (for example inductor and
  current-source cutsets) are rejected when the circuit is compiled.
- The linear fixed-step engine and reduced TD models do not control the local
  error unless requested (`adaptive=true` for reduced TD).
- Non-conservative device charges have no stored-energy function (their
  storage work is reported separately), and state-space blocks without a
  storage function report only their port energy.
