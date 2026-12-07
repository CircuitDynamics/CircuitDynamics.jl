# Transient events, hysteretic switches, ideal lines and superconducting event devices

Everything
here runs on the adaptive nonlinear TD engine
(`solve_transient(::CompiledNonlinearCircuit, times; ...)`, see
`docs/solvers.md`); circuits without event devices or `T` lines integrate exactly
as before (bitwise identical results, no per-step allocations).

## Event location in adaptive TD

An *event device* is a `TerminalDevice` whose kernel type implements the generic
functions below (all exported; defaults make every other device a non-event
device). Modes live in a mutable object inside the device `parameters`; the
kernel reads them.

| Function | Meaning |
|---|---|
| `event_count(kernel, p) -> Int` | number of guards (default `0`) |
| `event_device(kernel, p) -> Bool` | takes part in the machinery (default: has guards); `true` for guard-free devices whose transient behaviour differs from the static one |
| `event_guards!(g, kernel, p, y, t)` | guard values for the **current** mode at local coordinates `y` (terminal voltages, then internal states) and time `t`; `g ≤ 0` while the mode is consistent, an event occurs when a guard becomes `> 0` |
| `event_apply!(kernel, p, k, y, t) -> Symbol` | transition of guard `k` (mode change); may reset internal states `y[N+1:end]` in place (terminal voltages must not change); returns a log label |
| `event_initialize!(kernel, p, y, t) -> Bool` | choose the mode consistent with the TD initial point; `true` if it changed |
| `event_freeze!(kernel, p, frozen)` | `true`: kernel uses only the stored mode (TD); `false`: static characteristic (DC/AC/HB) |
| `event_state(kernel, p)` / `event_state!(kernel, p, s)` | copy / restore the mode (per-sample terminal currents) |
| `event_guard_scale(kernel, p, k)` | magnitude of guard `k`; events are located to `reltol*scale` (default scale 1) |

Engine behaviour (`src/analysis/transient/events.jl`, `nonlinear.jl`):

- **Private copy.** A run with event devices integrates a `deepcopy` of the
  circuit with frozen modes, so the caller's circuit (and DC/AC/HB on it, or
  concurrent runs) never sees TD modes. `result.circuit` is the caller's circuit.
- **Initial modes.** The initial point (DC or `initial`) is solved with the
  current modes, every device picks its consistent mode (`event_initialize!`),
  and the solve repeats until no mode changes (at most 32 rounds, else
  `CircuitSolveError`). Guards still positive at the start fire there as
  logged events (the hotspot uses this for bias above the switching current).
- **Location.** After a step passes its local-error test, guards are evaluated
  at the step end. A positive guard is bracketed between the accepted point and
  the step end and located on the method's dense-output polynomial with the
  Illinois method to `|g| ≤ reltol*scale` (or a time bracket of `minstep`). If
  the crossing is not at the step end the step is redone to end just past it
  (not counted as a rejection); a redone step whose guard lands within
  `[-tol, tol]` fires there, otherwise it is accepted and the crossing is
  located again in the next step (at most 16 redos per step).
- **Transition.** At the event point the sample is left-sided (pre-event
  state); fired guards are applied (`event_apply!`, internal-state resets
  update the stored charges), guards violated by the new modes cascade at the
  same time, and a guard firing twice at one time raises `CircuitSolveError`
  (zero-time chatter). 64 consecutive event steps without progress also raise.
- **Restart.** A backward-Euler micro-step of `max(minstep, min(1e-4 h, 1e-3 gap))` re-solves
  the algebraic unknowns in the new modes (full Newton, up to 100 iterations,
  device-limited steps accepted without residual decrease as in SPICE), then
  the integration restarts at order 1 (like a breakpoint) with the step size in
  use before the event.
- **Breakpoints.** Circuits with event devices also re-solve with a micro-step
  after every restart breakpoint (sources may jump there).
- **Results.** `NonlinearTransientResult.events::Vector{TransientEvent}` with
  `time`, `device`, `guard`, `kind`, `before`/`after` local coordinates;
  `event_times(result)`; `error_ratio` is the largest accepted local-error
  ratio. Rates of reported samples come from the interpolating
  polynomials (modes change between samples) and N-terminal device currents
  (`"<instance>.<terminal>"`) are evaluated in the mode valid at each sample
  (left-sided at events).

Example of a user event device (sawtooth integrator with reset, from
`test/analysis/td_events.jl`):

```julia
struct SawKernel end
(::SawKernel)(y, p) = (typeof(y)((0, 0, y[3])), typeof(y)(((y[1]-y[2])/p.r, -(y[1]-y[2])/p.r, -(y[1]-y[2])/p.tau)))
CircuitDynamics.event_count(::SawKernel, p) = 1
CircuitDynamics.event_guards!(g, ::SawKernel, p, y, t) = (g[1] = y[3] - 1; g)
CircuitDynamics.event_apply!(::SawKernel, p, k, y, t) = (y[3] = 0.0; :reset)
CircuitDynamics.event_initialize!(::SawKernel, p, y, t) = false
CircuitDynamics.event_freeze!(::SawKernel, p, frozen) = nothing
CircuitDynamics.event_state(::SawKernel, p) = nothing
CircuitDynamics.event_state!(::SawKernel, p, s) = nothing
device = TerminalDevice("Saw", ("p", "n"), SawKernel(); states=(("z", :voltage),), parameters=(; r=1e6, tau=1e-6))
```

## Hysteretic and hard switches (`spice.vswitch`, SPICE `S`/`W`)

| `vh` | Transient | DC / AC / HB (static) |
|---|---|---|
| `< 0` | `SmoothSwitch`: log-conductance C¹ transition over `vt ± |vh|` (LTspice) | same |
| `> 0` | `HystereticSwitch`: two modes, exactly `1/ron` / `1/roff`; on when `V(cp,cn)` rises above `vt+vh`, off below `vt-vh` | smooth transition over `vt ± vh` (no memory) |
| `= 0` (default, SPICE/LTspice) | hard switch at `vt` (same two-mode device) | smooth transition over `vt ± 0.1 V` |

The catalog default changed from `vh = 0.1` (smooth) to `vh = 0` (SPICE). For
`vh ≥ 0` the static characteristic is the smooth one, so DC operating
points of decks without `Vh` are unchanged; the hard band is not narrower
because the DC Newton (residual line search) cannot follow a conductance jump.
Inside the hysteresis band the TD initial mode is off (SPICE default) unless
the device was built with `HystereticSwitch(; on=true)`. A self-controlled hard
switch without hysteresis in a feedback loop is a sliding mode (zero-time
chatter) and is reported as `CircuitSolveError`, not integrated through.

## Ideal lossless transmission lines (`T`)

Netlist kind `:T` (`NetlistElement("T1", :T, p1, n1; control_positive=p2,
control_negative=n2, value=Z0, delay=TD)`); SPICE cards
`Tname p1 n1 p2 n2 Z0=z TD=t` (also `Zo=`, or `F=f [NL=0.25]` with `TD = NL/F`).
The line owns two branch unknowns (`name`, `name#2`): the port currents into the
line at `p1` and `p2`. With incident waves `w_k = v_k + Z0 i_k` the stamps are
the characteristic equations

    v1(t) - Z0 i1(t) = w2(t - TD),    v2(t) - Z0 i2(t) = w1(t - TD)

- **DC**: delayed waves taken at the current time (`v1 = v2`, `i1 = -i2`).
- **Linear AC** (`solve_ac`, `netlist_network`, dense model descriptors): the
  delayed terms are multiplied by `exp(-jωTD)` per frequency (exact).
- **TD (method of characteristics)**: the delayed waves move to the right-hand
  side from a history of accepted points (DC state before the start);
  interpolation is quadratic inside restart segments (never across a
  breakpoint or event). Steps never exceed the shortest delay; every restart
  (source corner, event, the start) schedules a *delay breakpoint* one delay
  later on every line (and so on, recursively, merged within `minstep`). The
  history waves take part in the local-error control (third divided
  difference, `trtol*(reltol*max|w| + vntol)`), because an algebraic port
  resolved too coarsely would corrupt the far end one delay later.
  Linear circuits (`solve_transient(::LinearCircuit)`) with `T` lines run on
  this adaptive engine. Stored energy/energy balance are `NaN` (energy on the
  line is not tracked; `energy=true` is rejected).
- **Nonlinear AC / HB**: a netlist `T` is rejected with a hint. Use
  `transmission_line_block(name, port1, port2; z0, delay)`, which returns two
  netlist resistors and a 4-port `LinearBlock` with the closed-form admittance
  of Branin's characteristic model (wave nodes `name#a1/#a2`); `Y(f)` is finite
  and real at DC, so DC, nonlinear AC and HB solve the same equations as the
  `T` element. Other consumers that only see `K`/`E` (PRIMA reduction,
  noise) do not model the delay.

## Superconducting models as devices on the shared engine

The bespoke integrators (step-doubling hotspot Newton, RK4 nanowire stepper,
galvanic n-tron initialization Newton) are gone. Physics stays in
`models/superconducting/*` (parameters, laws generic in the number type:
`_mb_rate_law`, `_nw_resistance`, `_nw_critical_current`, `_nw_loss`, result
types); the devices are `TerminalDevice`s in
`src/analysis/transient/superconducting_events.jl`; the public APIs are thin
adapters that build a netlist, run `solve_transient` and assemble the legacy
result types.

- **Hotspot** (`solve_transient(::LinearCircuit; nanowires=...)`): each host
  inductor gets an in-series hotspot event device (internal node `<L>#hs`,
  states: branch current and the resistance scaled by a power of two
  `κ = 2^round(log2(atol/resistance_atol))`, so voltage tolerances map onto
  `resistance_atol` exactly). Modes: superconducting/normal and, in the normal
  mode, free or pinned at `0`/`Rnormal`; guards: switching (`|I| - Isw +
  gain|Iph(t)|`, the trigger source law), retrapping (`Ir - |I|`), bounds and
  releases. The adapter returns the original unknowns, currents, energies
  (midpoint work over every accepted step), resistances (projected onto
  `[0, Rnormal]`), modes and `HotspotEvent`s (releases are not listed). The
  initial point is the storage/DC solve with fixed initial resistances.
  Tolerances: `rtol → reltol` (`trtol = 1`), `atol → abstol, vntol`.
- **Lumped nanowires** (`simulate_snspd`, `simulate_ntron(::NTron)`,
  `simulate_ntron(::GalvanicNTron)`): bias sources and loads are netlist
  elements; thermal nodes carry the temperature rise above the bath; photon
  heat enters as the exact cumulative deposited energy (a voltage source)
  through the thermal terminal's charge, so even one-ulp pulses deposit exactly;
  the wires (including the galvanic shared junction and the thermal link) are
  one `TerminalDevice` with internal currents and work-integral states
  (`∫ i·v`, load and bath energy) integrated with the same formula as the
  physical states. The device has no guards but is an `event_device` (static
  DC initial point with the integrals held at zero; transient mode frozen on
  the private copy). Default initial points: current divider (SNSPD, NTron),
  DC bath electrical equilibrium with held thermal nodes (galvanic n-tron).
  The former API tolerances described a fourth-order integrator; the
  second-order engine runs with `reltol = max(3e-7·rtol, 1e-12)`,
  `vntol = 3e-7·atol_temperature`, `abstol = atol_current`, `trtol = 1`, which
  keeps every existing accuracy and energy-balance test (down to 1e-25 J and
  1e-9 K) at the cost of more (cheap) steps.
- The moving-boundary helpers (`moving_boundary_rate`, `..._transition`,
  `..._correct`) remain the reference equations; `moving_boundary_rate` and the
  hotspot device share `_mb_rate_law`.

## Validation (Apple M1 Max, Julia 1.11, 1 thread)

| Case | Result |
|---|---|
| Schmitt relaxation oscillator (R=1k, C=1n, ron=10, vt=0.5, vh=0.2), period 0.856 µs | default tolerances: max period error 4.4e-3, first switching 3.3e-3; `reltol=1e-6, trtol=1`: 5.1e-5 / 4.6e-5 (integration-limited; event location to 7e-5 V) |
| Buck converter 12 V, D=0.5, 100 kHz, L=100µ, C=10µ, R=5, hard switch + diode, 300 periods (`reltol=1e-4`) | 600 events, 9 611 steps; average 5.5762 V vs analytic 5.5761 (1.1e-5), inductor ripple 2.0e-4, output ripple 1.5e-3 relative |
| T step responses (Rs=25, Z0=50, TD=1n; open/short/matched/150 Ω) | equal to the lattice diagram within 4e-15 V (103 steps) |
| T AC input impedance `Z0 (ZL + jZ0 tan βl)/(Z0 + jZL tan βl)` | relative error ≤ 1e-12 (4e-9 for a 1 GΩ "open") |
| LTspice deck `test/fixtures/spice/ltspice_tline.cir` (RC-loaded line) vs fine fixed-step reference | ours default 1.2e-2 / 6.8e-3 V (V(a)/V(b), 313 steps), `reltol=1e-5` 1.4e-3 / 2.5e-4 (719 steps); LTspice 9.8e-3 / 1.2e-3 (2 437 steps) |
| HB (`transmission_line_block`) vs linear AC with the `T` element | harmonic-1 relative difference < 1e-6, nonlinear AC < 1e-6 V |
| Hotspot device vs the former step-doubling integrator (`snspd_figure_case`, 18 µA / 25 µA, recorded goldens) | identical event sequences, event times within 7.8e-15 / 5.0e-13 s, currents within 2.1e-10 / 2.4e-9 A, energy balance 1.5e-21 / 6.2e-21 J; 902 / 1 404 steps, 0.014–0.10 s; all existing hotspot tests pass |
| SNSPD / NTron devices vs the former tight RK4 reference (recorded) | currents within 7.9e-13 / 1.7e-13 A, energy balance 6.5e-25 / 3.9e-25 J; 32 901 / 47 412 steps, 0.28 / 0.75 s warm (the RK4 engine: 1 859 / 26 787 step-doubled RK4 steps, 0.025 s for the SNSPD case); all existing nanowire, nTron and galvanic tests pass |

Tests: `test/analysis/td_events.jl`, `test/analysis/transmission_lines.jl`.

## Variable-order BDF (`method=:gear`)

`solve_transient(c, times; method=:gear, maxorder=5)` (alias `:bdf`; SPICE
`.options method=gear [maxord=k]`, which maps here with ngspice's default
`maxord = 2` unless given) integrates with variable-order, variable-step BDF of
orders 1–`maxorder` in Lagrange form: the step's `dq/dt` is the derivative of
the polynomial interpolating the charges at the new and the `k` newest
accepted points, solved by the same charge-form corrector (Jacobian reuse,
threaded evaluator, events, delays and breakpoints all apply). Histories are
combined as differences from the newest point, so constant solutions are
reproduced exactly.

- **Error estimate** (per order j = k-1, k, k+1): the BDF_j defect
  `q[t_{n+1},…,t_{n-j}]·Π_{m=1}^{j}(t_{n+1}-t_{n+1-m})` from Newton divided
  differences of the charges, mapped through the Newton matrix and weighted as
  for the other methods (`trtol*(reltol*max|x| + atol)`); right after a restart
  order 1 uses the rate-based backward-Euler defect.
- **Order selection** (DASSL-like): lower when the order-(k-1) estimate is not
  larger, raise after k+1 steps at constant order when the order-(k+1)
  estimate is smaller; the step follows the chosen order's estimate (growth
  0.2–2, none right after a rejection). Restarts (start, breakpoints, events)
  begin again at order 1.
- **Predictor and dense output** use the order-k polynomial.
- **Stability**: BDF3–5 are only A(α)-stable (86.0°, 73.4°, 51.8°). After
  four significant sign reversals of an unknown's increment since a restart,
  the modes of the linearized circuit near the step scale are estimated by
  shift-invert Arnoldi on `(a·dq + df)⁻¹·dq` with the existing factorization,
  and the order is capped at the highest order whose sector contains them (2
  for a lightly damped resonance; no cap for forced oscillations of
  well-damped circuits) until the next restart. At loose tolerances BDF damps
  high-Q oscillations (like SPICE gear); use `:trapezoidal` for resonators.

Measured (Apple M1 Max, 1 thread):

| Case | Result |
|---|---|
| Two-time-constant RC, `maxorder` k = 1…5 | error ∝ steps^-p with p = 1.00, 2.01, 3.09, 4.41, 6.05; dense output as accurate as the step points |
| `reltol = 1e-9`, same RC | gear 146 steps vs trapezoidal 1 745 (error 1e-8 vs 1.1e-7) |
| Diode ladder (202 unknowns, sine-driven), `trtol = 1` | `reltol = 1e-6`: gear 312 steps / 29 ms (error 1.2e-5 V) vs trapezoidal 1 302 / 54 ms (1.1e-5 V); `reltol = 1e-8`: gear 654 / 45 ms (1.1e-7 V) vs 6 027 / 212 ms (4.9e-7 V); default `reltol = 1e-3`: trapezoidal is better (75 vs 119 steps) |
| Q ≈ 1000 RLC, 60 periods | no growth for any `maxorder` (order capped at 2) |
| Hysteretic oscillator, `reltol = 1e-6` | period error 7.7e-6 (791 steps) vs trapezoidal 5.1e-5 (1 320 steps) |
| T-line lattice | exact (1e-12); the RC-loaded line converges, history interpolation is the limit |

Zero per-step allocations (allocations independent of the step count).
