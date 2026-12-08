# Julia netlists and hierarchy

```@meta
Description = "Build linear circuits in Julia with strict netlists, NetlistElement, reusable meta-components and .subckt hierarchy; solve DC, AC, transient and linear harmonics and extract RF networks."
```

Besides SPICE decks (see [SPICE decks](spice.md)), circuits can be written as
strict netlists or built from Julia objects. Linear netlists compile to the
sparse descriptor

```math
E\,\dot x + K x = b(t), \qquad \text{AC: } (K + j\omega E)\,x = b_\omega,
```

which DC, AC, linear harmonics, linear transient analysis, RF network
extraction and reduction share. Nonlinear devices are added to a netlist
through a [`ModelAssembly`](@ref) (see [Defining models](models.md)).

## Strict netlist syntax

[`parse_netlist`](@ref) and [`read_netlist`](@ref) accept a strict
SPICE-like subset and reject everything else with the line number:

```text
* Full-line comment
.title Optional descriptive title
Rname positive negative resistance
Lname positive negative inductance
Cname positive negative capacitance
Vname positive negative [DC value] [AC peak_magnitude [phase_degrees]]
Iname positive negative [DC value] [AC peak_magnitude [phase_degrees]]
Vname positive negative PULSE(low high delay rise fall width period)
Ename out+ out- ctrl+ ctrl- voltage_gain
Gname out+ out- ctrl+ ctrl- transconductance
Fname out+ out- Vcontrol current_gain
Hname out+ out- Vcontrol transresistance
Kname L1 L2 coupling
.param name=value [name=value ...]
.subckt MODEL pin... [params:] name=value...
.ends [MODEL]
Xname node... MODEL [params:] name=value...
.port name positive negative [reference_ohms]
.end
```

- R, L and C values (Ω, H, F) must be finite and positive. Use an ideal
  `Vshort a b 0` for a zero-ohm connection.
- A bare source value is DC. A PULSE-only card uses its low value at DC and
  does not create AC or harmonic excitation. AC magnitudes are peak values;
  phases are in degrees.
- Voltage polarity is `V(positive) − V(negative)`; a positive current-source
  current flows from the positive to the negative node through the source.
- Names and nodes are case-insensitive; `0` and `gnd` are ground.
- Scale suffixes `T G MEG K M U N P F` are accepted (`M` is milli). Trailing
  unit letters are rejected by this strict parser (the SPICE reader accepts
  them).
- E and H own a branch current like V; G and F inject current from `out+`
  through the element to `out-`. F and H sense the branch current of a V, L,
  E or H element. K couples two inductors with ``M = k\sqrt{L_1 L_2}``,
  ``|k| \le 1``; each coupled group's inductance matrix must be positive
  semidefinite.
- `.port` is a package-specific annotation that names an RF port with a
  positive real reference (default 50 Ω). It creates loads only in
  [`netlist_network`](@ref), not in DC, AC or transient analyses.

`.include`, `.model`, analysis directives and behavioral expressions are
rejected here; use [`run_netlist`](@ref) for full decks.

## Compile and solve

```julia
using CircuitDynamics

netlist = read_netlist("examples/netlists/rlc_driven.cir")   # or parse_netlist(text)
circuit = compile_netlist(netlist)
dc = solve_dc(circuit)
ac = solve_ac(circuit, Frequency(100, 200, 1001; unit=:MHz))
node_voltage(ac, "output")              # node voltage
node_voltage(ac, "cap", "output")       # differential voltage
branch_current(ac, "Lres")              # positive-to-negative current
```

[`compile_netlist`](@ref) returns a [`LinearCircuit`](@ref) with sparse `K`,
`E` and `source_stamps`. The unknowns are node voltages (`circuit.nodes`)
followed by the branch currents of inductors, voltage sources and E/H
elements (`circuit.branches`). `E` is generally singular and its rows have
different units (KCL in amperes, branch equations in volts); it is not an
ordinary mass matrix.

[`solve_dc`](@ref) uses the DC source values. [`solve_ac`](@ref) uses the AC
phasors at every frequency (a zero-frequency AC point still uses the AC
excitation). At DC, capacitors are open and inductors are shorts; no shunts are
added. Floating nodes, redundant ideal constraints and undamped poles raise
[`CircuitSolveError`](@ref) with the frequency and context. Ladder-shaped
circuits are solved per frequency by an O(N) elimination; see
[Analyses](analyses.md#AC).

Compiled circuits should be treated as read-only; recompile after changing
the netlist.

## Linear transient analysis

```julia
times = collect(0:80000) ./ (800 * f0)
transient = solve_transient(circuit, times;
    waveforms=Dict("Vdrive" => t -> cos(2pi * f0 * t)),
    initial=Dict("Cres" => 0.0, "Lres" => 0.0), method=:trapezoidal)
node_voltage(transient, "cap", "output"); branch_current(transient, "Lres")
```

The linear engine integrates with the trapezoidal rule
(`(E/h + K/2) x_new = (E/h − K/2) x_old + (b_old + b_new)/2`) or backward
Euler, reusing one factorization per step size. Every output time and
breakpoint ends a step, and `maxstep` subdivides the intervals. **There is no
local error control**: refine the output spacing or `maxstep`, or run the
circuit on the adaptive engine (`engine=:unified`; see
[Transient analysis](transient.md)).

- **Sources.** Netlist waveforms are used when present, otherwise DC values.
  `waveforms` overrides replace a source with a constant or a function of time.
  PULSE corners are scheduled automatically; declare the discontinuities of
  custom functions with `breakpoints=[...]`. Saved values at a breakpoint are
  right-sided.
- **Initial conditions.** `initial=nothing` solves the DC state at the first
  output time's source values. An `initial` dictionary gives capacitor
  voltages and inductor currents (omitted ones are zero) and the algebraic
  unknowns are solved consistently.
- **Topology.** Capacitor–voltage-source loops and inductor–current-source
  cutsets (higher index) are rejected rather than regularized.
- **Diagnostics.** `stored_energy` and `energy_balance` (stored-energy change
  minus delivered power less resistive loss) are recorded; capacitor currents
  come from the descriptor's storage rates, not finite differences.

## Linear harmonics

[`solve_harmonics`](@ref) solves the linear descriptor at DC and each retained
harmonic of a fundamental, with half-peak coefficients
(``x(t) = X_0 + 2\,\mathrm{Re}\sum_k X_k e^{i 2\pi k f_0 t}``). The fundamental
uses the AC phasor divided by two; `source_spectra` replaces whole source
spectra:

```julia
harmonic = solve_harmonics(driven, f0, 5;
    source_spectra=Dict("Vdrive" => ComplexF64[0.2, 0.5, 0, 0.1im, 0, 0]))
```

For nonlinear periodic steady state see [Harmonic balance](harmonic-balance.md).

## RF network extraction

[`netlist_network`](@ref) converts a passive netlist with `.port`
annotations into a [`Network`](@ref):

```julia
circuit = compile_netlist("examples/netlists/rlc_resonator.cir")
network = netlist_network(circuit, Frequency(0.5 * f0, 1.5 * f0, 10001))
```

Extraction adds matched port boundary conditions to the MNA system and
computes outgoing waves for each unit incident wave, without converting
through possibly singular Z or Y matrices. Nonzero independent sources are
rejected (zero-volt sources used as shorts or current probes are allowed).
For the example series resonator the extracted two-port agrees with the
analytic [`series_rlc`](@ref) network to 6.6·10⁻¹⁵.

## Reusable meta-components

A [`MetaComponent`](@ref) is the Julia analogue of `.subckt`: named pins,
parameter defaults and a body of primitive elements. Instances expand into the
same flat netlist before any analysis, so there is no second model to keep in
sync. A meta-component composes supported elements; it does not define a new
constitutive law (see [Devices](devices.md) for that).

```julia
cell = MetaComponent("rc_cell", ["in", "out", "ref"],
    "Rseries in out {R}\nCshunt out ref {C}";
    parameters=Dict("R" => 1000, "C" => 1e-6), symbol="rc_cell")
library = ComponentLibrary([cell])
fast = ComponentInstance("Xfast", cell, Dict("in" => "drive", "out" => "fast", "ref" => "0"))
slow = ComponentInstance("Xslow", cell, ["drive", "slow", "0"]; parameters=Dict("R" => 3000))
design = HierarchicalNetlist([NetlistElement("Vdrive", :V, "drive", "0"; dc=1, ac=1), fast, slow];
    components=library)

ac = solve_ac(compile_netlist(design), Frequency([10, 100, 1000]))
branch_current(ac, "r:xslow/rseries")
```

The same hierarchy can be written as text:

```julia
design = parse_netlist("""
.param GLOBAL_R=1k
.subckt rc_cell in out ref params: R=1k C=1u
Rseries in out {R}
Cshunt out ref {C}
.ends rc_cell
Vdrive drive 0 DC 1 AC 1
Xfast drive fast 0 rc_cell R={GLOBAL_R}
Xslow drive slow 0 rc_cell R={3 * GLOBAL_R}
.end
""")
```

- Positional connections follow the definition's pin order; a dictionary
  must bind exactly the declared pins. Instance names start with `X`.
  [`register_component!`](@ref) rejects duplicate definitions unless
  `replace=true`.
- Parameters are real numbers or expressions of identifiers, `pi`,
  `+ - * / ^` and parentheses (no function calls). Defaults may depend on other
  local or inherited parameters; instance overrides are evaluated in the
  caller's scope. Duplicate and cyclic definitions are rejected.
- Internal nodes are named `xleft:internal` (`xpair/xleft:internal` when
  nested) and elements keep a kind prefix (`c:xleft/cstore`). These names
  work in queries, initial conditions, waveform overrides and source spectra.
- [`flatten_netlist`](@ref) expands a design explicitly (default limits:
  32 levels and 100000 primitives).
- In the strict parser, subcircuit bodies contain R, L, C and independent
  sources; use the SPICE reader for subcircuits with controlled sources or
  devices.
- `symbol` is a presentation key for schematic tools; it has no electrical
  meaning. [`netlist_text`](@ref) exports the definitions and top-level cards.
  The NetlistSchematics helper does not yet draw `X` instances.

## Limitations

- The strict parser covers linear elements, independent sources, PULSE
  waveforms and linear hierarchy only.
- The linear transient engine has no local error control.
- `.port` annotations do not terminate circuits outside network extraction.
