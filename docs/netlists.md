# Linear netlists and an equivalent RLC resonator

CircuitDynamics.jl accepts a **strict SPICE-like subset**, compiles it into one linear
modified nodal analysis (MNA) descriptor, and supports DC, AC, harmonic solves,
linear transient integration, RF port extraction, and reduction into the
existing nonlinear HB solver. It is not a full SPICE implementation.

For LTspice/ngspice-style decks with `.model` devices, analysis directives,
`.step`, `.meas` and `.raw` output use the separate
[SPICE-compatible frontend](#spice-compatible-decks-run_netlist) (`parse_spice`,
`spice_circuit`, `run_netlist`). `parse_netlist`/`read_netlist` below keep their
strict behaviour.

Run the [netlist resonator example](../examples/experiments/netlist_resonator.jl):

```sh
julia --project=. examples/experiments/netlist_resonator.jl
```

## Supported syntax

```text
* Full-line comment
.title Optional descriptive title
Rname positive negative resistance
Lname positive negative inductance
Cname positive negative capacitance
Vname positive negative [DC value] [AC peak_magnitude [phase_degrees]]
Iname positive negative [DC value] [AC peak_magnitude [phase_degrees]]
Vname positive negative PULSE(low high delay rise fall width period)
Iname positive negative PULSE(low high delay rise fall width period)
Ename out+ out- ctrl+ ctrl- voltage_gain
Gname out+ out- ctrl+ ctrl- transconductance
Fname out+ out- Vcontrol current_gain
Hname out+ out- Vcontrol transresistance
Kname L1 L2 coupling
.param name=value [name=value ...]
.subckt MODEL pin... [params:] name=value...
  ...primitive cards and nested X instances...
.ends [MODEL]
Xname node... MODEL [params:] name=value...
.port name positive negative [reference_ohms]
.end
```

- R/L/C values are in ohms, henries and farads, respectively, and must be
  finite and strictly positive. Use an ideal `Vshort a b 0` for a zero-ohm
  constraint, not `Rshort a b 0`.
- A bare source value means DC: `V1 a 0 1` is a 1 V DC source.
  At least one DC, AC or PULSE value is required. A PULSE-only card uses its
  low value for DC; it does not implicitly supply AC or harmonic coefficients.
- Voltage polarity is `Vpositive - Vnegative`. Positive current-source current
  flows **from positive to negative**, so it removes current from the positive
  node. This differs from the existing HB source array's positive node-injection
  convention; the compiler handles that sign.
- AC magnitude is nonnegative and its optional phase is in degrees.
- Names and nodes are case-insensitive and stored lowercase. `0` and `gnd`
  are ground aliases. Element and port names must each be unique.
- Numeric suffixes, ignoring case: `T=1e12`, `G=1e9`, `MEG=1e6`, `K=1e3`,
  **`M=1e-3`**, `U=1e-6`, `N=1e-9`, `P=1e-12`, `F=1e-15`.
  Decimal/scientific notation and Fortran D exponents are accepted.
  Use `1u`, not `1uH`; trailing unit strings are not accepted by this strict
  parser (the SPICE frontend ignores them, as SPICE does, but warns for
  unrecognized or ambiguous trailing letters).
- Full-line `*` comments and inline `;` comments are accepted.
- `.end` is optional; if present, subsequent non-comment data are rejected.
  A plain first-line SPICE title is not inferred: use `.title` or a comment.
- `.port` is a package-specific annotation, not a SPICE voltage-source element.
  It names a differential RF port with a positive real reference, default 50 ohms.
  RF output port order is declaration order.

- Controlled sources (flat netlists): E (VCVS) and H (CCVS) own a branch
  current unknown like V; G (VCCS) and F (CCCS) output currents flow from `out+`
  through the element to `out-`. F/H sense the branch current of a V, L, E or H
  element (SPICE `I(Vx)` polarity). K couples two inductors with
  `M = k*sqrt(L1*L2)`, `|k| ≤ 1`; every coupled group's inductance matrix must
  be positive semidefinite (three coils with pairwise `|k| ≤ 1` can violate it).
  K has no terminals and no branch current. The hierarchical (`.param`/X) path
  accepts only R/L/C/V/I; use the SPICE frontend for subcircuits with controlled
  sources.

Unsupported syntax is rejected explicitly, usually with its input line number:
`.include`, `.model`, `.ac`, `.tran`, `.noise`, arbitrary behavioral expressions,
other waveform cards and device/model cards are not implemented by this strict
parser (see the SPICE frontend below). Scalar parameter arithmetic, `.param`, `.subckt`/`.ends`, X
instances and continuation lines are supported by the hierarchical frontend;
see [reusable meta-components](metacomponents.md) for scope and examples.
Nonlinear HB devices can instead be attached through the programmatic embedding
API below.

PULSE takes exactly seven arguments with SI times or accepted numeric suffixes.
Rise, fall, width and period must be positive; delay must be nonnegative;
rise + width + fall must not exceed period. Unrepresentable/overflowing corners
are rejected. Pulse corners are automatically scheduled during transients;
custom source callables still need explicit breakpoints. See
[dynamic nanowire netlists](transient-netlists.md) for attachments and examples.

## Read, compile and simulate

```julia
using CircuitDynamics

netlist = read_netlist("examples/netlists/rlc_driven.cir")
# Also: read_netlist(io), or parse_netlist(text).
# Hierarchical source returns HierarchicalNetlist; flatten_netlist resolves it.
circuit = compile_netlist(netlist)
# Also: compile_netlist(path).

dc = solve_dc(circuit)
ac = solve_ac(circuit, Frequency(100, 200, 1001; unit=:MHz))
output_voltage = node_voltage(ac, "output")
capacitor_voltage = node_voltage(ac, "cap", "output")
inductor_current = branch_current(ac, "Lres")
```

`CircuitResult.state` is complex and shaped `unknown × frequency`. Unknowns
are node voltages in `circuit.nodes` order, followed by inductor/voltage-source
branch currents in `circuit.branches` order. `node_voltage` supports differential
measurements and ground. `branch_current` supports all five implemented kinds
and returns current in the element's declared positive-to-negative direction.

`solve_dc` uses only DC source values at frequency zero. `solve_ac` uses peak AC
phasors at every requested frequency; DC source values are not added to that
small-signal sweep. A zero-frequency AC point still uses the AC excitation,
not the physical DC operating point.

### Shared descriptor

The compiler stamps

```text
E * dx/dt + K * x = source(t)
AC: (K + j*omega*E) * x = source_phasor
```

R contributes nodal conductance, C contributes nodal storage, and L adds a
branch-current unknown with `vL - L*diL/dt = 0`. Voltage sources add ideal
voltage constraints; current sources add signed current injection. E adds a
branch row `v⁺ - v⁻ - gain*(vc⁺ - vc⁻) = 0`, H `v⁺ - v⁻ - r*i_ctrl = 0`; G and F
add `K` columns on the control voltage or control branch current. K adds
`-M` to the two inductor rows of `E`. Nodes are numbered in first-reference
order (terminals, then E/G control nodes); branch unknowns belong to L, V, E and
H elements in element order.
`K`, `E` and `source_stamps` are exposed on `LinearCircuit`.

`E` is generally singular, and equation rows have different units (node-current
balance versus branch voltage). It is **not** an ordinary all-voltage ODE mass
matrix. The transient adapter below checks topology and initializes storage
consistently for a bounded index-1 scope, without inverting `E`.

DC capacitors are exactly open and DC inductors are exactly short; there are no
fabricated shunts or impedance regularization. Floating voltage references are
checked structurally, ignoring current sources as reference paths and ignoring
capacitors at DC. Other singular systems, including redundant ideal constraints
or undamped poles, raise `CircuitSolveError` with frequency and context.
Ground must establish every relevant voltage reference; no automatic common-mode
gauge or least-squares solution is inserted for floating circuits.

Public component/result containers and descriptor arrays are mutable in their
contents. Treat compiled circuits as read-only during simulation, and recompile
after changing a netlist. Element values themselves are immutable.

## Linear transient simulation

```julia
model = SeriesRLC(5, 1e-6, 1e-12)
f0 = resonance_frequency(model)
times = collect(0:80000) ./ (800*f0)
transient = solve_transient(circuit, times;
    waveforms=Dict("Vdrive" => t -> cos(2pi*f0*t)),
    initial=Dict("Cres" => 0.0, "Lres" => 0.0),
    method=:trapezoidal)
vc = node_voltage(transient, "cap", "output")
il = branch_current(transient, "Lres")
```

`solve_transient` accepts a `LinearCircuit` or `Netlist`. Times are finite,
nonnegative and strictly increasing, in seconds. `TransientResult.state` is
**unknown x time**, using exactly the same unknown order as `CircuitResult`,
but with real values. Voltage/current accessors retain their usual polarity and
return owned vectors. `sources` and `currents` store all independent source
values and element currents at the output times.

### Source and initialization contracts

- Sources use supported netlist waveforms when present, otherwise their **DC**
  values. A PULSE-only card defaults its DC value to `low`; an explicit DC
  card changes DC solving, but does not replace the PULSE law in transients.
  AC magnitudes/phases do not
  implicitly create a transient waveform. Overrides replace the entire source
  with a real constant or deterministic `law(time_seconds)` in volts/amperes.
  Names are case-insensitive; unknown/duplicate overrides and nonfinite or
  nonreal values are errors. Exceptions in custom laws propagate.
- `initial=nothing` solves DC equilibrium using the **actual waveform values
  at the first requested time**, not necessarily the netlist DC cards.
- An `initial` dictionary specifies capacitor voltages and inductor currents,
  positive-to-negative; **omitted storage values are zero**. Algebraic node
  voltages and voltage-source currents are solved while preserving these storage
  constraints. Dependent capacitor-loop voltages must agree. Compatibility uses
  `initial_atol=0` and `initial_rtol=1e-10` by default; absolute tolerance, when
  supplied, applies in each storage variable's units (V or A).
- DC initialization can be underdetermined even for a valid transient circuit.
  For example, a capacitor alone can retain any specified voltage. Supply
  explicit storage values rather than inventing a DC shunt.
- `.port` annotations are not hidden loads here. Add physical terminations
  just as for AC and harmonic solving.

### Integration and discontinuities

The default trapezoidal step solves

```text
(E/h + K/2) * xnew = (E/h - K/2) * xold + (bold + bnew)/2
```

`:backward_euler` is also available, using `(E/h + K)*xnew = E*xold/h + bnew`.
Both use the same compiled `E`, `K` and source stamps as AC/harmonic solving.
Row/column equilibration improves linear solve conditioning without changing
the physical descriptor.

Every output time and explicit breakpoint is an integration endpoint.
`maxstep`, if supplied, subdivides these intervals; otherwise each interval is
one step. **This linear netlist integrator has no adaptive error estimator.**
Refine output spacing or `maxstep` and check the observable of interest. (The
nonlinear engine — `compile_nonlinear`/`compile_models` with nonlinear devices,
or `run_netlist` with devices, tolerances or `engine=:nonlinear` — is adaptive
with LTE control; see [solvers](solvers.md).) Trapezoidal integration is
second order but does not suppress unresolved stiff modes; backward Euler is
first order and adds numerical damping. `maxsteps=1_000_000` bounds work and
raises `CircuitSolveError` if exceeded.

This is the **linear branch**, selected by an empty `nanowires` dictionary.
The shared API accepts `rtol`, `atol`, `resistance_atol`, `minstep` and
`maxiters`, but those options are **unused without nanowires**; they do not
control linear integration accuracy. `initial_atol` and `initial_rtol` only
check storage-initialization compatibility. Use output-spacing/`maxstep`
refinement for linear accuracy, not a tighter `rtol`/`atol`.
Nonempty nanowire attachments select the
[adaptive hotspot branch](transient-netlists.md#numerical-and-conservation-scope),
where these additional options do apply.

Declare every custom source discontinuity using `breakpoints=[...]`; supported
netlist PULSE waveforms supply their own breakpoints automatically, as do
`PulseSource` objects supplied through `waveforms`. Overriding a PULSE card with
a custom callback replaces both its law and its automatic corner schedule;
provide the equivalent explicit breakpoints for that callback. An interval
ending at a breakpoint evaluates sources at `prevfloat(breakpoint)`, then
re-solves algebraic variables using the source value exactly at the breakpoint.
Storage remains continuous; saved voltages/currents are **right-sided**.
Callbacks should use right-continuous conventions such as
`t -> t < switching_time ? before : after`. Undeclared jumps are not detected.

Storage topology determines the differential subspace independently of the
numerical magnitudes of capacitances and inductances. Floating references,
redundant ideal constraints, and unsupported higher-index topologies fail
explicitly. In particular, capacitor/ideal-voltage-source loops and
inductor/ideal-current-source cutsets need index reduction or additional
physical modeling; this adapter does not silently regularize them.

### Physical diagnostics and TD/FD consistency

`stored_energy` sums `C*vC^2/2 + L*iL^2/2`. `energy_balance` is stored-energy
change minus the integral of delivered source power less resistive loss.
Trapezoidal steps use midpoint voltage/current products; their linear storage
energy identity holds to roundoff. Backward Euler uses endpoint power, so the
defect also measures its numerical dissipation. These diagnostics are not
independent waveform-error estimates.

Capacitor currents are recovered from the continuous descriptor's storage rate
at each saved state, not from finite differences of the output samples.

The resonator example integrates 100 periods and projects the final 10 periods
into the positive fundamental coefficient, excluding the duplicated window
endpoint. It compares the **differential capacitor voltage** with the existing
AC/HB solution under identical 50-ohm source/load conditions. At 200, 400 and
800 samples/period, relative coefficient errors are approximately `1.57e-3`,
`3.92e-4` and `9.80e-5`: each step halving improves agreement by about four.
HB coefficients remain half-peak, while AC uses peak phasors.

### Visual comparison plots

```sh
julia --project=. examples/experiments/netlist_resonator_plots.jl
# Optional: choose an output directory.
julia --project=. examples/experiments/netlist_resonator_plots.jl /path/to/output
```

The [plot generator](../examples/experiments/netlist_resonator_plots.jl) reuses the
[resonator example's](../examples/experiments/netlist_resonator.jl) comparison data and writes:

- `netlist_resonator_comparison.html`: a self-contained, offline comparison page;
- `netlist_resonator_waveforms.svg`: startup, settled TD/AC/HB overlays,
  millivolt-scale waveform differences and logarithmic step-error convergence;
- `netlist_resonator_frequency.svg`: amplitude, phase and relative complex
  coefficient error over nine independent transient drive frequencies.

The default output directory is `examples/plots/`; generated files are ignored
by Git and can be regenerated without extra dependencies. SVGs are scalable
and can be opened directly in a browser or editor.

Read the startup panel as the approach to steady state, **not** as a solver
mismatch. Once settled, the three waveforms nearly overlap; the difference
panel reveals the small integration error. Halving the step reduces that error
by about four. The frequency amplitude panel multiplies TD/HB coefficients by
two so all three methods show peak volts. Phase uses the same cosine reference.
Numerical metrics and assertions use full-resolution data; only dense display
curves/markers are downsampled for readability.

This is shared-model consistency with controlled integration error, not exact
finite-step equality. The [hotspot adapter](transient-netlists.md) now adds
adaptive implicit moving-boundary nanowires with localized switching events.
Generic nonlinear charge/flux-law MNA with N-terminal devices now exists
([nonlinear models](nonlinear-models.md), [devices](devices.md)), and measured
networks can be fitted to causal rational models ([vector fitting](vector-fitting.md));
their TD realization inside the nonlinear DAE and stochastic transient sources
remain future work.

## RF network extraction

The passive [resonator netlist](../examples/netlists/rlc_resonator.cir) is:

```text
.title Netlist series RLC resonator
Rloss input rnode 5
Lres rnode cap 1u
Cres cap output 1p
.port input input 0 50
.port output output 0 50
.end
```

```julia
model = SeriesRLC(5, 1e-6, 1e-12)
f0 = resonance_frequency(model)
frequency = Frequency(0.5 * f0, 1.5 * f0, 10001)
circuit = compile_netlist("examples/netlists/rlc_resonator.cir")
network = netlist_network(circuit, frequency)
reference = series_rlc(frequency, model)
maximum(abs, network.s - reference.s)
```

Extraction adds matched port boundary conditions to the MNA system and computes
outgoing waves for each unit incoming wave. It does **not** convert through
potentially singular open-circuit Z or Y matrices. Thus the DC open-circuit S
limit and ideal-inductor thru at DC are supported when the port-loaded system
is well posed.

Nonzero independent source values are rejected for network extraction rather
than silently suppressed, including a nonzero PULSE high value with zero DC/AC.
Explicitly zero sources are allowed, including
zero-volt sources used as ideal shorts or branch-current probes.
`.port` metadata creates loads **only in `netlist_network`**; it is
not a hidden termination in `solve_dc`, `solve_ac` or harmonic solves.
Add physical source/load elements explicitly for those simulations.

The extracted `Network` works with existing analysis, Touchstone and
`NoiseNetwork(network, ThermalNoise(temperature))` APIs. This does not implement
an independent netlist-source-noise or `.noise` simulator.

## Driven resonator and harmonic balance

The [driven netlist](../examples/netlists/rlc_driven.cir) adds a 1 V peak voltage
source, a 50-ohm source resistor and a 50-ohm load to the same 5-ohm/1-uH/1-pF
series resonator. Its AC output voltage obeys `2*Voutput = S21` under those equal
references. The capacitor voltage is `Vcap - Voutput`, not `Vcap` alone.

### Linear Fourier solution

```julia
driven = compile_netlist("examples/netlists/rlc_driven.cir")
harmonic = solve_harmonics(driven, f0, 5)
vc = node_voltage(harmonic, "cap", "output")
```

This solves the full linear descriptor at DC and each retained harmonic. DC uses
the DC sources; the fundamental uses **AC phasor / 2**; higher-harmonic drives
default to zero, following the existing convention
`v(t) = V0 + 2real(sum(Vk*exp(im*k*2pi*f0*t)))`.

Supply extra commensurate tones or different DC through a complete override:

```julia
harmonic = solve_harmonics(driven, f0, 5;
    source_spectra=Dict("Vdrive" => ComplexF64[0.2, 0.5, 0, 0.1im, 0, 0]))
```

Each override names an existing independent source, replaces its entire spectrum,
has `H+1` finite coefficients and exactly real DC. Linear harmonic solving does
not generate nonlinear harmonics or perform Newton iteration.

### Existing nonlinear HB solver

```julia
problem = HBProblem(f0, 5, driven; nodes=["cap", "output"])
result = solve_hb(problem; atol=1e-14, rtol=1e-12)
capacitor_coefficient = result.voltage[1, 2] - result.voltage[2, 2]
```

This bridge reduces the descriptor to the named **retained voltage nodes** via a
Schur complement, reducing admittance and source together at DC and every
harmonic. Both the remaining-node elimination and resulting HB problem must be
well posed. If auxiliary elimination is singular, retain different/additional
nodes or use the full `solve_harmonics` for linear simulations; there is no
automatic ideal-constraint conversion or MNA nonlinear HB solver.

`devices=[HBBranch(custom_device, 1, 2)]` attaches existing nonlinear current/charge
models in the retained-node order. Nonlinear devices must touch only retained
nodes; they are not parsed from netlist cards. The test suite checks that a
polynomial branch added to a netlist embedding matches the equivalent manually
constructed nonlinear HB problem.

### Verified equivalence

For the example resonator:

| Quantity | Netlist result |
|---|---:|
| Resonance | 159.154943 MHz |
| Peak S21 | -0.423786 dB |
| Capacitor voltage under 1 V peak drive | 9.523810 V peak |
| Maximum two-port S error against `SeriesRLC`, 10,001 samples | 6.64e-15 |
| Reduced HB current residual | 7.27e-20 A |

Tests check all four S entries, unequal reference impedances, exact DC behavior,
AC capacitor/output voltages, branch-current continuity, thermal-noise agreement,
full harmonic versus reduced HB solutions, source signs and Fourier normalization,
plus malformed netlists and singular circuits.

These simulations use native Julia MNA solves. They do not establish a new
netlist speedup over scikit-rf; the [earlier RLC benchmarks](rlc-resonator.md)
measure component/network construction, not this descriptor solver.

## SPICE-compatible decks (`run_netlist`)

`parse_spice(text)` / `read_spice(path)` read LTspice/ngspice-style decks,
`spice_circuit(deck)` elaborates them into a flat `Netlist` plus bound devices,
`spice_compile` compiles that (linear `LinearCircuit` without devices,
`CompiledNonlinearCircuit` otherwise) and `run_netlist(path_or_text)` executes
every analysis:

```julia
run = run_netlist("deck.cir")                 # a path, or the deck text itself
tran = run["tran"]                            # AnalysisResult
tran.scale                                    # time points (s)
tran["V(out)"]; tran["I(R1)"]; tran["V(in,out)"]; tran["V(out)/V(in)"]
measurement(run, "trise")                     # .meas value (vector over .step points)
run["op", 2]                                  # result of .step point 2
write_raw("rc.raw", run, "tran")              # LTspice-readable waveform file
plot = only(read_raw("rc.raw")); plot["V(out)"]
```

### Syntax

- As in SPICE the **first line is the title** (`parse_spice(text; title=false)`
  disables this); `.title` overrides it. `*` comment lines, inline `;`
  comments, `+` continuations, case-insensitive names, `0`/`gnd` ground.
  Everything after `.end` is ignored.
- Numbers: `T G MEG K M MIL U N P F` suffixes (exact decimal scaling, `1M` is
  milli, `1F` is femto) followed by ignored unit letters. Ordinary units are
  accepted without warnings (`5A`, `1V`, `10pF`, `1kOhm`, `1nH`, `1ns`,
  `1kHz`, including case-insensitive full spellings such as `1pFarads`).
  Unrecognized or ambiguous letters after the scale suffix (or after the
  number if no scale matches) emit a warning naming the input and interpreted
  value, but preserve SPICE's interpretation: `1aF` → `1.0`, `1foo` →
  `1e-15`, `1nonsense` → `1e-9`. `A` means ampere, not an atto prefix;
  write `1e-18` for an atto-scale value in base SI. Prefer base-SI scientific
  notation whenever suffixes are ambiguous. Scale suffixes still take
  precedence over unit spellings, and unit letters do not check dimensions.
  These warnings also apply to expressions, behavioral-source literals and
  string parameters, waveform values (including PWL files), and measurement
  qualifiers; the strict `parse_netlist` parser still rejects trailing units.
- `.param a=1 b={2*a}` (braces optional in `.param`, required in element
  values; `'expr'` quotes are equivalent), `.func name(args) {expr}`. The safe
  expression language has `+ - * / % ^ **`, comparisons, `&& || !`, `?:`,
  `pi` and the functions `sin cos tan asin acos atan atan2 sinh cosh tanh asinh
  acosh atanh exp ln log log10 sqrt abs sgn floor ceil int round min max pow pwr
  pwrs limit if u uramp` (plus `mag db ph re im conj` for AC measurements). It is
  interpreted from a parsed AST; Julia code is never evaluated.
- `.subckt name pins [params:] a=1 ...` / `.ends`, `X... name [params:] a=2`.
  Instance parameters are evaluated in the caller's scope and must be declared
  on the `.subckt` line; `.param`, `.model` and `.func` inside a body are local.
  Internal nodes are `xinst:node`, elements `r:xinst/rname` (as `flatten_netlist`).
  F/H control sources and K inductors resolve to the local element first.
- `.include file`, `.lib file` (whole file) and `.lib file section` … `.endl`
  are expanded relative to the including file.
- Elements: R/L/C (`m=` multiplier, C/L `ic=`), V/I sources, E/G (linear gain;
  `VALUE={expr}` maps to a B source), F/H, K (two or more inductors; more than
  two couple every pair), X, and devices D/Q/M/J/S/W/B (below). Ideal lossless T lines are described in
  [transient events](transient-events.md). POLY/TABLE/LAPLACE sources and unknown parameters are
  rejected.
- Source cards: `[DC] v`, `AC mag [phase°]` and one waveform:
  `PULSE(v1 v2 td tr tf pw per)` (→ `PulseSource`; zero rise/fall or a missing
  period/width give an ideal-step/single-pulse `SpicePulseSource`),
  `SIN(vo va f td θ φ ncycles)` (→ `SinusoidalSource` when `td = θ = 0`, else
  `SpiceSineSource`), `EXP(v1 v2 td1 τ1 td2 τ2)` (→ `ExpSource`, SPICE defaults
  from `.tran` TSTEP), `PWL(t v ...) [td=] [r=]` or `PWL file=name`
  (→ `PWLSource`; `r=` at an interior knot gives `SpicePWLSource`), and
  `SFFM(vo va fc mdi fs)` (→ `SFFMSource`). Without `DC`, the DC value is the
  waveform at `t = 0`.

### Devices and `.model`

`.model name type(params)` cards bind device lines to registry ids;
model parameters use lowercase SPICE names, instance parameters are added:

| Line | Terminals | `.model` type → id | Instance parameters |
|---|---|---|---|
| `Dname a k model [area]` | (a, k) | `D` → `spice.diode` | `area` |
| `Qname c b e [s] model [area]` | (c, b, e[, s]) | `NPN`/`PNP` → `spice.npn`/`spice.pnp` | `area` |
| `Mname d g s b model [L= W= M=]` | (d, g, s, b) | `NMOS`/`PMOS` (level 1) → `spice.nmos`/`spice.pmos` | `l`, `w`, `m` |
| `Jname d g s model [area]` | (d, g, s) | `NJF`/`PJF` → `spice.njf`/`spice.pjf` | `area` |
| `Sname p n cp cn model` | (p, n, cp, cn) | `SW(Ron Roff Vt Vh)` → `spice.vswitch` | — |
| `Wname p n Vctrl model` | (p, n, ctl, 0) | `CSW(It Ih Ron Roff)` → `spice.vswitch` with `vt=It`, `vh=Ih` | — |
| `Bname p n V={expr}` / `I={expr}` | (p, n, V() nodes…) | behavioral (`behavioral_device`) | — |

W lines add an exact 1 Ω CCVS (`h:<name>#ctl`) whose output node `<name>#ctl`
carries `I(Vctrl)` volts. B expressions are flattened (subcircuit nodes renamed,
parameters substituted, `.func` inlined; `time` stays symbolic). Temperature
coefficients (`XTI EG XTB …`), flicker noise (`KF AF`) and LTspice metadata
(`mfg type Vpk Iave …`) have no effect at the 27 °C nominal temperature and are
dropped; `TNOM ≠ 27` is rejected.

If an id is not registered in the model registry (default
`load_model_catalog()`), compiling raises an `ArgumentError` naming it. The only
fallback is documented: when `spice.diode` is absent, D lines use the catalog
`nonlinear.diode` with `saturation_current = IS*area`, `ideality = N`,
`capacitance = CJO*area` (a constant junction capacitance: exact for `M=0`, an
approximation of the depletion capacitance otherwise), `transit_time = TT` and
`thermal_voltage = kT/q` at 27 °C; any other diode parameter is an error.

### Analyses and control directives

| Directive | Behaviour |
|---|---|
| `.op` | `solve_dc` (nonlinear: `.nodeset` guess, `.options` tolerances) |
| `.dc [lin\|dec\|oct] src start stop incr [src2 start2 stop2 incr2]` | source sweeps (first source innermost; linear decks factor `K` once, nonlinear decks continue from the previous point); the outer source is saved as a vector |
| `.ac dec\|oct\|lin n f1 f2` | `solve_ac` (nonlinear: about the DC operating point) |
| `.tran tstep tstop [tstart [tmax]] [uic]` | output grid `0:tstep:tstop` (`tstep = 0`: `tstop/1000`), trimmed to `t ≥ tstart`; `tmax` → `maxstep` |
| `.ic V(n)=v`, element `ic=` | without `uic`: held during the initial DC solution (ideal sources), as LTspice; with `uic`: initial storage from `.ic`/`ic=` (others zero) |
| `.nodeset V(n)=v` | initial guess of nonlinear DC solves |
| `.options` | `reltol abstol vntol chgtol trtol` → solver tolerances, `gmin` → `gmin_min`, `itl1`/`itl4` → DC/TD `maxiter`, `method=trap\|gear\|euler\|trbdf2`, `maxstep`; `plotwinsize numdgt …` accepted without effect; others rejected |
| `.step [lin\|dec\|oct] param name start stop incr`, `.step param name list ...`, `.step Vsrc ...` | serial sweep, first `.step` varies fastest; results per point |
| `.meas [tran\|ac\|dc\|op] name ...` | `FIND expr AT=x`, `FIND expr WHEN lhs=rhs`, `WHEN lhs=rhs`, `AVG/RMS/PP/MAX/MIN/INTEG expr [FROM= TO=]`, `TRIG ... VAL= ... TARG ... VAL=` (or `TRIG AT=`), `PARAM expr`; `RISE/FALL/CROSS=n|LAST`, `TD=` |
| `.save`/`.probe`/`.print`/`.plot` | keep only the listed `V()`/`I()` vectors (`all` keeps everything) |
| `.temp 27`, `.backanno`, `.port`, `.end` | accepted; other temperatures are rejected |

Linear decks run on the exact linear engines; the transient uses the fixed
`.tran` output grid (accuracy is controlled by `tstep`/`tmax`, as documented for
linear `solve_transient`). Decks with devices — or with `.options` TD tolerances,
`method=gear`/`trbdf2`, or `engine=:nonlinear` — use the nonlinear engines with
adaptive, LTE-controlled TD. `run_netlist(...; parameters, dc=(;...),
tran=(;...))` overrides `.param` values and solver keywords. Results are
named `op`, `dc`, `ac`, `tran` (`tran2`, … for repeats); vectors are
`V(node)` and `I(element)` (element currents positive-to-negative, two-terminal
device currents under the device's SPICE name). `.meas` values that cannot be
evaluated (condition never met) are recorded as failures; `measurement` raises
with the reason.

### `.raw` files

`write_raw(path, run, "tran"; format=:binary|:ascii, encoding=:utf16|:ascii)`
writes LTspice-compatible files: UTF-16LE header (as LTspice; `encoding=:ascii`
for ngspice-style headers), real binary data as Float64 (`Flags: real double
forward`), AC as ComplexF64 (`complex forward log`), `.step` runs concatenated
with the `stepped` flag. `read_raw(path)` returns the plots of a file and reads
LTspice (compressed Float32 data with a Float64 scale, `double`, `fastaccess`,
complex, ASCII `Values:`) and ngspice files; `raw_steps(plot)` splits stepped
data. Tests read LTspice XVII-generated fixtures in `test/fixtures/spice/`.

### Known limits

- No temperature analysis or scaling; no `.noise`, `.tf`, `.four`, `.sens`,
  `.pz`; no POLY/TABLE sources.
- Storage on source-determined nodes (a junction or MOS capacitance across an
  ideal supply, `.ic` holds against ideal sources) initializes with SPICE
  semantics; a capacitor–source loop whose charge-form stepping matrix is
  singular still raises `CircuitSolveError`. `run_netlist` sets the TD step floor `minstep = 1e-14*tstop`
  (SPICE-like; the solver default `1e-9*maxstep` is too coarse for picosecond
  junction modes on millisecond decks); override with `tran=(; minstep=...)`.
- `.step` runs serially. For threaded parameter studies call `run_netlist`
  (with `parameters=Dict(...)`) inside `sweep(f, values; threads=true)`; see
  [examples/threaded_sweep.jl](../examples/threaded_sweep.jl).
- netlist export: `netlist_text(netlist)` writes a flat netlist (all element
  kinds and waveforms) as SPICE cards; `spice_card(element)` one card.
