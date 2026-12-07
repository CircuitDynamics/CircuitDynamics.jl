# N-terminal devices and model authoring

CircuitDynamics's nonlinear MNA (`compile_nonlinear`, `solve_dc`, `solve_ac`,
`solve_transient`, `solve_hb`) accepts arbitrary **N-terminal devices with
internal states** (`TerminalDevice`), alongside the two-terminal
`BranchConstitutive` models of the [nonlinear guide](nonlinear-models.md). A
device is written as physics only — currents and charges as functions of
terminal voltages, internal states and parameters. Jacobians come from
ForwardDiff dual `SVector`s (static sizes, zero allocations), the device is
lowered into the fixed-pattern sparse evaluator with precomputed stamp
pointers, and devices of one concrete type are evaluated as one typed group.

## Writing a device with `@device`

```julia
using CircuitDynamics

@device MyDiode(p, n; Is=1e-14, N=1.0, Vt=0.02585, Cj0=0.0, tt=0.0) energy=:passive begin
    v = V(p, n)                         # terminal voltage difference (V(p) = to ground)
    id = Is*(exp(v/(N*Vt)) - 1)
    I(p, n) <= id                       # static current p → device → n
    Q(p, n) <= Cj0*v + tt*id            # charge p → n; its time derivative flows
    limit(v, :pn; vt=N*Vt, is=Is)       # optional SPICE pnjlim on v
end

d = MyDiode(Is=1e-12)                    # a TerminalDevice
device_values(d, [0.6, 0.0])            # (; q, f, dq, df) at terminal voltages
```

Rules of the body:

- Terminals are the positional names of the header; parameters are the keyword
  arguments (numeric defaults are stored as `Float64`; a parameter without a
  default is required; `p::T` annotations are accepted). Parameters are local
  variables inside the body.
- `V(a)` / `V(a, b)` read a terminal (or voltage-state) voltage / difference.
- `I(a, b) <= expr` adds a static current flowing from `a` through the device to
  `b`; `I(a) <= expr` from `a` to ground. `Q(...) <= expr` adds charge the same
  way. Contributions accumulate, so any number of lines may target the same
  terminals; ordinary Julia (`if`, loops, helper functions) is allowed.
- Internal states: `x = state(:x, :voltage)` (an internal node: its equation is
  a KCL, `I(x)`/`Q(x)` are currents/charges) or `state(:i, :current)` (a branch
  current: its equation is a voltage equation, `I(i)`/`Q(i)` carry volts/flux).
  Each state equation reads `d Q(x)/dt + I(x) = 0`.
- The body must be generic in the number type (ForwardDiff duals): avoid
  `Float64(x)` conversions of voltage-dependent values.
- `energy=:passive|:lossless|:unverified|:external` is metadata; terminal
  devices are not part of the nonlinear TD stored-energy bookkeeping.
- Use `@device` at top level (it defines a global template).

Storage (which linear combinations of the local coordinates the charges depend
on) is detected automatically from the charge Jacobian at deterministic sample
states (`device_storage(d)`; labels like `v(p,n)`). A charge Jacobian whose
range and row space differ in dimension (e.g. one charge depending nonlinearly
on two independent voltages) is rejected with an `ArgumentError`: such
storage is not representable in the index-1 IR.

### Internal state example

```julia
@device Integrator(in, out; tau=1e-6) begin
    x = state(:x, :voltage)
    Q(x) <= tau*x            # tau dx/dt …
    I(x) <= -V(in)           # … = V(in)
    I(out) <= -x             # inject x amperes into `out`
end
```

### Without the macro

`TerminalDevice(name, terminals, kernel; states, parameters, jacobian, limiter,
limit_pairs, energy)` takes a kernel `kernel(y::SVector{L}, parameters) ->
(q::SVector{L}, f::SVector{L})` with `y = [terminal voltages..., states...]`.
Rows are, per terminal, the KCL contribution (current leaving that node into the
device) and, per state, its own equation. A hand-written
`jacobian(y, p) -> (q, f, dq, df)` replaces ForwardDiff.

## Limiting

`limit(v, kind; ...)` declares Newton step limiting of a controlling voltage:
`:pn` (SPICE `pnjlim`, keywords `vt` and `is` or `vcrit`), `:fet` (`fetlim`,
keyword `vto`), `:vds` (`limvds`) or any function `(vnew, vold) -> v`.
`limit_step!(ev, x_trial, x_old)` applies all device limiters; the limited
differences of one device are mapped back to the MNA state with the joint
minimum-norm correction (`Δx = Cᵀ(CCᵀ)⁻¹δ`, keeping the device's other limited
differences fixed; a difference whose terminals share a node is skipped).
`solve_dc` and nonlinear TD call it every Newton iteration.

## Registering and instantiating

```julia
registry = ModelRegistry()            # or load_model_catalog()
register_device!(registry, MyDiode; id="user.mydiode", units=Dict("is"=>:ampere))
x1 = instantiate_model(registry, "user.mydiode", "xd1";
    terminals=["a", "0"], parameters=Dict("is"=>1e-12))
c = compile_nonlinear(ModelAssembly(registry, parse_netlist("V1 a 0 DC 0.7"); instances=[x1]))
op = solve_dc(c)
device_currents(c, "xd1", op.state)    # terminal currents (into the device)
```

- Parameters are registered under lowercase names with unit `units[name]`
  (default `:one`) and bounds `bounds[name] = (lower, upper)`.
- `terminals` are bound in declared order; `"0"`/`"gnd"` is ground. Definitions
  may declare optional trailing terminals (`required_terminals`), which default
  to ground (BJT substrate).
- `register_device!(registry, factory; id, terminals, parameters)` registers a
  plain factory `Dict{String,Float64} -> TerminalDevice`.
- `device_instance(device, "xname"; terminals, reservoir)` wraps one concrete
  device without a registry. Like `instantiate_model`, `:external`/
  `:unverified` devices need an explicit `reservoir` name.
- Instance names start with `x`. Device instance names and terminal nodes may
  contain hierarchy separators (`x_x1:m3`, `x1:d`).

Unknowns/rows of internal states are named `xname.state`; storage coordinates
`xname.<label>` (for `initialize_nonlinear(initial=Dict(...))`).

## SPICE compact models

`load_model_catalog()` registers (from `models/semiconductor/catalog.toml`):

| id | terminals | parameters (lowercase SPICE) |
|---|---|---|
| `spice.diode` | `a k` | is n rs cjo vj m tt bv ibv area gmin |
| `spice.npn`, `spice.pnp` | `c b e [s]` | is bf br nf nr vaf var ikf ikr ise ne isc nc rb re rc cje vje mje cjc vjc mjc tf tr area gmin |
| `spice.nmos`, `spice.pmos` | `d g s b` | vto kp gamma phi lambda rd rs cbd cbs cgso cgdo cgbo tox w l m gmin |
| `spice.njf`, `spice.pjf` | `d g s` | vto beta lambda rd rs cgs cgd is area gmin |
| `spice.vswitch` | `p n cp cn` | ron roff vt vh |

Julia constructors: `SpiceDiode`, `SpiceBJT(; polarity=:npn|:pnp)`,
`SpiceMOSFET(; polarity=:nmos|:pmos)`, `SpiceJFET(; polarity=:njf|:pjf)`,
`SmoothSwitch` (an `@device`). Conventions and deviations from SPICE:

- Temperature 27 °C (`Vt = kT/q`), no temperature scaling, no noise.
- `gmin` (SPICE GMIN, default `1e-12` S) is a conductance in parallel with every
  pn junction: diode intrinsic junction, BJT b–e and b–c, MOS bulk–drain and
  bulk–source, JFET gate–source and gate–drain (`i += gmin·v_junction`). It keeps
  ordinary circuits (bridges, off devices, floating junction nodes) nonsingular
  at DC, as in SPICE. `run_netlist` passes `.options gmin=...` to every junction
  device whose model card does not set `gmin`; analytic comparisons may pass
  `gmin=0`. DC homotopy (`solve_dc(...; homotopy=:auto)`) additionally supplies
  gmin stepping.
- `0` means "infinite" for `vaf`, `var`, `ikf`, `ikr` (SPICE); `bv = 0` disables
  diode breakdown (breakdown is the smooth additive `-ibv·exp(-(v+bv)/(n Vt))`).
- Series resistances (`rs`, `rb/re/rc`, `rd/rs`) > 0 add internal nodes
  (`a_int`, `c_int/b_int/e_int`, `d_int/s_int`); `area`/`m` scale as in SPICE.
- Junction depletion charges use SPICE's `fc = 0.5` linear extension.
- BJT: Gummel–Poon transport/base currents with `qb = q1(1+√(1+4q2))/2`,
  charges `tf·ibe/qb + depletion(cje)` and `tr·ibc + depletion(cjc)`; substrate
  terminal is inert (no CJS). SPICE folds GMIN into the junction currents
  (so a fraction reaches the collector through `1/qb`); here it is an explicit
  b–e/b–c parallel conductance.
- MOSFET level 1: square law with body effect (`gamma`, `phi`, SPICE tangent
  extension for `vbs > 0`), channel-length modulation, source/drain swap,
  bulk junction diodes with SPICE's default `IS = 1e-14 A` (×m). Gate charges
  are charge conserving: intrinsic `qgs = (2/3)Cox·a²/(a+b)`,
  `qgd = (2/3)Cox·b²/(a+b)` (`a`, `b` = gate overdrive at source/drain) whose
  self-derivatives equal Meyer's `Cgs`/`Cgd`, Meyer's gate–bulk charge as a
  function of `vgb - vto`, overlap `cgso·w`, `cgdo·w`, `cgbo·l`; constant `cbd`,
  `cbs`. PMOS uses SPICE's type-scaled `vto < 0`.
- JFET: Shichman–Hodges with gate junction diodes, depletion `cgs`, `cgd`
  (`pb = 1`, `m = 0.5`).
- `spice.vswitch`: smooth switch; log-conductance C¹ smoothstep from `1/roff`
  (`V(cp,cn) ≤ vt − |vh|`) to `1/ron` (`≥ vt + |vh|`). `vh < 0` is LTspice's
  smooth transition; `vh > 0` (hysteresis) is approximated by the same smooth
  transition on this path (event-driven hysteresis is described in
  [transient events](transient-events.md)); `vh = 0` (abrupt switching)
  raises `ArgumentError`.
- Limiting: `pnjlim` (diode, BJT `vbe`/`vbc`, JFET gate junctions, MOS `vbs`),
  `fetlim`/`limvds` (MOS `vgs`/`vds`).

## Behavioral sources

```julia
b = behavioral_device(:I, "V(a)^2/1k"; terminals=("0", "out"))   # current 0 → out
e = behavioral_device(:V, "2*V(in)"; terminals=("out", "0"))     # V(out) = 2 V(in)
inst = device_instance(e, "xe1"; reservoir="xe1")
```

The expression language is parsed by a hand-written parser into a typed
expression tree (no `eval`/`Meta.parse`): numbers with SPICE suffixes
(`1.5k`, `10meg`, `2u`, `25mil`), `+ - * / ^ **`, comparisons, `&& || !`,
`V(node)`, `V(a,b)`, `pi`, parameters (`parameters=Dict("gain"=>3)`,
case-insensitive) and `exp log ln log10 sqrt abs sin cos tan tanh sinh cosh atan
asin acos min max pow pwr atan2 limit(x,lo,hi) if(c,a,b) u sgn`. Unknown
identifiers/functions and current control `I(Vname)` raise `ArgumentError`.
Nodes referenced by `V(...)` become extra terminals; the device's terminal names
are the circuit node names, so `device_instance` binds them by default.
`time` reads the voltage of node `time` (`time_node` keyword), which must be
driven by a source equal to time, e.g. `VT time 0 DC 0` with
`waveforms=Dict("vt"=>t -> t)` in `solve_transient`.
Behavioral sources are active (`energy=:external`, reservoir required).

Numeric literals and string-valued parameters ignore ordinary trailing units
without warnings (`5A`, `1V`, `10pF`, `1kOhm`, `1nH`). Unknown or ambiguous
remaining letters warn with the input and interpreted value, without changing
SPICE scaling (`1aF` remains `1.0`; `A` is ampere, not atto). Use base-SI
scientific notation such as `1e-18` instead; see [numeric suffixes](netlists.md#syntax).

The SPICE reader uses `behavioral_instance(registry, name, kind, expression,
terminals; parameters)` (hook `_spice_behavioral_instance(registry, d)` with
`d.name`, `d.kind`, `d.expression`, `d.terminals`, optional `d.parameters`): it
accepts `kind` `:V`/`:I`/`"BV"`/`"BI"`, an optional leading `V=`/`I=`,
flattened node names inside `V(...)` (`V(x1:n)`), terminals `[p, n, referenced
nodes...]` in any order, names the instance `x_<name>` and uses the instance
name as the reservoir.
Discontinuous `if` expressions can defeat Newton's line search; prefer
continuous expressions.

## Device bypass

`NonlinearEvaluator(c; bypass=true)` (opt-in, e.g. `solve_dc(c;
evaluator=NonlinearEvaluator(c; bypass=true))`) skips re-evaluating terminal
devices whose local coordinates moved by less than `bypass_reltol·|y| +
bypass_vntol` (`bypass_abstol` for current states) and whose linearly predicted
current/charge change is within `bypass_reltol·|f| + bypass_abstol`
(`bypass_chgtol`) since their last Jacobian evaluation. A bypassed device stamps
its cached Jacobian and its cached linearization evaluated at the new
coordinates (SPICE's Norton update). `ev.device_evaluations`, `ev.bypassed`
count kernel calls and bypasses. Results agree with the plain evaluator to the
bypass tolerances.

## Limitations

- Device charges directly across an ideal voltage source (e.g. MOS overlap or
  junction capacitance on an ideal `VDD`) are supported since the wave-2
  integration: `initialize_nonlinear` returns `derivative === nothing` for such
  source-determined storage and nonlinear TD restarts with backward Euler (see
  [solvers](solvers.md#source-and-initialization-policy-is-explicit)). A
  capacitor–source loop whose charge-form stepping matrix is itself singular
  still raises `CircuitSolveError`.
- With `tox > 0` and zero overlap capacitances the MOS gate-charge Jacobian loses
  rank in cutoff; give overlap capacitances for transient analysis.
- Reduced TD (`compile_td`) rejects N-terminal devices.
- TD results report terminal-device currents as `"<instance>.<terminal>"`
  entries of `result.currents` (static plus displacement current, into the
  device); `device_currents(c, name, x[, xdot])` gives the same at one state.
  Device charges need not be conservative, so `stored_energy`/`energy_balance`
  are `NaN` for circuits with terminal devices and `energy=true` is rejected
  rather than reporting an unverified balance. There is no `branch_current` for
  devices.
- Temperature is fixed at 27 °C; no noise models for SPICE devices.
