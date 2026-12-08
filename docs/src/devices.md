# Devices

```@meta
Description = "Write N-terminal circuit devices in Julia with @device: internal states, automatic Jacobians, Newton limiting, SPICE diode/BJT/MOSFET/JFET models, behavioral sources and linear state-space blocks."
```

Every component of a compiled circuit takes one of three forms:

| Form | Examples | Compiled as |
|---|---|---|
| Netlist primitives `R L C V I E G F H K T` | netlist cards, catalog `electrical.*` models, flattened meta-components | constant sparse stamps in `E` and `K` |
| [`TerminalDevice`](@ref) (N terminals, internal states) | [`@device`](@ref), SPICE diode/BJT/MOSFET/JFET/switch, behavioral sources, current–charge laws, superconducting event devices | typed device groups, or constant stamps when linear |
| Linear multiport blocks | [`LinearStateSpaceBlock`](@ref) (vector-fitted data, PRIMA blocks, RF catalog multiports); [`LinearBlock`](@ref) for DC, AC and HB | constant stamps with internal state unknowns |

A device is written as physics only: currents and charges as functions of
terminal voltages, internal states and parameters. Jacobians come from
ForwardDiff dual numbers on static arrays (no allocation), devices of one
concrete type are evaluated as one group, and contributions go through stamp
positions precomputed at compile time.

## Writing a device with `@device`

```julia
using CircuitDynamics

@device MyDiode(p, n; Is=1e-14, N=1.0, Vt=0.02585, Cj0=0.0, tt=0.0) energy=:passive begin
    v = V(p, n)                         # terminal voltage difference
    id = Is * (exp(v / (N * Vt)) - 1)
    I(p, n) <= id                       # static current from p through the device to n
    Q(p, n) <= Cj0 * v + tt * id        # charge; its time derivative flows p → n
    limit(v, :pn; vt=N * Vt, is=Is)     # optional SPICE pnjlim on v
end

d = MyDiode(Is=1e-12)                    # a TerminalDevice
device_values(d, [0.6, 0.0])             # (; q, f, dq, df) at the terminal voltages
```

- Terminals are the positional names of the header; parameters are keyword
  arguments (numeric defaults are stored as `Float64`; a parameter without a
  default is required). Parameters are local variables in the body.
- `V(a)` and `V(a, b)` read a terminal (or voltage-state) voltage or a
  difference.
- `I(a, b) <= expr` adds a static current from `a` through the device to `b`;
  `I(a) <= expr` from `a` to ground. `Q(...) <= expr` adds charge the same way.
  Contributions accumulate, and ordinary Julia (`if`, loops, helper
  functions) is allowed.
- Internal states: `x = state(:x, :voltage)` declares an internal node (its
  equation is a KCL, so `I(x)` and `Q(x)` are currents and charges);
  `state(:i, :current)` declares a branch current (its equation is a voltage
  equation, so `I(i)` and `Q(i)` are voltages and fluxes). Each state equation
  reads ``d\,Q(x)/dt + I(x) = 0``.
- The body must be generic in the number type: avoid `Float64(x)` conversions
  of state-dependent values.
- `energy=:passive|:lossless|:unverified|:external` is the energy contract.
  Devices with `:external` or `:unverified` energy need an explicit energy
  `reservoir` name when instantiated; `:external` devices (behavioral
  sources) count as sources in transient energy bookkeeping.
- `stored_energy(expr)` optionally declares the stored energy ``W(y)`` in
  joules in closed form (see [Energy of devices](#Energy-of-devices)).
- Use `@device` at top level; it defines a global constructor.

Which combinations of local coordinates the charges depend on (the storage
coordinates) is detected from the charge Jacobian ([`device_storage`](@ref)).
A charge Jacobian whose range and row space differ in dimension is not
representable in the index-1 formulation and is rejected.

A device with an internal state:

```julia
@device Integrator(in, out; tau=1e-6) begin
    x = state(:x, :voltage)
    Q(x) <= tau * x          # tau dx/dt …
    I(x) <= -V(in)           # … = V(in)
    I(out) <= -x             # inject x amperes into `out`
end
```

[Defining models](models.md) and the
[custom device tutorial](examples/custom-device.md) place such devices in
circuits.

### Without the macro

`TerminalDevice(name, terminals, kernel; states, parameters, jacobian, limiter,
limit_pairs, energy, stored_energy)` takes a kernel
`kernel(y::SVector{L}, parameters) -> (q::SVector{L}, f::SVector{L})` with
`y = [terminal voltages…, states…]`. Rows are, per terminal, the current
leaving that node into the device and, per state, its own equation. A
hand-written `jacobian(y, p) -> (q, f, dq, df)` replaces automatic
differentiation. `TerminalDevice(device::AbstractNonlinearDevice)` wraps a
two-terminal law from the [harmonic-balance](harmonic-balance.md) branch
interface. `stored_energy(y, parameters) -> W` declares the stored energy.

### Energy of devices

Transient energy bookkeeping ([Energy bookkeeping](transient.md#Energy-bookkeeping))
splits the power a device absorbs, ``y\cdot(f(y) + \dot q)`` over its local
coordinates (equal to ``\sum v\,i`` over its terminals, since the internal
rows vanish), into the static power ``y\cdot f(y)`` (dissipated, or supplied
for `:external` devices) and the storage power ``y\cdot\dot q``.
[`device_energy_class`](@ref) reports how the storage power is accounted:

| Class | Charges | Stored energy |
|---|---|---|
| `:none` | no charges | `0` |
| `:declared` | `stored_energy` given | ``W(y)`` (checked: ``\nabla W = (\partial q/\partial y)^T y`` at sample states) |
| `:quadratic` | folded linear charges, symmetric ``C`` | ``y^T C y / 2`` |
| `:conservative` | symmetric charge Jacobian at the sample states | ``W(y) = \int_0^y y'\cdot dq = y\cdot q(y) - \int_0^1 y\cdot q(sy)\,ds`` (adaptive Gauss–Kronrod, QuadGK.jl) |
| `:nonconservative` | asymmetric Jacobian (Meyer gate charges), time-dependent charges, event devices with storage | none: ``\int y\cdot dq`` along the trajectory is reported as non-conservative work |
| `:storage` / `:port` | state-space blocks with / without a storage function | ``x^T P x/2`` / none (port energy reported as absorbed) |

A symmetric charge Jacobian means the charges are the gradient of a
co-energy, so ``y\cdot dq`` is exact and ``W`` is path independent. Junction
depletion and diffusion charges, overlap capacitances and linear charges are
conservative; the level-1 MOSFET's intrinsic Meyer-type gate charges and the
Gummel–Poon BJT's base-charge-modulated diffusion charges are not.
[`device_energy`](@ref)`(device, y)` evaluates ``W``. Internal-state rows should
be written in power-conjugate form (``z\cdot`` row is the power into the
device: currents and charges for `:voltage` states, voltages and fluxes for
`:current` states, as in ``d\,Q(x)/dt + I(x) = 0`` above) for the
static/storage split to be physical; the balance closes either way.

```julia
@device NLCap(a, b; C0=1e-9, C2=2e-10) energy=:lossless begin
    v = V(a, b)
    Q(a, b) <= C0*v + C2*v^3/3
    stored_energy(C0*v^2/2 + C2*v^4/4)   # optional: the quadrature gives the same
end
device_energy_class(NLCap())              # :declared (:conservative without the line)
```

### Newton limiting

`limit(v, kind; ...)` declares step limiting of a controlling voltage: `:pn`
(SPICE `pnjlim`, keywords `vt` and `is` or `vcrit`), `:fet` (`fetlim`, keyword
`vto`), `:vds` (`limvds`), or any function `(vnew, vold) -> v`. DC and
transient Newton iterations apply all device limiters
([`limit_step!`](@ref)); limited differences are mapped back to the circuit
state by a minimum-norm correction.

## Linear devices are folded

When a `TerminalDevice` is built, its kernel is traced once with exact affine
numbers. If every charge and current is an affine function of the local
coordinates without offset, the device's constant Jacobians are stamped into
`E` and `K` at compile time and the device is never evaluated during Newton
iterations. [`device_linearity`](@ref) reports `:linear` (fully folded),
`:charge` (charges folded, currents evaluated) or `:nonlinear`. Control flow or
conversions on state-dependent values, limiters, transient modes and time
inputs prevent folding. `linear=true` turns folding into a checked promise;
`linear=false` keeps the device evaluated. A ladder of capacitors written as
`@device` compiles to exactly the same matrices as one written with `C` cards,
and the test suite checks that the run times agree within 10 %.
[Speeding up simulations](optimization.md#Level-0:-always-on) has an executed
example.

## Registering and instantiating

```julia
registry = ModelRegistry()            # or load_model_catalog()
register_device!(registry, MyDiode; id="user.mydiode", units=Dict("is" => :ampere))
x1 = instantiate_model(registry, "user.mydiode", "xd1";
    terminals=["a", "0"], parameters=Dict("is" => 1e-12))
c = compile_nonlinear(ModelAssembly(registry, parse_netlist("V1 a 0 DC 0.7"); instances=[x1]))
op = solve_dc(c)
device_currents(c, "xd1", op.state)    # terminal currents into the device
```

- [`register_device!`](@ref) registers parameters under lowercase names with
  units (`units`, default dimensionless) and bounds (`bounds`). It also accepts
  a plain factory `Dict{String,Float64} -> TerminalDevice`.
- `terminals` are bound in declared order; `"0"` and `"gnd"` are ground.
  Optional trailing terminals default to ground (for example the BJT
  substrate).
- [`device_instance`](@ref)`(device, "xname"; terminals, reservoir)` wraps one
  device without a registry.
- Instance names start with `x`. Internal states are named `xname.state`.

Registered models can be used from SPICE decks through `X` lines with a dotted
model id: `XC1 out 0 electrical.capacitor c=1p`,
`XD1 a k spice.diode is=1e-14 cjo=2p`, or a user model registered with
`register_device!(reg, UserCap; id="user.capacitor")` and run with
`run_netlist(deck; registry=reg)`. Nodes bind the terminals (or ports, as
consecutive pairs) in declared order, and the device's terminal current is
reported as `I(X…)`.

## SPICE compact models

[`load_model_catalog`](@ref) registers:

| id | Terminals | Parameters (lowercase SPICE names) |
|---|---|---|
| `spice.diode` | `a k` | is n rs cjo vj m tt bv ibv area gmin |
| `spice.npn`, `spice.pnp` | `c b e [s]` | is bf br nf nr vaf var ikf ikr ise ne isc nc rb re rc cje vje mje cjc vjc mjc tf tr area gmin |
| `spice.nmos`, `spice.pmos` | `d g s b` | vto kp gamma phi lambda rd rs cbd cbs cgso cgdo cgbo tox w l m gmin |
| `spice.njf`, `spice.pjf` | `d g s` | vto beta lambda rd rs cgs cgd is area gmin |
| `spice.vswitch` | `p n cp cn` | ron roff vt vh |

The Julia constructors are [`SpiceDiode`](@ref),
[`SpiceBJT`](@ref)`(; polarity=:npn|:pnp)`,
[`SpiceMOSFET`](@ref)`(; polarity=:nmos|:pmos)`,
[`SpiceJFET`](@ref)`(; polarity=:njf|:pjf)` and `SmoothSwitch`.
Conventions and differences from SPICE:

- Nominal temperature 27 °C (``V_t = kT/q``), no temperature scaling and no
  device noise.
- `gmin` (default 10⁻¹² S) is a conductance in parallel with every pn
  junction (diode, BJT base–emitter and base–collector, MOS bulk junctions,
  JFET gate junctions), as in SPICE. `.options gmin=` sets it for model cards
  without their own value.
- `0` means infinite for `vaf`, `var`, `ikf` and `ikr`; `bv = 0` disables
  diode breakdown.
- Series resistances add internal nodes; `area` and `m` scale as in SPICE.
  Junction depletion charges use SPICE's `fc = 0.5` linear extension.
- **BJT:** Gummel–Poon transport and base currents with
  ``q_b = q_1(1 + \sqrt{1 + 4 q_2})/2``, diffusion charges `tf·ibe/qb` and
  `tr·ibc` plus depletion charges. The substrate terminal has no capacitance.
- **MOSFET level 1:** square law with body effect (`gamma`, `phi`, SPICE's
  extension for `vbs > 0`), channel-length modulation and bulk junction diodes
  (`IS = 1e-14 A`). Gate charges are charge-conserving: intrinsic
  ``q_{gs} = \tfrac23 C_{ox} a^2/(a + b)`` and
  ``q_{gd} = \tfrac23 C_{ox} b^2/(a + b)`` (``a``, ``b``: gate overdrive at
  source and drain), whose self-derivatives equal Meyer's capacitances, plus
  overlap capacitances `cgso·w`, `cgdo·w`, `cgbo·l`. `cbd` and `cbs` are
  constant.
- **JFET:** Shichman–Hodges with gate junction diodes and depletion `cgs`,
  `cgd`.
- **Switch:** see [Transient analysis](transient.md#Switches).
- **Limiting:** `pnjlim` on junction voltages and `fetlim`/`limvds` on MOS
  `vgs`/`vds`.

[`run_netlist`](@ref) reports device currents as `I(D1)` for two-terminal
devices, switches and behavioral sources, and `Ic(Q1)`, `Ib(Q1)`, `Ie(Q1)`,
`Is(Q1)`, `Id(M1)`, `Ig(M1)`, … for multi-terminal devices (current from the
node into the device), in `.op` and `.tran` results.

## Behavioral sources

```julia
b = behavioral_device(:I, "V(a)^2/1k"; terminals=("0", "out"))   # current 0 → out
e = behavioral_device(:V, "2*V(in)"; terminals=("out", "0"))     # V(out) = 2 V(in)
inst = device_instance(e, "xe1"; reservoir="xe1")
```

[`behavioral_device`](@ref) parses the expression with the SPICE expression
language (see [SPICE decks](spice.md#Syntax)) into an interpreted program; Julia
code is never evaluated, and a new expression does not trigger compilation.
Nodes read by `V(...)` become extra terminals. Parameters are passed with
`parameters=Dict("gain" => 3)`. Behavioral sources are active
(`energy=:external`) and need a reservoir name.

- **Current control.** With `current_control=true` (always enabled for SPICE
  `B` sources), `I(Vname)` reads the branch current of a `V`, `L`, `E` or `H`
  element or a constitutive branch, with SPICE's sign.
- **Time.** `time` (or `t`) is the exact simulation time, supplied through a
  reserved node `#time` driven by a reserved source; no user node is needed.
  Time-dependent devices are rejected by harmonic balance.
- Discontinuous `if` expressions can defeat Newton's line search; prefer
  continuous expressions.

Any `TerminalDevice` can bind a terminal to `#time` or to `#i:<element>`
through `device_instance(...; terminals=...)`.

## Linear state-space blocks

A [`LinearStateSpaceBlock`](@ref) is the common representation of linear
multiports in the time domain:

```julia
block = LinearStateSpaceBlock(E, A, B, C, D; energy=nothing, passive=nothing,
    terminals=nothing, name="", check_stability=:auto)
inst = state_space_instance("xblk", block; ports=[("p1", "n1"), "p2"])  # "p2" = ("p2", "0")
c = compile_nonlinear(ModelAssembly(registry, netlist; instances=[inst, devices...]))
```

The block equations are

```math
E\dot x = A x + B v, \qquad i = C x + D v, \qquad v_k = V(p_k) - V(n_k),
```

with port currents entering at `p_k`. `E` may be singular (algebraic states),
so exact thru connections and ideal transformers are representable. For a
regular pencil the port admittance is ``Y(s) = C (sE - A)^{-1} B + D``
([`block_admittance`](@ref)). Blocks fold into the constant matrices like any
linear device, so they work in DC, AC, adaptive TD, HB, sweeps and the SciML
extension. Metadata reports whether the pencil is `regular` and `stable` (no
right half-plane poles; [`state_space_instance`](@ref) rejects unstable blocks
unless `allow_unstable=true`) and the declared `energy` contract.

Producers:

- **Any realization** `E, A, B, C, D`, for example a series RLC resonator
  `LinearStateSpaceBlock([L 0; 0 C], [-R -1; 1 0], [1; 0;;], [1 0], zeros(1, 1); energy=:passive)`.
- **RF catalog multiports:** `state_space_instance(instance)` converts an
  instantiated catalog multiport (attenuator, amplifier, circulators) with its
  bound ports.
- **Vector fitting:** `LinearStateSpaceBlock(model::RationalModel)` (see
  [RF networks](rf-networks.md#Vector-fitting)). Scattering models whose
  `S(∞)` is close to `−1` (for example a shunt capacitance at a port) are
  realized in descriptor form to avoid very fast poles.
- **PRIMA:** [`port_block`](@ref)`(reduced)` (see
  [Model reduction](reduction.md#PRIMA-blocks-inside-nonlinear-circuits)).

```julia
network = read_touchstone("lowpass_filter.s2p")
model = vector_fit(network; poles=8)
block = state_space(model; block=true)
c = compile_nonlinear(ModelAssembly(ModelRegistry(),
    parse_netlist("V1 s 0 DC 0\nR1 s a 50\nRL b 0 50");
    instances=[state_space_instance("xf", block; ports=["a", "b"])]))
r = solve_transient(c, range(0, 20e-9; length=801);
    waveforms=Dict("v1" => t -> exp(-((t - 2e-9) / 0.3e-9)^2)), reltol=1e-6, trtol=1)
```

The block's states are rescaled internally so that they behave like port
voltages for error control. Terminal currents appear as
`"<instance>.p<k>"` and `"<instance>.n<k>"`. Limitations: a non-diagonal `E`
is diagonalized densely, so large sparse networks are better kept as netlists
or reduced first; reduced TD models ([`compile_td`](@ref)) do not accept
them.

Energy: `storage` (keyword of [`LinearStateSpaceBlock`](@ref)) is a storage
function ``S(x) = x^T P x/2``. By default (`storage=:auto`) it is computed for
certified (`:passive`, `:lossless`) regular blocks of at most 64 states: `P = E`
when `E` is symmetric and certifies the dissipation inequality (physical
realizations such as the series RLC above, PRIMA congruence models), otherwise
the available storage (stabilizing solution of the positive-real Riccati
equation). Port behaviour does not determine the physical storage uniquely;
pass `storage=P` (with ``P = E^T Q E``) to impose it. TD energy bookkeeping
reports the block's stored energy ``S(x)`` and dissipated power
``v^T(Cx + Dv) - x^T E^T Q (Ax + Bv)`` (``\ge 0`` for a certifying `P`);
without a storage function only the energy absorbed at the ports is reported
(`absorbed` in [`energy_terms`](@ref)).

## Device bypass

`NonlinearEvaluator(c; bypass=true)` skips re-evaluating devices whose local
coordinates and linearly predicted outputs moved less than the bypass
tolerances since their last evaluation (SPICE `BYPASS`); results agree with the
plain evaluator to those tolerances. See
[Speeding up simulations](optimization.md#Level-5:-execution).

## Limitations

- Nominal temperature only; no noise models for SPICE devices.
- With `tox > 0` and zero overlap capacitances the MOS gate-charge Jacobian
  loses rank in cutoff; give overlap capacitances for transient analysis. The
  intrinsic gate charge is not smooth at the saturation edge, which limits
  very tight transient tolerances.
- A capacitor–source loop whose charge-form stepping matrix is singular raises
  `CircuitSolveError`.
- Device charges need not be conservative; non-conservative charges have no
  stored-energy function, and their storage work is reported separately
  ([Energy of devices](#Energy-of-devices)).
- [`compile_td`](@ref) (reduced TD) rejects N-terminal devices.
