# Components: one abstraction, folded linear parts

Every component that enters a compiled circuit (`compile_nonlinear`,
`compile_dae`) ends up in one of three forms:

| Form | Examples | Compiled as |
|---|---|---|
| Netlist primitives `R L C V I E G F H K T` | netlist cards, catalog `electrical.*`, flattened meta components | constant sparse `K`/`E` stamps |
| `TerminalDevice` (N terminals, internal states) | `@device`, SPICE diode/BJT/MOS/JFET/switches, behavioral sources, superconducting event devices, `BranchConstitutive` models (`DiodeModel`, `JosephsonJunction`, `KineticInductor`, `CurrentChargeLaw`) | typed device groups (one kind) — or constant stamps when linear (below) |
| Linear multiport blocks | `LinearStateSpaceBlock` (vector-fitted S-parameters, PRIMA ports, RF catalog multiports); frequency-domain `LinearBlock` (AC/HB) | constant stamps with internal state unknowns |

## Linear components are folded into the constant matrices

When a `TerminalDevice` is constructed its kernel is traced once with exact
affine tracer numbers (`c₀ + c·y` per local coordinate). Sums, differences
and products/quotients by constants keep exact coefficients; any other
operation on a state-dependent value poisons the result, and comparing or
converting a state-dependent value (control flow on the state) classifies the
device as nonlinear. If the probe completes, the executed code path is the
path for *every* state, so every unpoisoned output is exactly affine — a
proof for the kernel as written, not a sampling heuristic. The traced
coefficients are cross-checked bitwise against the evaluated (ForwardDiff or
hand-written) Jacobians.

- All charges and currents affine without offset (`device_linearity(d) ==
  :linear`): the device's constant Jacobians are stamped into `E`/`K` at
  compile time through the generic `_linear_device_stamps` hook (the same one
  used by `LinearStateSpaceBlock`). There is no device group and no
  per-iteration evaluation — the circuit runs the primitive code path.
- Affine charges only (`:charge`, e.g. a diode with a linear junction
  capacitance): the charges are folded, the currents stay in the device group.
- Otherwise `:nonlinear`. Devices with limiters, transient events/modes or
  time inputs are never folded.

`@device Name(...) linear=true begin ... end` (or `TerminalDevice(...;
linear=true)`) makes full folding a checked promise (`ArgumentError` with the
reason otherwise); `linear=false` keeps a device group (reference runs).

```julia
@device UserCap(p, n; C=1e-12) energy=:lossless begin
    Q(p, n) <= C*V(p, n)
end
@device LCSection(a, b, g; L=1e-9, C=1e-12) energy=:lossless begin
    i = state(:i, :current)
    Q(i) <= L*i
    I(i) <= -V(a, b)
    I(a, b) <= i
    Q(b, g) <= C*V(b, g)
end
device_linearity(UserCap())      # :linear
```

A ladder of `UserCap` devices compiles to exactly the sparse `E`/`K`, unknowns,
storage and dynamic/algebraic split of the same ladder written with `C` cards
(bitwise), and DC/AC/TD results are bitwise equal; LC sections and coupled
inductors written as devices equal the primitive `L`/`C`/`K` stamps up to the
order of unknowns and the sign of the inductor rows. Timing parity is gated
by `test/performance/user_component_parity.jl` (`evaluate!`, DC, AC and TD
within 1.10×, compile within 1.25× of the primitive circuit; median of
interleaved a-b-b-a samples).

Measured on an M1 Max (1 thread, shared machine; ratios to the same circuit
written with primitive cards, medians of interleaved a-b-b-a samples):

| Component | TD before | TD after | compile after (2k / 20k) |
|---|---:|---:|---:|
| catalog `electrical.capacitor` (RC ladder) | 1.0–1.1 | 1.00 | 1.2 / 1.2–1.35 (was 5–7×) |
| `@device UserCap` (RC ladder) | 2.4–3.0 | 0.95–1.0 | 1.2 / 1.2–1.4 |
| `@device LCSection` (LC ladder) | 4.0–4.4 | 0.90–0.93 | — |
| `LinearStateSpaceBlock` LC ladder vs equal-size primitive ladder | 1.2–1.7 | 0.82–0.96 | — |
| user `@device` diode vs `spice.diode`, `evaluate!` | 1.30–1.42 | 0.96–1.07 | — |

(20 000-section compile ratios vary with machine load; they are gated only in
the opt-in `CIRCUITDYNAMICS_PERF_TESTS=1` run.)

Catalog meta primitives (`electrical.resistor/inductor/capacitor`) are lowered
directly to their primitive elements (the body is parsed once per component,
not once per instance).

## Branch models and RF multiports

`BranchConstitutive` models (two terminals plus a branch current, analytic
Jacobians) are evaluated by the same terminal-device groups through an
adapter (coordinates `[v(p), v(n), i, …]`, chain-rule Jacobians); names,
storage, constant stamps and energy bookkeeping are unchanged and results are
bitwise identical to the former dedicated evaluator. Consequently every device
kind runs on `ThreadedEvaluator`.

RF catalog multiports (`rf.attenuator`, `rf.amplifier.lowpass`,
`rf.circulator*`, `RealMultiport(::RationalModel)`) placed in a nonlinear
assembly are lowered through their exact admittance-form
`LinearStateSpaceBlock` (`state_space_instance(instance)`), so they can be
combined with devices.

`compile_models` of a purely linear catalog assembly uses the same compiler:
the multiports are lowered in their own power-wave coordinates (port currents
`i:<instance>.<port>`, states `<instance>.<state>`), and `CompiledModelCircuit`
is a thin view of the resulting `CompiledNonlinearCircuit` (`.dae`) adding the
unknown kinds, poles and stationarity class. Its DC/AC/HB analyses and TD
(`solve_transient(c, times)`, one fixed step per output interval, every source
law and callable, breakpoints; stored energy and the energy-balance residual
are computed from the solution) run on the shared engines.

## Legacy two-terminal devices and frequency-domain blocks

`TerminalDevice(device::AbstractNonlinearDevice)` realizes a memoryless
`device_current`/`device_charge` law (with its analytic
`device_conductance`/`device_capacitance` as Jacobian) as a two-terminal
device (`p`, `n`), usable in any circuit through `device_instance`. The nodal
`HBProblem` evaluates its `HBBranch` devices this way on the shared
`NonlinearEvaluator`. `Diode`, `DiodeModel` (`nonlinear.diode`) and
`SpiceDiode` (`spice.diode`) share one Shockley law (`_shockley_current`).

A frequency-domain `LinearBlock` may be listed among the `instances` of a
`ModelAssembly`: it becomes part of the compiled circuit
(`circuit.linear_blocks`, its nodes are circuit nodes) and DC, AC and HB embed
it automatically (passing it again via `linear_blocks=` does not double it).
Such circuits have no TD realization (`ArgumentError`; use
`LinearStateSpaceBlock`/`state_space_instance` or `vector_fit` for TD).

## Catalog declarations

Every shipped model declares its catalog entry next to its factory
(`_declare_catalog!(factory, :main | :semiconductor, "definition"; id,
version, description, capabilities, validity, energy, noise, parameters,
ports | terminals)`). `load_model_catalog()` builds the registry from these
declarations; `models/catalog.toml` and `models/semiconductor/catalog.toml`
are generated by `write_model_catalog(path, catalog)` and checked in
(`test/models/structure.jl` asserts they are in sync). User TOML catalogs
(`load_model_catalog(path; definitions)`) keep working with the declared
factories as the trusted `definition` keys.

## SPICE result vectors

`run_netlist` reports N-terminal device currents: `I(D1)` for two-terminal
devices, switches and B sources (current into the first terminal),
`Ic(Q1)`, `Ib(Q1)`, `Ie(Q1)`, `Is(Q1)` / `Id(M1)`, `Ig(M1)`, … for
multi-terminal devices (current from the node into the device), in `.op` and
`.tran` results (AC phasors are not reported).

## One engine for every device combination

The evaluator stores its device groups type-erased (`Vector{Any}`) and
evaluates each group behind a function barrier, so `NonlinearEvaluator` — and
with it `solve_dc`, the transient corrector, HB and AC — has the same type for
every circuit: the engine compiles once, and a deck with a new device
combination only compiles the new device kernels. B-source expressions are
evaluated by an allocation-free interpreter over a flattened program
(bitwise equal to the typed tree; about 4× slower per expression evaluation,
i.e. tens of nanoseconds), so every B source of a given arity has the same
type. First run of a deck with a never-seen B expression after precompile:
0.04 s (was 2.6–2.9 s); LTspice parity latency decks (`app/latency_decks.jl`)
`diode_clipper_b` 2.84 → 0.08 s. A deck whose only source is the reserved time
source still specializes the transient engine on that source-law type
(`diode_clipper_btime` ≈ 1 s), which belongs to the source-law handling of the
transient engine.
