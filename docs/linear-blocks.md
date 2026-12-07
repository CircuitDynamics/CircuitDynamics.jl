# Linear state-space blocks, behavioral `I(V)`/`time`, and the unified DAE

Three additions on the one assembled MNA DAE
`d q(x)/dt + f(x) = B u(t)` (`CompiledNonlinearCircuit`, alias `CircuitDAE`):

1. `LinearStateSpaceBlock`: the single generic representation of linear
   multiport components (vector-fitted S/Y data, PRIMA-reduced networks, RF
   catalog multiports, resonators, hand-written realizations), stamped into the
   DAE as extra unknowns, so they work in DC, AC, adaptive TD, HB, sweeps and
   the SciML extension with a fixed sparse pattern.
2. Behavioral sources with current control `I(Vname)` and the exact simulation
   `time` (no user-driven time node).
3. Unification entry points: `CircuitDAE`, `compile_dae(input)` and
   `solve_transient_unified(::LinearCircuit, times)` (the legacy linear TD
   contract on the adaptive engine).

## 1. State-space blocks

```julia
block = LinearStateSpaceBlock(E, A, B, C, D; energy=nothing, passive=nothing,
                              terminals=nothing, name="", check_stability=:auto)
inst  = state_space_instance("xblk", block; ports=[("p1", "n1"), "p2"])  # "p2" = ("p2", "0")
c     = compile_nonlinear(ModelAssembly(registry, netlist; instances=[inst, devices...]))
```

Equations (port voltages in, port currents out):

    E ẋ = A x + B v,     i = C x + D v,     v_k = V(p_k) - V(n_k)

`i_k` enters the block at `p_k` and leaves at `n_k`. `E` may be singular
(algebraic states). For a regular pencil `sE - A` the port admittance is
`Y(s) = C (sE - A)⁻¹ B + D` (`block_admittance(block, f)`). Implicit port
relations without an admittance (an exact thru `v1 = v2, i1 = -i2`, ideal
transformers) are blocks with a singular pencil: they are valid wherever the
overall MNA is regular, exactly like ideal sources.

Validation at construction: real finite matrices of consistent sizes
(`DimensionMismatch`/`ArgumentError`) and at least one port. Metadata:

- `regular` — whether `sE - A` is a regular pencil; `block_admittance` needs it.
- `stable` — for regular pencils, `true` when no finite generalized eigenvalue
  of `(A, E)` lies in the open right half plane beyond round-off (marginal
  poles such as a lossless resonator's are accepted); `nothing` for singular
  pencils or without the check (`check_stability=false` or more than 1500
  states with `:auto`). `state_space_instance` rejects `stable == false`
  unless `allow_unstable=true`.
- `energy` — `:passive`, `:lossless`, `:external` (active) or `:unverified`
  (default; `passive=true` is shorthand for `:passive`); `passive` is `true`
  for `:passive`/`:lossless`. It becomes the instance energy metadata;
  `:external`/`:unverified` blocks default their energy reservoir to the
  instance name.

### How a block is stamped

`state_space_instance` wraps the block as an N-terminal `TerminalDevice`
(terminals `p1, n1, p2, n2, …`, states `x1 … xn`) whose kernel is linear.
`compile_nonlinear` recognizes it (`_linear_device_stamps`) and writes its
constant Jacobians into `E` and `K` of the MNA instead of creating a device
group:

- state rows `E_b ẋ - A_b x - B_b v = 0` (`E`, `K`), KCL rows `+i` at `p_k`,
  `-i` at `n_k` (`K`);
- the evaluator copies these constants like any `E`/`K` entry (`mul!` and
  `copyto!` of `dq0`/`df0`), so the pattern is fixed at compile time and
  `evaluate!` allocates nothing (`test/analysis/state_space_blocks.jl` checks
  `@allocated == 0` with a 6-state block plus a diode, and that the Jacobian
  pattern is unchanged);
- DC solves `A x + B v = 0`, AC sees `jωE_b - A_b` exactly, HB samples the
  linear charges/currents exactly, TD integrates the block with the circuit
  (local error control, breakpoints, Jacobian reuse), sweeps/`ThreadedEvaluator`
  and the SciML extension use the same evaluator.

The device realization is a scaled copy of the user's: a non-diagonal `E` is
diagonalized by an SVD (`x = V x̂`; singular values below `16n·eps·σmax` are
algebraic), each state is divided by its largest response to a unit port
voltage (`|(sE - A)⁻¹B|` at DC and three fractions of the pencil scale) and each
state row by its largest `A` entry. States are therefore port-voltage-like and
labelled volts, so TD error control (`vntol`, `reltol`) and Newton update tests
apply physical tolerances. Unknowns are named `"<instance>.x<k>"`; storage
coordinates are the states with nonzero `E` entries. Port currents are exact.

Terminal currents appear in TD `currents` and `device_currents(c, name, x[, ẋ])`
as `"<instance>.p<k>"`/`"<instance>.n<k>"` (into the block). As for other
N-terminal devices, TD `stored_energy` is `NaN` (no energy contract) and
`energy=true` is rejected. ReducedTD/`compile_td` reject blocks (N-terminal
devices) explicitly.

The same block also works as a frequency-domain `LinearBlock(block, terminals)`
(nonlinear HB/AC/DC through `Y(f)`), which is how the tests cross-check the two
paths.

### Producers

**Any linear multiport model.** The block is the common target: a model only
has to produce `E, A, B, C, D` (directly, or as a power-wave realization).
For example a series R–L–C resonator is
`LinearStateSpaceBlock([L 0; 0 C], [-R -1; 1 0], [1; 0;;], [1 0], zeros(1, 1);
energy=:passive)` (states `i`, `v_C`; tested against `rlc_admittance`).

**RF catalog multiports.** `LinearStateSpaceBlock(m::RealMultiport)` converts a
power-wave realization `E ż = A z + B a`, `b = C z + D a` on real references
with the exact transformation below and keeps its energy contract;
`state_space_instance(instance::ModelInstance)` does this for an instantiated
catalog model with its bound ports, name and reservoir:

```julia
reg = load_model_catalog()
amp = instantiate_model(reg, "rf.amplifier.lowpass", "xamp"; parameters=Dict("gain" => 3.0),
    ports=Dict("input" => ("a", "0"), "output" => ("b", "0")), reservoir="xamp")
c = compile_nonlinear(ModelAssembly(reg, netlist; instances=[state_space_instance(amp), diode]))
```

Tested: `rf.attenuator` (D-only block at amplitude 0.5, descriptor at 0.95,
singular-pencil exact thru at 1), `rf.amplifier.lowpass` (`:external`; AC and
step response analytic), `rf.circulator` and `rf.circulator.lowpass`
(circulation to 1e-12), all equal to the frequency-domain `LinearBlock` path.
`compile_nonlinear` still rejects raw `RealMultiport` instances (existing
behaviour and tests); the conversion is explicit.

**Vector fitting.** `LinearStateSpaceBlock(model::RationalModel)` (also
`state_space(model; block=true)`; `state_space(model)` still returns the
`(; A, B, C, D)` Gilbert realization):

- `:y` models: `E = I`, the Gilbert realization directly.
- `:s` models (and `RealMultiport`) on real positive references (power,
  pseudo and traveling waves coincide there): `a = W(v + R i)`,
  `b = W(v - R i)`, `W = diag(1/(2√z0))`, `R = diag(z0)`, `b = S a`. If
  `σmin(I + D) ≥ 0.1` the port currents are eliminated (same states);
  otherwise (`S(∞) ≈ -1`, e.g. shunt capacitance at a port, or an exact thru)
  they become `p` algebraic states of a descriptor realization
  `E = [E 0; 0 0]`, which avoids a huge feedthrough and very fast poles.
- Improper models (`s·E` term) are rejected.

**PRIMA/SPRIM.** `port_block(reduced::ReducedLinearCircuit; name="")` uses only
the public fields `G, C, B, L, D, sources, probes, metadata.passivity_status`
(`Cr ż + Gr z = Br u`, `y = Lr z + Dr u`). Every independent source of the
reduced netlist is a port bound to its `(positive, negative)` nodes (stored as
the block's default `terminals`):

- `V` source + probe `("current", name)`: admittance form, `i = -I(V)`;
- `I` source + probe `("voltage", p, n)` (or reversed): the port current
  `i = -I` becomes an algebraic state and the probed voltage a constraint.

Mixed ports are allowed; missing probes are `ArgumentError`s. A `:passive`
reduction gives `passive = true`. Reduced circuits can therefore embed PRIMA blocks in
nonlinear circuits with `state_space_instance("xred", port_block(r))` without
new fields; do not define another `port_block(::ReducedLinearCircuit)`
method.

### Example: vector-fitted S-parameter filter in TD

```julia
network = read_touchstone("lowpass_filter.s2p")
model = vector_fit(network; poles=8)                 # :s, passive
block = state_space(model; block=true)               # descriptor (S(∞) ≈ -1)
c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 s 0 DC 0\nR1 s a 50\nRL b 0 50");
    instances=[state_space_instance("xf", block; ports=["a", "b"])]))
r = solve_transient(c, range(0, 20e-9; length=801);
    waveforms=Dict("v1" => t -> exp(-((t - 2e-9)/0.3e-9)^2)), reltol=1e-6, trtol=1)
```

### Validation (test/analysis/state_space_blocks.jl)

| Case | Result |
|---|---|
| RF catalog multiports (attenuator incl. exact thru, amplifier, circulators), series R–L–C | DC/AC/step analytic to 1e-12 (TD 1e-4), admittance = `LinearBlock` path to 1e-12 |
| Series R–C block vs netlist R–C | DC/AC to 1e-12, TD ≤ 2e-5 V, HB ≤ 1e-12, threaded `sweep` exact |
| VF (8 poles) of `lowpass_filter.s2p` | `Y` of the block = `LinearBlock(model)` to 1e-12 relative; Gaussian-pulse TD vs inverse FFT of the rational model and of the measured data ≤ 3e-4 of the peak (observed 1.2e-4 at `reltol=1e-6, trtol=1`); AC vs `LinearBlock` path ≤ 1e-10; diode HB with the block = HB with `LinearBlock(model)` to 1e-8 relative |
| PRIMA of a 40-section RC ladder (V ports and I ports) in a diode circuit | TD vs full circuit ≤ 1e-3 of the peak, AC ≤ 1e-5, DC 1e-8; full-order projection AC ≤ 1e-9 |
| Evaluator | `@allocated evaluate!` = 0, fixed Jacobian pattern, block Jacobian entries state independent |

### Limitations

- Non-diagonal `E` is diagonalized densely (`O(n²)` stamps); large sparse
  descriptor networks are better kept as netlists or reduced first.
- A model whose fit hides a capacitive port admittance in a huge feedthrough
  plus a pole near `-1e17` rad/s (e.g. a `:y` fit of a shunt-C port) is an
  ill-conditioned TD realization (adaptive TD can fail); fit `:s` data instead
  (descriptor realization above) or use the frequency-domain `LinearBlock` path.
- No energy bookkeeping for blocks; no reduced-TD (`compile_td`) support.

## 2. Behavioral sources: `I(Vname)` and exact `time`

`behavioral_device(kind, expression; terminals, parameters, time_node=nothing,
current_control=false)`:

- `I(Vname)` (opt-in `current_control=true`; SPICE `B` sources always enable
  it) reads the branch-current unknown `i:<vname>` of a `V`, `L`, `E` or `H`
  element or a constitutive branch instance, SPICE sign (from the positive
  terminal through the element to the negative one). The device gets a
  read-only terminal named `#i:<vname>` bound to that unknown by
  `compile_nonlinear` (its KCL contribution is dropped); unknown names (also
  resistors, which have no branch unknown) are `ArgumentError`s at compile
  time. Without the opt-in, `I(...)` is rejected as before.
- `time` (or `t`) is the exact simulation time: the device gets a terminal
  named `time` whose default binding (`device_instance`) is the reserved node
  `#time`. `compile_nonlinear` inserts the reserved source `v#time` (`#time` to
  ground, DC value 0 so operating points are at `t = 0`, waveform `t -> t` with
  rate 1 and no breakpoints) once per circuit when any device binds `#time`
  (several devices share it). Users need no node or source. `#time`/`v#time`
  are reserved (`ArgumentError` if user elements touch them) and appear in TD
  results (`node_voltage(r, "#time") == r.time`). Time-dependent devices do not
  declare HB capability (time is not periodic); `NonlinearHBProblem` rejects
  them. The legacy behaviour (read a user node driven by a source equal to
  time) is kept with an explicit `time_node="name"` or an explicit binding of
  the `time` terminal. An expression using both `time` and a node named `time`
  is rejected.
- Any `TerminalDevice` can bind a terminal to `#time` (exact time input) or
  `#i:<element>` (branch current) through `device_instance(...; terminals=...)`.

SPICE decks: `B` lines with `I(Vname)` (flattened names such as `v:x1/vs` in
subcircuits) and `time` work in `run_netlist`/`spice_compile`; the SPICE device
records list the `#i:` bindings among their terminals.

## 3. Unified entry points

- `CircuitDAE === CompiledNonlinearCircuit`.
- `compile_dae(input)` for a `CircuitDAE` (returned as is), `ModelAssembly`,
  `Netlist`/`HierarchicalNetlist` (no instances), `LinearCircuit` (same unknown
  ordering), `SpiceCircuit`, `SpiceDeck`, SPICE text or a deck path
  (`registry`, `parameters` keywords for SPICE inputs).
- `solve_transient_unified(circuit::LinearCircuit, times; waveforms, initial,
  method, maxstep, breakpoints, maxsteps, energy=true, kwargs...)` returns a
  legacy `TransientResult` computed by the adaptive engine: legacy `initial`
  semantics (storage by element name, omitted values zero), waveform overrides,
  breakpoints, per-step energy balance; extra keywords (`reltol`, `trtol`,
  `adaptive`, `force_output_steps`, …) go to the nonlinear `solve_transient`;
  hotspot-only legacy keywords are accepted and ignored; nanowires and element
  kinds outside R/L/C/V/I/E/G/F/H/K are `ArgumentError`s.

Parity (test/analysis/unified_engine.jl, `reltol=1e-6, trtol=1` vs the legacy
fixed-step engine with the fixtures' `maxstep`): all six linear golden
fixtures (bridge, RC, RL, series RLC, RC ladder, parallel RLC) agree with each
other within the fixture tolerances (`td_atol + 2e-3·max`) and both match the
closed-form references; the LTspice RC pulse deck matches the LTspice `.raw`
waveform (< 2e-3) and the legacy engine; an RLC with initial storage (TR and
BE) and a circuit with E/G/F/H/K elements, a PULSE override and an explicit
breakpoint agree state by state.

Planned dispatch (to be added in `src/analysis/transient/linear_and_hotspot.jl`
at merge; the legacy engine stays the default):

```julia
function solve_transient(circuit::LinearCircuit, times; engine::Symbol=:legacy, kwargs...)
    engine === :unified && return solve_transient_unified(circuit, times; kwargs...)
    engine === :legacy || throw(ArgumentError("engine must be :legacy or :unified"))
    # ... existing body unchanged ...
end
```

## 4. Unification notes

Kept generic: `compile_nonlinear` has no model-specific code
for blocks; it only asks the generic hook `_linear_device_stamps(device)` for
constant local `dq`/`df` matrices (any `TerminalDevice` type may implement it),
resolves the reserved bindings `#time`/`#i:<element>`, and inserts `v#time`.
Candidates to unify later:

- `RealMultiport` (power-wave state space with energy certificate) and the RF
  catalog factories (`_catalog_attenuator`, `_catalog_amplifier`,
  `_catalog_circulator*`) can become small factories producing
  `LinearStateSpaceBlock`s; `compile_nonlinear` could then accept catalog
  multiports directly (today it rejects them, asserted by
  `test/cross_domain/nonlinear_models.jl` and `test/analysis/reduced_td.jl`).
- The `RealMultiport` storage/supply certificate could move into the block to
  restore TD energy bookkeeping for linear devices (blocks report `NaN`).
- `LinearBlock` (frequency-domain `Y(f)` in HB/AC/DC) remains for non-rational
  data (tables, callables); rational sources (`RationalModel`, `RealMultiport`,
  blocks) can always use the TD-capable block instead.
- `Network`-returning helpers (`attenuator(f, …)`, `transmission_line(f, …)`,
  `series_rlc(f, …)`) are sampled responses: lumped ones have exact block
  factories (recipe above), distributed ones need `vector_fit` (or exact delay
  elements from the TD event/delay work).
- Netlist linear primitives (R/L/C/E/G/F/H/K) are linear multiports too; MNA
  stamps are sparser, but `@device` could detect constant-Jacobian kernels and
  route them through `_linear_device_stamps` automatically.
- Linear-only engines (`LinearCircuit` TD, `CompiledTDModel`/ReducedTD,
  `compile_models`' linear path) can move to the unified engine via
  `compile_dae`/`solve_transient_unified` once parity is accepted.
- Reserved bindings `#time` and `#i:<element>` are a generic device-input
  mechanism (exact time, branch-current sensing) for any `TerminalDevice`.
