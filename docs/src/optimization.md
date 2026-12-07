# Speeding up simulations

This page explains what CircuitDynamics.jl does with a circuit between the
input and the solver, which of those steps are always on, and which ones you can
choose — from picking an integrator and tolerances to exact structural
simplification, approximate model-order reduction and parallel execution. It
also covers floating-point accuracy, because most "make it faster" knobs are
really "make it less accurate" knobs, and you should know which is which.

Measured numbers quoted here come from the committed benchmark write-ups:
[Performance](performance.md), and in the repository `docs/performance.md`
(scaling, nonlinear TD, sweeps, cold start), `docs/ltspice-parity.md`
(matched-accuracy comparison with LTspice), `docs/transient-events.md`
(integration methods), `docs/reduced-td.md` and `docs/network-reduction.md`
(reduction and partitioned solves). They are single-machine results (Apple M1
Max, Julia 1.11, one BLAS thread, often on a shared host); use them for
orders of magnitude, then [measure your own circuit](#How-to-measure).

The optimizations form a ladder. Each level up costs more of your attention,
and from level 4 on the answer is an approximation that you must validate:

| Level | What | Exact? | You do |
|---|---|---|---|
| 0 | Sparse fixed-pattern assembly, symbolic reuse, typed device groups, folding of linear devices, zero-allocation evaluation, Jacobian reuse, O(N) AC on ladders | yes (to round-off) | nothing |
| 1 | Engine, integration method and tolerances | discretization error, controlled by tolerances | choose settings |
| 2 | Outputs: how many time points, which vectors | yes | ask for less |
| 3 | Exact structural simplification (shorts, series/parallel, resistive condensation) | yes (to round-off) | opt in, keep the nodes you need |
| 4 | Model-order reduction (PRIMA, reduced TD, LC sections, nonlinear subcircuit MOR, vector fitting) | no: sampled-band or training-domain error | validate |
| 5 | Execution: partitioned solves, device bypass, threads, precompilation, sysimage, GPU helper | yes, except bypass (tolerance) and Float32 | configure the runtime |

The snippets on this page are executed when the documentation is built (and by
the test suite). They share one session:

```@example opt
using CircuitDynamics, SparseArrays, LinearAlgebra
```

## From input to solver: the pipeline and its IR

[Architecture](architecture.md) describes the pipeline conceptually. In terms of
the data that each stage produces:

```text
 frontends                          elaboration               optional passes
 ─────────                          ───────────               ───────────────
 SPICE deck ── parse_spice ──┐
 Julia netlist (NetlistElement,     spice_circuit /           simplify_netlist
   parse_netlist) ───────────┼──►   flatten_netlist ──► Netlist ──► (exact; keep=...)
 .subckt / MetaComponent ────┘      parameters, X-instances,      │
                                    model binding                  ▼
 catalog models (instantiate_model)                        ModelAssembly
 @device / TerminalDevice ────────────────────────────────►  (netlist + instances)
 LinearStateSpaceBlock (state_space_instance, port_block)          │
                                                                    ▼  compile_nonlinear / compile_dae / spice_compile
 compiled circuit: CircuitDAE (= CompiledNonlinearCircuit)    d q(x)/dt + f(x) = B u(t)
   • constant sparse E (charges) and K (currents) of R/L/C/E/G/F/H/K, sources,
     folded linear devices and state-space blocks
   • typed device groups (one per concrete device type) with precomputed stamp
     pointers into one fixed union Jacobian pattern
   • source stamps and laws, breakpoints, event devices, delay lines (T)
                                                                    │
 NonlinearEvaluator: evaluate!(ev, x) fills q, f, dq, df (no allocation)
                                                                    │
 LinearSolveCache: equilibration + KLU (symbolic reuse) / LAPACK; optional partitioning
                                                                    │
 engines: DC (Newton, limiting, gmin/source stepping, pseudo-transient) · AC (sparse,
 threaded; O(N) chain solve for ladders) · TD (adaptive TR/BE/BDF2/TR-BDF2/gear;
 fixed-step linear engine) · HB (FFT residual, GMRES or direct) · noise (networks)
```

![Pipeline from authoring through the IR to the solvers](assets/pipeline.svg)

**Frontends.** A SPICE deck is tokenized by [`parse_spice`](@ref) and elaborated
by [`spice_circuit`](@ref) (parameters and `.func`s evaluated, subcircuits
flattened to names like `x1:n`, devices bound to registry ids).
[`parse_netlist`](@ref) and [`NetlistElement`](@ref) build the same `Netlist`
from Julia; meta-components and `.subckt`s flatten into it. Devices enter as
model instances: catalog models ([`instantiate_model`](@ref)), user devices
([`@device`](@ref), [`TerminalDevice`](@ref), [`device_instance`](@ref)) and
linear multiports ([`LinearStateSpaceBlock`](@ref) with
[`state_space_instance`](@ref)). A frequency-domain [`LinearBlock`](@ref)
(sampled S-parameters, a callable `Y(f)`) is not part of the DAE: it is added to
an AC, DC or harmonic-balance problem with `linear_blocks=[...]`, so it has no
transient behaviour.

**Elaboration** resolves names, parameters and hierarchy and checks the circuit;
it produces ordinary data, not generated code. Changing a parameter or a wire
means elaborating and compiling again (cheap: milliseconds for small decks, see
"Fixed setup" in `docs/ltspice-parity.md`).

**The compiled DAE** ([`CircuitDAE`](@ref), the same type as
[`CompiledNonlinearCircuit`](@ref)) is the IR every engine consumes. Unknowns
are node voltages (`v:node`), branch currents (`i:element`) and internal device
states (`xname.state`). Its constant part is two sparse matrices, `E` (charge
and flux) and `K` (static currents); everything nonlinear lives in typed device
groups. [`compile_dae`](@ref) accepts any input (deck text, `SpiceDeck`,
`Netlist`, `LinearCircuit`, `ModelAssembly`):

```@example opt
inverter = """CMOS inverter
.model nm NMOS(VTO=0.5 KP=200u CGSO=1n CGDO=1n)
.model pm PMOS(VTO=-0.5 KP=80u CGSO=1n CGDO=1n)
VDD vdd 0 1.8
VIN in 0 PULSE(0 1.8 0.1n 50p 50p 1n 2n)
M1 out in 0 0 nm W=1u L=0.18u
M2 out in vdd vdd pm W=2u L=0.18u
CL out 0 10f
.tran 5p 3n
.end"""
c = compile_dae(inverter)
(c isa CircuitDAE, c.unknown_names, nnz(c.E), nnz(c.K), length(c.devices))
```

The load capacitor `CL` is one entry of `E`; the two MOSFETs are evaluated as
one group of the same concrete device type. Linear circuits without devices
can also be compiled with [`compile_netlist`](@ref) to the cheaper descriptor
`E ẋ + K x = b(t)` ([`LinearCircuit`](@ref)), which the exact linear engines
use.

**Evaluator and linear solves.** [`NonlinearEvaluator`](@ref) evaluates every
device group into `q`, `f` and the sparse Jacobians `dq`, `df`, whose pattern
is fixed at compile time; [`LinearSolveCache`](@ref) equilibrates and
factors the Newton matrix with KLU, reusing the symbolic analysis and pivot
order as long as the pattern is unchanged. Every engine (DC, AC, TD, HB) runs
on these two objects.

## Level 0: always on

Nothing to configure; it helps to know what is there so you do not fight it.

**Sparsity and one pattern.** Assembly is sparse from the start and the
Jacobian pattern (the union of `E`, `K`, every device footprint and the
diagonal) is fixed at compile time. Newton iterations, time steps, homotopy
stages and frequency points only change values: one symbolic factorization
serves the whole run (`cache.symbolic_factorizations` stays at 1). Linear
analyses scale about linearly with circuit size (fitted exponents 1.0–1.3 for
ladders, meshes and resonator chains up to 10⁵ unknowns in
`docs/performance.md`; 2-D meshes in AC grow faster because of LU fill-in).

**Typed device groups and inlined kernels.** Devices of one concrete type
(all NMOS with the same parasitic flags, all diodes with series resistance,
...) form one group, so the kernel call is specialized and inlined, Jacobians
come from `ForwardDiff` dual `SVector`s, and contributions go through
precomputed stamp pointers. A warm `evaluate!` allocates nothing; this is
checked by the test suite (`test/performance/allocations.jl`), as is a
zero-allocation TD step loop.

**Folding of linear devices.** When a `TerminalDevice` is compiled, its kernel
is run once on exact affine tracer numbers. If every charge (and every current)
is an affine function of the terminal voltages and states without offset, the
device's constant Jacobians are added to `E` (and `K`) and the device is not
evaluated in Newton iterations at all. [`device_linearity`](@ref) reports the
outcome: `:linear` (fully folded), `:charge` (linear charges folded, currents
still evaluated) or `:nonlinear`.

```@example opt
@device LinearCap(p, n; C=1e-12) begin
    Q(p, n) <= C * V(p, n)
end
@device CubicCap(p, n; C0=1e-12, a=1e-13) begin
    v = V(p, n)
    Q(p, n) <= C0 * v + a * v^3 / 3
end
@device JunctionCap(p, n; C=1e-12, is=1e-14) begin
    v = V(p, n)
    Q(p, n) <= C * v
    I(p, n) <= is * expm1(v / 0.02585)
end
@device HalfWave(p, n; G=1e-3) begin
    v = V(p, n)
    I(p, n) <= (v > 0 ? G * v : 0.0)   # branches on the state: not provably affine
end
[device_linearity(d()) for d in (LinearCap, CubicCap, JunctionCap, HalfWave)]
```

A device is *not* folded when: its kernel compares or converts a
state-dependent value (`if v > 0`, `Float64(v)`, `abs(v)`) — even if the result
happens to be linear on one branch; an output has a constant offset (a built-in
source); it declares a limiter (`limit(...)`) or reads the simulation time; or
you pass `linear=false`. Pass `linear=true` to make construction fail with the
reason if folding is impossible. Netlist primitives (R, L, C, controlled
sources, K) are stamped directly, and linear state-space blocks
([`LinearStateSpaceBlock`](@ref), including PRIMA blocks and vector-fitted
models) fold the same way, so linear parts of a circuit cost nothing per Newton
iteration regardless of how they were written.

**Jacobian reuse.** The adaptive transient corrector uses modified Newton
(`jacobian_reuse=:auto`: from 64 unknowns) — it keeps a factorization across
iterations and steps while the measured contraction is good, and still applies
the exact discrete charge balance. Results agree with full Newton
(`jacobian_reuse=:never`) to the tolerances, not bitwise.

**AC.** Ladder-shaped linear circuits (series and shunt elements along a path)
are solved per frequency by an O(N) elimination, the same recursion as an ABCD
cascade; everything else uses the sparse solver with one symbolic analysis for
the whole sweep. Frequency points run in fixed chunks on threads when Julia
has several, with results bitwise identical to a serial sweep.

**Precompiled code.** The package image contains compiled code for common
decks and analyses, so the first result in a fresh process takes milliseconds
to a fraction of a second rather than seconds (see Level 5).

## Level 1: engine, method and tolerances

### Which engine runs

[`run_netlist`](@ref) picks an engine per deck:

- **Linear decks** (no devices) run on the exact linear engines: sparse DC and
  AC, and a **fixed-step** transient that takes `ceil(TSTEP/TMAX)` equal steps
  per output interval and reuses the factorization of `E/h + θK`. There is no
  local error control: accuracy is set by the `.tran` step and `TMAX`.
- **Decks with devices**, `.options` tolerances, `method=gear`/`trbdf2`, or
  `engine=:nonlinear` run on the adaptive engine (local-truncation-error
  control). Named tolerance keywords such as `xtol_abs` in `tran=(; ...)` also
  select it.

For a `LinearCircuit` built from Julia, `solve_transient(lin, times)` is the
fixed-step engine and `solve_transient(lin, times; engine=:unified)` runs the
same circuit on the adaptive engine with the same result type.

Which wins depends on the circuit. On large linear interconnect the fixed-step
engine is the fast one (factor once, back-substitute per step); on the RLC
ladders in `docs/ltspice-parity.md` the adaptive engine at equal `reltol` was
7× less accurate than LTspice (dispersive ringing behind the edges), while the
linear engine with `TMAX = TSTEP/2` matched LTspice's accuracy; it was faster
than LTspice from about 10³ unknowns on RC ladders and meshes and from 3·10⁴
unknowns on the RLC ladder. The adaptive engine pays a per-output-point
cost (a consistent-rate solve) that grows with fill-in: it is not usable on 2-D
meshes beyond a few thousand nodes, where the linear engine is unaffected.

### Integration methods

`method=` on [`solve_transient`](@ref) (or `.options method=...` in a deck):

| Method | Order | Use when | Avoid when |
|---|---|---|---|
| `:trapezoidal` (default) | 2 | default tolerances; resonators, oscillators (no numerical damping) | stiff turn-off transients: it can ring on algebraic/stiff modes |
| `:backward_euler` | 1 | robustness checks, very stiff switching | accuracy matters (first order, heavy damping) |
| `:bdf2` | 2, variable step | stiff circuits that ring with TR | high-Q resonators (damps them) |
| `:trbdf2` | 2, L-stable | stiff circuits at moderate tolerances; switching converters | — |
| `:gear` (`:bdf`) | 1–`maxorder` (default 5), variable order | **tight tolerances** on non-oscillatory or well-damped circuits | loose tolerances on high-Q circuits (BDF damps them; the order is capped at 2 for detected oscillations) |

Measured in `docs/transient-events.md`: on a two-time-constant RC at
`reltol=1e-9`, gear took 146 steps against trapezoidal's 1 745 (error 1e-8 vs
1.1e-7); on a 202-unknown diode ladder at `reltol=1e-6`, gear 29 ms vs 54 ms;
at the default `reltol=1e-3` trapezoidal was better (75 vs 119 steps). Variable
order pays off when you need accuracy, not at default settings.

```@example opt
times = range(0, 3e-9; length=301)
for method in (:trapezoidal, :bdf2, :trbdf2, :gear)
    r = solve_transient(c, times; method, reltol=1e-4)
    println(rpad(method, 13), r.accepted_steps, " accepted, ", r.rejected_steps, " rejected steps")
end
```

### Tolerances and what they mean

The adaptive engine accepts a step when the estimated local error of every
unknown satisfies `|err_i| ≤ trtol·(reltol·max|x_i| + atol_i)`, where
`max|x_i|` is the largest magnitude that unknown has reached and `atol_i` is
chosen by its unit:

| Keyword | Default | Meaning |
|---|---|---|
| `reltol` | `1e-3` | relative tolerance (step error control and Newton updates) |
| `vntol` | `1e-6` V | absolute floor for voltages (and other volt-like/dimensionless unknowns) |
| `abstol` | `1e-12` A | absolute floor for currents |
| `chgtol` | `1e-14` C | absolute floor for charges |
| `trtol` | `7` | SPICE's factor by which the LTE may exceed the Newton tolerance |
| `maxstep` | `(t_end - t_start)/50` | largest step; also the TMAX of `.tran` |
| `minstep` | `1e-9·maxstep` | smallest step before `NonlinearConvergenceError` (`run_netlist` uses `1e-14·tstop`) |
| `xtol_abs` | — | per-unknown absolute tolerances by name (`Dict("v:sense" => 1e-9)`) or vector |
| `signal_magnitudes`, `tolerance_fraction` | — , `1e-3` | per-unknown floors `fraction·magnitude` from declared expected magnitudes |
| `residual_abstol` | — | per-equation residual floors by `c.row_names` (KCL rows are in amperes) |

This is per-step control with SPICE semantics, so the **global** error is not
proportional to `reltol`: tightening `reltol` by 8× lowers it about 4× for the
second-order methods. With `trtol=1` the error is a few `reltol·max|x|` in
damped circuits; oscillators accumulate phase error per period. To claim an
accuracy, compare with a tighter run (for example `reltol=1e-6, trtol=1`).

`vntol` (1 µV) is an absolute floor: µV-scale signals (Josephson junctions,
sensor front ends) need it lowered, or better, a declared magnitude for just the
unknowns that carry them:

```@example opt
small = solve_transient(c, times; signal_magnitudes=Dict("v:out" => 1.8), tolerance_fraction=1e-4)
small.accepted_steps
```

In decks, the same keywords go through `run_netlist(deck; tran=(; ...))` or
`.options reltol=... abstol=... vntol=... chgtol=... trtol=... method=...`.

### Output points and dense output

Outputs between accepted steps come from the method's interpolating
polynomial. For differential unknowns that is as accurate as the steps; for
**algebraic** nodes whose slope changes inside a step (a rectifier node when a
diode turns on, a clipper output) it can be much less accurate.
`docs/ltspice-parity.md` measured the diode bridge at 0.15 V error for every
`reltol` from 1e-2 to 1e-5, and 8·10⁻⁵ V with `force_output_steps=true`, which
makes a step land on every output time (more steps). If the waveform at the
output points matters for such nodes, use `force_output_steps=true`;
`save_steps=true` additionally returns every accepted step.

```@example opt
landed = solve_transient(c, times; force_output_steps=true)
landed.accepted_steps
```

The output grid is also a cost: on small device decks, per-output
post-processing (device terminal currents, a consistent-rate solve) dominated a
warm run, and the same decks ran on par with LTspice with 100× fewer output
points (`docs/ltspice-parity.md`, "Output-grid sensitivity"). Ask for the time
resolution you need, not more.

### Summary of the parity lessons

From the matched-accuracy comparison in `docs/ltspice-parity.md`:

- Large linear interconnect: the linear engine with `TMAX = TSTEP/2` (or
  `/4`) matched LTspice's default accuracy; it won from ~10³ unknowns on RC
  ladders and meshes (2-D mesh of 10⁴ nodes: 10.7×) and from 3·10⁴ on the RLC
  ladder (on par below).
- Large oscillators and logic (≥ ~50 stages): trapezoidal at `reltol=3e-4`
  with `force_output_steps` matched and won (1.1–1.6× at 51/101 ring stages).
- Small device circuits (< 25 unknowns): 8–17× slower than LTspice at matched
  accuracy, dominated by per-output post-processing, not by the integrator.
- The two simulators' device models agree to 10⁻⁶–10⁻⁴ of the swing, except
  LTspice's non-ideal default inductors and the MOS intrinsic gate charge.

## Level 2: outputs

What you save is cheaper to compute, copy and keep than what you do not.

!!! warning "Not yet available"
    A `save=` selection is being added to the analyses. The agreed design:
    `save=:all` (default, today's behaviour) or a list of selectors —
    `"V(n)"`, `"V(a,b)"`, `"I(R1)"`, device terminal currents such as
    `"I(xm1.d)"` — so that only the selected vectors are recorded, and
    quantities that nothing needs (element currents, energies, consistent
    rates) are not computed at each output point. This section will be
    finalized when the keyword is released; until then use the options below.

Available today:

- In decks, `.save V(out) I(R1)` (and `.probe`, `.print`, `.plot`) limits the
  vectors returned by `run_netlist`; AC element currents such as `I(R1)` are
  computed on first access.
- Fewer output times: a coarser `.tran` TSTEP (with `TMAX` for accuracy on the
  linear engine), or fewer `times` in `solve_transient`.
- `energy=false` (the adaptive default) skips per-step energy integration.
- Reduced TD models ([`compile_td`](@ref)) record only their declared probes
  (`save_state=false`).

## Level 3: exact structural optimization

Exact passes change the equations only by algebraic identities, so results agree
to round-off and every original observable can be recovered.

[`simplify_netlist`](@ref) merges unexcited zero-volt sources used as shorts,
collapses series resistor chains, merges parallel R/C/L of the same kind,
removes dangling branches and source-free floating subgraphs, and with
`condense=true` eliminates internal nodes touched only by resistors by an exact
Schur complement emitted as positive resistors. Nodes you name in `keep`
(and ports, ground, device terminals, control nodes) are never removed.
[`reconstruct`](@ref) recovers the eliminated node voltages and element
currents from a result of the simplified circuit:

```@example opt
net = parse_netlist("""
V1 in 0 DC 1
R1 in a 1k
R2 a b 1k
R3 b out 2k
R4 out 0 1k
R5 out 0 1k
C1 out 0 1n
""")
simple, map = simplify_netlist(net; keep=["out"], condense=true)
op = solve_dc(compile_netlist(simple))
recovered = reconstruct(map, op)
([e.name for e in simple.elements], node_voltage(recovered, "a"),
    node_voltage(solve_dc(compile_netlist(net)), "a"))
```

For model assemblies, `compile_models(assembly; simplify=true, keep=[...])`
applies the same pass and keeps every node bound to a device; use
`simplify_netlist` + `reconstruct` directly when you need the removed nodes.
Simplification pays when a netlist has many series/parallel elements or
resistor-only subnetworks (extracted parasitics, power grids); it does nothing
for a circuit that is already minimal.

!!! warning "Not yet available"
    An `optimize=:exact` option is being added to the compile and analysis
    entry points. The agreed design: prune everything outside the influence
    cone of the requested outputs, then apply the keep-set simplification and
    resistive Schur condensation above automatically, with the saved
    observables (Level 2) as the keep set and exact reconstruction. Until it
    is released, call `simplify_netlist` yourself.

## Level 4: approximate model reduction

Reduction replaces part of a circuit by a smaller model that is accurate on a
stated band or training set. It is never on by default, every method reports
its own error measure, and none of these measures is a global waveform
guarantee: validate on the waveforms you care about.

**PRIMA / SPRIM for linear networks.** [`reduce_linear`](@ref) projects a linear
circuit (sources as inputs, `probes` as outputs) onto a Krylov subspace built
at several expansion points, adds order until every source-to-probe transfer
matches the exact one at sampled frequencies up to `bandwidth` within
`atol + rtol·max|H|` ([`ReductionOptions`](@ref)), and checks passivity
(R/L/C/V/I circuits must pass, otherwise [`PassivityError`](@ref)). Too small a
`max_order` raises [`ReductionToleranceError`](@ref) instead of returning an
unvalidated model. On a 316×316 RC mesh (≈10⁵ unknowns) the reduced transient
ran 1444× faster than the full sparse descriptor with 1.2·10⁻⁴ relative
waveform mismatch; the reduction itself cost about four full transients
(`docs/network-reduction.md`), so it pays off for repeated or long runs.

**PRIMA blocks inside nonlinear circuits.** A reduced network whose inputs are
voltage sources at its ports is a port admittance. `port_block(r)` turns it
into a [`LinearStateSpaceBlock`](@ref) and [`port_block_instance`](@ref) binds
it into a nonlinear circuit, where it folds into `E`/`K` like any linear device:

```@example opt
ladder = ["VP1 a0 0 DC 0 AC 1", "VP2 b 0 DC 0"]
for j in 1:30
    push!(ladder, "R$j a$(j-1) a$j 10", "C$j a$j 0 1p", "RG$j a$j 0 10k")
end
push!(ladder, "ROUT a30 b 25")
network = parse_netlist(join(ladder, "\n"))
r = reduce_linear(network; probes=[("current", "vp1"), ("current", "vp2")],
    options=ReductionOptions(rtol=1e-5, atol=1e-12, max_order=40, bandwidth=5e9))

registry = load_nonlinear_catalog()
diode = instantiate_model(registry, "nonlinear.diode", "xd";
    parameters=Dict("saturation_current" => 1e-12, "thermal_voltage" => 0.025),
    ports=Dict("branch" => ("a0", "0")))
drive = Netlist([NetlistElement("v1", :V, "s", "0"; waveform=SinusoidalSource(1.0, 1e8)),
    NetlistElement("rs", :R, "s", "a0"; value=50), NetlistElement("rb", :R, "b", "0"; value=1e9)])
block = port_block_instance("xblk", r; ports=[("a0", "0"), ("b", "0")])
reduced_c = compile_nonlinear(ModelAssembly(registry, drive; instances=[block, diode]))
full_net = Netlist(vcat(drive.elements, filter(e -> e.kind != :V, network.elements)))
full_c = compile_nonlinear(ModelAssembly(registry, full_net; instances=[diode]))
tgrid = range(0, 2e-8; length=201)
a = solve_transient(full_c, tgrid; reltol=1e-5)
b = solve_transient(reduced_c, tgrid; reltol=1e-5)
(r.metadata.order, length(full_c.unknown_names), length(reduced_c.unknown_names),
    maximum(abs, node_voltage(a, "a0") - node_voltage(b, "a0")))
```

!!! warning "Not yet available"
    An `optimize=:reduced` option is being added. The agreed design: find the
    large linear subnetworks between the device terminals and requested
    outputs, reduce them with PRIMA to port blocks under a stated tolerance and
    band, and report the reduction error with the result. It will be
    documented here when released; the explicit workflow above is the
    supported route today.

**Reduced transient models.** [`compile_td`](@ref)`(netlist; probes, mode=ReducedTD())`
projects eligible passive states of a circuit with retained devices and
integrates the result with a sparse corrector (`mode=TD()` keeps the full
model on the same integrator); `adaptive=true` adds local error control. See
the repository's `docs/reduced-td.md`.

**Nonlinear LC sections.** For long kinetic-inductance or nonlinear LC lines,
[`train_reduced_section`](@ref) learns a POD basis with energy-conserving
sampling from training transients, and [`validate_section_reduction`](@ref)
checks held-out waveforms (`docs/nonlinear-section-reduction.md`).

**Repeated nonlinear subcircuits.**
[`train_subcircuit_reduction`](@ref)`(c, training_results; instances)` learns a
POD basis of the interior states of every instance of one subcircuit
definition and a sparse weighted sample of its devices (ECSW) from full-order
transients; [`reduce_subcircuits`](@ref) applies it to any circuit containing
instances with the same layout (ports stay exact), and
[`validate_subcircuit_reduction`](@ref) compares held-out runs. The metadata
reports training-domain errors only: always validate on trajectories that were
not used for training, including different drive amplitudes.

**Vector fitting.** [`vector_fit`](@ref) turns tabulated S- or Y-parameters
into a causal, stable, optionally passivity-enforced rational model. Use it as
a frequency-domain [`LinearBlock`](@ref) for AC and HB, or as
`LinearStateSpaceBlock(model)` (folded into the DAE) when it must also work in
transient. A table used directly as a `LinearBlock` is interpolated between
samples and has no transient meaning.

**Validation workflow.** (1) Reduce with a tolerance a few times tighter than
the accuracy you need. (2) Compare the reduced and full models on held-out
inputs and on the observables you will use (including off-grid frequencies and
the largest expected amplitudes). (3) Check passivity flags and stability of
blocks (`state_space_instance` rejects unstable blocks unless
`allow_unstable=true`). (4) Amortize: reduction costs full solves; it pays off
for repeated, long, swept or Monte Carlo runs.

## Level 5: execution

**Partitioned, latency-aware solves.** `LinearSolveCache(; partition=...)`
factors by blocks: `:btf` (block-triangular, for one-way coupling such as
controlled sources), `:domains` (bordered block-diagonal domains of at most
`domain_size` unknowns with a Schur border) or `:auto`; only blocks whose values
changed are refactored, and `latency_tol > 0` additionally keeps nearly
unchanged (latent) blocks with iterative refinement. Wrap a solve in
[`with_linear_solve_options`](@ref) to apply it to the caches the engines
create:

```@example opt
# Two 200-node chains; the second is driven one way by the first.
chain(d) = spdiagm(-1 => fill(-1.0, 199), 0 => fill(d, 200), 1 => fill(-1.0, 199))
cache = factorize!(LinearSolveCache(; partition=:auto), [chain(4.0) spzeros(200, 200); -0.5I chain(4.0)])
factorize!(cache, [chain(4.0) spzeros(200, 200); -0.5I chain(5.0)])   # only block 2 changed
stats = partition_statistics(cache)
op_partitioned = with_linear_solve_options(partition=:auto) do
    solve_dc(c)                     # every cache created inside uses the option
end
(stats.active, stats.blocks, stats.blocks_skipped, op_partitioned.state ≈ solve_dc(c).state)
```

It helps only when activity is localized: refactoring after a change in one
corner of a 200×200 mesh was 2.3× faster, and a 60×60 RC mesh with diodes in
one corner ran 1.24× faster with partitioning and bypass, but a diode ladder
with activity everywhere became slower (476 vs 323 ms), because every block
changes every iteration (`docs/reduced-td.md`). Measure before adopting it.

**Device bypass.** `NonlinearEvaluator(c; bypass=true)` skips re-evaluating
devices whose terminal voltages and predicted outputs moved less than the
bypass tolerances (SPICE `BYPASS`); results agree to those tolerances only.
Pass the evaluator to [`solve_dc`](@ref); reduced transient models accept
`bypass=true` directly. The adaptive nonlinear transient does not bypass.

```@example opt
ev = NonlinearEvaluator(c; bypass=true)
solve_dc(c; evaluator=ev)
(ev.device_evaluations, ev.bypassed)
```

**Threads.** Start Julia with threads (`julia -t 4`). Then
[`sweep`](@ref)`(f, values)` runs independent points in parallel (32 points of
compile + DC + TD on a 402-unknown ladder: 2.95× on 4 threads,
`docs/performance.md`); AC frequency chunks, adaptive TD device kernels
(from 1024 devices) and output samples (from 2048 unknowns), and HB samples
(`threads=:auto`) use threads automatically above those sizes. Every threaded
path is bitwise identical to the serial one. Below those sizes threads do not
help: the LTspice-parity decks ran 0.85–1.29× of their single-thread times on 4
threads. Use `setup` to build per-task state once (for example the model
registry, which `run_netlist` otherwise reloads every call):

```@example opt
rc_text(r) = "RC\nV1 in 0 PULSE(0 1 0 1n 1n 50n 100n)\nR1 in out $r\nC1 out 0 10p\n.tran 1n 100n\n.end"
peaks = sweep([1e3, 2e3, 5e3]; setup=load_model_catalog) do r, registry
    maximum(run_netlist(rc_text(r); registry)["tran"]["V(out)"])
end
```

**Cold start.** The precompile workloads (representative decks with diodes,
BJTs, MOSFETs, switches and B sources; DC/AC/TD/HB/PRIMA/sweep) make the first
`run_netlist` of a covered deck take 7–145 ms in a fresh process instead of
1.3–2.9 s; `using CircuitDynamics` takes about 1.5 s (`docs/ltspice-parity.md`,
"Latency"). Device combinations that are not covered, and every distinct
behavioral (`B`) source expression, compile the engine anew (about 2.6–2.9 s
each). For command-line use, build a sysimage with PackageCompiler and run
`app/circuitdynamics-sim.jl` with it (`app/README.md`). To shorten
precompilation during development, PrecompileTools' preference
`precompile_workload = false` in `LocalPreferences.toml` disables the
workloads (and brings back the compile latency).

**GPU helper.** The companion package CircuitDynamicsGPU.jl runs supported
circuits (R/L/C, sources, catalog kinetic inductors and current/charge laws)
on Metal, CUDA or the CPU: graph-local circuits with fixed-step RK4, others
through a bounded dense MNA path (at most 512 unknowns by default). Metal
requires `precision=Float32`, which must be requested explicitly; compare with
a Float64 CPU run before trusting small signals. It simulates one circuit per
call; there is no batched-ensemble API, and no GPU speedup is claimed. See
[Companion packages](companions.md).

## Floating-point accuracy and numerical robustness

**Scalar-generic linear DC/AC.** [`NetlistElement`](@ref), [`Netlist`](@ref)
and [`LinearCircuit`](@ref) preserve the promoted scalar type of their
parameters. The same compilation and DC/AC algorithms run with `Float32`,
`Float64`, `BigFloat`, or ForwardDiff duals; buffers remain concretely typed.
Julia specializes the generic source for each concrete type, so a warm
Float64 call does not perform dual-number arithmetic or dynamic scalar dispatch.
Mixing Float32 and Float64 parameters promotes the circuit to Float64.

The Float64/ComplexF64 numerical backend retains its equilibrated LAPACK/KLU
and partitioned paths. `LinearSolveCache(T)` selects that backend for ordinary
doubles, an equilibrated dense Julia LU backend for other floating-point
types, or an implicit forward-AD solve for duals. For `A*x=b`, the latter
reuses the primal factorization to solve `A*dx=db-dA*x`; it does not factor
dual matrices with KLU or differentiate pivot choices. AD execution has
additional tangent work, and each new scalar/chunk type requires compilation.
See [the solver-backed LC tuning example](examples.md).

This is fixed-topology **linear DC/AC parameter AD** through [`solve_dc`](@ref),
[`solve_ac`](@ref), [`node_voltage`](@ref) and [`branch_current`](@ref), not differentiation
through transient time-step selection, nonlinear operating-point solves,
harmonic-balance solves, events, model reduction, or SPICE elaboration.
Those analysis engines retain Float64 storage. Constitutive kernels and
explicitly scalar-typed nonlinear evaluator buffers can evaluate dual states
and supported dual parameters, but that does not make their full analysis
engines parameter-differentiable.

**Equilibration.** Every factorization scales rows, then columns, of the
matrix (and the right-hand side), so voltage rows in volts and KCL rows in
amperes of very different magnitudes do not limit the pivoting. Physical
results are unchanged. The fixed characteristic scales used in residual norms
(`1e-3` V, `1e-6` A) are separate from accuracy tolerances.

**Singular or just ill-conditioned?** The pivot ratio of the equilibrated
factor is a cheap screen; below `1e-10` a 1-norm condition estimate decides, and
only estimates above `1/(16·eps)` (≈ 3·10¹⁴) are rejected as singular. So a
GMIN-level leak (10⁻¹² S beside 1 S) is accepted as the physical circuit it is,
while a truly floating node raises [`CircuitSolveError`](@ref). There is no SVD
and no regularization:

```@example opt
leaky = sparse([1.0+1e-12 -1.0; -1.0 1.0])     # a node held only by a 1 pS leak
floating = sparse([1.0 -1.0; -1.0 1.0])         # no path to ground at all
diag_cache = factorize!(LinearSolveCache(; diagnostic=true), leaky)
singular = try
    factorize!(LinearSolveCache(), floating); false
catch err
    err isa CircuitSolveError
end
(diag_cache.condest, singular)
```

**Round-off floors in Newton and step control.** In charge form the corrector
solves `a·q + history + f = b`; at small steps `a·q` and the history are large
and cancel. Each residual row is therefore accepted within
`8·eps·(|a·q| + |history| + |f| + |b|)` of zero in addition to the
tolerances — Newton cannot reduce round-off — and the last Newton update is
applied without re-evaluation, so stored charges satisfy the discrete equations
to round-off (exact discrete charge balance). The consequence: relative
tolerances near `eps` do not buy accuracy. The tightest profiles used in the
committed comparisons are `reltol=1e-7, trtol=0.1` (`docs/ltspice-parity.md`)
and `reltol=1e-9` with `method=:gear` (`docs/transient-events.md`); at tight
tolerances prefer `:gear`, whose higher order reaches them in far fewer steps.

**Mixed signal magnitudes.** Unit-wide floors (`vntol`, `abstol`, `chgtol`) suit
SPICE-scale circuits. For µV signals next to volt-level supplies, set
`xtol_abs` or `signal_magnitudes` for the small unknowns (Level 1) rather than
lowering `vntol` for the whole circuit, and `residual_abstol` for their
equations. These change convergence tests, not solver scaling, and do not
promise a global accuracy.

**Numbers in SPICE decks.** Scale suffixes follow SPICE (`M` is milli, `MEG`
is mega, `F` is femto). Ordinary trailing units are accepted silently (`10pF`,
`1kOhm`, `1nH`, `5A`); unrecognized or ambiguous letters produce a warning
with the interpreted value but keep SPICE's meaning: `1aF` is `1.0` (`A` is
ampere, not atto), `1foo` is `1e-15`. Write `1e-18` in base SI when in doubt.

**GMIN and homotopy.** SPICE junctions include a parallel conductance `gmin`
(default 10⁻¹² S; `.options gmin=` sets it for model cards without their own)
that keeps off devices and floating junction nodes solvable, as in SPICE. If
plain Newton fails, `solve_dc` tries gmin stepping, source stepping and
pseudo-transient continuation (`homotopy=:auto`), always finishing with a
Newton solve of the unperturbed circuit; perturbed solutions are never
returned. `op.strategy` and `op.stages` show what was needed.

**Conservation checks.** Transient results of circuits without N-terminal
devices carry `stored_energy` and `energy_balance` (source work minus
dissipation minus stored-energy change), a useful diagnostic for step-size
problems; with devices whose charges need not be conservative these are `NaN`
rather than unverified numbers. Charge is conserved to round-off by
construction (charge-form integration on the original `q`).

**Float32.** Single precision has about 7 significant digits: the `a·q +
history` cancellation at small steps, weak signals on top of large pumps, and
tolerances below ~1e-6 are all affected. The GPU helper reports the precision
and its round-off allowance in its results and refuses silent precision
reduction; validate against a Float64 CPU reference at converged time steps,
including weak-signal amplitude and phase.

## Decision guide

| Circuit / goal | Recommended settings |
|---|---|
| Small device deck (≲ 25 unknowns), few probes | Defaults; ask only for the output points you need; `force_output_steps=true` if rectifier/clipper waveforms at the output points matter; reuse one `registry` across calls |
| Large linear interconnect (RC/RLC/mesh, 10³–10⁵ nodes) | Linear engine (no devices, no `.options` tolerances) with `TMAX = TSTEP/2` for SPICE-default accuracy; `simplify_netlist(...; condense=true)`; PRIMA (`reduce_linear`) for repeated or long runs or many AC points |
| Large linear network driving a few devices | Reduce the network with `reduce_linear`, embed with `port_block_instance`; or keep it full with `jacobian_reuse=:auto` (default) and a coarse output grid |
| Large oscillator or logic chain (≥ 50 stages) | Adaptive engine, trapezoidal; `force_output_steps=true` for edge timing; `julia -t 4` from ~1000 devices |
| RF mixer / amplifier periodic steady state | Harmonic balance, not long transients: `NonlinearHBProblem` / `MultiToneHBProblem` with `operating_point=:auto`; S-parameter data as `LinearBlock` (or vector-fitted); check convergence in the number of harmonics |
| Tight-tolerance reference waveform | `method=:gear`, `reltol=1e-7`–`1e-9`, `trtol=1`, `force_output_steps=true`; confirm by halving `maxstep` or tightening once more |
| Parameter sweep | `sweep` with `julia -t N`, `setup=load_model_catalog`; `run_netlist(deck; parameters=...)` per point |
| Monte Carlo | As for sweeps, with per-point random parameters generated *before* the sweep (deterministic, thread-independent results); reduce repeated linear parts once with PRIMA and reuse the block |
| Superconducting nanowires / hotspots | `simulate_snspd`, `simulate_ntron` and hotspot attachments run on the shared adaptive engine as event devices; set accuracy through those APIs' own tolerance keywords (see their docstrings); `signal_magnitudes` or a lower `vntol` for µV-scale nodes; nonlinear LC section reduction for long kinetic-inductance lines |
| µV / pA signals beside large supplies | `signal_magnitudes` or `xtol_abs` for those unknowns, `residual_abstol` for their KCL rows; adaptive engine |
| Localized activity in a large circuit | Reduced TD with `bypass=true` and `partition=:domains`, or `with_linear_solve_options(partition=:domains)`; measure, it can be slower |

## How to measure

- **Warm and cold separately.** The first call in a process includes
  compilation. Time a second call for steady-state cost; time a fresh process
  (`julia --startup-file=no --project=. script.jl`) for cold start.
- **Single-threaded BLAS** (`OPENBLAS_NUM_THREADS=1`) unless you are measuring
  threading, best of several runs, and record the machine load: shared hosts
  move absolute times by tens of percent.
- **Allocations**: after a warm-up call, `@allocated` around the call inside a
  function. The evaluator and a warm KLU refactor/solve allocate nothing:

```@example opt
function evaluate_allocations(c)
    ev = NonlinearEvaluator(c)
    x = solve_dc(c).state
    evaluate!(ev, x)
    return @allocated evaluate!(ev, x)
end
evaluate_allocations(c)
```

- **Compare at matched accuracy.** A faster run at a looser effective accuracy
  is not a speedup: measure each configuration's error against a tight
  reference of the same simulator, as `docs/ltspice-parity.md` does.

Scripts in the repository (each documents its own command line):

| Script | Measures |
|---|---|
| `benchmark/scaling.jl` | compile/DC/AC/TD scaling on ladders, meshes and diode circuits; `--td-report`, `--sweep-report` |
| `benchmark/parity/run.jl` | matched-accuracy LTspice comparison (needs LTspice); `--methods`, `--large` |
| `benchmark/parity/profile_decks.jl` | where a warm `run_netlist` spends its time (parse, compile, DC, TD, outputs) |
| `benchmark/parity/overhead.jl`, `linear_step_cost.jl`, `mesh_rate_cost.jl` | output-grid, step-jitter and rate-solve costs |
| `benchmark/user_component_parity.jl` | cost of one component written as a primitive, catalog model, `@device` or affine law |
| `benchmark/linear_block_folding.jl` | user-written linear blocks and vector-fitted blocks vs primitives |
| `benchmark/latency_mor.jl` | partitioned refactorization, bypass, reduced TD |
| `benchmark/prima_mesh.jl` | PRIMA on a large RC mesh |
| `app/latency.jl`, `app/latency_using.jl`, `app/latency_decks.jl` | cold-start latency |
| `test/performance/` | allocation, scaling-exponent and threading gates run by the test suite |
