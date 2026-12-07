# Exact network boundary reduction

(For simulating only a selection of saved outputs — influence-cone pruning,
keep-set simplification and PRIMA port blocks — see
[output selection](output-selection.md).)

An N-port network can be compiled into an **exact sampled n-port boundary
network**, n ≪ N, after choosing loads at every hidden port. It is not
equivalent to dropping rows and columns except for matched wave terminations.
The retained order is the caller's order, not sorted order.

```julia
using CircuitDynamics
small = compile_network(large, [7, 2]; impedance=50)
b = port_response(small, [1, 0]) # retained-port × frequency outgoing waves
```

`reduce_ports` and sampled `compile_network` return an ordinary `Network` or
`NoiseNetwork`, so interpolation, conversions, network composition and noise
analysis continue to work with the smaller data. They preserve `name`, `s_def`,
frequency samples, and retained frequency-dependent references. The result
owns its frequency/S/reference/covariance arrays and does not retain the input
network. Sampled networks have no port-name metadata; indices are 1-based.

## Loads and conventions

Exactly one of these optional keywords may be supplied:

* `reflection`: a **raw dimensionless boundary coefficient** satisfying
  `a_hidden = gamma*b_hidden`. Default `nothing` means gamma = 0, i.e.
  noiseless matched wave loads.
* `impedance`: physical ohms, or `:open`, `:short`, `:matched`.

Each accepts a scalar, a vector with one entry per **ascending hidden-port
index**, a hidden-port × frequency matrix, or `f_hz -> scalar_or_vector`.
Matrices are never implicitly transposed and vectors are never interpreted
as frequency samples, including the one-hidden-port case. Use a 1 × F matrix
for that case. Coefficients must be finite; infinite impedance must be expressed
as `:open`. Load functions are evaluated on the requested grid and should be
deterministic; exceptions are not silently replaced with matched loads.

Real positive references give gamma = `(Zload-z0)/(Zload+z0)`, an open is +1,
and a short is −1. With complex positive-real power-wave references the
**network-side** coefficient is `(Zload-z0)/(Zload+conj(z0))`; an ideal short
is `-z0/conj(z0)`, not generally −1. The conversion follows the library's
voltage/current coefficient definitions for power, pseudo and traveling waves.
Raw coefficients avoid ambiguity but do not infer a physical passive load.
Finite negative impedances and active reflection coefficients are supported;
the result is **not claimed passive**. Thermal loads impose stricter conditions.

For hidden indices i and exposed indices e, the computation is

```
S_reduced = S_ee + S_ei * Γ * ((I - S_ii * Γ) \ S_ie)
```

Here parentheses mean that the solve is performed before the left
multiplications. The implementation uses LU solves, not a matrix inverse.
Exactly matched loads skip the feedback solve. Singular feedback raises
`CircuitSolveError` with the frequency; singular impedance-to-wave boundaries,
nonfinite values, duplicate/out-of-bounds ports and wrong shapes are rejected.
No pseudoinverse, diagonal regularization, passivity clipping of S, or
order-truncation fallback is used. Near-singular physical resonances can be
ill-conditioned; exact algebra does not guarantee a well-conditioned load.

## Noise is part of the boundary

For `NoiseNetwork`, all internal correlations are propagated, not just the
retained covariance submatrix:

```
W = S_ei Γ (I - S_ii Γ)^-1
L[:, e] = I
L[:, i] = W
C_reduced = L C L'
```

The formula uses solves in implementation. The current noise API requires
positive real power-wave references. Default loads are explicitly noiseless;
a warm matched termination is **not** noiseless:

```julia
warm = NoiseNetwork(large, ThermalNoise(300))
small_warm = reduce_ports(warm, [7, 2]; impedance=50, load_temperature=300)
```

`load_temperature` has the same scalar/vector/matrix/callback shapes, in
kelvin. Load sources are independent of each other and of the network sources,
with one-sided incoming wave covariance `kB*T*(1-abs2(gamma))` W/Hz. Their
transfer is `H = S_ei + W*S_ii`; `H*C_load*H'` is added. Passive loads at the
same temperature recover `kB*T*(I-S_reduced*S_reduced')` in thermal
equilibrium. Active loads with thermal temperature are rejected. Nonthermal
correlated load sources are not inferred; represent them as an explicit noisy
network and use network connections. `port_response` returns the deterministic
mean only; `noise_covariance(small_warm)` remains available separately.

## Compile a linear circuit without extracting all N columns

```julia
model = compile_network(netlist, ["readout", "drive"]; impedance=:open)
small = evaluate_network(model, frequency)
b1 = port_response(small, [1, 0]) # cached S; no new MNA solve
b2 = port_response(small, [0, 1])
```

`CompiledPortNetwork` snapshots the supplied `LinearCircuit`'s K/E matrices and
port incidences, preserving selected `.port` names in `model.port_names` and
hidden names in `model.terminated_names`. Subsequent mutation of the original
circuit does not change the snapshot. Its internal owned arrays are not a
public mutation interface. Callback closure state cannot be copied; the caller
is responsible for its determinism. Models accept scalar/vector/callback loads,
not grid-specific matrices, and evaluate on any valid grid without interpolation.
Callbacks are not invoked at compilation, so no unsupported zero-frequency
sample is required.

Exposed ports have matched reference conductances; hidden port loads are
stamped into MNA, and exact shorts add voltage constraints. Only n incident-wave
forcing columns are solved, rather than N. Frequency-specific initial
factorization still acts on the **full circuit state dimension** (plus exact
short constraints). The snapshot stores K/E, incidence, forcing and output
matrices and pre-stamped constant loads, **not all per-frequency factorizations**.
Callback-dependent loads are stamped with a block incidence product per frequency.
`evaluate_network` returns
the smaller sampled response cache; repeated model evaluation refactorizes.
Thus compilation saves repeated topology stamping and unnecessary RHS columns,
while eager sampled compilation saves storage and repeated wave multiplications.
It does not promise n-state solve complexity.

Independent DC/AC/PULSE sources must be zero/absent when extracting this
homogeneous scattering model; zero voltage probes are permitted.
PULSE excitations with zero DC but nonzero high levels are rejected; entirely
zero PULSE waveforms are permitted, using the same source guard as ordinary
netlist network extraction. Source-driven
responses belong to `solve_ac`/`solve_harmonics`/`solve_transient` and are not
silently incorporated into S. Circuit extraction does not automatically
synthesize resistor or terminal noise. Open boundaries may expose floating or
undamped modes; singular MNA is an error, not a matched-load fallback.

## Time domain: what is and is not reduced

**Port count is not state count.** Hiding a port does not remove capacitor
voltages, inductor currents, mutual coupling modes, or thermal/hotspot states.
Even an exact one-port impedance may contain many coupled resonance poles.
These APIs perform frequency-domain boundary reduction only and cannot be
passed to the transient solver as a smaller circuit.

For a linear descriptor `E*ẋ + K*x = B*u`, an internal block can be eliminated
instantaneously only if its E rows **and columns** are zero and K_ii is
nonsingular. Then `x_i = K_ii \ (B_i*u - K_ie*x_e)` and the Schur complement
reduces K and B together; output matrices/direct feedthrough and original-state
reconstruction must also be transformed. General MNA constraints can require
descriptor-coordinate transformations and index checks. This feature does not
introduce another state eliminator beside the existing transient backend.

If E_ii is dynamic, exact elimination introduces rational frequency dependence,
equivalently convolution/memory kernels or a state-space realization that
retains the required poles. Arbitrary sampled S data alone do not specify a
unique causal, stable, passive time-domain realization or initial stored
energy. Approximate balanced/model-order reduction would require stability,
passivity and error verification over a specified band. Nonlinear hotspot
thermal states must remain even when their electrical ports are hidden.
Terminal impedances may themselves need dynamic states; frequency callbacks
are not arbitrary memoryless time-domain laws. Initial capacitor/inductor and
thermal states and source/terminal-noise transfer sensitivities remain part of
the full transient problem, not assumptions recoverable from reduced S.

## Reproducible validation and timing

Run the real, passive 64-resonator array example:

```
julia --startup-file=no --project=. examples/experiments/network_reduction.jl
julia --startup-file=no --project=. benchmark/reduction.jl
```

The example checks **actual** 64 × 64 × 81 → 2 × 2 × 81 shapes, equality with
direct reduced circuit evaluation, retained coupling/resonance sensitivity,
reciprocity/passivity, thermal equilibrium, and owned storage sizes. The
benchmark prints Julia/CPU/architecture/Julia-thread/BLAS-thread details, warms
each operation, and reports min/median/max of seven samples plus allocation
bytes. It separately measures sampled compilation, topology compilation,
full/reduced forcing sweeps, and batches of cached responses. Hardware, BLAS,
load conditioning, state dimension and port/state ratios affect performance;
these measurements are evidence for the fixture, not universal speed promises.
Tests in `test/reduction.jl` cover analytic open/short/matched feedback, retained
ordering, complex-reference conventions, shape/source/singular errors,
physical-scale correlated noise, equilibrium and circuit snapshot isolation.

An illustrative run on Apple M1, arm64 macOS, Julia 1.11.1, OpenBLAS ILP64,
one Julia thread and **one BLAS thread**, recorded these warm seven-sample
min/median/max times (seconds):

| Operation | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Sampled matched compilation | 0.000966 | 0.001090 | 0.002684 |
| Circuit topology snapshot | 0.000284 | 0.000294 | 0.000410 |
| Full 64-column sweep | 0.063407 | 0.073091 | 0.096135 |
| Compiled 2-column sweep | 0.027109 | 0.031664 | 0.043411 |
| 100 full cached responses, selecting two outputs | 0.033738 | 0.042406 | 0.048112 |
| 100 reduced cached responses | 0.000439 | 0.000486 | 0.000878 |

Owned sampled storage measured **5,392,239 → 8,655 bytes**, a 623× reduction
including metadata, versus a 1024× reduction in S elements alone. The actual
S array shape was 64 × 64 × 81 → 2 × 2 × 81; MNA remained 128-dimensional.
Median allocated bytes for full/compiled sweeps were 112,316,304 / 43,490,544.
These ratios concern this matched passive fixture, not arbitrary feedback
compilation or arbitrary circuit state reduction. The default eight-BLAS-thread
run was much more variable on the shared machine. To reproduce the
single-BLAS-thread configuration after package integration:

```
julia --startup-file=no --project=. -e 'using LinearAlgebra; BLAS.set_num_threads(1); include("benchmark/reduction.jl")'
```

## Exact topology simplification of netlists

```julia
simplified, map = simplify_netlist(netlist; keep=["out"], condense=true)
result = reconstruct(map, solve_ac(compile_netlist(simplified), frequency))
node_voltage(result, "internal_node")   # every original node and element
branch_current(result, "vsense")
```

`simplify_netlist` returns an ordinary `Netlist` usable by every analysis and a
`SimplificationMap`. All passes are exact algebraic identities of the MNA
equations; tests check every original node voltage and element current (DC, AC
and TD) to 1e-12 relative to the observable scale. Passes:

* **0 V shorts.** Unexcited V sources (`dc = ac = 0`, no nonzero waveform) merge
  their nodes. A merge is refused if it would join two pinned nodes, close a
  loop of shorts, make an inductor/source/opaque or kept element a self-loop,
  or remove the control of an F/H element. The short's current is recovered by
  KCL over the side of the short tree away from the representative node.
* **Series resistors** through unpinned nodes with exactly two resistor
  connections (divider weights recover the node), **parallel R/C/L** of the
  same kind (current shares `C_k/ΣC`, `L_eq/L_k`; inductors named by a K
  coupling are never merged), **dangling R/C/L** branches (zero current).
* **Source-free floating subgraphs** (no ground, source, pinned node or retained
  element) are removed and listed in `map.report.floating`. They make the
  original MNA singular, so their observables are undetermined and
  `reconstruct` raises `ArgumentError` for them.
* **Resistive static condensation** (`condense=true`): internal nodes touched
  only by resistors are eliminated by star-mesh transformation (Gaussian
  elimination of a Laplacian) in minimum-degree order. Eliminating a node with
  neighbor conductances `g_i`, `G = Σg_i` adds `g_i g_j / G` between neighbors:
  the Schur complement of a resistive Laplacian is again a Laplacian with
  nonpositive off-diagonals, emitted as positive resistors `rschur*` computed
  from products of positive numbers only (exact zeros are dropped). Fill is
  bounded by `max_degree` (default 8) and `fill_budget` (resistor count at most
  `(1 + fill_budget)` times its value before condensation, default 0.5).

Pinned nodes are never removed: ground, `keep` nodes, port nodes, nodes of
`reducible=false` elements and every terminal or control node of elements of
kinds other than R/L/C/V/I (treated as opaque and copied unchanged). Probes
belong in `keep`; `keep` entries naming elements keep them unmerged. Merged
elements are named `<first>#m`. Removed element names are rejected by
waveform overrides and initial-storage dictionaries of the simplified circuit.

Two passes change ill-posed originals into well-posed ones and are therefore
reported rather than silent: a dangling capacitor leaves its open node without
a DC reference in the original (`CircuitSolveError`), whereas the simplified
circuit gives the `f → 0` limit; parallel ideal inductors form a loop with an
indeterminate DC current, whereas the merged inductor has one. Both are exact
for AC (f > 0) and for transients without an initial circulating current.

`compile_models(assembly; simplify=true, keep=...)` (default `false`) applies
the same exact simplification to the base netlist, pinning every instance
terminal; removed nodes are then absent from the compiled circuit (use
`simplify_netlist` + `reconstruct` to recover them).

## PRIMA and SPRIM for linear circuits with ports

```julia
reduced = reduce_linear(circuit; probes=[("voltage", "out", "0"), ("current", "rs1")],
    options=ReductionOptions(rtol=1e-3, atol=1e-9, bandwidth=2e9, max_order=96,
        validation_points=16), method=:prima)   # or :sprim
solve_ac(reduced, frequency); solve_dc(reduced)
solve_transient(reduced, times; waveforms)     # ReducedTransientResult
passivity_check(reduced)
```

Inputs are the circuit's independent sources (netlist order), outputs the
probes. The MNA pencil is put in passive form (`G = D*K`, `C = D*E`, branch
rows negated) so that `G + Gᵀ ⪰ 0` and `C ⪰ 0` for R/L/C/V/I circuits. Block
Arnoldi builds an orthonormal basis of `(K + s0 E)⁻¹ B` and
`((K + s0 E)⁻¹ E)^k (K + s0 E)⁻¹ B` at several real expansion points (default
`2π·bandwidth·[0, 1/8, 1]`; a singular `s0 = 0` falls back to a small shift),
each factored once with a KLU `LinearSolveCache`. The congruence projection
`Gr = VᵀGV`, `Cr = VᵀCV`, `Br = VᵀDB` preserves `Gr + Grᵀ ⪰ 0`, `Cr ⪰ 0`.
SPRIM splits the basis into node-voltage and branch-current blocks, preserving
the 2×2 MNA structure (zero branch-branch block of `Gr`; `metadata.node_block`).

**Adaptive order.** After each round (one block per expansion point) the
reduced transfer is compared with the exact full transfer (one sparse complex
factorization per frequency) at `validation_points` log-spaced frequencies up
to `bandwidth`, plus DC when solvable, with the per-entry criterion
`abs(error) ≤ atol + rtol·max_band|H_entry|`. A failing round adds the exact
solution at the worst frequency (rational Krylov interpolation) and the next
Krylov blocks. Exceeding `max_order` raises `ReductionToleranceError`; nothing
unvalidated is returned. This is a sampled criterion, not a continuous-band or
waveform certificate.

**Passivity.** `passivity_check` tests the structure of the small reduced
matrices (eigenvalues of `(Gr + Grᵀ)/2` and `Cr`) and the sampled
positive-real condition `λmin(Hp + Hpᴴ) ≥ 0` of the power-conjugate port
transfer `Hp(jω) = Brᵀ(Gr + jωCr)⁻¹Br` (`uᵀy` is the power delivered by the
sources). For R/L/C/V/I circuits it must pass at construction, otherwise
`PassivityError` is thrown. Circuits with other element kinds are reduced and
validated but passivity is not claimed (`passivity_status = :not_claimed`).

Current probes support R/L/V/I elements; capacitor currents need a voltage
probe. `basis` (for `x ≈ V z`) is kept only with `keep_basis=true`.

### RC mesh benchmark

`benchmark/prima_mesh.jl`: 316×316 RC mesh (r = 1 Ω, c = 0.1 pF per node,
99 864 unknowns, 298 945 elements), four ports driven by pulse sources through
10 Ω, six probes (four port nodes, mesh center, one source-resistor current).
Apple M1 Max, Julia 1.11.1, one Julia/BLAS thread:

| Quantity | Value |
|---|---:|
| `compile_netlist` | 0.27 s |
| `reduce_linear` (PRIMA, rtol 1e-3, 2 GHz, 16 validation points) | 12.3 s, order 32 (2 rounds, 1 snapshot) |
| Max AC error, 11 off-grid frequencies, all probes | 1.0e-7 relative |
| Passivity | structure and sampled PR test pass |
| TD 386 trapezoidal steps, full sparse descriptor (`compile_td`, UMFPACK, factor reuse) | 3.14 s |
| TD same grid, reduced | 2.2 ms (**1444×**) |
| TD linear MNA solver (KLU, all element currents) | 6.9 s (3163×) |
| Max waveform mismatch per probe | 1.2e-4 relative |

The reduction itself costs about four full transient runs here (it is dominated
by the 17 exact complex validation factorizations); it pays off for repeated
transients, long simulations, parameter sweeps of the sources, or AC sweeps.

### PRIMA blocks inside nonlinear circuits (`port_block`, W3-1)

A reduced circuit whose inputs are voltage sources at its ports is a port
admittance:

```julia
r = reduce_linear(network; probes=[("current", "vp1"), ("current", "vp2")], options)
m = port_block_matrices(r)        # E, A, B, C, D, ports, sources, validated, passivity
block = port_block(r)             # LinearStateSpaceBlock (contract W3-1, modeling/blocks/state_space.jl)
inst = port_block_instance("xblk", r; ports=[("a0", "0"), ("b", "0")])  # state_space_instance(name, port_block(r); ports)
```

`port_block_matrices` is the power-conjugate realization `E ẋ = A x + B v`,
`i = C x + D v` with `E = Cr`, `A = -Gr`, `B = Br`, `C = Brᵀ`, `D = 0`: port
voltages in, currents *into the block* out. The congruence projection uses the
same basis for inputs and outputs, so `Y(s) = C(sE - A)⁻¹B` matches the full
port-admittance moments at every expansion point and is passive by
construction for R/L/C/V/I networks; it needs no output probes. `validated` is
`true` when every port-source current was a `reduce_linear` probe, i.e. the
admittance entries were part of the sampled-band check. Current-source inputs
are rejected (they are not admittance ports). `port_block(r)` (Agent L) builds
the `LinearStateSpaceBlock` from the probe outputs (`C = -Lr` for V ports, and
current-source ports as algebraic states); `port_block_instance` binds it with
`state_space_instance` and raises `ArgumentError` in builds without the W3-1
API. Test: `test/analysis/nonlinear_mor.jl` compares `Y(jω)` of a 60-section
two-port against the exact DC/AC port currents (`rtol 1e-4`), checks sampled
positive-realness, and (when W3-1 is present) `block_admittance` of
`port_block(r)` and a diode-loaded nonlinear TD of the block against the full
network.
