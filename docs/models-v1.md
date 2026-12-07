# Shared linear model catalog: V1

V1 provides eight reusable linear models in [the catalog](../models/catalog.toml),
with trusted Julia definitions under [primitives](../models/primitives) and
[RF models](../models/rf). The consolidated catalog also contains the four
[nonlinear primitives](nonlinear-models.md); the table below describes only V1's
linear subset.
Each assembled circuit has **one real descriptor**, used by transient TD,
stationary AC and exact linear harmonic balance. These are not three
independently maintained device implementations.

This is the first implementation slice of the
[joint-model architecture](model-language-architecture.md), not its complete
nonlinear or ModelingToolkit frontend. Runtime dependencies remain Julia
standard libraries. Existing netlist, network and nonlinear HB APIs remain
available separately.

## Start with the review plots

- [Amplifier review gallery](../examples/plots/model_catalog_review.html):
  intrinsic/matched-load gain, phase, zero-state startup, and settled TD versus
  harmonic balance, with analytical references.
- [Standalone amplifier SVG](../examples/plots/model_catalog_amplifier.svg).
- [Executable catalog example](../examples/experiments/model_catalog.jl).
- [Plot generator](../examples/experiments/model_catalog_plots.jl).

From the project root:

```sh
julia --project=. examples/experiments/model_catalog.jl
julia --project=. examples/experiments/model_catalog_plots.jl
```

The plot generator uses gain 3, a 2 MHz pole, a 2 V peak/1 MHz source at
30-degree phase, and explicit 50-ohm source/load resistors. On Julia 1.11.1,
the measured maximum errors were:

| Check | Maximum error |
| --- | --- |
| Complex voltage gain versus the analytical pole | `1.49e-15` |
| AC peak phasor versus twice the positive-frequency harmonic coefficient | `0 V` |
| Zero-state TD startup versus the analytical solution | `2.08e-7 V` |
| Settled TD versus the harmonic waveform | `6.14e-8 V` |

The maximum integration step is 0.125 ns; the TD checks require errors below
`1e-5 V`. These are agreement checks for this example, not a general error
bound, hardware qualification or performance comparison.

## Individual models

All eight linear entries declare `td`, `ac` and `linear_hb`. Versions are explicit;
all shipped entries are version 1. Bare numerical overrides are in the
declared SI units.

| ID | Named ports | Parameters | Equations / interpretation |
| --- | --- | --- | --- |
| `electrical.resistor` | `branch` | `r > 0`, ohms | `v = r*i` |
| `electrical.inductor` | `branch` | `l > 0`, henries | `v = l*di/dt` |
| `electrical.capacitor` | `branch` | `c > 0`, farads | `i = c*dv/dt` |
| `electrical.series_rlc` | `branch` | positive `r`, `l`, `c` | Actual series R/L/C primitives assembled through the meta-component hierarchy |
| `rf.attenuator` | `input`, `output` | `0 <= amplitude <= 1`, `z0 > 0` ohms | Reciprocal matched wave transmission; `S12 = S21 = amplitude`, zero reflections |
| `rf.amplifier.lowpass` | `input`, `output` | `gain > 0`, `pole > 0`, `z0 > 0` | `S21(s) = gain*pole/(s+pole)`, other S entries zero; explicit reservoir required |
| `rf.circulator` | `p1`, `p2`, `p3` | `z0 > 0` ohms | Ideal lossless routing `1 -> 2 -> 3 -> 1` |
| `rf.circulator.lowpass` | `p1`, `p2`, `p3` | `0 <= amplitude <= 1`, `pole > 0`, `z0 > 0` | `S(s) = amplitude*pole/(s+pole)*P`, where `P` is the cyclic routing matrix |

**`pole` is an angular rate in radians/second, not Hz.** For a 2 MHz corner,
use `pole = 2pi * 2e6`. The attenuator/circulator `amplitude` is a linear wave
amplitude, not dB. For a positive attenuation of `loss_db`, use
`amplitude = 10^(-loss_db/20)`.

The amplifier is a deterministic functional realization, not a transistor,
compression, saturation or quantum-amplifier model. Both circulators are ideal
mathematical realizations, not fitted ferrite devices or a reproduction of a
particular published wideband circulator.

### Physical states and energy

Primitive capacitor/inductor storage is `c*v^2/2` and `l*i^2/2`.
The RF definitions retain real wave states rather than storing an unrelated
frequency response:

- Amplifier: `dz/dt = pole*(a1-z)` and `b2 = gain*z`.
  Its checked storage certificate is `W = gain^2*z^2/pole`.
  Reservoir supply is `(gain^2-1)*a1^2`, and dissipation is
  `gain^2*(a1-z)^2 + a2^2`.
- Low-pass circulator: `dz/dt = pole*(a-z)` and
  `b = amplitude*P*z`. Its certificate is
  `W = amplitude^2*dot(z,z)/pole`, with dissipation
  `amplitude^2*sum(abs2,a-z) + (1-amplitude^2)*sum(abs2,a)`.
- Memoryless attenuator: dissipation is
  `(1-amplitude^2)*sum(abs2,a)`. The exact thru at amplitude 1 and the ideal
  circulator are lossless and have no internal states.

These certificates implement `dW/dt = P_rf + P_supply - P_dissipation`.
The reservoir is an explicit identifier and signed energy bookkeeping
contract, **not a simulated DC supply, efficiency model or noise bath**.
In particular, the amplifier's signed supply can be negative when gain is
below one; V1 still requires the explicit binding for that catalog entry.

## Run one circuit in TD, AC and linear HB

```julia
using CircuitDynamics

registry = load_model_catalog()
model_ids(registry)  # sorted (id, version) pairs

amplifier = instantiate_model(
    registry, "rf.amplifier.lowpass", "xamp";
    version=1,
    parameters=Dict(
        "gain" => SIValue(3, :one),
        "pole" => SIValue(2pi * 2e6, :radian_per_second),
        "z0" => SIValue(50, :ohm)),
    ports=Dict(
        "input" => ("input", "0"),
        "output" => ("output", "0")),
    reservoir="external_supply")

base = parse_netlist("""
Vdrive drive 0 DC 0 AC 2 30
Rsource drive input 50
Rload output 0 50
""")
circuit = compile_models(ModelAssembly(registry, base; instances=[amplifier]))

ac = solve_ac(circuit, Frequency([1e6]))
hb = solve_harmonics(circuit, 1e6, 3)
times = collect(range(0, 4e-6; length=1601))
td = solve_transient(circuit, times;
    waveforms=Dict("vdrive" => SinusoidalSource(2, 1e6; phase=pi/6)),
    initial=Dict(), maxstep=1 / (8000 * 1e6))

ac_peak = node_voltage(ac, "output")[1]
hb_coefficient = node_voltage(hb, "output")[2]  # column 1 is DC
@assert isapprox(ac_peak, 2hb_coefficient; atol=1e-10, rtol=0)

waves = model_waves(td, "xamp", "output")
internal_states = model_state(td, "xamp")  # state x time
power = model_power(td, "xamp")            # RF/supply/dissipation in watts
intrinsic_s = model_scattering(amplifier, Frequency([1e6]))
```

The compiled descriptor is `E*dx/dt + K*x = source(t)`. AC solves
`(K + j*2pi*f*E)*X = source`, while linear HB solves its DC and harmonic
blocks with explicit Fourier normalization. TD integrates the same descriptor
without inverting a singular circuit `E`.

`ModelAssembly` also accepts a hierarchical base netlist. Model instances,
parameters, definitions and numerical realizations are copied into owned
assembly/compiler snapshots. Recompile to apply deliberate model changes.
Do not modify the compiled matrices in place.

### Loading, waves and source conventions

Every port binding is an oriented `(positive, negative)` node pair.
RF current is positive **entering the device**. For a positive real reference
`R`:

```text
a = (v/sqrt(R) + sqrt(R)*i)/2
b = (v/sqrt(R) - sqrt(R)*i)/2
v*i = a^2 - b^2
```

Waves have units `sqrt(watt)`. A reference is coordinate metadata, **not a
hidden physical load**. Add actual source/load resistors, as above.
`model_scattering` is intrinsic `output x input x frequency` S data;
loaded circuit node ratios are different observables. For the matched
amplifier example, `Vout/Vin = S21`, but `Vout/Vdrive = S21/2`.
The ideal circulator sends an incident wave at `p1` to `p2`; with a matched
50-ohm Thevenin source and matched loads, the receiving voltage is half the
source voltage.

AC values are **peak phasors**; AC-card phases are in degrees.
Positive-frequency HB coefficients are **half peak**:

```text
x(t) = X0 + 2*real(sum(Xk*exp(j*k*2pi*f0*t)))
```

`SinusoidalSource(A, f; phase, offset)` means
`offset + A*cos(2pi*f*t + phase)`; its phase is in **radians**.
AC cards do not implicitly create TD waveforms. TD defaults to DC sources.
`initial=nothing` initializes equilibrium for the source at the first time;
`initial=Dict()` requests zero stored coordinates, with algebraic constraints
solved consistently. Use `circuit.storage_names` and `circuit.storage_units`
to inspect initialization keys and units; for example,
`initial=Dict("xamp.z1" => 0.0)` sets this amplifier's filtered-wave state.
TD of these linear catalog models uses the fixed-step linear descriptor
integrator, which has no adaptive error estimator: refine the output spacing
and maximum step and check convergence. (Assemblies with nonlinear or
N-terminal devices compile to `CompiledNonlinearCircuit`, whose TD is adaptive
and LTE-controlled.) Write `8000 * f0`,
not `8000f0`: the latter is a Julia Float32 literal.

`model_waves` returns voltage, current, incoming/outgoing waves and reference;
`model_state` returns declared RF state coordinates. Memoryless RF models
return zero state rows. Lumped catalog models elaborate into primitive
branches; inspect those with `node_voltage`/`branch_current`, rather than RF
state/wave accessors.

`model_power` uses instantaneous watts for TD and normalized per-frequency
average contributions for AC/DC/HB. Its `reservoir` field is the binding
identifier, not a power vector. `supply` and `dissipation` carry the latter.
Frequency-result `average` sums RF harmonic contributions for HB, but is
`nothing` for a multi-frequency AC sweep: independent experiments must not be
added together.

## Authoring another linear model

[Catalog metadata](../models/catalog.toml) — generated from each model's
`_declare_catalog!` declaration next to its factory (`write_model_catalog`
regenerates the file; a test keeps it in sync) — records schema version, stable
ID/version, description, parameter units/defaults/bounds, oriented ports and
references, capabilities, validity, energy contract and noise status.
Unknown/missing schema fields and wrong unit tags are rejected.
`SIValue` checks an explicit unit tag; it is not a general unit-conversion or
symbolic dimensional-analysis system. Plain numbers and supported scalar
parameter expressions use the declared SI units.

A trusted factory returns either:

1. `MetaComponent`: actual R/L/C composition with no hidden independent
   sources, reusing the existing hierarchy/parameter parser; or
2. `RealMultiport(E, A, B, C, D, references; ...)`:
   `E*dz/dt = A*z + B*a`, `b = C*z + D*a`.

RF references must be fixed positive real impedances. Stateful `E` must be
invertible; the promised stable realization requires left-half-plane poles.
Passivity/losslessness is not just metadata: the constructor checks a
positive-semidefinite quadratic storage/dissipation certificate. Active or
unverified models require an explicit reservoir. Circuit compilation retains
port currents and wave constraints directly; it does **not** invert `I-D` or
`I+D`, which can be singular for valid ideal devices.

For project-specific models, construct a `ModelDefinition` and use
`register_model!(registry, definition)`. A separate TOML catalog can be loaded
with `load_model_catalog(path; definitions=trusted_factory_mapping)`.
The loader selects explicitly supplied factory functions; it does not execute
arbitrary expressions from model metadata. Adding a new built-in requires a
factory, catalog entry, and analytical/TD/AC/HB/energy/failure tests.

## Validation

At the original V1 checkpoint, executed on **Julia 1.11.1**:

- **2033/2033 default core assertions passed**, including **430 new model
  assertions** and existing hierarchy, transient, HB, noise and hotspot tests.
- **240 optional-backend assertions passed** in the pinned environment
  (238 in its main testset plus two extension-activation assertions).
- The catalog integration example, SI-tagged documentation workflow and
  analytical plot checks passed.

The model tests are [catalog contracts](../test/models/catalog.jl),
[shared circuit/physics checks](../test/cross_domain/model_circuit.jl) and
[required failure cases](../test/models/invalid.jl). They cover actual RLC
elaboration parity, all circulation directions/reflections, loaded amplifier
step response, physical descriptor residuals, initialization, energy supply,
unit/schema errors and independent snapshots. TD/Fourier full-state errors
decrease approximately fourfold when samples per cycle double for the dynamic
models; ideal circulation agrees to approximately `2e-15`.

Run the default suite with:

```sh
julia --project=. test/runtests.jl
```

Optional setup is documented in the
[Symbolics/SciML guide](optional-linear-backends.md).
Julia 1.10/1.12 runtime qualification has not been performed; the existing
minimum compatibility declaration is retained, not claimed newly certified.

## Explicit V1 limits

- **No JPA or KTWPA yet.** The subsequent
  [nonlinear primitive foundation](nonlinear-models.md) provides shared
  Josephson phase and kinetic flux models on a separate nonlinear circuit
  path. Neither increment includes full parametric amplifiers, pump depletion,
  signal/idler sideband analysis, quasiperiodic HB or quantum noise.
- `linear_hb` is an exact LTI harmonic solve, not a new nonlinear Newton HB
  implementation. Passing a compiled model circuit to nonlinear `HBProblem`
  is rejected; the existing nonlinear netlist/network APIs remain separate.
- Model-circuit TD runs on the unified nonlinear engine (fixed steps at the
  requested outputs unless `maxstep` is smaller): constants, every source law
  (`SinusoidalSource`, PULSE/`PulseSource`, PWL, EXP, SFFM) and callables
  `t -> value` are supported and breakpoints are honoured. Callbacks and
  hotspot attachments are rejected.
- No automatic thermal or active model noise. `model_noise` explicitly
  rejects inference, including for passive catalog elements.
- No fitted frequency tables, exact delays, complex/frequency-dependent RF
  references, arbitrary descriptor-index reduction or sparse scalability.
- The optional Symbolics/SciML adapters support their original linear
  netlist path, not `CompiledModelCircuit`; unsupported calls are rejected.
- These models do not certify real hardware behavior, switching dynamics or
  closed-loop stability merely because an individual realization is stable.

The [architecture proposal](model-language-architecture.md) covers the next
nonlinear/storage-authoring stages and their research references.
