# Model catalog

```@meta
Description = "The versioned CircuitDynamics.jl model catalog: linear RLC primitives, RF attenuators, amplifiers and circulators, nonlinear diode, capacitor, Josephson junction and kinetic inductor, and SPICE device models."
```

[`load_model_catalog`](@ref) returns a [`ModelRegistry`](@ref) of trusted,
versioned [`ModelDefinition`](@ref)s. Each definition declares SI-unit
parameters with defaults and bounds, oriented ports or terminals,
capabilities (DC, AC, TD, HB), a validity statement, an energy contract and a
noise status. [`instantiate_model`](@ref) binds parameter overrides and nodes
into an owned [`ModelInstance`](@ref); instance names start with `x`.

```julia
registry = load_model_catalog()
model_ids(registry)                      # sorted (id, version) pairs
amplifier = instantiate_model(registry, "rf.amplifier.lowpass", "xamp";
    parameters=Dict("gain" => SIValue(3, :one),
        "pole" => SIValue(2pi * 2e6, :radian_per_second), "z0" => SIValue(50, :ohm)),
    ports=Dict("input" => ("input", "0"), "output" => ("output", "0")),
    reservoir="external_supply")
```

Bare numbers are interpreted in the declared SI units; [`SIValue`](@ref)
additionally checks an explicit unit tag. [`load_nonlinear_catalog`](@ref)
returns a view with the nonlinear primitives (`nonlinear.*`). The SPICE device models
(`spice.*`) are described in [Devices](devices.md#SPICE-compact-models).

## Linear and RF models

| Id | Ports | Parameters | Behaviour |
|---|---|---|---|
| `electrical.resistor` | `branch` | `r > 0` (Ω) | ``v = r i`` |
| `electrical.inductor` | `branch` | `l > 0` (H) | ``v = l\, di/dt`` |
| `electrical.capacitor` | `branch` | `c > 0` (F) | ``i = c\, dv/dt`` |
| `electrical.series_rlc` | `branch` | `r`, `l`, `c > 0` | series R, L and C primitives |
| `electrical.lossy_capacitor` | `branch` | `capacitance` (F), `conductance` (S) | ``Q = C v`` with parallel leakage ``I = G v`` |
| `rf.attenuator` | `input`, `output` | `0 ≤ amplitude ≤ 1`, `z0 > 0` (Ω) | reciprocal matched transmission ``S_{12} = S_{21} =`` `amplitude` |
| `rf.amplifier.lowpass` | `input`, `output` | `gain > 0`, `pole > 0` (rad/s), `z0` | ``S_{21}(s) = \text{gain}\cdot\text{pole}/(s + \text{pole})``; active, needs a reservoir |
| `rf.circulator` | `p1`, `p2`, `p3` | `z0` | ideal lossless routing 1 → 2 → 3 → 1 |
| `rf.circulator.lowpass` | `p1`, `p2`, `p3` | `amplitude`, `pole`, `z0` | ``S(s) = \text{amplitude}\cdot\text{pole}/(s + \text{pole})\cdot P`` with the cyclic routing matrix ``P`` |

`pole` is an angular rate in rad/s (a 2 MHz corner is `pole = 2pi * 2e6`), and
`amplitude` is a linear wave amplitude (`10^(-loss_db/20)` for a loss in dB).
The amplifier is a functional model, not a transistor or compression model;
the circulators are ideal mathematical realizations.

**Waves and energy.** RF ports use power waves on a real reference ``R``,
``a = (v/\sqrt R + \sqrt R\, i)/2``, ``b = (v/\sqrt R - \sqrt R\, i)/2``, with
current positive into the device. The reference is coordinate metadata, not a
hidden load: add source and load resistors explicitly. Stateful RF models keep
real wave states and a checked storage certificate, so that
``dW/dt = P_\text{RF} + P_\text{supply} - P_\text{dissipation}``. The reservoir of
an active model is a bookkeeping identifier, not a simulated supply.

**Analyses.** A linear catalog assembly compiles to one descriptor shared by
transient, AC and linear harmonics, with accessors for model quantities:

```julia
base = parse_netlist("""
Vdrive drive 0 DC 0 AC 2 30
Rsource drive input 50
Rload output 0 50
""")
circuit = compile_models(ModelAssembly(registry, base; instances=[amplifier]))
ac = solve_ac(circuit, Frequency([1e6]))
hb = solve_harmonics(circuit, 1e6, 3)
td = solve_transient(circuit, collect(range(0, 4e-6; length=1601));
    waveforms=Dict("vdrive" => SinusoidalSource(2, 1e6; phase=pi/6)),
    initial=Dict(), maxstep=1 / (8000 * 1e6))
model_waves(td, "xamp", "output")          # voltage, current, incident/outgoing waves
model_state(td, "xamp")                    # internal states × time
model_power(td, "xamp")                    # RF, supply and dissipated power (W)
model_scattering(amplifier, Frequency([1e6]))   # intrinsic S data
```

The transient of a linear catalog assembly uses fixed steps (one per output
interval, subdivided by `maxstep`) without local error control; refine the
step to check convergence. `initial=Dict()` requests zero storage, while
`initial=nothing` starts from equilibrium at the first source values. RF
catalog multiports can also be combined with nonlinear devices through their
admittance-form state-space realization ([`state_space_instance`](@ref); see
[Devices](devices.md#Linear-state-space-blocks)).

## Nonlinear primitives

All four entries have an oriented `branch` port, declare DC, AC, TD and HB,
and use one storage/static law for every analysis.

**`nonlinear.diode`**: `saturation_current` (A), `thermal_voltage` (V),
`ideality`, `capacitance` (F), `transit_time` (s).

```math
I(v) = I_s\,\mathrm{expm1}\!\left(\frac{v}{n V_t}\right), \qquad Q(v) = C v + \tau\, I(v).
```

Exponential overflow is rejected rather than clipped. There is no breakdown or
depletion capacitance (use `spice.diode` for those).

**`nonlinear.capacitor`**: `capacitance` (F) and `cubic` (F/V²).

```math
Q(v) = C v + \frac{\alpha}{3} v^3, \qquad C_\text{diff}(v) = C + \alpha v^2, \qquad W(v) = \tfrac12 C v^2 + \tfrac14 \alpha v^4 .
```

The [constitutive-model tutorial](examples/constitutive-model.md) builds this
law from a current–charge description.

## Package catalogs

Model packages add catalogs with [`register_catalog_model!`](@ref), usually in
their `__init__`; the registered models then belong to
[`load_model_catalog`](@ref)`()`, the default SPICE registry and
`BUILTIN_MODEL_FACTORIES`, and [`write_model_catalog`](@ref)`(path, catalog)`
writes the package catalog as TOML. The Josephson junction and the kinetic
inductor below are provided this way by
[SuperconductingDevices.jl](superconducting.md) (catalog `:superconducting`):
they are available after `using SuperconductingDevices`, and without it a
reference to their IDs fails with a message naming the package.

**`nonlinear.josephson_rcsj`**: `critical_current` (A), `resistance` (Ω),
`capacitance` (F). The junction phase ``\delta`` is an unknown of the circuit:

```math
i = I_c \sin\delta + \frac{v}{R} + C\frac{dv}{dt}, \qquad v = \frac{\Phi_0}{2\pi}\frac{d\delta}{dt}.
```

DC and AC require a strictly subcritical bias on the zero-well branch
(``|\delta_0| < \pi/2``); the small-signal inductance is
``L = \Phi_0 / (2\pi I_c \cos\delta_0)``. Transient analysis may cross phase
wells. Harmonic balance requires libration in the zero well (collocation phase
``|\delta| < \pi``, zero mean voltage); these are validity checks, not a
stability certificate.

**`nonlinear.kinetic_inductor`**: `geometric_inductance`,
`kinetic_inductance` (H), `current_scale` (A).

```math
L_\text{diff}(i) = L_g + L_k\left(1 + \frac{i^2}{I_*^2}\right), \qquad \lambda(i) = (L_g + L_k)\,i + \frac{L_k\, i^3}{3 I_*^2}.
```

The model is lossless and lumped (no heating, propagation or pump depletion).

```julia
using CircuitDynamics, SuperconductingDevices

registry = load_nonlinear_catalog()
junction = instantiate_model(registry, "nonlinear.josephson_rcsj", "xjj";
    parameters=Dict("critical_current" => SIValue(1e-6, :ampere),
        "resistance" => SIValue(1000, :ohm), "capacitance" => SIValue(1e-12, :farad)),
    ports=Dict("branch" => ("a", "0")))
circuit = compile_models(ModelAssembly(registry, parse_netlist("I1 0 a DC 0.3u");
    instances=[junction]))
op = solve_dc(circuit; rtol=1e-11)
ac = solve_ac(circuit, Frequency([3e9]); operating_point=op, sources=Dict("i1" => 1e-9))
hb = solve_hb(NonlinearHBProblem(circuit, 3e9, 15;
    source_spectra=Dict("i1" => vcat([0.3e-6, 0.09e-6], zeros(14))));
    operating_point=op, rtol=1e-10, atol=1e-12)
```

For transient initialization an explicit storage dictionary must give every
key of `circuit.storage_names`; alternatively supply a complete state or rely
on `initial=nothing`, which solves equilibrium at the first source values.

**Agreement.** For each primitive the repository example
`examples/experiments/nonlinear_integration.jl` compares a settled transient
with harmonic balance and biased AC with the analytic differential law. The
maximum settled TD/HB differences are 3.3·10⁻⁸ V (diode), 5.8·10⁻⁷ V
(capacitor), 3.5·10⁻¹¹ V (junction) and 2.4·10⁻⁹ V (kinetic inductor); the AC
relative errors are below 5·10⁻¹⁶.

## Adding models

Each shipped model declares its catalog entry next to its factory; the
checked-in TOML files `models/catalog.toml` and
`models/semiconductor/catalog.toml` are generated from these declarations by
[`write_model_catalog`](@ref), and a test keeps them in sync. A trusted factory
returns a [`MetaComponent`](@ref) (a composition of primitives), a
`RealMultiport` (a wave-domain state-space realization with a checked energy
certificate), a branch constitutive law, or a [`TerminalDevice`](@ref).

For project-specific models, build a [`ModelDefinition`](@ref) and call
[`register_model!`](@ref), or use [`register_device!`](@ref) for `@device`
models. A separate TOML catalog can be loaded with
`load_model_catalog(path; definitions=factories)`; the loader calls only the
supplied factory functions and never executes expressions from metadata. The
[constitutive-model tutorial](examples/constitutive-model.md) walks through a
complete definition. A package that ships models registers them with
[`register_catalog_model!`](@ref) (see [Writing a model package](superconducting.md#Writing-a-model-package)).
