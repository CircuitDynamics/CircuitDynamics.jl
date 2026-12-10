# Superconducting nanowires

```@meta
Description = "Simulate superconducting nanowire single-photon detectors (SNSPD) and nanocryotrons (nTron) in Julia with reduced-order electrothermal models, moving-boundary hotspots in netlists, and frozen-state RF networks."
```

[SuperconductingDevices.jl](superconducting.md), the superconducting-device
package of the CircuitDynamics.jl repository, provides three related nanowire
models (load it with `using SuperconductingDevices`):

| Model | Entry points | Physics |
|---|---|---|
| Lumped electrothermal wire | [`Nanowire`](@ref), [`SNSPD`](@ref), [`simulate_snspd`](@ref) | kinetic inductance, one local thermal node, temperature- and current-dependent resistance |
| Thermally gated and galvanic nTron | [`NTron`](@ref), [`GalvanicNTron`](@ref), [`simulate_ntron`](@ref) | gate and channel wires with a thermal link; `GalvanicNTron` adds the shared electrical junction |
| Moving-boundary hotspot in a netlist | [`HotspotModel`](@ref), [`HotspotAttachment`](@ref), `solve_transient(...; nanowires=...)` | the `nanowireDynamic` switching and resistance-growth equations of the MIT-licensed [snspd-spice](https://github.com/qnngroup/snspd-spice) library |

All three run on the shared adaptive transient engine as event devices (see
[Transient analysis](transient.md#Events-and-event-devices)).

!!! note "Scope"
    These are reduced-order models for circuit studies. They are not
    distributed hotspot solvers or calibrated detector models, and their
    responses are not predictions of detection efficiency, timing jitter or
    photon-energy thresholds. Parameters in the examples are illustrative,
    not fitted material constants. The models and their sources are reviewed
    in the repository's design record
    [`docs/design/nanowire-literature.md`](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/docs/design/nanowire-literature.md).

## Lumped SNSPD

```julia
using CircuitDynamics, SuperconductingDevices

wire = Nanowire(inductance=80e-9, heat_capacity=2e-18, thermal_conductance=2e-9,
    bath_temperature=2, critical_temperature=8, critical_current=25e-6,
    normal_resistance=1000)
detector = SNSPD(wire; bias_current=22.6e-6, load_resistance=50)
times = collect(range(0, 30e-9; length=601))
trace = simulate_snspd(detector, times; photons=[EnergyPulse(2e-9, 5e-12, 1.28e-19)])
```

An ideal current source ``I_b`` feeds the wire (kinetic inductance ``L``,
resistance ``R(I, T)``) in parallel with a load ``R_L``:

```math
V = R_L (I_b - I), \qquad L\frac{dI}{dt} = V - I R(I, T), \qquad C\frac{dT}{dt} = I^2 R(I, T) + P_\text{optical} - G (T - T_\text{bath}).
```

Absorbed optical energy ([`EnergyPulse`](@ref)`(start, duration, energy)`)
heats the thermal node only; it does not force the wire normal. Switching
follows when heating lowers the local critical current below the wire
current, and is sustained by Joule heating. The heat capacity is that of an
effective heated volume.

**Constitutive laws.** The critical current is
``I_c(T) = I_{c0}\,[1 - (T/T_c)^2]^{3/2}`` below ``T_c`` and zero above. The
resistance is a reversible transition between `residual_resistance` (default
0) and `normal_resistance`, driven by the larger of a thermal fraction (width
`temperature_width = 0.05`) and a current fraction (width
`current_width = 0.02`) with a smoothstep profile; below both transitions the
resistance is exactly the residual value. Inductance and heat capacity are
constant. The keywords `critical_current_law(wire, T)`,
`resistance_law(wire, I, T)` and `heat_loss_law(wire, T)` replace the
corresponding laws; they must be deterministic and generic in the number
type.

## nTron models

[`NTron`](@ref)`(gate, channel; channel_bias_current, thermal_coupling, ...)` is
a thermally gated surrogate: the gate and channel are independent electrical
branches whose thermal nodes exchange heat through a conductance ``K``. A
[`CurrentPulse`](@ref) increments the gate source.

[`GalvanicNTron`](@ref)`(gate, channel; channel_bias_current, thermal_coupling=0, ...)`
adds the shared junction of a physical three-terminal device: gate and drain
currents enter the junction and the source carries ``I_s = I_g + I_d``. The
channel inductance and resistance are split between the drain and source
segments (`drain_inductance_fraction`, `drain_resistance_fraction`, default
one half), and the state is ``[I_g, I_d, T_g, T_\text{ch}]``:

```math
\begin{bmatrix} L_g + L_s & L_s \\ L_s & L_d + L_s \end{bmatrix}
\begin{bmatrix} \dot I_g \\ \dot I_d \end{bmatrix} =
\begin{bmatrix} V_g - R_g I_g - R_s I_s \\ V_d - R_d I_d - R_s I_s \end{bmatrix}.
```

Neither model resolves current crowding at the choke, spatial heat diffusion
or separate electron and phonon temperatures.

## Simulation options and results

```julia
simulate_snspd(device, times; photons=EnergyPulse[], initial=nothing, options...)
simulate_ntron(device, times; gate_pulses=CurrentPulse[], gate_photons=EnergyPulse[],
    channel_photons=EnergyPulse[], initial=nothing, options...)
```

| Option | Default | Meaning |
|---|---:|---|
| `rtol` | `1e-5` | relative accuracy |
| `atol_current` | `1e-11` A | absolute current tolerance |
| `atol_temperature` | `1e-6` K | absolute temperature tolerance |
| `maxstep` | span/50 | maximum step (s) |
| `minstep` | `0` (engine default) | minimum step (s) |
| `maxsteps` | `1_000_000` | limit on attempted steps |

The models integrate with variable-order BDF (`method=:gear`) and every pulse
edge is a breakpoint; deposited energy enters as the exact cumulative pulse
energy, so even very short pulses deposit exactly their energy. Default
initial states use bath temperatures and a resistive current-divider estimate
of the currents (not a nonlinear DC solve); pass `initial`
(`[I, T]` for an SNSPD, `[Ig, Ic, Tg, Tc]` for an nTron) when a different
operating point is needed. Failures raise [`NanowireIntegrationError`](@ref);
no partial trace is returned.

A [`NanowireTrace`](@ref) holds the time, state, current, temperature,
resistance, output voltage and the power flows (Joule, bath, optical,
coupling, source, load) together with the deposited energy, so that the energy
balance can be checked. For a `GalvanicNTron`, `trace.metadata` also gives the
source current, junction voltage and segment resistances.

## Hotspots in netlists

A moving-boundary hotspot can be attached in series with any inductor of a
linear netlist without rewiring the circuit:

```julia
circuit = compile_netlist("examples/netlists/snspd_readout.cir")
wire = HotspotModel(kinetic_inductance=200e-9)
trace = solve_transient(circuit, range(0, 100e-9; length=2001);
    nanowires=Dict("lwire" => HotspotAttachment(wire; trigger_source="iphoton")),
    maxstep=0.1e-9)
node_voltage(trace, "readout"); branch_current(trace, "lwire")
hotspot_resistance(trace, "lwire")
```

The host branch becomes ``v = L\,dI/dt + R_\text{hs} I``. In the normal state
the resistance grows by the moving-boundary law; the wire switches when
``|I| - I_\text{sw} + g\,|I_\text{ph}| > 0`` (default trigger gain 10, with
``I_\text{ph}`` the named trigger current source) and retraps when
``|I| < I_\text{hs}``, resetting the resistance to zero. The resistance is
bounded by the normal-wire resistance through logged bound events; currents
are never clamped. The host inductance must equal the model's
`kinetic_inductance` (constant inductance is a reduction of the upstream
nonlinear flux law). The trigger term is a switching stimulus inherited from
the upstream model, not an energy-deposition equation.

The underlying equations are available directly: [`MovingBoundaryNanowire`](@ref)
(with the upstream default geometry and material parameters),
[`moving_boundary_scales`](@ref), [`moving_boundary_rate`](@ref),
[`moving_boundary_transition`](@ref) and [`moving_boundary_correct`](@ref).

## Frozen-state RF networks

[`nanowire_impedance`](@ref)`(wire, f; current, temperature)` returns the
series impedance ``Z(f) = R(I_0, T_0) + j 2\pi f L`` at a frozen operating
state, and [`nanowire_network`](@ref) wraps it as a two-port (or, for a
`GalvanicNTron`, a gate/drain/source three-port) for RF analysis. These are not
small-signal linearizations: the resistance is frozen, so electrothermal
feedback is not included.

## Validation

`test/cross_domain/galvanic_ntron.jl` compares the constant-resistance
electrical solution with a matrix exponential and checks terminal power,
magnetic and thermal energy and refinement. The adaptive engine reproduces
recorded reference waveforms of the SNSPD, nTron and galvanic nTron examples
to about 10⁻¹³ A and 10⁻⁶ K, and the netlist hotspot examples with identical
event sequences. The repository examples `examples/snspd.jl`,
`examples/ntron.jl`, `examples/experiments/galvanic_ntron.jl` and
`examples/experiments/snspd_netlist.jl` reproduce the figures.
