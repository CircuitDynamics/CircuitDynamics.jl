# Validation studies

```@meta
Description = "Validation studies for CircuitDynamics.jl: resonators against closed-form results, an LC ladder against the telegrapher equations, model-catalog and nonlinear-model agreement across TD, AC and HB."
```

The repository's `examples/` folder contains longer studies that compare
CircuitDynamics.jl with closed-form or independently computed references.
Each runs from the repository root with
`julia --startup-file=no --project=. examples/<name>.jl`, needs no plotting
package, and writes self-contained HTML/SVG reports to `examples/plots/`. The
test suite runs reduced versions of them.

## Series RLC two-port

`examples/rlc_resonator.jl` and `examples/netlist_resonator.jl` build a series
R–L–C branch (5 Ω, 1 µH, 1 pF) between two 50 Ω ports, once with the
[`series_rlc`](@ref) network constructor and once from R/L/C netlist cards,
and compare frequency response, thermal noise and harmonic steady state.

| Quantity | Result |
|---|---:|
| Resonance ``1/(2\pi\sqrt{LC})`` | 159.154943 MHz |
| Unloaded Q ``\sqrt{L/C}/R`` | 200 |
| Loaded Q ``\sqrt{L/C}/(R + 100\ \Omega)`` | 9.523810 |
| Peak ``S_{21}`` | −0.423786 dB |
| Loaded half-power bandwidth | 16.711269 MHz |
| Matched-source noise figure at 290 K | 0.413927 dB |
| Netlist two-port against the analytic network (10001 samples) | 6.6·10⁻¹⁵ |
| Capacitor voltage under 1 V peak drive | 9.523810 V peak |

The netlist version also integrates 100 periods in the time domain and
compares the settled fundamental with AC and HB: the relative error falls
from 1.6·10⁻³ to 9.8·10⁻⁵ as the step goes from 200 to 800 samples per
period, about fourfold per halving (second-order convergence).
[`SeriesRLC`](@ref), [`rlc_impedance`](@ref), [`rlc_admittance`](@ref),
[`resonance_frequency`](@ref) and [`quality_factor`](@ref) provide the analytic
quantities.

## Parallel and coupled resonators

`examples/parallel_rlc.jl` drives a parallel RLC tank (100 kΩ, 1 µH, 1 pF)
from a current source; the impedance peak at 159.154943 MHz equals the loss
resistance, the unloaded Q is 100 and the half-power bandwidth 1.591549 MHz.
`examples/coupled_resonators.jl` couples two such tanks through a capacitor
and resolves the hybridized modes. `examples/resonator_hybridization.jl`
excites the coupled pair with a pulse in the time domain and compares the
transient spectrum with the frequency-domain response, distinguishing a pulse
spectrum from harmonic-balance coefficients and port loading from natural
poles.

## LC ladder against the telegrapher equations

`examples/telegraph_ladder.jl` builds a 100-section LC ladder for a lossless
2 m line (250 nH/m, 100 pF/m: ``Z_0 = 50`` Ω, delay 10 ns) between a 25 Ω
source and a 100 Ω load, and compares it with an exact solution of the
continuous telegrapher equations driven by the same smooth 8 ns pulse.

| Comparison | Peak-normalized voltage error |
|---|---:|
| Single-pulse transient against the exact PDE (worst of input, midpoint, load) | 0.40 % |
| Change of the transient when the time step is halved | 0.012 % |
| Periodic HB against the exact periodic PDE | 0.40 % |
| Settled periodic transient against the exact periodic PDE | 0.41 % |

The remaining 0.4 % is the spatial discretization of the ladder, not the
integrator. `examples/reduced_transmission_line.jl` reduces a 1000-cell
version of the line with the reduced transient compiler (see
[Model reduction](../reduction.md#Reduced-transient-models)).

## Model catalog and nonlinear models

`examples/model_catalog.jl` runs the RF amplifier of the
[model catalog](../catalog.md) in AC, linear harmonics and transient analysis:
the complex gain matches the analytic pole to 1.5·10⁻¹⁵, AC and harmonic
coefficients agree exactly, and the transient matches the analytic start-up
and the harmonic waveform to 2·10⁻⁷ V.
`examples/nonlinear_integration.jl` compares a settled transient with
harmonic balance and biased AC with the analytic differential law for the
four nonlinear catalog primitives (see
[Model catalog](../catalog.md#Nonlinear-primitives)).
`examples/metacomponents.jl` checks that hierarchical designs give the same
AC, transient and harmonic results as manually flattened circuits.

See [Tutorials](../examples.md) for the executed tutorials.
