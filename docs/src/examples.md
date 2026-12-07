# Examples

Every block below is executed when the documentation is built. Longer standalone
scripts live in the repository's `examples/` folder and run with
`julia --project=. examples/<name>.jl`.

## RC low-pass, three analyses on one circuit

```@example ex
using CircuitDynamics

deck = """RC low-pass
V1 in 0 DC 0 AC 1 PULSE(0 1 0 1n 1n 5m 10m)
R1 in out 1k
C1 out 0 1u
.op
.ac dec 5 1 10k
.tran 50u 5m
.end"""
run = run_netlist(deck)
ac = run["ac"]
tran = run["tran"]
(corner_gain = abs(ac["V(out)"][argmin(abs.(ac.scale .- 159.0))]),
 final_voltage = tran["V(out)"][end])
```

The −3 dB corner is ``1/(2\pi RC) \approx 159`` Hz, so the gain there is about 0.707.

## Tune an LC resonator to 600 MHz with forward-mode AD

Here the **circuit solver is the differentiable objective**: a 1 V AC source
drives a series resistor, inductor and capacitor. The inductor remains exactly
**10 nH**, while `ForwardDiff` tunes the capacitor from **3 pF** to about
**7.036193 pF**. A fixed **1 Ω** resistor regularizes the resonant solve without
moving the zero-reactance frequency.

The capacitor is parameterized as ``C = (1\,\mathrm{pF})\exp(\theta)`` so accepted
iterates stay positive. At each trial value we construct actual
[`NetlistElement`](@ref)s, [`compile_netlist`](@ref), and [`solve_ac`](@ref) at
600 MHz. The objective is the imaginary part of the solved input impedance:
``Z_\mathrm{in}=V(\mathrm{in})/[-I(\mathrm{Vdrive})]``. The minus sign matters:
SPICE's voltage-source branch current flows into the source, opposite to the
current delivered to the load.

```@example lc_ad
using CircuitDynamics, ForwardDiff

function reactance_at_target(theta)
    capacitance = 1e-12 * exp(theta)
    elements = NetlistElement[
        NetlistElement("Vdrive", :V, "in", "0"; ac=1),
        NetlistElement("Rseries", :R, "in", "inductor"; value=1.0),
        NetlistElement("Lfixed", :L, "inductor", "capacitor"; value=10e-9),
        NetlistElement("Ctune", :C, "capacitor", "0"; value=capacitance),
    ]
    circuit = compile_netlist(Netlist(elements))
    ac = solve_ac(circuit, Frequency([600e6]))
    impedance = only(node_voltage(ac, "in")) / -only(branch_current(ac, "vdrive"))
    return imag(impedance)
end

theta0 = log(3e-12 / 1e-12)
(initial_reactance_ohm = reactance_at_target(theta0),
 solver_gradient_ohm_per_log_C = ForwardDiff.derivative(reactance_at_target, theta0))
```

Ordinary floating-point calls and dual-valued calls use the same public
constructors and solve functions; the dual-valued capacitance is preserved
through the compiled descriptor and complex AC state. No LC formula or
example-only differentiation rule supplies this gradient.

The executable
[`examples/experiments/lc_forward_ad.jl`](https://github.com/itstorque/CircuitDynamics.jl/blob/main/examples/experiments/lc_forward_ad.jl)
applies Newton steps ``\theta \leftarrow \theta-X_\mathrm{in}/
(\partial X_\mathrm{in}/\partial\theta)`` with backtracking, stopping when
``|X_\mathrm{in}| \leq 10^{-10}\,\Omega``. Its history records the capacitance,
circuit reactance and solver-derived gradient at every accepted iterate:

```@example lc_ad
experiment = normpath(joinpath(dirname(pathof(CircuitDynamics)), "..",
    "examples", "experiments", "lc_forward_ad.jl"))
include(experiment)
data = LCForwardADExample.lc_tuning_demo()
@assert data.history[1].gradient ≈ ForwardDiff.derivative(reactance_at_target, theta0)
@assert abs(reactance_at_target(data.log_capacitance)) < 1e-9
(fixed_inductance_nH = data.inductance * 1e9,
 tuned_capacitance_pF = data.capacitance * 1e12,
 newton_steps = length(data.history) - 1,
 input_impedance_ohm = data.impedance,
 measured_resonance_MHz = data.resonance / 1e6)
```

```@example lc_ad
LCForwardADExample.write_plots(data, "assets"); # hide
nothing # hide
```

![Capacitance iterates and circuit-reactance convergence using ForwardDiff through the solver](assets/lc_forward_ad_tuning.svg)

The before/after traces below also come from solved voltages and currents.
The initial circuit resonates near 919 MHz; tuning moves its input-reactance
zero to 600 MHz, where its input impedance is 1 Ω. The resonant frequency is
**measured independently by bisection of circuit input reactance**, rather
than calculated from the component values.

![Circuit AC input reactance and impedance magnitude before and after tuning to 600 MHz](assets/lc_forward_ad_response.svg)

Finally, check the solver gradient against central finite differences in the
same logarithmic parameter. The familiar ``C=1/[(2\pi f)^2L]`` expression is
used **only as an independent verification after tuning**, never as the
objective, gradient, or measured resonance:

```@example lc_ad
h = 1e-5
finite_difference = (reactance_at_target(data.log_capacitance + h) -
                     reactance_at_target(data.log_capacitance - h)) / (2h)
analytic_capacitance = 1 / ((2pi * 600e6)^2 * 10e-9)
@assert isfinite(data.gradient) && data.gradient != 0
@assert isapprox(data.gradient, finite_difference; rtol=1e-7)
@assert isapprox(data.capacitance, analytic_capacitance; rtol=1e-10)
(solver_gradient = data.gradient,
 central_difference = finite_difference,
 independent_analytic_capacitance_pF = analytic_capacitance * 1e12)
```

Run the standalone example and regenerate both dependency-free SVG figures:

```sh
julia --project=. examples/experiments/lc_forward_ad.jl
```

The script writes them into `docs/src/assets/` by default. The dedicated example
tests check the solved reactance, circuit-measured resonance, positive
capacitance, fixed inductance, and finite/nonzero AD gradients against central
finite differences at both the initial and tuned capacitance.

## A diode pumped at 1 MHz (harmonic balance)

```@example ex
registry = load_model_catalog()
diode = instantiate_model(registry, "spice.diode", "xd";
    terminals=["a", "0"], parameters=Dict("is" => 1e-14, "n" => 1.0, "cjo" => 1e-12))
pumped = compile_models(ModelAssembly(registry,
    parse_netlist("V1 s 0 DC 0.5\nR1 s a 50"); instances=[diode]))
hb = solve_hb(NonlinearHBProblem(pumped, 1e6, 7;
    source_spectra=Dict("v1" => [0.5, 0.15, 0, 0, 0, 0, 0, 0]));
    operating_point=:auto)
round.(abs.(node_voltage(hb, "a")); digits=4)
```

The same diode definition would drive a transient or small-signal AC analysis
unchanged.

## A user-written device with an internal state

```@example ex
@device Memory(p, n; c=1e-9, r=1e3) energy=:external begin
    v = state(:v, :voltage)
    Q(v) <= c * v
    I(v) <= (v - V(p, n)) / r
    I(p, n) <= v / r
end
dev = device_instance(Memory(), "xm"; terminals=["a", "0"], reservoir="xm")
c = compile_nonlinear(ModelAssembly(load_model_catalog(),
    parse_netlist("V1 a 0 DC 1"); instances=[dev]))
node_voltage(solve_dc(c), "a")
```

## Cryogenic thermal noise

The opt-in Callen-Welton model uses symmetrized noise, including the
zero-point half photon. At thermal equilibrium a matched passive attenuator
returns the bath density when its input uses the same convention:

```@example cryogenic
using CircuitDynamics

f = Frequency([4e9, 6e9, 8e9])
bath = CallenWeltonNoise(0.020)
atten = NoiseNetwork(attenuator(f, 20), bath)
theta = thermal_noise_psd(bath, f)
output = output_noise_psd(atten; source_model=bath)
@assert isapprox(output, theta; rtol=1e-12)
(bath_density_W_per_Hz = theta,
 noise_figure_dB = noise_figure(atten; reference_model=bath))
```

This is not emitted heat or a photon-counting noise figure. The standalone
`cryogenic_noise.jl` example also includes an imperfect circulator and a
hotter dump load, and reports their separate contributions at the device.

## Scripts in the repository

| Script | Shows |
|---|---|
| `cmos_ring_oscillator.jl` | SPICE deck, MOS devices, ideal supply, `.ic`, adaptive TD, `.meas` |
| `bjt_amplifier.jl` | BJT `.op`/`.ac`, gain vs. small-signal hand estimate |
| `diode_mixer_hb.jl` | Multi-tone HB, S-parameter filter `LinearBlock`, vector-fitted block |
| `prima_rc_mesh.jl` | PRIMA reduction of an RC mesh, AC/TD accuracy and speed |
| `memristor_device.jl` | `@device` with an internal state vs. an independent RK4 reference |
| `threaded_sweep.jl` | `sweep(...; threads=true)` over `run_netlist` decks |
| `vector_fit_touchstone.jl` | Touchstone → passive rational model, hold-out check |
| `first_solve_latency.jl` | Fresh-process first-result latency |
| `cryogenic_noise.jl` | Symmetrized thermal noise, an imperfect circulator, and a mixed-temperature noise budget |
| `experiments/lc_forward_ad.jl` | Solver-backed ForwardDiff tuning of a positive capacitor to 600 MHz with L fixed at 10 nH; AC response and convergence SVG plots |
