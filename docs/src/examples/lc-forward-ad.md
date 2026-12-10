# Tune an LC resonator to 600 MHz with forward-mode AD

```@meta
Description = "Tune a Julia LC circuit to 600 MHz using ForwardDiff through the AC solver, with positive capacitance, convergence plots and independent gradient checks."
```

Here the **circuit solver is the differentiable objective**: a 1 V AC source
drives a series resistor, inductor and capacitor. The inductor remains exactly
**10 nH**, while `ForwardDiff` tunes the capacitor from **3 pF** to about
**7.036193 pF**. A fixed **1 Ω** resistor regularizes the resonant solve without
moving the zero-reactance frequency.

The capacitor is parameterized as ``C = (1\,\mathrm{pF})\exp(\theta)`` so accepted
iterates stay positive. For each trial value the objective builds the
circuit from [`NetlistElement`](@ref)s, compiles it with
[`compile_netlist`](@ref) and solves it with [`solve_ac`](@ref) at 600 MHz. The objective is the imaginary part of the solved input impedance:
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
[`examples/experiments/lc_forward_ad.jl`](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/examples/experiments/lc_forward_ad.jl)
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
LCForwardADExample.write_plots(data, "../assets"); # hide
nothing # hide
```

![Capacitance iterates and circuit-reactance convergence using ForwardDiff through the solver](../assets/lc_forward_ad_tuning.svg)

The before/after traces below also come from solved voltages and currents.
The initial circuit resonates near 919 MHz; tuning moves its input-reactance
zero to 600 MHz, where its input impedance is 1 Ω. The resonant frequency is
**measured independently by bisection of circuit input reactance**, rather
than calculated from the component values.

![Circuit AC input reactance and impedance magnitude before and after tuning to 600 MHz](../assets/lc_forward_ad_response.svg)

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

The script writes them into `docs/src/assets/` by default. During documentation
execution, the nested page writes to `../assets/` so both figures remain in the
shared documentation assets directory. The dedicated example tests check the
solved reactance, circuit-measured resonance, positive capacitance, fixed
inductance, and finite/nonzero AD gradients against central finite differences
at both the initial and tuned capacitance.

Return to [Tutorials](../examples.md).
