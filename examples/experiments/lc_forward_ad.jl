module LCForwardADExample

using CircuitDynamics
using ForwardDiff
using Printf

include(joinpath(@__DIR__, "netlist_resonator_plots.jl"))
using .NetlistResonatorPlots: series, panel, document

const TARGET_FREQUENCY = 600e6
const FIXED_INDUCTANCE = 10e-9
const SERIES_RESISTANCE = 1.0
const CAPACITANCE_SCALE = 1e-12
const INITIAL_CAPACITANCE = 3e-12

function lc_circuit(capacitance)
    elements = NetlistElement[
        NetlistElement("Vdrive", :V, "in", "0"; ac=1),
        NetlistElement("Rseries", :R, "in", "inductor"; value=SERIES_RESISTANCE),
        NetlistElement("Lfixed", :L, "inductor", "capacitor"; value=FIXED_INDUCTANCE),
        NetlistElement("Ctune", :C, "capacitor", "0"; value=capacitance),
    ]
    return compile_netlist(Netlist(elements; title="ForwardDiff-tuned series LC"))
end

function input_impedance(capacitance, frequency::Frequency)
    ac = solve_ac(lc_circuit(capacitance), frequency)
    # SPICE source current flows into Vdrive, opposite to the load input current.
    return node_voltage(ac, "in") ./ (-branch_current(ac, "vdrive"))
end

capacitance_from_log(log_capacitance) = CAPACITANCE_SCALE * exp(log_capacitance)

function input_reactance(log_capacitance)
    capacitance = capacitance_from_log(log_capacitance)
    impedance = input_impedance(capacitance, Frequency([TARGET_FREQUENCY]))
    return imag(only(impedance))
end

function tune_lc(; initial_capacitance=INITIAL_CAPACITANCE,
                 reactance_tol=1e-10, max_steps=20)
    isfinite(initial_capacitance) && initial_capacitance > 0 ||
        throw(ArgumentError("initial capacitance must be positive and finite"))
    isfinite(reactance_tol) && reactance_tol > 0 ||
        throw(ArgumentError("reactance tolerance must be positive and finite"))
    max_steps isa Integer && !(max_steps isa Bool) && max_steps > 0 ||
        throw(ArgumentError("max_steps must be a positive integer"))
    log_capacitance = log(initial_capacitance / CAPACITANCE_SCALE)
    history = NamedTuple{(:iteration, :capacitance, :reactance, :gradient),
                         Tuple{Int,Float64,Float64,Float64}}[]
    for iteration in 0:max_steps
        reactance = input_reactance(log_capacitance)
        gradient = ForwardDiff.derivative(input_reactance, log_capacitance)
        isfinite(reactance) && isfinite(gradient) && !iszero(gradient) ||
            error("circuit objective or ForwardDiff derivative is invalid")
        capacitance = capacitance_from_log(log_capacitance)
        push!(history, (; iteration, capacitance, reactance, gradient))
        abs(reactance) <= reactance_tol &&
            return (; capacitance, log_capacitance, reactance, gradient, history)
        iteration == max_steps && break
        step = reactance / gradient
        accepted = false
        for _ in 1:30
            trial = log_capacitance - step
            trial_capacitance = capacitance_from_log(trial)
            if isfinite(trial_capacitance) && trial_capacitance > 0 &&
                    abs(input_reactance(trial)) < abs(reactance)
                log_capacitance = trial
                accepted = true
                break
            end
            step /= 2
        end
        accepted || error("Newton backtracking could not reduce the circuit reactance")
    end
    error("LC tuning did not converge within $max_steps Newton steps")
end

function measured_resonance(capacitance; lower=0.5TARGET_FREQUENCY,
                            upper=2TARGET_FREQUENCY, atol_hz=1e-3)
    isfinite(lower) && isfinite(upper) && 0 < lower < upper ||
        throw(ArgumentError("resonance bracket must be positive, finite, and increasing"))
    isfinite(atol_hz) && atol_hz > 0 ||
        throw(ArgumentError("frequency tolerance must be positive and finite"))
    reactance(f) = imag(only(input_impedance(capacitance, Frequency([f]))))
    left, right = reactance(lower), reactance(upper)
    iszero(left) && return lower
    iszero(right) && return upper
    signbit(left) != signbit(right) ||
        throw(ArgumentError("circuit reactance does not bracket a resonance"))
    for _ in 1:80
        midpoint = (lower + upper) / 2
        value = reactance(midpoint)
        (iszero(value) || upper - lower <= atol_hz) && return midpoint
        if signbit(value) == signbit(left)
            lower, left = midpoint, value
        else
            upper = midpoint
        end
    end
    error("circuit resonance measurement did not converge")
end

function lc_tuning_demo(; initial_capacitance=INITIAL_CAPACITANCE, points=901)
    points isa Integer && !(points isa Bool) && points >= 3 ||
        throw(ArgumentError("sweep points must be an integer of at least three"))
    tuning = tune_lc(; initial_capacitance)
    frequency = Frequency(0.5TARGET_FREQUENCY, 2TARGET_FREQUENCY, points)
    initial_response = input_impedance(initial_capacitance, frequency)
    tuned_response = input_impedance(tuning.capacitance, frequency)
    impedance = only(input_impedance(tuning.capacitance, Frequency([TARGET_FREQUENCY])))
    resonance = measured_resonance(tuning.capacitance)
    initial_resonance = measured_resonance(initial_capacitance)
    h = 1e-5
    finite_difference_gradient = (input_reactance(tuning.log_capacitance + h) -
                                 input_reactance(tuning.log_capacitance - h)) / (2h)

    # Independent checks only: neither formula enters the objective or its derivative.
    analytic_capacitance = 1 / ((2pi * TARGET_FREQUENCY)^2 * FIXED_INDUCTANCE)
    analytic_frequency = 1 / (2pi * sqrt(FIXED_INDUCTANCE * tuning.capacitance))
    @assert abs(imag(impedance)) < 1e-9
    @assert isapprox(resonance, TARGET_FREQUENCY; atol=1e-3, rtol=0)
    @assert isapprox(tuning.capacitance, analytic_capacitance; rtol=1e-10)
    @assert isapprox(tuning.gradient, finite_difference_gradient; rtol=1e-7)
    return (; tuning..., target_frequency=TARGET_FREQUENCY, inductance=FIXED_INDUCTANCE,
            resistance=SERIES_RESISTANCE, initial_capacitance, impedance, resonance,
            initial_resonance, finite_difference_gradient, analytic_capacitance,
            analytic_frequency, frequency, initial_response, tuned_response)
end

function tuning_plot(data)
    iterations = [h.iteration for h in data.history]
    capacitances = [h.capacitance * 1e12 for h in data.history]
    residuals = [max(abs(h.reactance), 1e-14) for h in data.history]
    xlim = (0, max(1, last(iterations)))
    panels = [
        panel("capacitance", "Tune C; L stays exactly 10 nH",
            @sprintf("Start %.3f pF; finish %.6f pF", data.initial_capacitance * 1e12,
                     data.capacitance * 1e12),
            [series(iterations, capacitances, "Circuit Newton iterates", "#2563eb"),
             series(iterations, capacitances, "Accepted iterates", "#2563eb"; style=:markers)];
            position=(90, 165, 450, 225), xlabel="Newton iteration", ylabel="Capacitance (pF)",
            xlim, ylim=(0, 1.15maximum(capacitances)), xticks=iterations),
        panel("residual", "ForwardDiff through compile_netlist + solve_ac",
            "Objective = Im[V(in) / -I(Vdrive)] at 600 MHz",
            [series(iterations, residuals, "|Input reactance|", "#15803d"),
             series(collect(xlim), [1e-10, 1e-10], "Stopping tolerance", "#d97706"; dashed=true)];
            position=(690, 165, 450, 225), xlabel="Newton iteration", ylabel="Absolute reactance (ohm)",
            xlim, ylim=(1e-14, 1.2maximum(residuals)), yscale=:log,
            xticks=iterations, yticks=[1e-14, 1e-10, 1e-6, 1e-2, 1e2]),
    ]
    return document("Solver-backed forward AD: tune an LC resonator to 600 MHz",
        "A 1 V AC source drives series R = 1 ohm, L = 10 nH, and a positive tunable capacitor.",
        panels, "The gradient differentiates the compiled MNA solve. Residuals below 1e-14 ohm are floored only for logarithmic display.";
        height=550)
end

function response_plot(data)
    frequencies = data.frequency.hz .* 1e-6
    initial_reactance, tuned_reactance = imag.(data.initial_response), imag.(data.tuned_response)
    initial_magnitude, tuned_magnitude = abs.(data.initial_response), abs.(data.tuned_response)
    reactance_limits = extrema(vcat(initial_reactance, tuned_reactance))
    ylim = (1.1min(0, reactance_limits[1]), 1.1max(0, reactance_limits[2]))
    target = data.target_frequency / 1e6
    panels = [
        panel("reactance", "Circuit input reactance crosses zero at 600 MHz",
            @sprintf("Circuit root: initial %.3f MHz; tuned %.6f MHz",
                     data.initial_resonance / 1e6, data.resonance / 1e6),
            [series(frequencies, initial_reactance, "Initial C", "#64748b"),
             series(frequencies, tuned_reactance, "Tuned C", "#2563eb"),
             series([target, target], collect(ylim), "600 MHz", "#d97706"; dashed=true)];
            position=(90, 165, 450, 225), xlabel="Frequency (MHz)", ylabel="Input reactance (ohm)",
            xlim=extrema(frequencies), ylim, xticks=[300, 600, 900, 1200],
            yticks=[-150, -100, -50, 0, 50]),
        panel("impedance", "Series resistance regularizes the resonant solve",
            @sprintf("Tuned input impedance at 600 MHz: %.6f %+.3gi ohm",
                     real(data.impedance), imag(data.impedance)),
            [series(frequencies, initial_magnitude, "Initial C", "#64748b"),
             series(frequencies, tuned_magnitude, "Tuned C", "#2563eb")];
            position=(690, 165, 450, 225), xlabel="Frequency (MHz)", ylabel="|Input impedance| (ohm)",
            xlim=extrema(frequencies),
            ylim=(0.8data.resistance, 1.2maximum(initial_magnitude)), yscale=:log,
            xticks=[300, 600, 900, 1200], yticks=[1, 3, 10, 30, 100]),
    ]
    return document("Before and after tuning: measured circuit AC response",
        "Both traces come from actual voltage/current solutions, not the explicit LC formula.",
        panels, "The resonant frequency is measured by bisection of circuit input reactance; the LC formula is a separate verification only.";
        height=550)
end

function write_plots(data, output_dir)
    mkpath(output_dir)
    tuning_path = abspath(joinpath(output_dir, "lc_forward_ad_tuning.svg"))
    response_path = abspath(joinpath(output_dir, "lc_forward_ad_response.svg"))
    write(tuning_path, tuning_plot(data))
    write(response_path, response_plot(data))
    return (; tuning_path, response_path)
end

function main(; output_dir=joinpath(@__DIR__, "..", "..", "docs", "src", "assets"))
    data = lc_tuning_demo()
    plots = write_plots(data, output_dir)
    @printf("Fixed L: %.3f nH; series R: %.3f ohm\n", data.inductance * 1e9, data.resistance)
    @printf("C: %.3f -> %.6f pF in %d Newton steps\n",
            data.initial_capacitance * 1e12, data.capacitance * 1e12, length(data.history) - 1)
    @printf("Circuit input impedance at 600 MHz: %.9f %+.3gi ohm\n",
            real(data.impedance), imag(data.impedance))
    @printf("Circuit-measured resonance: %.9f MHz\n", data.resonance / 1e6)
    @printf("Solver AD gradient: %.9f ohm per log(C / 1 pF); central difference: %.9f\n",
            data.gradient, data.finite_difference_gradient)
    @printf("Independent analytic capacitance check: %.6f pF\n", data.analytic_capacitance * 1e12)
    println("Plots: ", plots.tuning_path, "\n       ", plots.response_path)
    return (; data..., plots)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    LCForwardADExample.main()
end
