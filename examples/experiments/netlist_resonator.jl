module NetlistResonatorExample

using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "..", "circuits", "rlc_resonator.jl"))
using .RLCResonatorCircuits: netlist_resonator_circuits

function transient_comparison(circuit, frequency; samples=800, periods=100, window_periods=10)
    isfinite(frequency) && frequency > 0 || throw(ArgumentError("frequency must be positive and finite"))
    all(n -> n isa Integer && !(n isa Bool) && n > 0, (samples, periods, window_periods)) ||
        throw(ArgumentError("sample and period counts must be positive integers"))
    window_periods <= periods || throw(ArgumentError("Fourier window exceeds the simulated periods"))
    times = collect(0:periods*samples) ./ (samples * frequency)
    trace = solve_transient(circuit, times;
        waveforms=Dict("vdrive" => t -> cos(2pi*frequency*t)),
        initial=Dict("cres" => 0.0, "lres" => 0.0))
    window = (length(times)-window_periods*samples+1):length(times)
    voltage = node_voltage(trace, "cap", "output")
    coefficient = sum(voltage[window] .* cis.(-2pi*frequency .* times[window])) / length(window)
    return (; trace, voltage, coefficient, samples, frequency)
end

function main()
    model, passive, driven = netlist_resonator_circuits()
    f0 = resonance_frequency(model)
    frequency = Frequency(0.5 * f0, 1.5 * f0, 10001)
    network = netlist_network(passive, frequency)
    reference = series_rlc(frequency, model)
    error = maximum(abs, network.s - reference.s)
    @assert error < 1e-12
    @printf("Netlist two-port vs SeriesRLC maximum S error: %.3g\n", error)
    peak = argmax(abs2.(network.s[2, 1, :]))
    @printf("Resonance: %.6f MHz; peak S21: %.6f dB\n",
            frequency[peak] / 1e6, s_db(network)[2, 1, peak])

    ac = solve_ac(driven, frequency)
    @assert maximum(abs, 2 .* node_voltage(ac, "output") - network.s[2, 1, :]) < 1e-12
    capacitor = node_voltage(ac, "cap", "output")
    @printf("AC capacitor voltage at resonance: %.6f V peak\n", abs(capacitor[peak]))

    harmonics = solve_harmonics(driven, f0, 5)
    problem = HBProblem(f0, 5, driven; nodes=["cap", "output"])
    result = solve_hb(problem; atol=1e-14, rtol=1e-12)
    @assert maximum(abs, result.voltage[1, :] - node_voltage(harmonics, "cap")) < 1e-12
    @assert maximum(abs, result.voltage[2, :] - node_voltage(harmonics, "output")) < 1e-12
    vc = result.voltage[1, 2] - result.voltage[2, 2]
    @assert 2abs(vc) ≈ quality_factor(model; series_resistance=100)
    @printf("Netlist HB capacitor voltage: %.6f V peak; residual: %.3g A\n",
            2abs(vc), result.residual_norm)
    println("DC state: ", solve_dc(driven).state[:, 1])
    println("AC is peak-phasor normalized; positive HB coefficients are half-peak.")

    comparisons = [transient_comparison(driven, f0; samples) for samples in (200, 400, 800)]
    errors = [abs(c.coefficient - vc) / abs(vc) for c in comparisons]
    for (comparison, relative_error) in zip(comparisons, errors)
        @assert maximum(abs, comparison.trace.energy_balance) < 1e-21
        @printf("TD vs HB: %d samples/period; relative coefficient error %.6g\n",
                comparison.samples, relative_error)
    end
    @assert all(errors[1:end-1] ./ errors[2:end] .> 3.9)
    @assert errors[end] < 1e-4
    println("Shared-descriptor TD/AC/HB agreement converges at second order.")
    return (; model, f0, frequency, network, ac, capacitor, driven, harmonics,
            hb=result, comparisons, errors)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    NetlistResonatorExample.main()
end
