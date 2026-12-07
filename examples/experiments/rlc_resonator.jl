using CircuitDynamics
using Printf
using LinearAlgebra

include(joinpath(@__DIR__, "..", "circuits", "rlc_resonator.jl"))
using .RLCResonatorCircuits: series_resonator_model

model = series_resonator_model()
f0 = resonance_frequency(model)
z0 = 50.0
total_resistance = model.resistance + 2z0
loaded_q = quality_factor(model; series_resistance=2z0)
frequency = Frequency(0.5 * f0, 1.5 * f0, 10001)
resonator = series_rlc(frequency, model; z0)
peak_index = argmax(abs2.(resonator.s[2, 1, :]))
@printf("Series RLC: R = %.1f ohm, L = %.3g H, C = %.3g F\n",
        model.resistance, model.inductance, model.capacitance)
@printf("Resonance: %.6f MHz; unloaded Q: %.3f; 50-ohm loaded Q: %.3f\n",
        f0 / 1e6, quality_factor(model), loaded_q)
@printf("Peak S21: %.6f dB at %.6f MHz\n",
        s_db(resonator)[2, 1, peak_index], frequency[peak_index] / 1e6)
@printf("Loaded -3 dB bandwidth: %.6f MHz\n", f0 / loaded_q / 1e6)
@assert ispassive(resonator) && isreciprocal(resonator)

thermal = NoiseNetwork(resonator, ThermalNoise(290))
@printf("Noise figure at resonance: %.6f dB\n", noise_figure(thermal)[peak_index])

# Capacitor voltage under a 1 V peak Thevenin drive, including both 50-ohm ports.
harmonics = 5
source = zeros(ComplexF64, 1, harmonics + 1)
y = zeros(ComplexF64, 1, 1, harmonics + 1)
for k in 0:harmonics
    omega = 2pi * k * f0
    feed = inv(total_resistance + im * omega * model.inductance)
    y[1, 1, k + 1] = feed + im * omega * model.capacitance
    source[1, k + 1] = k == 1 ? 0.5 * feed : 0
end
problem = HBProblem(f0, harmonics, y, source)
result = solve_hb(problem; atol=1e-14, rtol=1e-12)
voltage = result.voltage
@assert 2abs(voltage[1, 2]) ≈ loaded_q
@assert maximum(abs, hb_residual(problem, voltage)) < 1e-13
@printf("HB capacitor fundamental: %.6f V peak; residual: %.3g A\n",
        2abs(voltage[1, 2]), maximum(abs, hb_residual(problem, voltage)))

let directory = joinpath(@__DIR__, "..", ".rlc-roundtrip-$(getpid())-$(time_ns())")
    mkpath(directory)
    file = joinpath(directory, "rlc.s2p")
    try
        write_touchstone(file, resonator)
        @assert read_touchstone(file).s ≈ resonator.s
        println("Resonator Touchstone round-trip verified")
    finally
        rm(file; force=true)
        isempty(readdir(directory)) && rm(directory)
    end
end
