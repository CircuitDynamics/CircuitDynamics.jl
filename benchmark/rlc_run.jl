using CircuitDynamics
using LinearAlgebra
using Printf
include("timing.jl")

BLAS.set_num_threads(1)
count = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 100_000
repeats = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 15
count >= 3 && repeats > 0 || error("count must be at least 3 and repeats must be positive")
model = SeriesRLC(5, 1e-6, 1e-12)
f0 = resonance_frequency(model)
reference = 50.0
frequency = Frequency(0.5 * f0, 1.5 * f0, count)

function composed_rlc(frequency, model, reference)
    resistor = series_impedance(frequency, model.resistance; z0=reference)
    inductor = series_impedance(frequency, f -> 2pi * im * f * model.inductance; z0=reference)
    capacitor = series_impedance(frequency, f -> inv(2pi * im * f * model.capacitance); z0=reference)
    return cascade(cascade(resistor, inductor), capacitor)
end

timings = [
    "rlc_composed" => measure(() -> composed_rlc(frequency, model, reference), repeats),
    "rlc_combined" => measure(() -> series_rlc(frequency, model; z0=reference), repeats),
]
results = joinpath(@__DIR__, "results")
mkpath(results)
open(joinpath(results, "julia_rlc.tsv"), "w") do io
    for (key, value) in [
        "frequency_count" => count, "repeats" => repeats,
        "resistance" => model.resistance, "inductance" => model.inductance,
        "capacitance" => model.capacitance, "reference" => reference,
        "start_hz" => first(frequency.hz), "stop_hz" => last(frequency.hz),
        "julia" => VERSION, "cpu" => Sys.cpu_info()[1].model,
        "julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads(),
    ]
        println(io, key, '\t', value)
    end
    for (key, value) in timings
        println(io, key, '\t', value)
        @printf("Julia %s: %.3f ms\n", key, value * 1e3)
    end
end
