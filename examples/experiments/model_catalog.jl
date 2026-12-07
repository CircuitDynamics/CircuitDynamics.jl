using CircuitDynamics

if !isdefined(@__MODULE__, :ModelCatalogCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "model_catalog.jl"))
end
using .ModelCatalogCircuits: catalog_amplifier

registry, amplifier, base, circuit = catalog_amplifier()
f0 = 1e6
ac = solve_ac(circuit, Frequency([f0]))
hb = solve_harmonics(circuit, f0, 3)
times = collect(0:1536) ./ (128*f0)
td = solve_transient(circuit, times;
    waveforms=Dict("vdrive"=>SinusoidalSource(2, f0; phase=pi/6)), initial=Dict())
samples = 513:1536
coefficient = sum(node_voltage(td, "output")[samples] .*
    exp.(-2pi*im*f0 .* td.time[samples])) / length(samples)
@assert abs(coefficient - node_voltage(hb, "output")[2]) < 2e-4
@assert node_voltage(ac, "output")[1]/2 ≈ node_voltage(hb, "output")[2]
@assert maximum(abs, td.energy_balance) < 1e-15
println("Model IDs: ", model_ids(registry))
println("Original state order: ", circuit.unknown_names)
println("AC peak output: ", node_voltage(ac, "output")[1])
println("HB half-peak output: ", node_voltage(hb, "output")[2])
println("TD settled Fourier coefficient: ", coefficient)
println("Explicit reservoir: ", model_power(td, "xamp").reservoir)
