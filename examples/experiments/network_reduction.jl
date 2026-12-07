using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "circuits", "network_reduction.jl"))
using .NetworkReductionCircuits: network_reduction_circuit

function run_network_reduction_example()
    netlist = network_reduction_circuit()
    frequency = Frequency(0.2, 2.0, 81; unit=:GHz)
    retained = [1, 2]
    full = netlist_network(netlist, frequency)
    reduced = compile_network(full, retained)
    model = compile_network(netlist, ["p1", "p2"])
    evaluated = evaluate_network(model, frequency)
    @assert size(full.s) == (64, 64, 81)
    @assert size(reduced.s) == (2, 2, 81)
    @assert evaluated.s ≈ reduced.s
    @assert ispassive(reduced)
    @assert isreciprocal(reduced)
    incident = zeros(ComplexF64, 64)
    incident[1] = 1
    @assert port_response(full, incident)[retained, :] ≈ port_response(reduced, [1, 0])

    # A different boundary changes resonance; hidden physical LC states still exist.
    opened = evaluate_network(compile_network(netlist, retained; impedance=:open), frequency)
    @assert maximum(abs, opened.s - reduced.s) > 1e-4
    temperature = 300.0
    thermal = reduce_ports(NoiseNetwork(full, ThermalNoise(temperature)), retained;
                           load_temperature=temperature)
    @assert isapprox(thermal.covariance,
        noise_covariance(ThermalNoise(temperature), thermal.network); rtol=1e-9, atol=1e-33)
    @printf("S dimensions: %s → %s\n", string(size(full.s)), string(size(reduced.s)))
    @printf("Owned sampled storage: %d → %d bytes (%.1f× smaller)\n",
            Base.summarysize(full), Base.summarysize(reduced),
            Base.summarysize(full) / Base.summarysize(reduced))
    @printf("Circuit state dimension remains %d; excitation columns: %d → %d\n",
            size(model.K, 1), nports(full), size(model.forcing, 2))
    @printf("Maximum change with open hidden ports: %.4g\n", maximum(abs, opened.s - reduced.s))
    @printf("Peak intrinsic/terminated noise PSD at 300 K: %.4g W/Hz\n",
            maximum(real.(thermal.covariance[1, 1, :])))
    return (; netlist, frequency, full, reduced, model)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && run_network_reduction_example()
