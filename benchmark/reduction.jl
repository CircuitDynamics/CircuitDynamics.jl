using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "examples", "network_reduction.jl"))

function reduction_timing(label, operation; samples=7)
    operation()
    times = Float64[]
    bytes = Int[]
    for _ in 1:samples
        GC.gc()
        measurement = @timed operation()
        push!(times, measurement.time)
        push!(bytes, measurement.bytes)
    end
    ordered = sort(times)
    @printf("%-34s min/median/max = %.6f / %.6f / %.6f s; median allocations %d bytes\n",
            label, first(ordered), ordered[cld(samples, 2)], last(ordered),
            sort(bytes)[cld(samples, 2)])
    return ordered[cld(samples, 2)]
end

function benchmark_network_reduction()
    @printf("Julia %s, %s, CPU %s\n", string(VERSION), string(Sys.MACHINE), Sys.CPU_NAME)
    @printf("Julia threads %d; BLAS threads %d; BLAS %s\n",
            Threads.nthreads(), BLAS.get_num_threads(), string(BLAS.get_config()))
    circuit = compile_netlist(network_reduction_circuit(64))
    frequency = Frequency(0.2, 2.0, 81; unit=:GHz)
    kept = [1, 2]
    full = netlist_network(circuit, frequency)
    model = compile_network(circuit, kept)
    reduced = compile_network(full, kept)
    @assert size(full.s) == (64, 64, 81)
    @assert size(reduced.s) == (2, 2, 81)
    @assert evaluate_network(model, frequency).s ≈ reduced.s
    @assert Base.summarysize(reduced) < Base.summarysize(full) / 100
    @printf("Actual S shape %s → %s; owned bytes %d → %d\n",
            string(size(full.s)), string(size(reduced.s)),
            Base.summarysize(full), Base.summarysize(reduced))
    reduction_timing("sampled compile (matched)", () -> compile_network(full, kept))
    reduction_timing("circuit topology snapshot", () -> compile_network(circuit, kept))
    baseline = reduction_timing("full 64-column circuit sweep",
                                () -> netlist_network(circuit, frequency))
    compiled = reduction_timing("compiled 2-column circuit sweep",
                                () -> evaluate_network(model, frequency))
    incident = zeros(ComplexF64, 64)
    incident[1] = 1
    @assert port_response(full, incident)[kept, :] ≈ port_response(reduced, [1, 0])
    # Batches make tiny cached responses measurable without claiming solve speedups.
    response_full = reduction_timing("100 full cached responses",
        () -> [port_response(full, incident)[kept, :] for _ in 1:100])
    response_small = reduction_timing("100 reduced cached responses",
        () -> [port_response(reduced, [1, 0]) for _ in 1:100])
    @printf("Measured sweep ratio %.2f×; cached-response ratio %.2f× (not universal guarantees)\n",
            baseline / compiled, response_full / response_small)
end

benchmark_network_reduction()
