function adapter_report(a::Union{GraphAdapter{T},ChainAdapter{T}}) where T
    graph = graph_data(a)
    return (; topology=graph.topology, precision=T,
        unknowns=length(graph.capacitance)+length(graph.inductors),
        storage=:local_grounded_charge_and_branch_flux,
        method=:rk4, dense_allocation=false, suggested_step=graph.suggested_step)
end

function adapter_report(a::DenseMNAAdapter)
    return (; topology=:general_mna, precision=eltype(a.K), unknowns=size(a.K, 1),
        storage=:original_charge_flux_constraints, method=:trapezoidal, dense_allocation=true)
end

"""
    compile_gpu(input; backend=:cpu, precision=Float64, adapter=:auto,
                max_dense_unknowns=512)

Snapshot existing definitions and automatically select a verified path/local-storage
graph or bounded general smooth MNA adapter. No circuit-specific kernels are authored.
Metal requires explicit precision=Float32 and `using Metal`.
"""
function compile_gpu(input; backend=:cpu, precision=Float64, adapter=:auto, max_dense_unknowns=512)
    precision in (Float32, Float64) || throw(ArgumentError("precision must be Float32 or Float64"))
    adapter in (:auto, :chain, :graph, :dense) ||
        throw(ArgumentError("adapter must be :auto, :chain, :graph or :dense"))
    bound = positive_integer(max_dense_unknowns, "max_dense_unknowns")
    selected = backend isa AbstractBackend ? backend : backend isa Symbol ? select_backend(Val(backend)) :
        throw(ArgumentError("backend must be :cpu, :metal, :cuda or an AbstractBackend"))
    backend_name(selected) == :metal && precision != Float32 &&
        throw(GPUCompileError(:precision, "Metal/MPS requires explicit precision=Float32; Float64 is never silently downgraded"))
    snapshot = snapshot_input(input)
    for model in snapshot.instances
        adapt_law(model.implementation, precision; name=model.name)
    end
    reason = ""
    if adapter == :dense
        lowered = build_dense(snapshot, precision; max_unknowns=bound)
    else
        candidate = try_build_graph(snapshot, precision)
        if candidate.adapter === nothing
            adapter == :auto || throw(GPUCompileError(:topology, candidate.reason))
            reason = candidate.reason
            lowered = build_dense(snapshot, precision; max_unknowns=bound)
        else
            lowered = candidate.adapter
            adapter == :chain && !(lowered isa ChainAdapter) &&
                throw(GPUCompileError(:topology, "connectivity is not a path graph"))
            adapter == :graph && lowered isa ChainAdapter && (lowered = lowered.graph)
        end
    end
    report = merge(adapter_report(lowered), (; backend=backend_name(selected),
        selection_reason=reason, model_reduction=false, graph_inferred=true))
    return GPUCircuit(lowered, selected, report)
end

compilation_report(circuit::GPUCircuit) = circuit.report

"""
    simulate_gpu(compiled, times; waveforms=Dict(), probes=nothing, save_state=false, ...)

Run the selected adapter without moving internal state back to the CPU per step.
The integration method is disclosed by compilation_report. Small circuits save all
probes by default; above 64 nodes/branches only first/last nodes and no branches
are selected. Specify probes=(nodes=[...], branches=[...]) to override.
"""
function simulate_gpu(circuit::GPUCircuit, times; kwargs...)
    return solve_adapter(circuit.adapter, circuit.backend, times; kwargs...)
end

function simulate_gpu(input, times; backend=:cpu, precision=Float64, adapter=:auto,
        max_dense_unknowns=512, kwargs...)
    circuit = compile_gpu(input; backend, precision, adapter, max_dense_unknowns)
    return simulate_gpu(circuit, times; kwargs...)
end

function node_voltage(result::SimulationResult, positive, negative="0")
    function voltage(name)
        key = CircuitDynamics._node_name(name)
        key == "0" && return zeros(length(result.time))
        j = findfirst(==(key), result.node_names)
        j === nothing && throw(ArgumentError("node '$name' was not saved; select it in probes"))
        return vec(copy(result.voltage[j, :]))
    end
    return voltage(positive)-voltage(negative)
end

function branch_current(result::SimulationResult, name)
    j = findfirst(==(lowercase(string(name))), result.branch_names)
    j === nothing && throw(ArgumentError("branch '$name' was not saved; select it in probes"))
    return vec(copy(result.current[j, :]))
end
