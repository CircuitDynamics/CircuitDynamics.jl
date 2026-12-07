export ModelFrequencyResult

function _check_circuit_reference(circuit::CompiledModelCircuit, frequency; port_loads=false)
    port_loads && throw(ArgumentError("model circuit loads must be explicit elements"))
    edges = [(e.positive, e.negative) for e in circuit.netlist.elements
        if e.kind in (:R, :L, :V) || (e.kind == :C && frequency > 0)]
    append!(edges, [(p.positive, p.negative) for b in circuit.blocks for p in b.instance.ports])
    return _check_reference_edges(circuit.nodes, edges, frequency)
end

"""Original unknown×frequency phasors, with `:dc`, `:peak` or `:fourier` source convention."""
struct ModelFrequencyResult
    circuit::CompiledModelCircuit
    frequency::Frequency
    state::Matrix{ComplexF64}
    sources::Dict{String,Vector{ComplexF64}}
    convention::Symbol
end

function solve_ac(circuit::CompiledModelCircuit, frequency::Frequency)
    circuit.stationarity == :unstable && throw(ArgumentError("unstable assembled circuit has no stationary AC response"))
    all(m -> :ac in m.definition.capabilities, circuit.instances) ||
        throw(ArgumentError("an assembled model does not support AC"))
    sources = Dict(e.name => fill(e.ac, length(frequency)) for e in circuit.netlist.elements if e.kind in (:V, :I))
    return ModelFrequencyResult(circuit, frequency, _linear_frequency_states(circuit, frequency, sources), sources, :peak)
end
