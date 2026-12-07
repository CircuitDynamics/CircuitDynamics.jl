function solve_dc(circuit::CompiledModelCircuit)
    circuit.stationarity == :unstable && throw(ArgumentError("unstable assembled circuit has no stable DC equilibrium"))
    all(m -> :ac in m.definition.capabilities, circuit.instances) ||
        throw(ArgumentError("an assembled model does not support stationary DC"))
    sources = Dict(e.name => ComplexF64[e.dc] for e in circuit.netlist.elements if e.kind in (:V, :I))
    frequency = Frequency([0])
    return ModelFrequencyResult(circuit, frequency, _linear_frequency_states(circuit, frequency, sources), sources, :dc)
end
