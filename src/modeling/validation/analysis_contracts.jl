for function_name in (:symbolic_circuit, :sciml_circuit, :HBProblem, :netlist_network)
    @eval $function_name(circuit::CompiledModelCircuit, args...; kwargs...) =
        throw(ArgumentError("this analysis is not supported for model circuits; use their explicit TD/AC/linear-harmonic APIs"))
end
