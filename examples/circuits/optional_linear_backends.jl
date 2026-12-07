module OptionalLinearCircuits

using CircuitDynamics

function optional_linear_circuit()
    return parse_netlist("""
    V1 input 0 DC 1 AC 1
    R1 input middle 20
    L1 middle cap 1m
    C1 cap 0 1u
    """)
end

end
