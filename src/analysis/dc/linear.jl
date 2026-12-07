export solve_dc

function solve_dc(circuit::LinearCircuit{T}) where T
    sources = Dict(element.name => Complex{T}[element.dc]
                   for element in circuit.netlist.elements if element.kind in (:V, :I))
    return _solve_circuit(circuit, Frequency([0]), sources)
end
solve_dc(netlist::Netlist) = solve_dc(compile_netlist(netlist))
