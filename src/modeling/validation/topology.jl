function _check_circuit_reference(circuit, frequency; port_loads=false)
    edges = [(e.positive, e.negative) for e in circuit.netlist.elements
             # controlled-source outputs (E/G/F/H) count as
             # reference paths so the structural check never rejects a circuit that
             # only their stamps determine; truly singular systems fail factorization.
             if e.kind in (:R, :L, :V, :E, :G, :F, :H) || (e.kind == :C && frequency > 0)]
    if port_loads
        append!(edges, [(p.positive, p.negative) for p in circuit.netlist.ports])
    end
    # ideal T lines conduct between their ports.
    append!(edges, _tline_reference_edges(circuit.netlist.elements))
    return _check_reference_edges(circuit.nodes, edges, frequency)
end

function _check_reference_edges(nodes, edges, frequency)
    adjacency = Dict(node => String[] for node in vcat(nodes, ["0"]))
    for (a, b) in edges
        push!(adjacency[a], b)
        push!(adjacency[b], a)
    end
    seen, stack = Set{String}(), ["0"]
    while !isempty(stack)
        node = pop!(stack)
        node in seen && continue
        push!(seen, node)
        append!(stack, adjacency[node])
    end
    floating = filter(node -> !(node in seen), nodes)
    labels = join(floating, ", ")
    isempty(floating) ||
        throw(CircuitSolveError("floating voltage reference at $frequency Hz for nodes $labels; current sources do not establish a reference and capacitors are open at DC"))
    return nothing
end

function _check_circuit_references(circuit, frequency; port_loads=false)
    first(frequency.hz) == 0 && _check_circuit_reference(circuit, 0; port_loads)
    last(frequency.hz) > 0 && _check_circuit_reference(circuit, last(frequency.hz); port_loads)
    return nothing
end
