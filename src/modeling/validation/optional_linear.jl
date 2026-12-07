function _linear_snapshot(input::Union{Netlist,LinearCircuit})
    circuit = input isa Netlist ? compile_netlist(input) : input
    netlist = Netlist(copy(circuit.netlist.elements);
        ports=copy(circuit.netlist.ports), title=circuit.netlist.title)
    canonical = compile_netlist(netlist)
    circuit.nodes == canonical.nodes && circuit.branches == canonical.branches ||
        throw(ArgumentError("circuit ordering does not match its netlist; recompile the netlist"))
    size(circuit.K) == size(circuit.E) == size(canonical.K) ||
        throw(DimensionMismatch("descriptor matrices must match the netlist unknown count"))
    _all_finite(circuit.K) && _all_finite(circuit.E) ||
        throw(ArgumentError("descriptor matrices must be finite"))
    keys(circuit.source_stamps) == keys(canonical.source_stamps) ||
        throw(ArgumentError("source stamps do not match the netlist"))
    for (name, stamp) in circuit.source_stamps
        length(stamp) == size(circuit.K, 1) && all(isfinite, stamp) ||
            throw(ArgumentError("invalid source stamp '$name'"))
        stamp == canonical.source_stamps[name] ||
            throw(ArgumentError("modified source stamps must be recompiled from the netlist"))
    end
    circuit.K == canonical.K && circuit.E == canonical.E ||
        throw(ArgumentError("modified descriptor stamps must be recompiled from the netlist"))
    return LinearCircuit(netlist, copy(circuit.nodes), copy(circuit.branches),
        copy(circuit.K), copy(circuit.E),
        Dict(name => copy(stamp) for (name, stamp) in circuit.source_stamps))
end
