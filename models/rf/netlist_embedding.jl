export netlist_network

"""
Extract an RF network from .port metadata using matched wave boundary conditions.
Nonzero source values are rejected; explicitly zero V sources can represent
ideal shorts/current probes. .port references are not loads in solve_ac/DC.
"""
function netlist_network(circuit::LinearCircuit, frequency::Frequency)
    any(_netlist_has_excitation, circuit.netlist.elements) &&
        throw(ArgumentError("network extraction requires explicitly zero independent source values"))
    ports = circuit.netlist.ports
    isempty(ports) && throw(ArgumentError("network extraction requires .port declarations"))
    _check_circuit_references(circuit, frequency; port_loads=true)
    dimension, p = size(circuit.K, 1), length(ports)
    lookup = _node_lookup(circuit.nodes)
    b = sparse(hcat((_incidence(lookup, port.positive, port.negative, dimension) for port in ports)...))
    scale = Diagonal(inv.(sqrt.([port.z0 for port in ports])))
    load = b * (scale * scale) * b'
    forcing = 2 .* Matrix(b) * scale
    output = scale * b'
    s = Array{ComplexF64,3}(undef, p, p, length(frequency))
    for (k, f) in enumerate(frequency.hz)
        states = _circuit_solve(_circuit_matrix(circuit, f) + load, forcing, f, "port-loaded circuit")
        s[:, :, k] .= output * states - Matrix{ComplexF64}(I, p, p)
    end
    return Network(frequency, s; z0=[port.z0 for port in ports], name=circuit.netlist.title)
end
netlist_network(netlist::Netlist, frequency::Frequency) =
    netlist_network(compile_netlist(netlist), frequency)
