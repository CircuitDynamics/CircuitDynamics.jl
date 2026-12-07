module NetworkReductionCircuits

using CircuitDynamics

"""A passive array of LC resonators, coupled capacitively to their neighbors."""
function network_reduction_circuit(port_count=64)
    elements = NetlistElement[]
    ports = NetlistPort[]
    for j in 1:port_count
        node = "r$j"
        push!(elements, NetlistElement("R$j", :R, node, "0"; value=1200))
        push!(elements, NetlistElement("L$j", :L, node, "0"; value=(10 + j / port_count) * 1e-9))
        push!(elements, NetlistElement("C$j", :C, node, "0"; value=(2 + j / port_count) * 1e-12))
        push!(ports, NetlistPort("p$j", node; z0=50 + 10j / port_count))
        j < port_count && push!(elements,
            NetlistElement("Cc$j", :C, node, "r$(j + 1)"; value=0.5e-12))
    end
    return Netlist(elements; ports, title="capacitively coupled $port_count-resonator array")
end

end
