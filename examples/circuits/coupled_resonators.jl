module CoupledResonatorCircuits

using CircuitDynamics

const NETLIST_DIRECTORY = normpath(joinpath(@__DIR__, "..", "netlists"))

function parameters(netlist::Netlist)
    values = Dict(e.name => e.value for e in netlist.elements)
    @assert values["rleft"] == values["rright"]
    @assert values["lleft"] == values["lright"]
    @assert values["cleft"] == values["cright"]
    return (resistance=values["rleft"], inductance=values["lleft"],
            capacitance=values["cleft"], coupling=get(values, "ccouple", 0.0))
end

function coupled_resonator_circuits()
    passive = read_netlist(joinpath(NETLIST_DIRECTORY, "coupled_resonators.cir"))
    driven = read_netlist(joinpath(NETLIST_DIRECTORY, "coupled_resonators_driven.cir"))
    return (; passive, driven)
end

function modal_drive(netlist::Netlist, mode::Symbol)
    mode in (:single, :symmetric, :antisymmetric) ||
        throw(ArgumentError("mode must be :single, :symmetric, or :antisymmetric"))
    current = only(e.ac for e in netlist.elements if e.name == "idriveleft")
    right = mode == :single ? zero(current) : mode == :symmetric ? current : -current
    elements = [e.name == "idriveright" ?
                NetlistElement(e.name, :I, e.positive, e.negative; dc=e.dc, ac=right) : e
                for e in netlist.elements]
    return compile_netlist(Netlist(elements; ports=netlist.ports, title=netlist.title))
end

function without_coupling(netlist::Netlist)
    return Netlist(filter(e -> e.name != "ccouple", netlist.elements);
                   ports=netlist.ports, title=netlist.title * " (decoupled)")
end

function terminated_tanks(driven::Netlist, z0)
    elements = vcat(driven.elements,
        [NetlistElement("Rterminationleft", :R, "left", "0"; value=z0),
         NetlistElement("Rterminationright", :R, "right", "0"; value=z0)])
    return compile_netlist(Netlist(elements; title="Physically terminated coupled tanks"))
end

function driven_circuit(passive::Netlist; coupling=nothing, right_capacitance=nothing)
    elements = NetlistElement[]
    for element in passive.elements
        element.kind in (:R, :L, :C) || throw(ArgumentError("use a passive RLC fixture"))
        if element.name == "ccouple" && coupling !== nothing
            coupling == 0 && continue
            element = NetlistElement(element.name, :C, element.positive, element.negative; value=coupling)
        elseif element.name == "cright" && right_capacitance !== nothing
            element = NetlistElement(element.name, :C, element.positive, element.negative; value=right_capacitance)
        end
        push!(elements, element)
    end
    append!(elements, [
        NetlistElement("Idriveleft", :I, "0", "left"; ac=1),
        NetlistElement("Idriveright", :I, "0", "right"; ac=0)])
    return compile_netlist(Netlist(elements; ports=passive.ports, title=passive.title))
end

end
