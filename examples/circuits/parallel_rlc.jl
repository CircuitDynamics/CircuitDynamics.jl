module ParallelRLCCircuits

using CircuitDynamics

const NETLIST_DIRECTORY = normpath(joinpath(@__DIR__, "..", "netlists"))

function parameters(netlist::Netlist)
    values = Dict(e.name => e.value for e in netlist.elements)
    return (resistance=values["rloss"], inductance=values["lres"],
            capacitance=values["cres"])
end

function parallel_rlc_circuits()
    passive = read_netlist(joinpath(NETLIST_DIRECTORY, "parallel_rlc.cir"))
    driven = compile_netlist(joinpath(NETLIST_DIRECTORY, "parallel_rlc_driven.cir"))
    return (; passive, driven)
end

"""Add the physical load; a port declaration alone does not terminate solve_ac."""
function terminated_tank(driven, z0)
    return compile_netlist(Netlist(vcat(driven.netlist.elements,
        [NetlistElement("Rtermination", :R, "tank", "0"; value=z0)])))
end

end
