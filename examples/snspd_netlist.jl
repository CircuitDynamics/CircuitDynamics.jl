include(joinpath(@__DIR__, "experiments", "snspd_netlist.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    snspd_netlist_demo()
end
