include(joinpath(@__DIR__, "experiments", "netlist_resonator.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    NetlistResonatorExample.main()
end
