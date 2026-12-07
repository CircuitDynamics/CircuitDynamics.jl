include(joinpath(@__DIR__, "experiments", "netlist_resonator_plots.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("provide at most one output directory"))
    NetlistResonatorPlots.main(isempty(ARGS) ? joinpath(@__DIR__, "plots") : only(ARGS))
end
