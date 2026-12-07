include(joinpath(@__DIR__, "experiments", "resonator_hybridization.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("provide at most one output directory"))
    ResonatorHybridizationExample.main(isempty(ARGS) ? joinpath(@__DIR__, "plots") : only(ARGS))
end
