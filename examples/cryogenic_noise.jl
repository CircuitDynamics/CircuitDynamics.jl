include(joinpath(@__DIR__, "experiments", "cryogenic_noise.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    run_cryogenic_noise()
end
