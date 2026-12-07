include(joinpath(@__DIR__, "experiments", "coupled_resonators.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    CoupledResonatorsExample.main()
end
