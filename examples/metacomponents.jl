include(joinpath(@__DIR__, "experiments", "metacomponents.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    MetaComponentsExample.main()
end
