include(joinpath(@__DIR__, "experiments", "ntron.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    ntron_demo()
end
