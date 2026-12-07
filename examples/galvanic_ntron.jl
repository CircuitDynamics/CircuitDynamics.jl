include(joinpath(@__DIR__, "experiments", "galvanic_ntron.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    galvanic_ntron_demo()
end
