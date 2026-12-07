include(joinpath(@__DIR__, "experiments", "optional_linear_backends.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    optional_linear_demo()
end
