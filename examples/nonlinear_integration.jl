include(joinpath(@__DIR__, "experiments", "nonlinear_integration.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    nonlinear_integration(isempty(ARGS) ? nothing : only(ARGS))
end
