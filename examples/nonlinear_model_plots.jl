include(joinpath(@__DIR__, "experiments", "nonlinear_model_plots.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    nonlinear_model_plots()
end
