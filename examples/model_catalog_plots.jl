include(joinpath(@__DIR__, "experiments", "model_catalog_plots.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    model_catalog_plots()
end
