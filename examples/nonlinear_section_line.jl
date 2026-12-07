include(joinpath(@__DIR__, "experiments", "nonlinear_section_line.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("provide at most one output directory"))
    NonlinearSectionLineExample.main(isempty(ARGS) ? joinpath(@__DIR__, "plots") : only(ARGS))
end
