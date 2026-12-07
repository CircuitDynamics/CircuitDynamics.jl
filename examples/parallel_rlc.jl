include(joinpath(@__DIR__, "experiments", "parallel_rlc.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    ParallelRLCExample.main()
end
