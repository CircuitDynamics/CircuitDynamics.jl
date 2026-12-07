include(joinpath(@__DIR__, "experiments", "network_reduction.jl"))

abspath(PROGRAM_FILE) == abspath(@__FILE__) && run_network_reduction_example()
