include(joinpath(@__DIR__,"experiments","reduced_transmission_line.jl"))
if abspath(PROGRAM_FILE)==@__FILE__
    ReducedTransmissionLineExample.main()
end
