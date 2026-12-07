include(joinpath(@__DIR__, "experiments", "snspd.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    snspd_demo()
end
