using CircuitDynamics

include(joinpath(@__DIR__, "..", "circuits", "network.jl"))
using .NetworkCircuits: network_fixture

frequency = Frequency(1, 10, 1001; unit=:GHz)
line, filter, network = network_fixture(frequency)

println("Network: ", nports(network), " ports; ", length(network), " frequencies")
println("Passive: ", ispassive(network), "; reciprocal: ", isreciprocal(network))
println("S21 at 1 GHz: ", s_db(network)[2, 1, 1], " dB")
println("Line delay: ", group_delay(line)[1], " s")

let directory = joinpath(@__DIR__, "..", ".network-roundtrip-$(getpid())-$(time_ns())")
    mkpath(directory)
    path = joinpath(directory, "network.s2p")
    try
        write_touchstone(path, network)
        restored = read_touchstone(path)
        @assert restored.s ≈ network.s
        println("Touchstone round-trip verified")
    finally
        rm(path; force=true)
        isempty(readdir(directory)) && rm(directory)
    end
end
