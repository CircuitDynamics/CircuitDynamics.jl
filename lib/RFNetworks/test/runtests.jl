using Test
using LinearAlgebra
using Random
using RFNetworks

@testset "RFNetworks.jl" begin
    @testset "Standalone package" begin
        # RFNetworks is the lower layer: loading it must not load CircuitDynamics.
        @test !any(id -> id.name == "CircuitDynamics", keys(Base.loaded_modules))
        @test Set(names(RFNetworks)) ⊇ Set([:Network, :Frequency, :cascade, :vector_fit,
                                           :read_touchstone, :NoiseNetwork])
    end
    include("network.jl")
    include("touchstone.jl")
    include("noise.jl")
    include("quantum_noise.jl")
    include("vector_fitting.jl")
end
