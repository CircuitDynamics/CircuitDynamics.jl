using Test
using LinearAlgebra
using CircuitDynamics
using SuperconductingDevices

@testset "SuperconductingDevices.jl" begin
    include("package.jl")
    include("nanowire.jl")
    include("galvanic_ntron.jl")
    include("hotspot_transient.jl")
end
