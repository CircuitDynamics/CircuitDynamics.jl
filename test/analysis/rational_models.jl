using Test
using LinearAlgebra
using CircuitDynamics

# Circuit-level realizations of vector-fitted models (the fitting itself is tested
# with RFNetworks).
@testset "Vector-fitted models as circuit blocks" begin
    network = read_touchstone(joinpath(@__DIR__, "..", "fixtures", "lowpass_filter.s2p"))
    model = vector_fit(network; poles=8)
    @test model.passive === true
    multiport = RealMultiport(model)
    @test multiport.references == [50.0, 50.0]
    block = LinearBlock(model, ["a", "b"])
    @test isreal(block_admittance(block, 0.0))
    @test block_admittance(block, 1.234e9) ≈ s2y(reshape(model(1.234e9), 2, 2, 1), 50.0)[:, :, 1]
    mp_block = LinearBlock(multiport, ["a", "b"])
    @test block_admittance(mp_block, 1.234e9) ≈ block_admittance(block, 1.234e9) rtol=1e-9
    @test state_space(model; block=true) isa LinearStateSpaceBlock
    ymodel = vector_fit(network; poles=8, parameter=:y)
    @test_throws ArgumentError RealMultiport(ymodel)
end
