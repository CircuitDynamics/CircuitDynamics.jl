using Test
using LinearAlgebra

module _CryogenicNoiseExample
include(joinpath(@__DIR__, "..", "..", "examples", "cryogenic_noise.jl"))
end

@testset "Callen-Welton thermal noise: examples and documentation" begin
    h, kB = 6.62607015e-34, 1.380649e-23
    bath = CallenWeltonNoise(0.020)
    f = Frequency([0.0, 1e6, 6e9, 8e9])
    points = length(f)
    density = thermal_noise_psd(bath, f)

    @testset "Cryogenic circulator example and component budget" begin
        result = _CryogenicNoiseExample.cryogenic_noise_budget()
        @test nports(result.network) == 2
        @test size(result.network.covariance) == (2, 2, length(result.frequency))
        @test result.output ≈ sum(values(result.budget)) rtol=1e-12 atol=0
        @test all(>(0), result.budget.dump)
        @test !iszero(result.network.covariance[1, 2, 1])
        reference_density(T, frequency) =
            (h * frequency / 2) / tanh(h * frequency / (2kB * T))
        reference = [0.0081 * reference_density(300, frequency) +
                     0.991 * reference_density(0.020, frequency) +
                     0.0009 * reference_density(4, frequency)
                     for frequency in result.frequency.hz]
        @test result.output ≈ reference rtol=1e-12 atol=0

        equilibrium = _CryogenicNoiseExample.cryogenic_noise_budget(f;
            bath_temperature=0.020, dump_temperature=0.020, source_temperature=0.020)
        @test equilibrium.output ≈ density rtol=1e-12 atol=0
        @test equilibrium.network.covariance ≈
              noise_covariance(bath, equilibrium.network.network) rtol=1e-12 atol=0
        @test_throws ArgumentError _CryogenicNoiseExample.cryogenic_noise_budget(; dump_temperature=-1)
    end

    @testset "Quantum documentation examples" begin
        root = joinpath(@__DIR__, "..", "..")
        blocks = (
            (joinpath(root, "docs", "src", "noise.md"),
             r"```julia\n(using CircuitDynamics\n\nf = Frequency\(\[4e9.*?)```"s),
            (joinpath(root, "docs", "src", "examples", "cryogenic-noise.md"),
             r"```@example cryogenic\n(.*?)```"s),
        )
        for (index, (path, pattern)) in enumerate(blocks)
            block = only(collect(eachmatch(pattern, read(path, String)))).captures[1]
            document = Module(Symbol("QuantumNoiseDoc", index))
            Base.include_string(document, block, path)
            # Latest world: the bindings were created after this block started (Julia 1.12).
            @test Base.invokelatest(isdefined, document, :bath)
        end
    end
end
