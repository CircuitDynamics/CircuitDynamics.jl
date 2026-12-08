using Test
using LinearAlgebra

module _CryogenicNoiseExample
include(joinpath(@__DIR__, "..", "..", "examples", "cryogenic_noise.jl"))
end

@testset "Callen-Welton thermal noise" begin
    h, kB = 6.62607015e-34, 1.380649e-23
    bath = CallenWeltonNoise(0.020)
    f = Frequency([0.0, 1e6, 6e9, 8e9])
    points = length(f)
    density = thermal_noise_psd(bath, f)

    @testset "PSD normalization and numerical limits" begin
        @test (@inferred thermal_noise_psd(bath, 6e9)) == density[3]
        @test density[1] == kB * bath.temperature
        @test density[3] ≈ h * 6e9 / 2 rtol=2e-6 atol=0
        @test thermal_noise_psd(ThermalNoise(290), f) == fill(kB * 290, points)
        @test thermal_noise_psd(CallenWeltonNoise(290), 1e6) ≈ kB * 290 rtol=1e-12 atol=0
        @test thermal_noise_psd(CallenWeltonNoise(0), f) ≈ h / 2 .* f.hz rtol=1e-15 atol=0
        @test thermal_noise_psd(CallenWeltonNoise(0), 0.0) == 0
        @test thermal_noise_psd(CallenWeltonNoise(nextfloat(0.0)), 6e9) == h / 2 * 6e9
        @test thermal_noise_psd(bath, nextfloat(0.0)) == kB * bath.temperature
        @test thermal_noise_psd(CallenWeltonNoise(floatmax(Float64)), 6e9) ==
              kB * floatmax(Float64)
        @test isfinite(thermal_noise_psd(bath, floatmax(Float64)))

        for temperature in (0.020, 4.0, 290.0), frequency in (1e-9, 1e6, 6e9, 1e15)
            reference = setprecision(256) do
                half = BigFloat("6.62607015e-34") * BigFloat(frequency) / 2
                half / tanh(half / (BigFloat("1.380649e-23") * BigFloat(temperature)))
            end
            @test thermal_noise_psd(CallenWeltonNoise(temperature), frequency) ≈
                  Float64(reference) rtol=2e-15 atol=0
        end
        for value in (-1.0, Inf, NaN)
            @test_throws ArgumentError CallenWeltonNoise(value)
            @test_throws ArgumentError thermal_noise_psd(bath, value)
            @test_throws ArgumentError thermal_noise_psd(ThermalNoise(290), value)
        end
    end

    @testset "Passive covariance and restrictions" begin
        S = ComplexF64[0.1 0.3im 0.05; 0.2 0.1im 0.15; 0.1 0.2 0]
        network = Network(f, repeat(reshape(S, 3, 3, 1), 1, 1, points); z0=[50, 75, 100])
        noisy = NoiseNetwork(network, bath)
        deficit = Matrix{ComplexF64}(I, 3, 3) - S * S'
        @test size(noisy.covariance) == (3, 3, points)
        for point in 1:points
            @test noisy.covariance[:, :, point] ≈ density[point] .* deficit rtol=1e-12 atol=0
        end
        @test !iszero(noisy.covariance[1, 2, 3])
        @test all(iszero, NoiseNetwork(thru(f), bath).covariance)
        @test output_noise_psd(NoiseNetwork(matched(f), CallenWeltonNoise(0))) ≈
              h / 2 .* f.hz rtol=1e-15 atol=0
        @test_throws ArgumentError NoiseNetwork(Network(f, 10 .* network.s), bath)
        active = Network(f, repeat(reshape(2 .* Matrix{Float64}(I, 2, 2), 2, 2, 1),
                                   1, 1, points))
        @test_throws ArgumentError NoiseNetwork(active, CallenWeltonNoise(0))
        @test_throws ArgumentError NoiseNetwork(Network(f, network.s; z0=50 + im), bath)
        @test_throws ArgumentError NoiseNetwork(Network(f, network.s; s_def=:pseudo), bath)
    end

    @testset "Matched source, reference and integration conventions" begin
        network = attenuator(f, 6)
        gain = abs2.(network.s[2, 1, :])
        noisy = NoiseNetwork(network, bath)
        @test output_noise_psd(noisy; source_model=bath) ≈ density rtol=1e-12 atol=0
        @test output_noise_psd(noisy; source_temperature=bath.temperature) ≈
              (1 .- gain) .* density .+ gain .* (kB * bath.temperature) rtol=1e-12 atol=0
        @test output_noise_psd(noisy; source_model=ThermalNoise(bath.temperature)) ==
              output_noise_psd(noisy; source_temperature=bath.temperature)
        @test noise_factor(noisy; reference_model=bath) ≈ 1 ./ gain rtol=1e-12
        @test noise_figure(noisy; reference_model=bath) ≈ fill(6.0, points) rtol=1e-12
        @test noise_factor(noisy; reference_model=ThermalNoise(290)) ==
              noise_factor(noisy; temperature=290) == noise_factor(noisy)
        @test integrated_noise_power(noisy; source_model=bath) ≈
              integrate_noise_psd(f, density) rtol=1e-12 atol=0
        @test integrated_noise_power(noisy; band=(1e6, 6e9), source_model=bath) ≈
              integrate_noise_psd(f, density; band=(1e6, 6e9)) rtol=1e-12 atol=0
        @test_throws ArgumentError output_noise_psd(noisy; source_temperature=20, source_model=bath)
        @test_throws ArgumentError integrated_noise_power(noisy; source_temperature=20, source_model=bath)
        @test_throws ArgumentError noise_factor(noisy; temperature=20, reference_model=bath)
        @test_throws ArgumentError noise_figure(noisy; temperature=20, reference_model=bath)
        @test_throws ArgumentError output_noise_psd(noisy; source_model=bath, input_port=3)
        @test_throws ArgumentError noise_factor(noisy; reference_model=ThermalNoise(0))
        @test_throws ArgumentError noise_factor(noisy; reference_model=CallenWeltonNoise(0))

        positive_f = Frequency([4e9, 6e9, 8e9])
        vacuum = CallenWeltonNoise(0)
        vacuum_atten = NoiseNetwork(attenuator(positive_f, 6), vacuum)
        @test output_noise_psd(vacuum_atten; source_model=vacuum) ≈
              h / 2 .* positive_f.hz rtol=1e-12 atol=0
        @test noise_factor(vacuum_atten; reference_model=vacuum) ≈ fill(10^0.6, 3)
        zero_gain = NoiseNetwork(Network(positive_f, zeros(2, 2, 3)), zeros(2, 2))
        @test all(isinf, noise_factor(zero_gain; reference_model=vacuum))
        @test all(isinf, noise_figure(zero_gain; reference_model=vacuum))
    end

    @testset "Reflected equilibrium and unequal-temperature cascade" begin
        reflected_s = repeat(reshape(ComplexF64[0.1 0.4im; 0.4im -0.15], 2, 2, 1),
                             1, 1, points)
        reflected = NoiseNetwork(Network(f, reflected_s), bath)
        atten = NoiseNetwork(attenuator(f, 6), bath)
        equilibrium = cascade(reflected, atten)
        @test equilibrium.covariance ≈ noise_covariance(bath, equilibrium.network) rtol=1e-12 atol=0

        warm_model = CallenWeltonNoise(4)
        warm = NoiseNetwork(attenuator(f, 20), warm_model)
        cold = NoiseNetwork(attenuator(f, 20), bath)
        chain = cascade(warm, cold)
        expected = 0.99 .* (density .+ 0.01 .* thermal_noise_psd(warm_model, f))
        @test output_noise_psd(chain) ≈ expected rtol=1e-12 atol=0
    end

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
