using Test
using LinearAlgebra

struct _NoiseTestModel <: AbstractNoiseModel
    density::Float64
end

function CircuitDynamics.noise_covariance(model::_NoiseTestModel, network::Network)
    C = zeros(ComplexF64, nports(network), nports(network), length(network))
    C[end, end, :] .= model.density
    return C
end

@testset "Native noise models" begin
    kB = 1.380649e-23
    temperature = 290.0
    kT = kB * temperature
    frequency = Frequency([1e9, 2e9, 4e9])
    points = length(frequency)
    attenuator = zeros(ComplexF64, 2, 2, points)
    transmission = 0.5 * cis(0.3)
    attenuator[1, 2, :] .= transmission
    attenuator[2, 1, :] .= transmission
    network = Network(frequency, attenuator; name="6 dB attenuator")
    noisy = NoiseNetwork(network, ThermalNoise(temperature))
    expected = kT * (1 - abs2(transmission))

    @test size(noisy.covariance) == (2, 2, points)
    @test nports(noisy) == 2
    @test length(noisy) == points
    @test all(isapprox.(real.(noisy.covariance[1, 1, :]), expected; rtol=1e-12, atol=0))
    @test all(isapprox.(real.(noisy.covariance[2, 2, :]), expected; rtol=1e-12, atol=0))
    @test all(iszero, noisy.covariance[1, 2, :])
    @test all(isapprox.(output_noise_psd(noisy), expected; rtol=1e-12, atol=0))
    @test all(isapprox.(output_noise_psd(noisy; source_temperature=temperature), kT;
                       rtol=1e-12, atol=0))
    @test noise_factor(noisy; temperature=temperature) ≈ fill(4.0, points)
    @test noise_figure(noisy; temperature=temperature) ≈ fill(10log10(4.0), points)
    @test integrated_noise_power(noisy) ≈ expected * 3e9 rtol=1e-12 atol=0
    @test integrated_noise_power(noisy; band=(1.5e9, 3e9)) ≈ expected * 1.5e9 rtol=1e-12 atol=0

    @test all(iszero, NoiseNetwork(network, ThermalNoise(0)).covariance)
    @test all(iszero, NoiseNetwork(thru(frequency), ThermalNoise(temperature)).covariance)
    load = NoiseNetwork(matched(frequency), ThermalNoise(temperature))
    @test output_noise_psd(load) ≈ fill(kT, points) rtol=1e-12 atol=0
    @test_throws ArgumentError noise_factor(load)
    @test_throws ArgumentError ThermalNoise(-1)
    @test_throws ArgumentError ThermalNoise(Inf)
    @test_throws ArgumentError ThermalNoise(NaN)
    active = copy(attenuator)
    active[2, 1, :] .= 2
    @test_throws ArgumentError NoiseNetwork(Network(frequency, active), ThermalNoise(temperature))
    @test_throws ArgumentError NoiseNetwork(Network(frequency, active), ThermalNoise(0))
    @test_throws ArgumentError NoiseNetwork(Network(frequency, attenuator; z0=50 + 1im),
                                            ThermalNoise(temperature))
    @test_throws ArgumentError NoiseNetwork(Network(frequency, attenuator; s_def=:pseudo),
                                            ThermalNoise(temperature))

    @testset "Covariance validation at physical density scales" begin
        covariance = kT .* ComplexF64[2 im; -im 1]
        model = CovarianceNoise(covariance)
        supplied = NoiseNetwork(network, model)
        @test supplied.covariance[:, :, 2] ≈ covariance rtol=1e-12 atol=0
        covariance[1, 1] = 0
        @test supplied.covariance[1, 1, 1] ≈ 2kT rtol=1e-12 atol=0
        returned = noise_covariance(supplied)
        returned[1, 1, 1] = 0
        @test supplied.covariance[1, 1, 1] ≈ 2kT rtol=1e-12 atol=0
        @test all(iszero, NoiseNetwork(network, zeros(2, 2)).covariance)
        @test_throws ArgumentError CovarianceNoise(kT .* [1 1; 0 1])
        @test_throws ArgumentError CovarianceNoise(kT .* [1 2; 2 1])
        @test_throws ArgumentError CovarianceNoise(kT .* [1 0; 0 -1e-5])
        @test_throws ArgumentError CovarianceNoise([NaN 0; 0 1])
        @test_throws ArgumentError CovarianceNoise([Inf 0; 0 1])
        @test_throws DimensionMismatch CovarianceNoise(ones(2, 3))
        @test_throws DimensionMismatch NoiseNetwork(network, ones(1, 1))
        @test_throws DimensionMismatch NoiseNetwork(network, zeros(2, 2, points + 1))
        # Relative roundoff is tolerated; an absolute "1e-12 W/Hz" test is not used.
        almost_psd = kT .* [1 0; 0 -1e-12]
        @test minimum(eigvals(Hermitian(CovarianceNoise(almost_psd).covariance))) >= 0
        @test output_noise_psd(NoiseNetwork(network, _NoiseTestModel(kT))) ≈
              fill(kT, points) rtol=1e-12 atol=0
        @test_throws ArgumentError NoiseNetwork(network, _NoiseTestModel(-kT))
    end

    @testset "Independent source helpers" begin
        white = noise_covariance(WhiteNoise([kT, 2kT]), network)
        @test white[:, :, 1] ≈ Diagonal([kT, 2kT]) rtol=1e-12 atol=0
        @test noise_covariance(WhiteNoise(kT), network)[:, :, 2] ≈
              kT .* Matrix{Float64}(I, 2, 2) rtol=1e-12 atol=0
        @test_throws ArgumentError WhiteNoise(-kT)
        @test_throws ArgumentError WhiteNoise(Float64[])
        @test_throws DimensionMismatch noise_covariance(WhiteNoise([kT]), network)
        q = 1.602176634e-19
        @test shot_noise_psd(-1e-3) ≈ 2q * 1e-3 rtol=1e-12 atol=0
        shot = noise_covariance(ShotNoise(1e-3; wave_transfer=2 + im), network)
        @test real(shot[1, 1, 1]) ≈ 5 * 2q * 1e-3 rtol=1e-12 atol=0
        shot_ports = noise_covariance(ShotNoise([1e-3, -2e-3]; wave_transfer=[1, 2]), network)
        @test real(shot_ports[2, 2, 2]) ≈ 4 * 2q * 2e-3 rtol=1e-12 atol=0
        @test_throws ArgumentError shot_noise_psd(Inf)
        @test_throws ArgumentError shot_noise_psd(1; charge=0)
        @test_throws ArgumentError ShotNoise(NaN; wave_transfer=1)
        @test_throws ArgumentError ShotNoise(1; wave_transfer=Inf)
        @test_throws ArgumentError ShotNoise(Float64[]; wave_transfer=1)
        @test_throws ArgumentError ShotNoise(1; wave_transfer=ComplexF64[])
        flicker = noise_covariance(FlickerNoise([1e-12, 2e-12]), network)
        @test real.(flicker[1, 1, :]) ≈ 1e-12 ./ frequency.hz rtol=1e-12 atol=0
        @test flicker_noise_psd(10; coefficient=2, exponent=2) ≈ 0.02
        @test_throws ArgumentError flicker_noise_psd(0; coefficient=1)
        @test_throws ArgumentError FlickerNoise(1; exponent=-1)
        @test_throws ArgumentError noise_covariance(FlickerNoise(1), matched(Frequency([0.0])))
    end

    @testset "Correlated complex linear propagation" begin
        C = kT .* ComplexF64[2 im; -im 1]
        H = ComplexF64[1 + im 2; -im 0.5; 0 1]
        expected_covariance = H * C * H'
        @test propagate_covariance(H, C) ≈ expected_covariance rtol=1e-12 atol=0
        Ccube = repeat(reshape(C, 2, 2, 1), 1, 1, points)
        Hcube = repeat(reshape(H, 3, 2, 1), 1, 1, points)
        Hcube[:, :, 2] .*= 2
        @test propagate_covariance(H, Ccube)[:, :, 1] ≈ expected_covariance rtol=1e-12 atol=0
        @test propagate_covariance(Hcube, C)[:, :, 2] ≈ 4expected_covariance rtol=1e-12 atol=0
        @test propagate_covariance(Hcube, Ccube)[:, :, 3] ≈ expected_covariance rtol=1e-12 atol=0
        @test propagate_covariance(H, NoiseNetwork(network, C))[:, :, 1] ≈
              expected_covariance rtol=1e-12 atol=0
        J = ComplexF64[2 im; 0 3]
        Cout = linearized_covariance(J, C)
        @test J * Cout * J' ≈ C rtol=1e-12 atol=0
        @test_throws DimensionMismatch propagate_covariance(ones(1, 3), C)
        @test_throws DimensionMismatch propagate_covariance(Hcube, zeros(2, 2, points + 1))
        @test_throws ArgumentError propagate_covariance(fill(NaN, 1, 2), C)
        @test_throws DimensionMismatch linearized_covariance(ones(1, 2), C)
        @test_throws SingularException linearized_covariance(zeros(2, 2), C)
    end

    @testset "Equilibrium cascade and Friis" begin
        twice = cascade(noisy, noisy)
        thermal_cascade = noise_covariance(ThermalNoise(temperature), twice.network)
        @test twice.covariance ≈ thermal_cascade rtol=1e-12 atol=0
        @test twice.network.s[2, 1, :] ≈ fill(transmission^2, points)
        @test noise_factor(twice) ≈ fill(16.0, points)
        # A mismatched, lossy reciprocal network exercises reflected noise.
        reflected_s = repeat(reshape(ComplexF64[0.1 0.4im; 0.4im -0.15], 2, 2, 1),
                             1, 1, points)
        reflected = NoiseNetwork(Network(frequency, reflected_s), ThermalNoise(temperature))
        equilibrium = cascade(reflected, noisy)
        @test equilibrium.covariance ≈
              noise_covariance(ThermalNoise(temperature), equilibrium.network) rtol=1e-12 atol=0
        gain1, gain2, factor1, factor2 = 10.0, 5.0, 2.0, 3.0
        amplifier1 = zeros(ComplexF64, 2, 2, points)
        amplifier2 = similar(amplifier1)
        fill!(amplifier2, 0)
        amplifier1[2, 1, :] .= sqrt(gain1)
        amplifier2[2, 1, :] .= sqrt(gain2)
        stage1 = NoiseNetwork(Network(frequency, amplifier1),
                              Diagonal([0.0, kT * gain1 * (factor1 - 1)]))
        stage2 = NoiseNetwork(Network(frequency, amplifier2),
                              Diagonal([0.0, kT * gain2 * (factor2 - 1)]))
        @test noise_factor(stage1) ≈ fill(factor1, points)
        @test noise_factor(cascade(stage1, stage2)) ≈
              fill(factor1 + (factor2 - 1) / gain1, points)
        zero_gain = NoiseNetwork(Network(frequency, zeros(2, 2, points)), zeros(2, 2))
        @test all(isinf, noise_factor(zero_gain))
        @test all(isinf, noise_figure(zero_gain))
        @test_throws ArgumentError noise_factor(noisy; temperature=0)
        @test_throws ArgumentError noise_factor(noisy; temperature=Inf)
        @test_throws ArgumentError output_noise_psd(noisy, 3)
        @test_throws ArgumentError output_noise_psd(noisy; source_temperature=-1)
        @test_throws ArgumentError output_noise_psd(noisy; source_temperature=290, input_port=3)
        different_reference = NoiseNetwork(Network(frequency, attenuator; z0=75),
                                            ThermalNoise(temperature))
        @test_throws ArgumentError cascade(noisy, different_reference)
        other_frequency = NoiseNetwork(Network(Frequency([1e9, 2e9, 5e9]), attenuator),
                                        ThermalNoise(temperature))
        @test_throws ArgumentError cascade(noisy, other_frequency)
        @test_throws ArgumentError cascade(noisy, load)
    end

    @testset "Arbitrary internal connections preserve correlations" begin
        S = zeros(ComplexF64, 5, 5, points)
        couplings = ComplexF64[0.1im, 0.2, -0.3im, 0.1]
        S[1, 2:5, :] .= reshape(couplings, 4, 1)
        u = ComplexF64[1, im, 0.5, -im, 2]
        C = kT .* (u * u' + Matrix{Float64}(I, 5, 5))
        multiport = NoiseNetwork(Network(frequency, S), C)
        connected = innerconnect(multiport, [(2, 3), (4, 5)])
        H = reshape(vcat(1, couplings[[2, 1, 4, 3]]), 1, 5)
        @test nports(connected) == 1
        @test connected.covariance[:, :, 1] ≈ H * C * H' rtol=1e-12 atol=0
        @test all(iszero, connected.network.s)
        unchanged = innerconnect(multiport, Tuple{Int,Int}[])
        @test unchanged.covariance ≈ multiport.covariance rtol=1e-12 atol=0
        @test_throws ArgumentError innerconnect(multiport, [(2, 2)])
        @test_throws ArgumentError innerconnect(multiport, [(0, 3)])
        @test_throws ArgumentError innerconnect(multiport, [(2, 3), (3, 4)])
        @test_throws ArgumentError innerconnect(noisy, [(1, 2)])
        @test_throws ArgumentError connect(noisy, 0, noisy, 1)
        complex_reference = NoiseNetwork(Network(frequency, S; z0=50 + im), C)
        @test_throws ArgumentError innerconnect(complex_reference, [(2, 3)])
        @test_throws ArgumentError output_noise_psd(complex_reference)
    end

    @testset "Bandwidth integration" begin
        f = Frequency([1.0, 2.0, 4.0])
        @test integrate_noise_psd(f, [1.0, 2.0, 4.0]) ≈ 7.5
        @test integrate_noise_psd(f, [1.0, 2.0, 4.0]; band=(1.5, 3.0)) ≈ 3.375
        @test integrate_noise_psd(f, ones(3); band=(2.0, 2.0)) == 0
        @test integrate_noise_psd(Frequency([1.0]), [3.0]) == 0
        @test_throws DimensionMismatch integrate_noise_psd(f, ones(2))
        @test_throws ArgumentError integrate_noise_psd(f, [1.0, -1e-30, 1.0])
        @test_throws ArgumentError integrate_noise_psd(f, [1.0, NaN, 1.0])
        @test_throws ArgumentError integrate_noise_psd(f, ones(3); band=(0.0, 3.0))
        @test_throws ArgumentError integrate_noise_psd(f, ones(3); band=(3.0, 2.0))
    end
end
