using Test
using LinearAlgebra
using Random
using CircuitDynamics

# Known 2-port admittance with one real pole and two complex pairs.
function vft_known(rng)
    poles = ComplexF64[-1e9, -2e8 + 3e9im, -5e8 + 7e9im]
    residues = [let r = 1e8 .* randn(rng, ComplexF64, 2, 2); (r + transpose(r)) ./ 2 end for _ in 1:3]
    residues[1] = real.(residues[1])
    D = [0.1 0.02; 0.02 0.05]
    H(s) = D + sum(isreal(a) ? residues[k] ./ (s - a) :
                   residues[k] ./ (s - a) + conj.(residues[k]) ./ (s - conj(a)) for (k, a) in enumerate(poles))
    return poles, residues, D, H
end

vft_sigma(model, f) = opnorm(rational_response(model, f))

@testset "Vector fitting and passivity" begin
    rng = MersenneTwister(2718)

    @testset "Exact recovery of a known rational response" begin
        poles, residues, D, H = vft_known(rng)
        f = Frequency(collect(range(0, 10e9; length=201)))
        data = cat([H(2π * im * x) for x in f.hz]...; dims=3)
        for count in (5, 6)
            model = vector_fit(f, data; parameter=:y, poles=count, passivity=false)
            @test model.rms_error < 1e-12
            @test model.passive === nothing
            @test all(a -> real(a) < 0, model.poles)
            check = Frequency(collect(range(3e7, 12e9; length=37)))
            @test maximum(k -> norm(rational_response(model, check.hz[k]) - H(2π * im * check.hz[k])), 1:37) <
                1e-10 * maximum(abs, data)
            count == 5 || continue
            found = sort(model.poles; by=a -> (imag(a), real(a)))
            @test found ≈ sort(poles; by=a -> (imag(a), real(a))) rtol=1e-9
            for (k, a) in enumerate(found)
                j = findfirst(b -> isapprox(a, b; rtol=1e-9), poles)
                @test model.residues[:, :, k] ≈ residues[j] rtol=1e-8
            end
            @test model.D ≈ D rtol=1e-9
        end
        model = vector_fit(f, data; parameter=:y, poles=5, passivity=false)
        ss = state_space(model)
        @test size(ss.A) == (2 * (1 + 2 + 2), 2 * (1 + 2 + 2))
        @test maximum(real, eigvals(ss.A)) < 0
        for x in (0.0, 1.3e9, 6.6e9)
            s = 2π * im * x
            @test ss.C * ((s * I - ss.A) \ ss.B) + ss.D ≈ H(s) rtol=1e-9
            @test model(x) == rational_response(model, x)
        end
        @test rational_response(model, Frequency([1e9, 2e9])) ≈ cat(model(1e9), model(2e9); dims=3)
        @test isreal(model(0.0))
        @test_throws ArgumentError vector_fit(f, data; parameter=:z)
        @test_throws ArgumentError vector_fit(f, data; poles=0)
        @test_throws ArgumentError vector_fit(f, data; poles=ComplexF64[1e9])
        @test_throws ArgumentError vector_fit(f, data; asymptote=:E)
        @test_throws ArgumentError vector_fit(f, data; poles=500, passivity=false)
        @test_throws DimensionMismatch vector_fit(f, data[:, :, 1:10])
        # Explicit initial poles and the s-proportional asymptote.
        E = [1e-12 0.0; 0.0 2e-12]
        data_e = cat([H(2π * im * x) + 2π * im * x .* E for x in f.hz]...; dims=3)
        model_e = vector_fit(f, data_e; parameter=:y, poles=ComplexF64[-1e8, -1e8 + 2e9im, -1e8 + 8e9im],
            asymptote=:DE, passivity=false)
        @test model_e.rms_error < 1e-9 * maximum(abs, data_e)
        @test model_e.E ≈ E rtol=1e-6
        @test_throws ArgumentError state_space(model_e)
        @test_throws ArgumentError vector_fit(f, data_e; parameter=:y, asymptote=:DE, passivity=true)
    end

    @testset "Touchstone fixture: lossy L-C low-pass" begin
        path = joinpath(@__DIR__, "..", "fixtures", "lowpass_filter.s2p")
        network = read_touchstone(path)
        @test nports(network) == 2 && first(network.frequency.hz) == 0
        raw = vector_fit(network; poles=8, passivity=false)
        @test raw.rms_error < 1e-7          # data carries 8 significant digits
        model = vector_fit(network; poles=8)
        @test model.passive === true
        @test model.rms_error < 2e-6
        @test model.perturbation < 1e-5
        @test model.z0 == [50.0, 50.0] && model.parameter === :s
        dense = vcat(collect(range(0, 20e9; length=4001)), exp10.(range(9, 13; length=400)))
        @test maximum(x -> vft_sigma(model, x), dense) <= 1 + 1e-10
        diagnostics = passivity_violations(model)
        @test isempty(diagnostics.frequencies) && diagnostics.worst <= 1e-10
        @test maximum(abs, Network(model, network.frequency).s - network.s) < 1e-5
        multiport = RealMultiport(model)
        @test multiport.references == [50.0, 50.0]
        block = LinearBlock(model, ["a", "b"])
        @test isreal(block_admittance(block, 0.0))
        @test block_admittance(block, 1.234e9) ≈ s2y(reshape(model(1.234e9), 2, 2, 1), 50.0)[:, :, 1]
        mp_block = LinearBlock(multiport, ["a", "b"])
        @test block_admittance(mp_block, 1.234e9) ≈ block_admittance(block, 1.234e9) rtol=1e-9
        # Admittance-parameter fit of the same data (finite Y thanks to the series loss).
        ymodel = vector_fit(network; poles=8, parameter=:y)
        @test ymodel.passive === true
        Y = s2y(network)
        @test maximum(k -> norm(ymodel(network.frequency.hz[k]) - Y[:, :, k]), 1:length(network)) <
            1e-4 * maximum(abs, Y)
        hermitian_min(x) = eigmin(Hermitian((ymodel(x) + ymodel(x)') / 2))
        @test minimum(hermitian_min, dense) >= -1e-12 * maximum(abs, Y)
        @test_throws ArgumentError RealMultiport(ymodel)
        @test_throws ArgumentError vector_fit(renormalize(network, [50, 75]; s_def=:pseudo); poles=8)
    end

    @testset "Passivity enforcement of non-passive data" begin
        network = read_touchstone(joinpath(@__DIR__, "..", "fixtures", "lowpass_filter.s2p"))
        gain = Network(network.frequency, network.s .* 1.03)
        unenforced = vector_fit(gain; poles=8, passivity=false)
        diagnostics = passivity_violations(unenforced)
        @test diagnostics.worst > 0.02
        @test !isempty(diagnostics.frequencies)
        # Reported Hamiltonian crossings are frequencies where σmax touches 1.
        crossings = something(diagnostics.crossings, Float64[])
        @test all(x -> abs(vft_sigma(unenforced, x) - 1) < 1e-5, crossings)
        enforced = vector_fit(gain; poles=8)
        @test enforced.passive === true
        dense = vcat(collect(range(0, 20e9; length=8001)), exp10.(range(9, 13; length=400)))
        @test maximum(x -> vft_sigma(enforced, x), dense) <= 1 + 1e-9
        @test isempty(passivity_violations(enforced).frequencies)
        @test 0 < enforced.perturbation < 0.05
        # The passive model stays close to the (necessarily non-passive) data.
        @test enforced.rms_error < 0.03
        @test_throws ArgumentError vector_fit(gain; poles=8, passivity_iterations=0)
    end
end
