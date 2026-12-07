module ResonatorHybridizationTests

using CircuitDynamics
using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "..", "examples", "resonator_hybridization.jl"))
const Example = ResonatorHybridizationExample

@testset "Hybridized modes, avoided crossing and voltage weights" begin
    l, c, cc = 1e-6, 1e-12, 0.1e-12
    modes = Example.normal_modes(l, c, c, cc)
    @test modes.frequencies ≈ [inv(2pi*sqrt(l*(c+2cc))), inv(2pi*sqrt(l*c))]
    @test modes.left_weights ≈ [0.5, 0.5]
    @test prod(modes.vectors[:, 1]) < 0
    @test prod(modes.vectors[:, 2]) > 0
    for k in 1:2
        vector = modes.vectors[:, k]
        lhs = vector ./ l
        rhs = (2pi*modes.frequencies[k])^2 .* (modes.capacitance * vector)
        @test norm(lhs-rhs) / norm(lhs) < 1e-13
    end
    uncoupled = Example.normal_modes(l, c, c, 0)
    @test uncoupled.frequencies ≈ fill(inv(2pi*sqrt(l*c)), 2)
    tuning = Example.tuning_sweep((resistance=1e5, inductance=l, capacitance=c, coupling=cc))
    @test all(tuning.frequency[2, :] .> tuning.frequency[1, :])
    @test tuning.bare_left[51] ≈ tuning.bare_right[51]
    @test tuning.weight[:, 51] ≈ [0.5, 0.5]
    @test tuning.weight[1, 1] < 0.2
    @test tuning.weight[1, end] > 0.8
    @test all(0 .<= tuning.weight .<= 1)
    @test maximum(abs, diff(tuning.weight; dims=2)) < 0.05
    @test_throws ArgumentError Example.normal_modes(l, c, c, -cc)
    @test_throws ArgumentError Example.normal_modes(0, c, c, cc)
end

@testset "Pulse spectrum units, phase and sampled Fourier integration" begin
    pulse = PulseSource(0, 1e-3, 20e-9, 0.2e-9, 0.2e-9, 1e-9, 4e-6)
    f0 = inv(2pi*sqrt(1e-6*1e-12))
    spectrum = Example.pulse_integral(pulse, [-f0, 0, f0])
    @test spectrum[2] ≈ 1.2e-12
    @test spectrum[1] ≈ conj(spectrum[3])
    times = collect(range(0, 40e-9; length=10001))
    sampled = Example.sampled_integrals(times, permutedims(pulse.(times)), [0, f0])
    @test sampled[1, 1] ≈ spectrum[2] rtol=1e-12
    @test abs(sampled[1, 2]-spectrum[3]) / abs(spectrum[3]) < 2e-6
    simple = Example.sampled_integrals([0, 1, 2], [1 1 1; 0 1 2], [0])
    @test simple[:, 1] ≈ [2, 2]
    @test_throws ArgumentError Example.pulse_integral(
        PulseSource(1e-6, 1e-3, 0, 1e-9, 1e-9, 1e-9, 4e-9), [f0])
    @test_throws ArgumentError Example.sampled_integrals([0, 1, 3], [1 1 1], [f0])
    @test_throws ArgumentError Example.sampled_integrals([0, 1], [1 NaN], [f0])
    @test_throws DimensionMismatch Example.sampled_integrals([0, 1], [1 1 1], [f0])
end

@testset "Left-only pulse, cross-talk controls, energy and TD/FD convergence" begin
    mktempdir() do directory
        result = Example.main(directory)
        data = result.data
        fine, spectrum = last(data.responses), last(data.spectra)
        @test all(isfile, result.paths) && isfile(result.html_path)
        @test data.parameters.coupling == 0.1e-12
        @test maximum(abs, data.control_response.voltage[2, :]) == 0
        @test data.control_response.trace.stored_energy[1] == 0
        @test all(iszero, fine.trace.sources["idriveright"])
        @test maximum(abs, fine.voltage[2, :]) > 0.5maximum(abs, fine.voltage[1, :])
        @test maximum(data.energy.right) > 0.2maximum(fine.trace.stored_energy)
        @test fine.trace.stored_energy[1] == 0
        @test maximum(abs, data.energy.left + data.energy.right + data.energy.coupling -
                                 fine.trace.stored_energy) < 1e-24
        @test maximum(abs, fine.trace.energy_balance) < 1e-21
        @test all(data.errors[1:end-1] ./ data.errors[2:end] .> 3.6)
        @test data.errors[end] < 2e-3
        @test maximum(abs.(spectrum.td - spectrum.infinite) ./
                      maximum(abs.(spectrum.infinite); dims=2)) < 2e-3
        @test size(spectrum.td) == (2, length(data.spectral_frequency))

        short = Example.pulse_response(data.circuit, data.pulse, 300e-9, data.modes.symmetric)
        check = Example.spectral_comparison(data.circuit, short, data.pulse,
            Frequency([data.modes.antisymmetric, (data.modes.antisymmetric+data.modes.symmetric)/2,
                       data.modes.symmetric]))
        uncorrected = maximum(abs.(check.td-check.infinite) ./ maximum(abs.(check.infinite); dims=2))
        @test check.tail > 0.1
        @test check.maximum_error < 2e-3
        @test uncorrected > 20check.maximum_error

        html = read(result.html_path, String)
        @test length(collect(eachmatch(r"<g role=\"group\"", html))) == 10
        @test length(collect(eachmatch(r"class=\"calculation-note\"", html))) == 10
        @test all(occursin("data-panel=\"$panel\"", html) for panel in 21:30)
        @test occursin("How the frequency-domain plots are calculated", html)
        @test occursin("How the pulse plots are calculated", html)
        @test occursin("How the validation plots are calculated", html)
        @test all(!occursin("calculation-note", read(path, String)) for path in result.paths)
        @test occursin("finite", html) && occursin("endpoint", html)
        @test occursin("Voltage integral magnitude (V ns)", html)
        @test occursin("Voltage ratio (not power fraction)", html)
        @test !occursin(r"<script|(src|href)=\"https?://", html)
        @test !occursin("NaN", html)
        @test_throws ArgumentError Example.pulse_response(data.circuit, data.pulse, 10e-9, data.modes.symmetric)
        @test_throws ArgumentError Example.pulse_response(data.circuit, data.pulse, 5e-6, data.modes.symmetric)
        @test_throws ArgumentError Example.pulse_response(data.circuit, data.pulse, 2e-6, 0)
        @test_throws ArgumentError Example.pulse_response(data.circuit, data.pulse, 2e-6, data.modes.symmetric; samples=0)
    end
end

end
