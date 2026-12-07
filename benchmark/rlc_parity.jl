using CircuitDynamics
using Test

results = joinpath(@__DIR__, "results")
reference_path = joinpath(results, "upstream_rlc.s2p")
isfile(reference_path) || error("Run benchmark/rlc_reference.py first")
upstream = read_touchstone(reference_path)
model = SeriesRLC(5, 1e-6, 1e-12)
native = series_rlc(upstream.frequency, model)
f0 = resonance_frequency(model)

@testset "Full-sweep RLC upstream parity and resonance" begin
    @test native.s ≈ upstream.s rtol=1e-12 atol=1e-13
    @test maximum(abs, native.s - upstream.s) < 1e-12
    z = rlc_impedance.(Ref(model), upstream.frequency.hz)
    transmission = 100 ./ (100 .+ z)
    reflection = z ./ (100 .+ z)
    @test native.s[2, 1, :] ≈ transmission rtol=1e-12 atol=1e-13
    @test native.s[1, 1, :] ≈ reflection rtol=1e-12 atol=1e-13
    @test native.s[1, 2, :] ≈ transmission rtol=1e-12 atol=1e-13
    @test native.s[2, 2, :] ≈ reflection rtol=1e-12 atol=1e-13
    step = maximum(diff(upstream.frequency.hz))
    peak = argmax(abs2.(native.s[2, 1, :]))
    @test abs(upstream.frequency[peak] - f0) <= step / 2 + 1e-6
    @test first(upstream.frequency.hz) ≈ 0.5 * f0
    @test last(upstream.frequency.hz) ≈ 1.5 * f0
    total = model.resistance + 100
    discriminant = sqrt(total^2 + 4 * model.inductance / model.capacitance)
    lower = (discriminant - total) / (4pi * model.inductance)
    upper = (discriminant + total) / (4pi * model.inductance)
    points = series_rlc(Frequency([lower, f0, upper]), model)
    @test abs2(points.s[2, 1, 1]) ≈ abs2(points.s[2, 1, 2]) / 2
    @test abs2(points.s[2, 1, 3]) ≈ abs2(points.s[2, 1, 2]) / 2
    @test f0 / (upper - lower) ≈ quality_factor(model; series_resistance=100)
end
println("RLC parity verified over ", length(upstream), " frequencies")
