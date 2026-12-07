using CircuitDynamics
using Test
using LinearAlgebra

results = joinpath(@__DIR__, "results")
isfile(joinpath(results, "reference.tsv")) ||
    error("Run benchmark/reference.py first to generate the upstream numerical oracle")
oracle = Dict{String,Vector{ComplexF64}}()
for line in eachline(joinpath(results, "reference.tsv"))
    fields = split(line, '\t')
    oracle[fields[1]] = [complex(parse.(Float64, split(x, ','))...) for x in fields[2:end]]
end

@testset "Pinned scikit-rf numerical parity" begin
    for p in (1, 2, 3, 4)
        s = reshape(oracle["input_s_$p"], p, p, 3)
        z0 = reshape(oracle["input_z0_$p"], p, 3)
        for definition in (:power, :pseudo, :traveling)
            suffix = "$(p)_$definition"
            n = Network(Frequency([1e9, 2e9, 3e9]), s; z0, s_def=definition)
            z, y = s2z(n), s2y(n)
            @test vec(z) ≈ oracle["s2z_$suffix"] rtol=2e-12 atol=1e-12
            @test vec(y) ≈ oracle["s2y_$suffix"] rtol=2e-12 atol=1e-14
            @test vec(z2s(z, z0; s_def=definition)) ≈ oracle["z2s_$suffix"] atol=1e-12
            @test vec(y2s(y, z0; s_def=definition)) ≈ oracle["y2s_$suffix"] atol=1e-12
            @test vec(renormalize(n, 75; s_def=:power).s) ≈ oracle["renormalize_$suffix"] atol=1e-12
        end
    end
    f = Frequency([1e9, 2e9, 3e9])
    a = reshape(oracle["input_s_2"], 2, 2, 3)
    b = a .* (0.7 + 0.2im)
    @test vec(cascade(Network(f, a), Network(f, b)).s) ≈ oracle["cascade"] atol=1e-12
    @test vec(s2t(a)) ≈ oracle["s2t"] atol=1e-12
    @test vec(cascade(Network(f, a), Network(f, b; z0=75)).s) ≈ oracle["mismatched_cascade"] atol=1e-12
    n4 = Network(f, reshape(oracle["input_s_4"], 4, 4, 3))
    @test vec(innerconnect(n4, 2, 3).s) ≈ oracle["innerconnect"] atol=1e-12
    for p in (2, 3)
        n = read_touchstone(joinpath(results, "upstream_$p.s$(p)p"))
        expected = p == 2 ? a : reshape(oracle["input_s_3"], p, p, 3)
        @test n.s ≈ expected atol=1e-12
        write_touchstone(joinpath(results, "julia_$p.s$(p)p"), n)
    end
end
