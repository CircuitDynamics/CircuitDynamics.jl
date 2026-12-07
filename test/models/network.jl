@testset "Frequency and network validation" begin
    @test Frequency(1, 2, 3; unit=:GHz).hz == [1e9, 1.5e9, 2e9]
    @test Frequency(1, 100, 3; spacing=:log).hz ≈ [1, 10, 100]
    @test_throws ArgumentError Frequency([1, 1])
    @test_throws ArgumentError Frequency([-1, 2])
    @test_throws ArgumentError Frequency([NaN])
    @test_throws ArgumentError Frequency([1]; unit=:invalid)
    f = Frequency([1, 2])
    @test_throws DimensionMismatch Network(f, zeros(2, 2, 1))
    @test_throws ArgumentError Network(f, zeros(2, 2, 2); z0=1im)
    @test_throws DimensionMismatch Network(f, zeros(2, 2, 2); z0=[50])
    @test_throws ArgumentError Network(f, zeros(2, 2, 2); s_def=:invalid)
end

@testset "S/Z/Y wave conventions and reusable workspace" begin
    rng = MersenneTwister(421)
    for p in (1, 2, 4), def in (:power, :pseudo, :traveling)
        f = Frequency([1, 2, 3])
        s = 0.07 .* randn(rng, ComplexF64, p, p, 3)
        z0 = repeat(reshape([30 + 13i + (2i - 4)im for i in 1:p], p, 1), 1, 3)
        n = Network(f, s; z0, s_def=def)
        z = s2z(n)
        y = s2y(n)
        @test z2s(z, z0; s_def=def) ≈ s atol=1e-13
        @test y2s(y, z0; s_def=def) ≈ s atol=1e-13
        for k in 1:3
            @test z[:, :, k] * y[:, :, k] ≈ Matrix{ComplexF64}(I, p, p) atol=1e-12
        end
        out = similar(s)
        w = ConversionWorkspace(p)
        @test s2z!(out, s, z0; s_def=def, workspace=w) === out
        @test out ≈ z
        @test z2s!(out, z, z0; s_def=def, workspace=w) ≈ s atol=1e-13
        @test_throws ArgumentError s2z!(s, s, z0)
        @test_throws DimensionMismatch s2z!(out, s, z0; workspace=ConversionWorkspace(p + 1))
        changed = renormalize(n, 75; s_def=:power)
        restored = renormalize(changed, z0; s_def=def)
        @test restored.s ≈ n.s atol=1e-13
        @test s2z(changed) ≈ z atol=1e-11
    end
    f = Frequency([1, 2])
    @test s2z(short(f)) == zeros(ComplexF64, 1, 1, 2)
    @test s2y(open_circuit(f)) == zeros(ComplexF64, 1, 1, 2)
    @test_throws SingularException s2z(open_circuit(f))
    @test_throws SingularException s2y(short(f))
    @test renormalize(thru(f), 75).s ≈ thru(f; z0=75).s
    @test renormalize(thru(f), [50, 75]).s ≈ thru(f; z0=[50, 75]).s
end

_cascade_allocation(out, a, b) = @allocated cascade!(out, a, b)

@testset "Composition and physical media" begin
    f = Frequency(0.1, 1, 101; unit=:GHz)
    a, b = attenuator(f, 3), attenuator(f, 7)
    c = cascade(a, b)
    @test c.s ≈ attenuator(f, 10).s
    @test connect(a, 2, b, 1).s ≈ c.s
    @test cascade([a, b, thru(f)]).s ≈ c.s
    @test cascade(a, thru(f; z0=75)).s ≈ renormalize(a, [50, 75]).s atol=1e-13
    @test terminate(a, 2).s[1, 1, :] == zeros(length(f))
    @test terminate(thru(f), 2, 0.5).s[1, 1, :] ≈ fill(0.5, length(f))
    @test s2t(c.s) ≈ cat((s2t(a.s)[:, :, k] * s2t(b.s)[:, :, k] for k in 1:length(f))...; dims=3)
    @test t2s(s2t(c)) ≈ c.s
    @test ispassive(c) && isreciprocal(c)
    @test !ispassive(Network(f, 2 .* thru(f).s))
    unilateral = zeros(ComplexF64, 2, 2, length(f))
    unilateral[2, 1, :] .= 0.1
    @test !isreciprocal(Network(f, unilateral))
    @test s_db(c)[2, 1, :] ≈ fill(-10, length(f))
    line = transmission_line(f, x -> 2pi * im * x / 3e8, 50, 0.03)
    @test abs.(line.s[2, 1, :]) ≈ ones(length(f))
    @test group_delay(line) ≈ fill(0.03 / 3e8, length(f)) rtol=1e-12
    @test transmission_line(f, 1000, 50, 100).s == zeros(ComplexF64, 2, 2, length(f))
    series = series_impedance(f, 50)
    @test series.s[:, :, 1] ≈ [1/3 2/3; 2/3 1/3]
    shunt = shunt_admittance(f, 1/50)
    @test shunt.s[:, :, 1] ≈ [-1/3 2/3; 2/3 -1/3]
    @test series_impedance(f, 0; z0=[50, 75]).s ≈ thru(f; z0=[50, 75]).s
    @test_throws ArgumentError cascade(a, matched(f))
    @test_throws ArgumentError cascade(a, attenuator(Frequency([1]), 3))
    @test_throws ArgumentError cascade!(a.s, a.s, b.s)
    @test_throws ArgumentError innerconnect(a, 1, 1)
    @test_throws ArgumentError innerconnect(a, [(1, 2)])
    @test_throws BoundsError connect(a, 0, b, 1)
    @test_throws ArgumentError transmission_line(f, 0, 50, -1)
    out = similar(a.s)
    _cascade_allocation(out, a.s, b.s)
    @test _cascade_allocation(out, a.s, b.s) == 0
    invalid = copy(a.s)
    invalid[1, 2, 1] = NaN
    @test_throws ArgumentError cascade!(out, invalid, b.s)
    @test_throws ArgumentError s2t(invalid)
    @test_throws ArgumentError t2s(invalid)
end

@testset "General connection and noise transfer identity" begin
    rng = MersenneTwister(42)
    f = Frequency([1, 2])
    s = 0.1 .* randn(rng, ComplexF64, 6, 6, 2)
    n = Network(f, s)
    result = innerconnect(n, [(2, 5), (3, 4)])
    for k in 1:2
        sk = s[:, :, k]
        se, l, ext = CircuitDynamics._connection_response(sk, [(2, 5), (3, 4)])
        @test ext == [1, 6]
        @test result.s[:, :, k] ≈ se
        ae = randn(rng, ComplexF64, 2)
        noise = randn(rng, ComplexF64, 6)
        p = zeros(ComplexF64, 6, 6)
        p[2, 5] = p[5, 2] = p[3, 4] = p[4, 3] = 1
        forcing = zeros(ComplexF64, 6)
        forcing[ext] .= ae
        full_b = (I - sk * p) \ (sk * forcing + noise)
        @test full_b[ext] ≈ se * ae + l * noise
    end
    @test_throws ArgumentError innerconnect(n, [(1, 2), (2, 3)])
end

@testset "Interpolation" begin
    f = Frequency([1, 3])
    n = Network(f, reshape(ComplexF64[1im, 2im], 1, 1, 2))
    g = Frequency([1, 2, 3])
    @test interpolate(n, g).s[1, 1, :] == [1im, 1.5im, 2im]
    @test_throws ArgumentError interpolate(n, Frequency([0]))
    @test interpolate(n, f).s == n.s
    @test interpolate(matched(Frequency([1])), Frequency([1])).s == zeros(1, 1, 1)
end
