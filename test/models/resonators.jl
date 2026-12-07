@testset "Series RLC resonance, bandwidth and loading" begin
    model = SeriesRLC(5, 1e-6, 1e-12)
    f0 = resonance_frequency(model)
    r, l, c, z0 = model.resistance, model.inductance, model.capacitance, 50.0
    total = r + 2z0
    @test f0 ≈ 1 / (2pi * sqrt(l * c))
    @test quality_factor(model) ≈ 200
    @test quality_factor(model; series_resistance=2z0) ≈ 1000 / 105
    @test rlc_impedance(model, f0) ≈ r atol=1e-12
    @test rlc_admittance(model, 0) === 0.0 + 0.0im
    @test rlc_admittance(model, f0) ≈ 1 / r atol=1e-13

    # The -3 dB points are relative to the lossy resonator's own transmission peak.
    discriminant = sqrt(total^2 + 4l / c)
    lower = (discriminant - total) / (4pi * l)
    upper = (discriminant + total) / (4pi * l)
    n = series_rlc(Frequency([0, lower, f0, upper, 2 * f0]), model)
    peak = 2z0 / total
    @test n.s[:, :, 1] == Matrix{ComplexF64}(I, 2, 2)
    @test n.s[2, 1, 3] ≈ peak atol=1e-13
    @test n.s[1, 1, 3] ≈ r / total atol=1e-13
    @test abs2(n.s[2, 1, 2]) ≈ peak^2 / 2
    @test abs2(n.s[2, 1, 4]) ≈ peak^2 / 2
    @test upper - lower ≈ total / (2pi * l)
    @test f0 / (upper - lower) ≈ quality_factor(model; series_resistance=2z0)
    @test ispassive(n) && isreciprocal(n)
    lossless = SeriesRLC(0, l, c)
    @test quality_factor(lossless) == Inf
    @test series_rlc(Frequency([f0]), lossless).s[:, :, 1] ≈ [0 1; 1 0] atol=1e-13

    f = Frequency(0.5 * f0, 1.5 * f0, 1001)
    composed = cascade([series_impedance(f, r),
                        series_impedance(f, hz -> 2pi * im * hz * l),
                        series_impedance(f, hz -> inv(2pi * im * hz * c))])
    @test maximum(abs, composed.s - series_rlc(f, model).s) < 1e-12
    @test series_rlc(f, model).s ≈ series_impedance(f, hz -> rlc_impedance(model, hz)).s atol=1e-13
    @test series_rlc(f, model; z0=[25, 75]).s ≈
          series_impedance(f, hz -> rlc_impedance(model, hz); z0=[25, 75]).s atol=1e-13
    @test renormalize(series_rlc(f, model), [25, 75]).s ≈
          series_rlc(f, model; z0=[25, 75]).s atol=1e-13
end

@testset "Resonator noise and harmonic steady state" begin
    model = SeriesRLC(5, 1e-6, 1e-12)
    f0 = resonance_frequency(model)
    f = Frequency(0.8 * f0, 1.2 * f0, 201)
    n = series_rlc(f, model)
    thermal = NoiseNetwork(n, ThermalNoise(290))
    density = output_noise_psd(thermal, 2; source_temperature=290)
    kt = 1.380649e-23 * 290
    @test density ./ kt ≈ 1 .- abs2.(n.s[2, 2, :]) atol=1e-12
    # This is a bilateral reflecting circuit, not a matched attenuator.
    @test noise_factor(thermal) ≈ fill(1 + model.resistance / 50, length(f)) atol=1e-12

    h, total = 5, model.resistance + 100
    source_voltage = zeros(ComplexF64, 1, h + 1)
    source_voltage[1, 1] = 0.2
    source_voltage[1, 2] = 0.5
    source_voltage[1, 4] = 0.1 - 0.03im
    source = similar(source_voltage)
    y = zeros(ComplexF64, 1, 1, h + 1)
    expected = similar(source_voltage)
    for k in 0:h
        omega = 2pi * k * f0
        feed = inv(total + im * omega * model.inductance)
        y[1, 1, k + 1] = feed + im * omega * model.capacitance
        source[1, k + 1] = source_voltage[1, k + 1] * feed
        expected[1, k + 1] = source_voltage[1, k + 1] /
            (1 - omega^2 * model.inductance * model.capacitance +
             im * omega * total * model.capacitance)
    end
    problem = HBProblem(f0, h, y, source)
    result = solve_hb(problem; atol=1e-14, rtol=1e-12)
    actual = result.voltage
    @test actual ≈ expected atol=1e-12
    @test hb_small_signal(result, source) ≈ actual atol=1e-12
    @test maximum(abs, hb_residual(problem, actual)) < 1e-13
    @test abs(actual[1, 2] / source_voltage[1, 2]) ≈ quality_factor(model; series_resistance=100)
end

@testset "Resonator invalid inputs" begin
    for values in ((-1, 1e-6, 1e-12), (NaN, 1e-6, 1e-12), (1, 0, 1e-12),
                   (1, Inf, 1e-12), (1, 1e-6, 0), (1, 1e-6, NaN))
        @test_throws ArgumentError SeriesRLC(values...)
    end
    model = SeriesRLC(5, 1e-6, 1e-12)
    @test_throws ArgumentError rlc_impedance(model, 0)
    @test_throws ArgumentError rlc_impedance(model, -1)
    @test_throws ArgumentError rlc_admittance(model, NaN)
    @test_throws ArgumentError quality_factor(model; series_resistance=-1)
    @test_throws ArgumentError quality_factor(SeriesRLC(1e-308, 1e308, 1e-308))
    @test_throws ArgumentError series_rlc(Frequency([1]), model; z0=50+1im)
end
