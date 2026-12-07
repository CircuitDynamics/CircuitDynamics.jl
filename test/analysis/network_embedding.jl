@testset "Network embeddings and HB/noise integration" begin
    f0, h, conductance = 1e6, 3, 0.02
    grid = Frequency(collect(0:h) .* f0)
    source = zeros(ComplexF64, 1, h + 1)
    source[1, 1] = 1e-3
    source[1, 2] = 2e-3 - 1e-3im
    source[1, 4] = 0.5e-3im
    linear = matched(grid; z0=1 / conductance)
    problem = HBProblem(f0, h, linear, source)
    result = solve_hb(problem)
    @test hb_small_signal(result, source) ≈ source ./ conductance
    @test hb_coefficients(hb_coordinates(source), 1, h) ≈ source
    forcing_psd = shot_noise_psd(1e-3)
    covariance = Matrix{Float64}(I, 2h + 1, 2h + 1) .* forcing_psd
    voltage_covariance = hb_covariance(result, covariance)
    @test voltage_covariance ./ forcing_psd ≈ Matrix{Float64}(I, 2h + 1, 2h + 1) ./ conductance^2
    @test linearized_covariance(hb_jacobian(result), covariance) ./ forcing_psd ≈
          voltage_covariance ./ forcing_psd

    nonlinear = HBProblem(f0, h, linear, source;
                         devices=[HBBranch(PolynomialDevice([0.0, 0.0, 0.0, 0.02]), 1)])
    operating_point = solve_hb(nonlinear)
    j = hb_jacobian(operating_point)
    c = hb_covariance(operating_point, covariance)
    @test j * (c ./ forcing_psd) * j' ≈ Matrix{Float64}(I, 2h + 1, 2h + 1) atol=1e-12
    @test c ./ forcing_psd ≈ linearized_covariance(j, covariance) ./ forcing_psd
    @test maximum(abs, c - Diagonal(diag(c))) / maximum(abs, c) > 1e-3
    @test_throws ArgumentError HBProblem(f0, h, matched(Frequency([1, 2])), source)
    @test_throws ArgumentError HBProblem(0, h, linear, source)
    @test_throws ArgumentError HBProblem(f0, -1, linear, source)
    @test_throws SingularException HBProblem(f0, h, short(grid), source)
    @test_throws ArgumentError hb_covariance(result, -covariance)
    @test_throws ArgumentError linearized_covariance(hb_jacobian(result), -covariance)
end
