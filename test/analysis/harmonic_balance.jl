using Test
using LinearAlgebra
using SparseArrays

struct HBTanhDevice <: AbstractNonlinearDevice
    gain::Float64
    capacitance::Float64
end
CircuitDynamics.device_current(d::HBTanhDevice, v::Real) = d.gain*tanh(v)
CircuitDynamics.device_conductance(d::HBTanhDevice, v::Real) = d.gain/cosh(v)^2
CircuitDynamics.device_charge(d::HBTanhDevice, v::Real) = d.capacitance*tanh(v)
CircuitDynamics.device_capacitance(d::HBTanhDevice, v::Real) = d.capacitance/cosh(v)^2

struct HBBadDerivative <: AbstractNonlinearDevice end
CircuitDynamics.device_current(::HBBadDerivative, v::Real) = v
CircuitDynamics.device_conductance(::HBBadDerivative, v::Real) = -1.0

struct HBNonfiniteDevice <: AbstractNonlinearDevice end
CircuitDynamics.device_current(::HBNonfiniteDevice, v::Real) = NaN
CircuitDynamics.device_conductance(::HBNonfiniteDevice, v::Real) = 1.0

struct HBBuggyDevice <: AbstractNonlinearDevice end
CircuitDynamics.device_current(::HBBuggyDevice, v::Real) = error("device implementation bug")
CircuitDynamics.device_conductance(::HBBuggyDevice, v::Real) = 1.0

struct HBTinyStepDevice <: AbstractNonlinearDevice end
CircuitDynamics.device_current(::HBTinyStepDevice, v::Real) = 1.0
CircuitDynamics.device_conductance(::HBTinyStepDevice, v::Real) = 1e300

# Independent dense complex Fourier integration, not the solver's basis/packing.
function hb_test_dense_residual(problem, voltage; samples=4093)
    n, columns = size(voltage)
    h = columns-1
    residual = zeros(ComplexF64, n, columns)
    for k in 0:h
        residual[:, k+1] = problem.Y[:, :, k+1]*voltage[:, k+1] - problem.source[:, k+1]
    end
    phases = [2π*s/samples for s in 0:(samples-1)]
    values = [real(voltage[node, 1]) +
              sum(2real(voltage[node, k+1]*exp(im*k*phase)) for k in 1:h; init=0.0)
              for node in 1:n, phase in phases]
    for branch in problem.devices
        for k in 0:h
            coefficient = 0.0im
            for s in 1:samples
                v = (branch.positive == 0 ? 0.0 : values[branch.positive, s]) -
                    (branch.negative == 0 ? 0.0 : values[branch.negative, s])
                coefficient += (device_current(branch.device, v) +
                    im*(2π*problem.f0*k)*device_charge(branch.device, v))*exp(-im*k*phases[s])
            end
            coefficient /= samples
            branch.positive == 0 || (residual[branch.positive, k+1] += coefficient)
            branch.negative == 0 || (residual[branch.negative, k+1] -= coefficient)
        end
    end
    return residual
end

function hb_test_finite_difference(problem, voltage; samples=129)
    x = hb_coordinates(voltage)
    ws = HBWorkspace(problem; samples=samples)
    jacobian = hb_jacobian(problem, voltage; workspace=ws)
    finite_difference = similar(jacobian)
    for column in eachindex(x)
        step = 1e-6*max(1.0, abs(x[column]))
        plus, minus = copy(x), copy(x)
        plus[column] += step
        minus[column] -= step
        rp = hb_coordinates(hb_residual(problem, hb_coefficients(plus, ws.nodes, ws.harmonics); workspace=ws))
        rm = hb_coordinates(hb_residual(problem, hb_coefficients(minus, ws.nodes, ws.harmonics); workspace=ws))
        finite_difference[:, column] = (rp-rm)/(2step)
    end
    return jacobian, finite_difference
end

@testset "Native harmonic balance" begin
    @testset "Lazy nodal Jacobian snapshots and eager storage" begin
        problem = HBProblem(1000.0, 1, reshape([2.0, 2.0], 1, 1, 2),
            ComplexF64[0.2 0.05]; devices=[HBBranch(PolynomialDevice([0.0, 0.0, 0.0, 1.0]), 1)])
        workspace = HBWorkspace(problem)
        result = solve_hb(problem; workspace)
        @test result.jacobian isa CircuitDynamics._HBLazyJacobian
        @test result.jacobian.cache === nothing
        reference = hb_jacobian(problem, result.voltage)
        original = copy(result.voltage)
        result.voltage .= 100
        workspace.engine.DF .= 0
        problem.Y .= 100
        @test result.jacobian.cache === nothing
        @test hb_jacobian(result) ≈ reference
        problem.Y .= 2
        for mode in (:auto, :dense, :sparse)
            eager = solve_hb(problem; initial=original, store_jacobian=mode)
            @test eager.jacobian isa (mode === :sparse ? SparseMatrixCSC : Matrix{Float64})
            @test hb_jacobian(eager) ≈ reference
        end
        sparse_lazy = solve_hb(problem; dense_jacobian_limit=0)
        @test sparse_lazy.jacobian.cache === nothing
        @test copy(sparse_lazy.jacobian) isa SparseMatrixCSC
        @test_throws ArgumentError solve_hb(problem; store_jacobian=:invalid)
        @test_throws ArgumentError solve_hb(problem; dense_jacobian_limit=-1)
        singular = HBProblem(1000.0, 0, zeros(1, 1, 1), ones(1, 1))
        for mode in (:lazy, :auto, :dense, :sparse)
            @test_throws HBConvergenceError solve_hb(singular; store_jacobian=mode)
            @test_throws HBConvergenceError solve_hb(problem; store_jacobian=mode, maxiter=0)
        end
    end

    @testset "Coordinates, linear DC and commensurate tones" begin
        f0, h = 1e6, 3
        y = zeros(ComplexF64, 2, 2, h+1)
        for k in 0:h
            y[:, :, k+1] = [0.05+im*k*0.01 -0.01; -0.01 0.03+im*k*0.02]
        end
        source = ComplexF64[0.001 0.0002-0.0001im 0.0001im 0.0003;
                            -0.0002 0.0004im -0.0001 0.0001-0.0001im]
        problem = HBProblem(f0, h, y, source)
        result = solve_hb(problem; atol=1e-14, rtol=1e-12)
        expected = hcat([y[:, :, k+1]\source[:, k+1] for k in 0:h]...)
        @test result.voltage ≈ expected atol=1e-13
        @test result.converged
        @test result.iterations == 1
        @test result.residual_norm <= result.tolerance
        @test maximum(abs, result.residual) < 1e-14
        @test hb_coefficients(hb_coordinates(expected), 2, h) == expected
        @test all(isreal, result.voltage[:, 1])
        times = [0.0, 1/(4*f0), 1/(2*f0)]
        waveform = hb_waveform(result, times)
        @test waveform[:, 1] ≈ real.(expected[:, 1]) + 2real.(sum(expected[:, 2:end]; dims=2)[:, 1])
        @test waveform[:, 2] ≈ real.(expected[:, 1]) +
            2real.(sum(expected[:, k+1]*(im^k) for k in 1:h))
        @test hb_waveform(expected, f0, times) ≈ waveform
        @test size(hb_waveform(result, Float64[])) == (2, 0)
        @test maximum(abs, hb_test_dense_residual(problem, result.voltage; samples=1031)) < 1e-14

        callback_problem = HBProblem(f0, h, f -> [0.05+im*(f/f0)*0.01 -0.01;
                                                  -0.01 0.03+im*(f/f0)*0.02], source)
        @test solve_hb(callback_problem).voltage ≈ expected
        dc = HBProblem(1.0, 0, reshape([0.2], 1, 1, 1), reshape([0.3], 1, 1))
        @test solve_hb(dc).voltage[1, 1] ≈ 1.5
        @test HBWorkspace(dc).samples == 1
        @test solve_hb(HBProblem(1.0, 0, zeros(1, 1, 1), zeros(1, 1))).iterations == 0
        y[1, 1, 1], source[1, 1] = 999.0, 999.0
        @test problem.Y[1, 1, 1] == 0.05
        @test problem.source[1, 1] == 0.001
        resistor_source = reshape(ComplexF64[0.004, 0.002-0.001im, 0.0003im, 0], 1, h+1)
        resistor = HBProblem(f0, h, fill(0.02, 1, 1, h+1), resistor_source)
        @test solve_hb(resistor).voltage ≈ resistor_source/0.02 atol=1e-14
    end

    @testset "Exact cubic harmonics and nonlinear Newton" begin
        h, g, cubic, a, dc = 3, 0.02, 0.3, 0.1-0.04im, 0.07
        y = reshape(fill(ComplexF64(g), h+1), 1, 1, h+1)
        voltage = reshape(ComplexF64[dc, a, 0, 0], 1, h+1)
        # Exact coefficients of (dc + a*exp(it) + conj(a)*exp(-it))^3.
        nonlinear = ComplexF64[dc^3+6dc*abs2(a), 3dc^2*a+3abs2(a)*a,
                               3dc*a^2, a^3]
        source = g*voltage + cubic*reshape(nonlinear, 1, h+1)
        device = PolynomialDevice([0.0, 0.0, 0.0, cubic])
        problem = HBProblem(2e5, h, y, source; devices=[HBBranch(device, 1)])
        ws = HBWorkspace(problem)
        @test ws.samples >= 4h+1
        @test ws.analysis*ws.synthesis ≈ Matrix{Float64}(I, 2h+1, 2h+1) atol=1e-14
        @test maximum(abs, hb_residual(problem, voltage; workspace=ws)) < 1e-16
        @test maximum(abs, hb_test_dense_residual(problem, voltage)) < 1e-15
        result = solve_hb(problem; workspace=ws, atol=1e-13, rtol=1e-11)
        @test result.voltage ≈ voltage atol=1e-10
        @test result.iterations > 1
        @test result.residual_norm <= result.tolerance
        @test maximum(abs, hb_test_dense_residual(problem, result.voltage)) < 2e-12
        jacobian, finite_difference = hb_test_finite_difference(problem, voltage)
        @test jacobian ≈ finite_difference rtol=1e-7 atol=1e-10
        @test abs(jacobian[2, 6]) > 1e-4
        @test hb_jacobian(result) == result.jacobian
        jacobian_copy = hb_jacobian(result)
        jacobian_copy[1, 1] = 123.0
        @test result.jacobian[1, 1] != 123.0
        original_voltage, original_jacobian = copy(result.voltage), copy(result.jacobian)
        changed = HBProblem(3e5, h, 2y, source/2; devices=[HBBranch(device, 1)])
        @test solve_hb(changed, ws).converged
        @test result.voltage == original_voltage
        @test result.jacobian == original_jacobian
        @test solve_hb(problem; initial=result, workspace=ws).iterations == 0
        @test solve_hb(problem; initial=voltage, maxiter=0).converged

        # Cubing the highest retained voltage harmonic produces out-of-band 3H.
        highest_voltage = reshape(ComplexF64[0, 0, 0, a], 1, h+1)
        highest_source = g*highest_voltage
        highest_source[1, h+1] += cubic*3abs2(a)*a
        highest = HBProblem(2e5, h, y, highest_source; devices=[HBBranch(device, 1)])
        @test maximum(abs, hb_residual(highest, highest_voltage)) < 1e-16
        @test maximum(abs, hb_residual(highest, highest_voltage;
                                      workspace=HBWorkspace(highest; samples=4h+1))) < 1e-16
        @test maximum(abs, hb_residual(highest, highest_voltage;
                                      workspace=HBWorkspace(highest; samples=2h+1))) > 1e-4
        @test maximum(abs, hb_test_dense_residual(highest, highest_voltage)) < 1e-15
    end

    @testset "Exponential diode and independently oversampled residual" begin
        diode = Diode(; saturation_current=1e-8, thermal_voltage=0.02585)
        h, g = 9, 0.01
        source = zeros(ComplexF64, 1, h+1)
        source[1, 1], source[1, 2], source[1, 3] = 0.003, 0.0008-0.0003im, 0.0001im
        problem = HBProblem(1e6, h, reshape(fill(g, h+1), 1, 1, h+1), source;
                            devices=[HBBranch(diode, 1)])
        result = solve_hb(problem; atol=1e-13, rtol=1e-10)
        @test result.converged
        @test 0.1 < real(result.voltage[1, 1]) < 0.3
        @test abs(result.voltage[1, 4]) > 1e-6
        @test maximum(abs, hb_test_dense_residual(problem, result.voltage; samples=8191)) < 2e-11
        @test maximum(abs, hb_residual(problem, result.voltage;
                                      workspace=HBWorkspace(problem; samples=1025))) < 2e-11
        jacobian, finite_difference = hb_test_finite_difference(problem, result.voltage)
        @test jacobian ≈ finite_difference rtol=1e-6 atol=1e-9
        @test device_current(diode, 0.0) == 0.0
        @test device_current(diode, -10.0) ≈ -diode.saturation_current
        @test device_conductance(diode, 0.0) ≈ diode.saturation_current/diode.thermal_voltage
        @test device_current(diode, 1e-12) ≈ diode.saturation_current*expm1(1e-12/diode.thermal_voltage)
        @test_throws DomainError device_current(diode, 100.0)
        @test_throws DomainError device_conductance(diode, 100.0)
        scaled_diode = Diode(; saturation_current=1e-300, thermal_voltage=1.0)
        @test device_current(scaled_diode, 1000.0) ≈ exp(log(1e-300)+1000.0)
        @test device_conductance(scaled_diode, 1000.0) ≈ exp(log(1e-300)+1000.0)
        # A full first Newton trial overflows; backtracking must recover without clipping.
        hard = HBProblem(1.0, 0, zeros(1, 1, 1), reshape([1e-3], 1, 1);
                         devices=[HBBranch(Diode(), 1)])
        recovered = solve_hb(hard; max_backtracks=50, atol=1e-14, rtol=1e-10)
        @test real(recovered.voltage[1, 1]) ≈ 0.02585*log1p(1e9) atol=1e-10
        @test recovered.residual_norm <= recovered.tolerance
        @test_throws HBConvergenceError solve_hb(hard; max_backtracks=0)
        @test_throws HBConvergenceError solve_hb(hard; initial=reshape([100.0], 1, 1))
    end

    @testset "Nonlinear charge, displacement and node branch stamping" begin
        f0, h, g = 1e6, 5, 0.02
        capacitor = PolynomialDevice([0.0]; charge_coefficients=[0.0, 1e-9, 0.0, 2e-9])
        a, dc = 0.08+0.03im, 0.05
        voltage = reshape(ComplexF64[dc, a, 0, 0, 0, 0], 1, h+1)
        cubic = ComplexF64[dc^3+6dc*abs2(a), 3dc^2*a+3abs2(a)*a, 3dc*a^2, a^3, 0, 0]
        qcoeff = 1e-9*voltage + 2e-9*reshape(cubic, 1, h+1)
        source = g*voltage
        for k in 1:h
            source[1, k+1] += im*(2π*f0*k)*qcoeff[1, k+1]
        end
        problem = HBProblem(f0, h, reshape(fill(g, h+1), 1, 1, h+1), source;
                            devices=[HBBranch(capacitor, 1)])
        @test maximum(abs, hb_residual(problem, voltage)) < 1e-16
        result = solve_hb(problem; atol=1e-13, rtol=1e-10)
        @test result.voltage ≈ voltage atol=1e-9
        @test maximum(abs, hb_test_dense_residual(problem, result.voltage)) < 1e-12
        jacobian, finite_difference = hb_test_finite_difference(problem, voltage)
        @test jacobian ≈ finite_difference rtol=1e-7 atol=1e-10
        @test jacobian[1, :] ≈ [g; zeros(2h)] atol=1e-14
        @test jacobian[2, 3] < 0
        @test jacobian[3, 2] > 0
        @test device_charge(capacitor, 0.2) ≈ 1e-9*0.2 + 2e-9*0.2^3
        @test device_capacitance(capacitor, 0.2) ≈ 1e-9 + 6e-9*0.2^2

        y = zeros(2, 2, 3)
        for k in 1:3
            y[:, :, k] = [0.02 0.0; 0.0 0.03]
        end
        source2 = ComplexF64[0.002 0.0008+0.0002im 0; -0.001 -0.0004im 0.0001]
        nonlinear = PolynomialDevice([0.0, 0.005, 0.01, 0.03];
                                      charge_coefficients=[0.0, 3e-10, 0.0, 1e-10])
        branches = [HBBranch(nonlinear, 1, 2),
                    HBBranch(PolynomialDevice([0.0, 0.004]), 0, 1)]
        two_node = HBProblem(f0, 2, y, source2; devices=branches)
        solved = solve_hb(two_node; atol=1e-13, rtol=1e-10)
        @test maximum(abs, hb_test_dense_residual(two_node, solved.voltage)) < 1e-12
        jacobian2, fd2 = hb_test_finite_difference(two_node, solved.voltage)
        @test jacobian2 ≈ fd2 rtol=1e-7 atol=1e-10
        @test jacobian2[1, 2] < 0
        reversed = HBProblem(f0, 2, y, source2;
                             devices=[HBBranch(PolynomialDevice([0.0, 0.005, -0.01, 0.03];
                                 charge_coefficients=[0.0, 3e-10, 0.0, 1e-10]), 2, 1),
                                      branches[2]])
        @test solve_hb(reversed).voltage ≈ solved.voltage atol=1e-8
    end

    @testset "Custom analytic device and linearized mixing" begin
        h, f0, g = 3, 2e6, 0.03
        source = reshape(ComplexF64[0.01, 0.006-0.002im, 0.001im, 0.0], 1, h+1)
        custom = HBTanhDevice(0.02, 1e-10)
        problem = HBProblem(f0, h, reshape(fill(g, h+1), 1, 1, h+1), source;
                            devices=[HBBranch(custom, 1)])
        result = solve_hb(problem; atol=1e-13, rtol=1e-10,
                          workspace=HBWorkspace(problem; samples=129))
        @test maximum(abs, hb_test_dense_residual(problem, result.voltage)) < 1e-12
        jacobian, finite_difference = hb_test_finite_difference(problem, result.voltage)
        @test jacobian ≈ finite_difference rtol=1e-7 atol=1e-10
        forcing = reshape(ComplexF64[0, 0.001+0.0004im, 0, 0], 1, h+1)
        response = hb_small_signal(result, forcing)
        @test abs(response[1, 3]) > 1e-6
        @test hb_small_signal(result, hb_coordinates(forcing)) ≈ hb_coordinates(response)
        epsilon = 1e-4
        perturbed = HBProblem(f0, h, problem.Y, source+epsilon*forcing; devices=problem.devices)
        shifted = solve_hb(perturbed; initial=result, atol=1e-14, rtol=1e-12,
                           workspace=HBWorkspace(perturbed; samples=129))
        @test (shifted.voltage-result.voltage)/epsilon ≈ response rtol=1e-5 atol=1e-7

        m = length(hb_coordinates(source))
        covariance = zeros(m, m)
        covariance[2, 2], covariance[3, 3] = 2e-12, 1e-12
        mixed = hb_covariance(result, covariance)
        inverse = inv(result.jacobian)
        @test mixed ≈ inverse*covariance*transpose(inverse) rtol=1e-12
        @test issymmetric(mixed)
        @test minimum(eigvals(Symmetric(mixed))) > -1e-22
        @test abs(mixed[2, 4]) > 1e-15
        @test hb_covariance(result, zeros(m, m)) == zeros(m, m)
        @test_throws DimensionMismatch hb_covariance(result, zeros(2, 2))
        bad_covariance = copy(covariance)
        bad_covariance[1, 2] = 1e-9
        @test_throws ArgumentError hb_covariance(result, bad_covariance)
        @test_throws ArgumentError hb_covariance(result, -Matrix{Float64}(I, m, m))
        @test_throws ArgumentError hb_covariance(result, fill(NaN, m, m))
        @test_throws ArgumentError hb_covariance(result, -1e-100*Matrix{Float64}(I, m, m))
        @test_throws DimensionMismatch hb_small_signal(result, zeros(2))
        @test_throws DimensionMismatch hb_small_signal(result, zeros(2, h+1))
        @test_throws ArgumentError hb_small_signal(result, fill(NaN, m))
        @test_throws ArgumentError hb_small_signal(result, fill(1.0im, 1, h+1))
        dc_linear = solve_hb(HBProblem(1.0, 0, reshape([0.2], 1, 1, 1), reshape([0.1], 1, 1)))
        @test hb_small_signal(dc_linear, [0.04]) ≈ [0.2]
        @test hb_covariance(dc_linear, reshape([0.04], 1, 1))[1, 1] ≈ 1.0
        ungrounded = solve_hb(HBProblem(1.0, 0, zeros(1, 1, 1), zeros(1, 1)))
        @test_throws ArgumentError hb_small_signal(ungrounded, [1.0])
        @test_throws ArgumentError hb_covariance(ungrounded, ones(1, 1))
    end

    @testset "Validation, explicit failures and no false convergence" begin
        y, source = ones(1, 1, 2), zeros(ComplexF64, 1, 2)
        for f in (0.0, -1.0, NaN, Inf, 1.0im)
            @test_throws ArgumentError HBProblem(f, 1, y, source)
        end
        for h in (-1, 1.5, true, typemax(Int))
            @test_throws ArgumentError HBProblem(1.0, h, y, source)
        end
        @test_throws ArgumentError HBProblem(1e308, 1, y, source)
        @test_throws ArgumentError HBProblem(1.0, 0, zeros(0, 0, 1), zeros(0, 1))
        @test_throws DimensionMismatch HBProblem(1.0, 2, y, source)
        @test_throws ArgumentError HBProblem(1.0, 1, ones(1, 2), source)
        @test_throws DimensionMismatch HBProblem(1.0, 1, ones(2, 2, 2), source)
        @test_throws ArgumentError HBProblem(1.0, 1, "not an admittance", source)
        @test_throws ArgumentError HBProblem(1.0, 1, y, [1.0])
        @test_throws DimensionMismatch HBProblem(1.0, 1, f -> ones(2, 2), source)
        @test_throws ArgumentError HBProblem(1.0, 1, f -> 1.0, source)
        @test_throws ArgumentError HBProblem(1.0, 1, f -> fill(Inf, 1, 1), source)
        for invalid in (NaN, Inf, -Inf, 1.0im)
            bad_source = copy(source)
            bad_source[1, 1] = invalid
            @test_throws ArgumentError HBProblem(1.0, 1, y, bad_source)
            bad_y = ComplexF64.(y)
            bad_y[1, 1, 1] = invalid
            @test_throws ArgumentError HBProblem(1.0, 1, bad_y, source)
        end
        @test_throws ArgumentError HBProblem(1.0, 1, y, fill(NaN, 1, 2))
        @test_throws ArgumentError HBProblem(1.0, 1, fill(Inf, 1, 1, 2), source)
        polynomial = PolynomialDevice([1.0, 2.0, 3.0, 4.0])
        @test device_current(polynomial, 0.2) ≈ 1+2*0.2+3*0.2^2+4*0.2^3
        @test device_conductance(polynomial, 0.2) ≈ 2+6*0.2+12*0.2^2
        @test device_charge(polynomial, 0.2) == 0.0
        @test device_capacitance(polynomial, 0.2) == 0.0
        @test device_conductance(PolynomialDevice([2.0]), 3.0) == 0.0
        @test_throws ArgumentError PolynomialDevice(Float64[])
        @test_throws ArgumentError PolynomialDevice([Inf])
        @test_throws ArgumentError PolynomialDevice([1.0im])
        @test_throws ArgumentError PolynomialDevice([1.0]; charge_coefficients=[NaN])
        for kwargs in ((; saturation_current=0.0), (; saturation_current=-1.0),
                       (; thermal_voltage=0.0), (; ideality=-1.0),
                       (; saturation_current=NaN), (; ideality=Inf),
                       (; thermal_voltage=1e308, ideality=1e308))
            @test_throws ArgumentError Diode(; kwargs...)
        end
        @test_throws ArgumentError HBBranch(polynomial, 1, 1)
        @test_throws ArgumentError HBBranch(polynomial, -1, 0)
        @test_throws ArgumentError HBBranch(polynomial, 1.5, 0)
        @test_throws ArgumentError HBProblem(1.0, 1, y, source; devices=[HBBranch(polynomial, 2)])
        @test_throws ArgumentError HBProblem(1.0, 1, y, source; devices=[polynomial])
        @test_throws ArgumentError HBProblem(1.0, 1, y, source; devices=nothing)
        problem = HBProblem(1.0, 1, y, source)
        @test_throws ArgumentError HBWorkspace(problem; samples=2)
        @test_throws ArgumentError HBWorkspace(problem; samples=3.5)
        @test_throws DimensionMismatch solve_hb(problem; workspace=HBWorkspace(
            HBProblem(1.0, 0, ones(1, 1, 1), ones(1, 1))))
        @test_throws ArgumentError solve_hb(problem; workspace="invalid")
        @test_throws ArgumentError hb_residual(problem, source; workspace="invalid")
        @test_throws ArgumentError hb_jacobian(problem, source; workspace="invalid")
        @test_throws DimensionMismatch solve_hb(problem; initial=zeros(1, 3))
        @test_throws ArgumentError solve_hb(problem; initial=ones(2))
        @test_throws ArgumentError solve_hb(problem; initial=fill(1.0im, 1, 2))
        @test_throws ArgumentError solve_hb(problem; initial=fill(NaN, 1, 2))
        for kwargs in ((; atol=-1.0), (; rtol=Inf), (; maxiter=-1),
                       (; maxiter=2.5), (; max_backtracks=-1), (; armijo=0.0),
                       (; armijo=1.0), (; armijo=NaN))
            @test_throws ArgumentError solve_hb(problem; kwargs...)
        end
        @test_throws ArgumentError hb_coordinates(zeros(0, 2))
        @test_throws ArgumentError hb_coordinates(fill(1.0im, 1, 2))
        @test_throws DimensionMismatch hb_coefficients([1.0], 1, 1)
        @test_throws ArgumentError hb_coefficients([NaN], 1, 0)
        @test_throws ArgumentError hb_coefficients([1.0], 0, 0)
        @test_throws ArgumentError hb_waveform(source, 0.0, [0.0])
        @test_throws ArgumentError hb_waveform(source, 1.0, [Inf])
        @test_throws ArgumentError hb_waveform(source, 1e308, [1e308])
        @test_throws DimensionMismatch hb_jacobian(problem, zeros(2, 2))
        problem.source[1, 1] = 1.0im
        @test_throws ArgumentError solve_hb(problem)
        problem.source[1, 1] = 0.0
        problem.Y[1, 1, 1] = NaN
        @test_throws ArgumentError hb_residual(problem, source)

        nonsolvable = HBProblem(1.0, 0, zeros(1, 1, 1), ones(1, 1))
        error = try
            solve_hb(nonsolvable)
        catch caught
            caught
        end
        @test error isa HBConvergenceError
        @test error.reason == :singular_jacobian
        @test occursin("singular_jacobian", sprint(showerror, error))
        nonlinear = HBProblem(1.0, 0, ones(1, 1, 1), ones(1, 1);
                              devices=[HBBranch(PolynomialDevice([0.0, 0.0, 0.0, 1.0]), 1)])
        exhausted = try
            solve_hb(nonlinear; maxiter=1, atol=1e-14, rtol=0)
        catch caught
            caught
        end
        @test exhausted isa HBConvergenceError
        @test exhausted.reason == :maxiter
        @test exhausted.residual_norm > 1e-14
        @test_throws HBConvergenceError solve_hb(nonlinear; maxiter=0)
        bad_derivative = HBProblem(1.0, 0, zeros(1, 1, 1), ones(1, 1);
                                  devices=[HBBranch(HBBadDerivative(), 1)])
        failed_search = try
            solve_hb(bad_derivative)
        catch caught
            caught
        end
        @test failed_search isa HBConvergenceError
        @test failed_search.reason == :line_search
        tiny_step = HBProblem(1.0, 0, zeros(1, 1, 1), zeros(1, 1);
                             devices=[HBBranch(HBTinyStepDevice(), 1)])
        @test_throws HBConvergenceError solve_hb(tiny_step)
        nonfinite = HBProblem(1.0, 0, zeros(1, 1, 1), zeros(1, 1);
                             devices=[HBBranch(HBNonfiniteDevice(), 1)])
        @test_throws HBConvergenceError solve_hb(nonfinite)
        @test_throws DomainError hb_residual(nonfinite, zeros(1, 1))
        buggy = HBProblem(1.0, 0, zeros(1, 1, 1), zeros(1, 1);
                         devices=[HBBranch(HBBuggyDevice(), 1)])
        @test_throws ErrorException solve_hb(buggy)
        large_source = HBProblem(1.0, 0, ones(1, 1, 1), fill(1e308, 1, 1))
        @test_throws ArgumentError solve_hb(large_source; rtol=1e308)
    end
end
