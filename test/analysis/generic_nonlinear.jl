using Test
using LinearAlgebra
using Random
using CircuitDynamics

function generic_charge_circuit(; reverse=false, series_inductor=false)
    evaluations = Ref(0)
    law = CurrentChargeLaw(
        current=VoltagePolynomial(:current, (0.0, 0.002)),
        charge=VoltagePolynomial(:charge, (0.0, 1e-6, 0.0, 2e-5 / 3, 0.0, 1e-6)))
    original = compile_current_charge(law)
    kernel = y -> begin
        evaluations[] += 1
        original.kernel(y)
    end
    model = BranchConstitutive(original.coordinates, original.rows,
        original.storage_rows, original.storage_indices, kernel;
        energy_kernel=original.energy_kernel, loss_kernel=original.loss_kernel,
        energy=original.energy, validity=original.validity)
    registry = load_model_catalog()
    definition = ModelDefinition("test.generic_charge", 1, p -> model;
        description="User-authored quintic branch",
        ports=[ModelPort("dipole", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb],
        validity="Smooth passive current/charge law", energy=:passive,
        noise=:unsupported)
    register_model!(registry, definition)
    terminals = reverse ? ("0", "sense") : ("sense", "0")
    instance = instantiate_model(registry, "test.generic_charge", "xcustom_branch";
        ports=Dict("dipole" => terminals))
    text = "Vexcite drive 0 DC 0.1 AC 0.05\n"
    text *= series_inductor ?
        "Rfeed drive coil 100\nLseries coil sense 1e-3" : "Rfeed drive sense 100"
    netlist = parse_netlist(text)
    return compile_models(ModelAssembly(registry, netlist; instances=[instance])), evaluations
end

# Independent collocation formula retains allocating blocks as a reference.
function general_hb_reference(problem, coordinates; jacobian=true)
    circuit = problem.circuit
    n, d = length(circuit.unknown_names), 2problem.harmonics + 1
    samples = reshape(coordinates, n, d) * problem.synthesis'
    charge = zeros(n, problem.samples)
    current = zeros(n, problem.samples)
    derivative = problem.spectral_derivative * problem.analysis
    matrix = jacobian ? zeros(n * d, n * d) : nothing
    for sample in 1:problem.samples
        values = nonlinear_values(circuit, samples[:, sample])
        charge[:, sample] .= values.q
        current[:, sample] .= values.f
        if jacobian
            for a in 1:d, b in 1:d
                rows, columns = (a - 1) * n .+ (1:n), (b - 1) * n .+ (1:n)
                matrix[rows, columns] .+= problem.synthesis[sample, b] .* (
                    derivative[a, sample] .* values.dq +
                    problem.analysis[a, sample] .* values.df)
            end
        end
    end
    residual = charge * derivative' + current * problem.analysis' -
        reshape(hb_coordinates(problem.source), n, d)
    return vec(residual), matrix
end

@testset "Generic nonlinear solver contracts and allocations" begin
    circuit, evaluations = generic_charge_circuit()
    point = solve_dc(circuit)
    n = length(point.state)

    @testset "One constitutive evaluation per physical residual" begin
        derivative = collect(range(0.01, 0.02; length=n))
        forcing = zeros(n)
        values = nonlinear_values(circuit, point.state)
        expected = values.dq * derivative + values.f - forcing
        evaluations[] = 0
        @test nonlinear_residual(circuit, point.state, derivative, forcing) == expected
        @test evaluations[] == 1
        @test_throws ArgumentError nonlinear_values(circuit, reshape(point.state, n, 1))
        @test_throws ArgumentError nonlinear_values(circuit, complex.(point.state))
        @test_throws ArgumentError nonlinear_values(circuit, falses(n))
        @test_throws DomainError nonlinear_values(circuit, fill(NaN, n))
        @test_throws DimensionMismatch nonlinear_residual(circuit, point.state, zeros(n - 1))
        @test_throws DimensionMismatch nonlinear_residual(circuit, point.state, derivative, zeros(n - 1))
        @test_throws ArgumentError nonlinear_residual(circuit, point.state, complex.(derivative))
        @test_throws DomainError nonlinear_residual(circuit, point.state, fill(Inf, n))
        @test_throws DomainError nonlinear_residual(circuit, point.state, derivative, fill(NaN, n))
        @test_throws DomainError nonlinear_residual(circuit, fill(1e40, n), fill(1e200, n))
    end

    @testset "Dimension-independent HB and arbitrary model/port names" begin
        rng = MersenneTwister(1903)
        for harmonics in (0, 1, 3), reverse in (false, true),
                series_inductor in (false, true)
            candidate, _ = generic_charge_circuit(; reverse, series_inductor)
            op = solve_dc(candidate)
            candidate_size = length(op.state)
            spectrum = zeros(ComplexF64, harmonics + 1)
            spectrum[1] = 0.1
            harmonics > 0 && (spectrum[2] = 0.025)
            problem = NonlinearHBProblem(candidate, 1000, harmonics;
                source_spectra=Dict("vexcite" => spectrum))
            coordinates = 0.001 .* randn(rng, candidate_size * (2harmonics + 1))
            actual, matrix = CircuitDynamics._nl_hb_evaluate(problem, coordinates)
            reference, reference_matrix = general_hb_reference(problem, coordinates)
            @test actual ≈ reference rtol=2e-14 atol=2e-14
            @test matrix ≈ reference_matrix rtol=2e-14 atol=2e-14
            residual_only, no_matrix = CircuitDynamics._nl_hb_evaluate(
                problem, coordinates; jacobian=false)
            @test residual_only == actual
            @test no_matrix === nothing
            result = solve_hb(problem; operating_point=op)
            @test result.converged
            @test result.residual_norm <= result.tolerance
            @test size(result.jacobian) == (
                candidate_size * (2harmonics + 1), candidate_size * (2harmonics + 1))
            @test node_voltage(op, "sense") ≈ 0.1 / 1.2
        end
        problem = NonlinearHBProblem(circuit, 1000, 1)
        coordinates = hb_coordinates(hcat(complex.(point.state), zeros(ComplexF64, n)))
        _, matrix = CircuitDynamics._nl_hb_evaluate(problem, coordinates)
        differences = similar(matrix)
        for column in eachindex(coordinates)
            step = 1e-6 * max(abs(coordinates[column]), circuit.state_scales[mod1(column, n)])
            plus, minus = copy(coordinates), copy(coordinates)
            plus[column] += step
            minus[column] -= step
            differences[:, column] .= (
                first(general_hb_reference(problem, plus; jacobian=false)) -
                first(general_hb_reference(problem, minus; jacobian=false))) / (2step)
        end
        @test matrix ≈ differences rtol=2e-7 atol=1e-9
        overflowing = NonlinearHBProblem(circuit, 1e300, 1)
        @test_throws DomainError CircuitDynamics._nl_hb_evaluate(overflowing, fill(1e40, 3n))
    end

    @testset "HB allocation reduction at identical dimensions" begin
        problem = NonlinearHBProblem(circuit, 1000, 5)
        coordinates = hb_coordinates(hcat(complex.(point.state), zeros(ComplexF64, n, 5)))
        for _ in 1:3
            general_hb_reference(problem, coordinates)
            CircuitDynamics._nl_hb_evaluate(problem, coordinates)
        end
        reference_bytes = @allocated general_hb_reference(problem, coordinates)
        actual_bytes = @allocated CircuitDynamics._nl_hb_evaluate(problem, coordinates)
        println("GENERIC_HB_ALLOCATION_BYTES legacy=$reference_bytes optimized=$actual_bytes")
        @test actual_bytes < reference_bytes / 4
    end

    @testset "Residual-only Newton trials retain convergence and failures" begin
        full_calls, residual_calls = Ref(0), Ref(0)
        evaluate = x -> begin
            full_calls[] += 1
            ([x[1]^2 - 2], reshape([2x[1]], 1, 1))
        end
        residual = x -> begin
            residual_calls[] += 1
            [x[1]^2 - 2]
        end
        reference = CircuitDynamics._nl_newton(evaluate, [0.1], ones(1);
            analysis=:dc, atol=1e-12, rtol=1e-10)
        original_calls = full_calls[]
        full_calls[] = 0
        actual = CircuitDynamics._nl_newton(evaluate, [0.1], ones(1);
            analysis=:dc, atol=1e-12, rtol=1e-10, residual_evaluate=residual)
        @test actual.x == reference.x
        @test actual.iterations == reference.iterations
        @test actual.jacobian == reference.jacobian
        @test actual.residual_norm == reference.residual_norm
        @test full_calls[] == actual.iterations + 1
        @test full_calls[] < original_calls
        @test residual_calls[] > 0
        failure = try
            CircuitDynamics._nl_newton(x -> ([x[1] - 1], ones(1, 1)), [0.0], ones(1);
                analysis=:dc, max_backtracks=1,
                residual_evaluate=x -> throw(DomainError(x, "invalid trial")))
            nothing
        catch error
            error
        end
        @test failure isa NonlinearConvergenceError
        @test failure.reason == :line_search
    end
end
