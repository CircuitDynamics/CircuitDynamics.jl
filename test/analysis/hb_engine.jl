using Test
using LinearAlgebra
using Random
using SparseArrays
using CircuitDynamics
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

function hbe_diode(text; parameters=Dict("saturation_current" => 1e-6, "thermal_voltage" => 0.1,
        "capacitance" => 1e-6, "transit_time" => 1e-4), id="nonlinear.diode")
    registry = load_nonlinear_catalog()
    model = instantiate_model(registry, id, "xmodel"; parameters,
        ports=Dict("branch" => ("a", "0")))
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances=[model]))
end

# RC ladder with a catalog diode to ground at every node (benchmark topology).
function hbe_ladder(stages)
    lines = ["V1 n0 0 DC 0.5"]
    for k in 1:stages
        push!(lines, "R$k n$(k-1) n$k 10")
        push!(lines, "C$k n$k 0 1e-9")
    end
    registry = load_model_catalog()
    instances = [instantiate_model(registry, "nonlinear.diode", "xd$k";
        ports=Dict("branch" => ("n$k", "0"))) for k in 1:stages]
    return compile_models(ModelAssembly(registry, parse_netlist(join(lines, "\n")); instances))
end

hbe_spectrum(h, dc, amplitude) = vcat([dc, amplitude / 2], zeros(max(h - 1, 0)))[1:(h + 1)]

# The pre-FFT dense path: `_nl_newton` on the reference collocation residual.
function hbe_legacy(problem, op; atol=1e-10, rtol=1e-8)
    c = problem.circuit
    n, h = length(c.unknown_names), problem.harmonics
    scales = repeat(c.row_scales, 2h + 1)
    x0 = hb_coordinates(hcat(complex.(op.state), zeros(ComplexF64, n, h)))
    result = CircuitDynamics._nl_newton(x -> CircuitDynamics._nl_hb_evaluate(problem, x), x0, scales;
        analysis=:hb, atol, rtol, reference=norm(hb_coordinates(problem.source) ./ scales, Inf),
        residual_evaluate=x -> first(CircuitDynamics._nl_hb_evaluate(problem, x; jacobian=false)))
    return hb_coefficients(result.x, n, h)
end

function hbe_cases()
    diode = hbe_diode("V1 s 0 DC 0.2\nR1 s a 100")
    charge = hbe_diode("V1 s 0 DC 0.1\nR1 s a 100"; id="nonlinear.capacitor",
        parameters=Dict("capacitance" => 1e-6, "cubic" => 2e-5))
    inductive = hbe_diode("V1 s 0 DC 0.2\nR1 s b 50\nL1 b a 1e-2")
    return [(diode, "v1", 0.2, 0.04), (charge, "v1", 0.1, 0.15), (inductive, "v1", 0.2, 0.05),
        (hbe_ladder(3), "v1", 0.5, 0.2)]
end

@testset "Scalable harmonic-balance engine" begin
    rng = MersenneTwister(4404)
    cases = hbe_cases()

    @testset "Lazy result Jacobians, snapshots and eager compatibility" begin
        c = cases[1][1]
        p = NonlinearHBProblem(c, 1000.0, 2;
            source_spectra=Dict("v1" => hbe_spectrum(2, 0.2, 0.04)))
        result = solve_hb(p; operating_point=:auto)
        J = result.jacobian
        @test J isa CircuitDynamics._HBLazyJacobian
        @test J.cache === nothing
        @test size(J) == (length(c.unknown_names)*5, length(c.unknown_names)*5)
        @test eltype(J) === Float64
        @test J.cache === nothing
        reference = hb_jacobian(p, result.state)
        @test J[1, 1] ≈ reference[1, 1]
        @test J.cache isa Matrix{Float64}
        @test J.builder === nothing
        @test Matrix(J) ≈ reference
        @test Matrix{Float64}(J) ≈ reference
        @test copy(J) ≈ reference
        @test sparse(J) ≈ reference
        @test factorize(J) \ ones(size(J, 1)) ≈ reference \ ones(size(J, 1))
        @test lu(J) \ ones(size(J, 1)) ≈ reference \ ones(size(J, 1))
        @test J \ ones(size(J, 1)) ≈ reference \ ones(size(J, 1))
        rhs = collect(1.0:size(J, 1))
        @test J * rhs ≈ reference * rhs
        product = similar(rhs)
        @test mul!(product, J, rhs) ≈ reference * rhs
        previous = copy(product)
        @test mul!(product, J, rhs, 2.0, 3.0) ≈ 2reference*rhs + 3previous
        owned = hb_jacobian(result)
        owned[1, 1] += 1
        @test J[1, 1] ≈ reference[1, 1]
        owned = sparse(J)
        owned[1, 1] += 1
        @test J[1, 1] ≈ reference[1, 1]

        calls = Ref(0)
        deferred = CircuitDynamics._HBLazyJacobian(2, () -> (calls[] += 1; [2.0 0; 0 3]))
        @test size(deferred) == (2, 2) && calls[] == 0
        @test lu(deferred) \ ones(2) ≈ [0.5, 1/3]
        @test calls[] == 1
        @test copy(deferred) == [2.0 0; 0 3]
        @test sparse(deferred) == sparse([2.0 0; 0 3])
        @test calls[] == 1

        blockproblem = NonlinearHBProblem(c, p.f0, p.harmonics;
            source_spectra=Dict("v1" => hbe_spectrum(2, 0.2, 0.04)),
            linear_blocks=[LinearBlock(f -> reshape([2e-3 + im*f*1e-7], 1, 1), ["a"])])
        blockresult = solve_hb(blockproblem; operating_point=:auto)
        blockreference = hb_jacobian(blockproblem, blockresult.state)
        blocksnapshot = CircuitDynamics._hb_result_jacobian(blockproblem, blockresult.state;
            dense_limit=0)
        @test blocksnapshot.cache === nothing
        blockresult.state .= 0
        blockproblem.terms[1].Y[2][1, 1] += 3
        @test sparse(blocksnapshot) ≈ blockreference
        @test blocksnapshot.cache isa SparseMatrixCSC

        state = copy(result.state)
        snapshot = CircuitDynamics._hb_result_jacobian(p, state)
        @test snapshot.cache === nothing
        state .= 0
        result.state .= 0
        @test snapshot.cache === nothing
        @test hb_jacobian(result) ≈ reference
        @test copy(snapshot) ≈ reference
        for mode in (:auto, :dense, :sparse)
            eager = solve_hb(p; operating_point=:auto, store_jacobian=mode)
            @test eager.jacobian isa (mode === :sparse ? SparseMatrixCSC : Matrix{Float64})
            @test eager.jacobian ≈ reference
            @test CircuitDynamics._hb_result_jacobian(p, eager.state; mode) ≈ reference
        end
        eager = solve_hb(p; operating_point=:auto, store_jacobian=:auto, dense_jacobian_limit=0)
        @test eager.jacobian isa SparseMatrixCSC
        matrixfree = solve_hb(p; operating_point=:auto, solver=:krylov, direct_limit=0,
            dense_jacobian_limit=0)
        @test matrixfree.jacobian.cache === nothing
        @test copy(matrixfree.jacobian) isa SparseMatrixCSC
        @test matrixfree.jacobian ≈ reference rtol=1e-6
        for mode in (:invalid, "lazy")
            @test_throws ArgumentError solve_hb(p; operating_point=:auto, store_jacobian=mode)
        end
        @test_throws ArgumentError solve_hb(p; operating_point=:auto, dense_jacobian_limit=-1)
        @test_throws ArgumentError solve_hb(p; operating_point=:auto, backend_options=(; unsupported=true))

        engine = CircuitDynamics._hb_engine(p)
        initial = hb_coordinates(hcat(complex.(solve_dc(c).state), zeros(ComplexF64, length(c.unknown_names), 2)))
        run = CircuitDynamics._hb_drive!(engine, initial; solver=:direct, continuation=:none,
            tolerance=1e-10, maxiter=80, max_backtracks=40)
        CircuitDynamics._hb_direct_solve!(similar(initial), engine, run.linear, ones(length(initial)))
        factorizations = run.linear.direct.factorizations
        @test CircuitDynamics._hb_check_converged!(engine, run) === nothing
        @test run.linear.direct.factorizations == factorizations

        for mode in (:lazy, :auto, :dense, :sparse)
            @test_throws NonlinearConvergenceError solve_hb(p; operating_point=:auto,
                store_jacobian=mode, maxiter=0, continuation=:none)
        end
        # A floating linear node has zero residual at the supplied initial state,
        # but its singular derivative must still fail the converged-state check.
        floating = hbe_diode("R1 b z 100"; parameters=Dict("saturation_current" => 1e-6,
            "thermal_voltage" => 0.1))
        singular = NonlinearHBProblem(floating, 1000.0, 1)
        for mode in (:lazy, :auto, :dense, :sparse), solver in (:direct, :krylov)
            error = try
                solve_hb(singular; initial=zeros(ComplexF64, length(floating.unknown_names), 2),
                    store_jacobian=mode, solver, direct_limit=solver === :direct ? 2000 : 0,
                    continuation=:none)
                nothing
            catch caught
                caught
            end
            @test error isa NonlinearConvergenceError
            @test error.reason === :singular
        end

        multi = MultiToneHBProblem(c, [1000.0, 1100.0], BoxTruncation(1, 1);
            source_spectra=Dict("v1" => Dict((0, 0) => 0.2, (1, 0) => 0.02)))
        multires = solve_hb(multi; operating_point=:auto)
        @test multires.jacobian isa CircuitDynamics._HBLazyJacobian
        @test multires.jacobian.cache === nothing
        eager = solve_hb(multi; operating_point=:auto, store_jacobian=:sparse)
        multires.state .= 0
        @test hb_jacobian(multires) ≈ eager.jacobian
    end

    @testset "FFT residual, matrix-free J*v and sparse assembly vs reference" begin
        for (c, source, dc, amplitude) in cases, h in (0, 1, 3, 6),
                layout in (:default, :minimal, :legacy, :odd)
            f0 = c === cases[end][1] ? 1e8 : 1000.0
            spectra = Dict(source => hbe_spectrum(h, dc, amplitude))
            problem = layout === :default ? NonlinearHBProblem(c, f0, h; source_spectra=spectra) :
                layout === :minimal ? NonlinearHBProblem(c, f0, h; source_spectra=spectra, oversample=1) :
                layout === :legacy ? NonlinearHBProblem(c, f0, h; source_spectra=spectra, samples=8h + 1) :
                NonlinearHBProblem(c, f0, h; source_spectra=spectra, samples=4h + 3)
            layout === :minimal && @test problem.samples >= 2h + 1
            n, d = length(c.unknown_names), 2h + 1
            op = solve_dc(c)
            x = hb_coordinates(hcat(complex.(op.state), zeros(ComplexF64, n, h))) .+
                0.02 .* randn(rng, n * d) .* repeat(c.state_scales, d)
            reference, matrix = CircuitDynamics._nl_hb_evaluate(problem, x)
            engine = CircuitDynamics._hb_engine(problem)
            residual = similar(x)
            CircuitDynamics._hb_residual!(residual, engine, x; jacobian=false)
            @test norm(residual - reference, Inf) <= 1e-12 * max(norm(reference, Inf), 1)
            CircuitDynamics._hb_residual!(residual, engine, x; jacobian=true)
            @test norm(residual - reference, Inf) <= 1e-12 * max(norm(reference, Inf), 1)
            scale = max(norm(matrix, Inf), 1)
            for _ in 1:3
                v = randn(rng, n * d)
                product = similar(v)
                CircuitDynamics._hb_jvp!(product, engine, v)
                @test norm(product - matrix * v, Inf) <= 1e-10 * scale * norm(v, Inf)
            end
            assembled = CircuitDynamics._hb_assemble(engine)
            @test assembled isa SparseMatrixCSC
            @test norm(assembled - matrix, Inf) <= 1e-10 * scale
        end
        problem = NonlinearHBProblem(cases[end][1], 1e8, 5; source_spectra=Dict("v1" => hbe_spectrum(5, 0.5, 0.2)))
        engine = CircuitDynamics._hb_engine(problem)
        x = hb_coordinates(hcat(complex.(solve_dc(problem.circuit).state), zeros(ComplexF64, 8, 5)))
        CircuitDynamics._hb_residual!(similar(x), engine, x; jacobian=true)
        v, y = randn(rng, length(x)), similar(x)
        CircuitDynamics._hb_jvp!(y, engine, v)
        @test (@allocated CircuitDynamics._hb_jvp!(y, engine, v)) == 0
    end

    @testset "Sparse evaluator Jacobians (fixed pattern) match the dense path" begin
        # The evaluator is natively sparse with a fixed pattern; compare the
        # sparse engine against the independent dense collocation reference.
        c = cases[end][1]
        n, h = length(c.unknown_names), 4
        problem = NonlinearHBProblem(c, 1e8, h; source_spectra=Dict("v1" => hbe_spectrum(h, 0.5, 0.2)))
        sparse_engine = CircuitDynamics._hb_engine(problem)
        P = sparse_engine.pattern
        @test sparse_engine.sparse_mode
        @test sparse_engine.ev.df isa SparseMatrixCSC
        @test nnz(P) < n^2
        evaluate!(sparse_engine.ev, solve_dc(c).state)
        rows, columns, _ = findnz(sparse_engine.ev.df)
        @test all(CircuitDynamics._hb_pattern_position(P.colptr, P.rowval, i, j) > 0
                  for (i, j) in zip(rows, columns))
        x = hb_coordinates(hcat(complex.(solve_dc(c).state), zeros(ComplexF64, n, h))) .+
            0.02 .* randn(rng, n * (2h + 1))
        reference, matrix = CircuitDynamics._nl_hb_evaluate(problem, x)
        r = similar(x)
        CircuitDynamics._hb_residual!(r, sparse_engine, x; jacobian=true)
        @test norm(r - reference, Inf) <= 1e-12 * max(norm(reference, Inf), 1)
        v, y = randn(rng, length(x)), similar(x)
        CircuitDynamics._hb_jvp!(y, sparse_engine, v)
        @test norm(y - matrix * v, Inf) <= 1e-10 * max(norm(matrix, Inf), 1) * norm(v, Inf)
        @test CircuitDynamics._hb_assemble(sparse_engine) ≈ matrix rtol=1e-12
        CircuitDynamics._hb_precondition_factor!(sparse_engine)
        @test all(cache -> cache.factorizations == 1, sparse_engine.pre_caches)
        @test sparse_engine.pre_caches[2].eltype == ComplexF64
    end

    @testset "Direct, Krylov and legacy dense Newton agree" begin
        for (c, source, dc, amplitude) in cases, h in (2, 7)
            f0 = c === cases[end][1] ? 1e8 : 1000.0
            problem = NonlinearHBProblem(c, f0, h; source_spectra=Dict(source => hbe_spectrum(h, dc, amplitude)))
            op = solve_dc(c)
            legacy = hbe_legacy(problem, op; atol=1e-13, rtol=1e-11)
            direct = solve_hb(problem; operating_point=op, solver=:direct, atol=1e-13, rtol=1e-11)
            krylov = solve_hb(problem; operating_point=op, solver=:krylov, atol=1e-13, rtol=1e-11)
            automatic = solve_hb(problem; operating_point=op)
            @test direct.solver == :direct && krylov.solver == :krylov && automatic.solver == :direct
            @test krylov.linear_iterations > 0
            scale = maximum(abs, legacy)
            @test maximum(abs, direct.state - legacy) <= 1e-9 * scale
            @test maximum(abs, krylov.state - legacy) <= 1e-9 * scale
            @test maximum(abs, automatic.state - legacy) <= 1e-6 * scale
            @test direct.jacobian isa AbstractMatrix{Float64}
            @test direct.jacobian ≈ CircuitDynamics._nl_hb_evaluate(problem, hb_coordinates(direct.state))[2] rtol=1e-10
            @test maximum(abs, krylov.residual ./ c.row_scales) <= krylov.tolerance
            sparse_result = solve_hb(problem; operating_point=op, store_jacobian=:sparse)
            @test sparse_result.jacobian isa SparseMatrixCSC
            @test hb_jacobian(sparse_result) ≈ direct.jacobian rtol=1e-6 atol=1e-12
        end
        c = cases[1][1]
        problem = NonlinearHBProblem(c, 1000.0, 3; source_spectra=Dict("v1" => hbe_spectrum(3, 0.2, 0.04)))
        explicit = solve_hb(problem; operating_point=solve_dc(c))
        automatic = solve_hb(problem; operating_point=:auto)
        @test automatic.state ≈ explicit.state rtol=1e-12
        @test_throws ArgumentError solve_hb(problem; operating_point=:auto, solver=:dense)
        @test_throws ArgumentError solve_hb(problem; operating_point=:auto, continuation=:sometimes)
        @test_throws ArgumentError NonlinearHBProblem(c, 1000.0, 3; oversample=0.5)
        @test_throws ArgumentError NonlinearHBProblem(c, 1000.0, 3; samples=12)
        @test NonlinearHBProblem(c, 1000.0, 7).samples == 30
        @test NonlinearHBProblem(c, 1000.0, 7; oversample=1).samples == 15
    end

    @testset "HB matches a settled long transient (Krylov solver)" begin
        c = cases[1][1]
        f, drive, h = 1000.0, 0.04, 9
        problem = NonlinearHBProblem(c, f, h; source_spectra=Dict("v1" => hbe_spectrum(h, 0.2, drive)))
        hb = solve_hb(problem; operating_point=:auto, solver=:krylov, atol=1e-12, rtol=1e-10)
        times = collect(range(0, 12 / f; length=1921))
        td = solve_transient(c, times; waveforms=Dict("v1" => SinusoidalSource(drive, f; offset=0.2)),
            maxstep=1 / (320f))
        @test norm(node_voltage(td, "a")[(end - 159):end] -
            hb_waveform(hb, times[(end - 159):end])[2, :], Inf) < 2e-6
    end

    @testset "Multi-tone HB" begin
        c = hbe_diode("V1 s m DC 0.2\nV2 m 0 DC 0\nR1 s a 100")
        op = solve_dc(c)
        f1 = 1000.0
        @testset "Commensurate tones collapse to single-tone HB" begin
            A1, A2, H = 0.05, 0.03, 16
            torus = MultiToneHBProblem(c, [f1, 2 * f1], BoxTruncation(8, 4); source_spectra=Dict(
                "v1" => Dict((0, 0) => 0.2, (1, 0) => A1 / 2), "v2" => Dict((0, 1) => A2 / 2)))
            @test torus.dims == [36, 18]
            two = solve_hb(torus; operating_point=op)
            single = solve_hb(NonlinearHBProblem(c, f1, H; source_spectra=Dict(
                "v1" => hbe_spectrum(H, 0.2, A1), "v2" => vcat([0.0, 0.0, A2 / 2], zeros(H - 2)))); operating_point=op)
            collapsed = zeros(ComplexF64, H + 1)
            voltage = node_voltage(two, "a")
            for (j, m) in enumerate(vcat([[0, 0]], torus.mixing))
                k = m[1] + 2m[2]
                if k == 0
                    collapsed[1] += j == 1 ? voltage[j] : 2real(voltage[j])
                elseif k <= H
                    collapsed[k + 1] += voltage[j]
                end
            end
            @test maximum(abs, collapsed[1:8] - node_voltage(single, "a")[1:8]) < 1e-8
            engine = CircuitDynamics._hb_engine(torus)
            x = hb_coordinates(two.state) .+ 1e-3 .* randn(rng, length(hb_coordinates(two.state)))
            r = similar(x)
            CircuitDynamics._hb_residual!(r, engine, x; jacobian=true)
            J = CircuitDynamics._hb_assemble(engine)
            v, y = randn(rng, length(x)), similar(x)
            CircuitDynamics._hb_jvp!(y, engine, v)
            @test norm(y - J * v, Inf) <= 1e-10 * norm(J, Inf) * norm(v, Inf)
            column = 7
            step = 1e-7
            xp, xm, rp, rm = copy(x), copy(x), similar(x), similar(x)
            xp[column] += step; xm[column] -= step
            CircuitDynamics._hb_residual!(rp, engine, xp); CircuitDynamics._hb_residual!(rm, engine, xm)
            @test norm((rp - rm) / 2step - J[:, column], Inf) <= 1e-5 * norm(J, Inf)
        end
        @testset "Two-tone IM3: product placement and 3 dB/dB slope" begin
            for f2 in (1100.0, 1000 * sqrt(2)), truncation in (DiamondTruncation(5), BoxTruncation(4, 4))
                amplitudes = (0.002, 0.004)
                im3 = Float64[]
                for A in amplitudes
                    p = MultiToneHBProblem(c, [f1, f2], truncation; source_spectra=Dict(
                        "v1" => Dict((0, 0) => 0.2, (1, 0) => A / 2), "v2" => Dict((0, 1) => A / 2)))
                    @test mixing_frequencies(p)[mixing_index(p, (2, -1))] ≈ 2 * f1 - f2
                    @test mixing_frequencies(p)[mixing_index(p, (-1, 2))] ≈ 2 * f2 - f1
                    @test mixing_index(p, (1, -2)) == mixing_index(p, (-1, 2))
                    @test mixing_index(p, (0, 0)) == 1
                    @test issorted(mixing_frequencies(p))
                    r = solve_hb(p; operating_point=op, atol=1e-14, rtol=1e-12)
                    @test r.converged
                    push!(im3, abs(node_voltage(r, "a")[mixing_index(p, (2, -1))]))
                end
                @test abs(log(im3[2] / im3[1]) / log(amplitudes[2] / amplitudes[1]) - 3) < 0.1
            end
        end
        @testset "Two-tone HB matches a settled transient" begin
            f2, A = 1100.0, 0.04
            p = MultiToneHBProblem(c, [f1, f2], BoxTruncation(6, 6); source_spectra=Dict(
                "v1" => Dict((0, 0) => 0.2, (1, 0) => A / 2), "v2" => Dict((0, 1) => A / 2)))
            hb = solve_hb(p; operating_point=op, solver=:krylov)
            @test hb.solver == :krylov
            direct = solve_hb(p; operating_point=op, solver=:direct)
            @test maximum(abs, hb.state - direct.state) < 1e-8
            period = 10 / f1
            times = collect(range(0, 2period; length=2 * 3200 + 1))
            td = solve_transient(c, times; maxstep=1 / (320 * f1), waveforms=Dict(
                "v1" => SinusoidalSource(A, f1; offset=0.2), "v2" => SinusoidalSource(A, f2)))
            last = (length(times) - 3200):length(times)
            row = findfirst(==("v:a"), c.unknown_names)
            @test norm(td.state[row, last] - hb_waveform(hb, times[last])[row, :], Inf) < 5e-6
        end
        @test_throws ArgumentError MultiToneHBProblem(c, [f1, f1], BoxTruncation(2, 2))
        @test_throws ArgumentError MultiToneHBProblem(c, [f1, 1100.0], BoxTruncation(2, 2);
            source_spectra=Dict("v1" => Dict((3, 0) => 0.1)))
        @test_throws DimensionMismatch MultiToneHBProblem(c, [f1, 1100.0], BoxTruncation(2))
        @test_throws ArgumentError MultiToneHBProblem(c, [f1, 1100.0]; samples=[4, 7])
        jj = hbe_diode("I1 0 a DC 0.3u"; id="nonlinear.josephson_rcsj", parameters=Dict())
        @test_throws ArgumentError MultiToneHBProblem(jj, [1e9, 1.1e9])
    end

    @testset "Amplitude continuation for strongly driven diodes" begin
        c = hbe_diode("V1 s 0 DC 0\nR1 s a 1"; parameters=Dict("capacitance" => 1e-9, "transit_time" => 1e-7))
        op = solve_dc(c)
        h, amplitude = 30, 30.0
        problem = NonlinearHBProblem(c, 1e6, h; source_spectra=Dict("v1" => hbe_spectrum(h, 0.0, amplitude)))
        failure = try
            solve_hb(problem; operating_point=op, continuation=:none)
            nothing
        catch error
            error
        end
        @test failure isa NonlinearConvergenceError
        solved = solve_hb(problem; operating_point=op)
        @test solved.converged && solved.continuation_steps > 0
        @test solved.residual_norm <= solved.tolerance
        @test node_voltage(solved, "s")[2] ≈ amplitude / 2 rtol=1e-10
        forced = solve_hb(problem; operating_point=op, continuation=:always)
        @test forced.state ≈ solved.state rtol=1e-7 atol=1e-9
        @test_throws NonlinearConvergenceError solve_hb(problem; operating_point=op, maxiter=0)

        # Pseudo-arclength corrector follows the same branch to λ=1.
        weak = NonlinearHBProblem(c, 1e6, 6; source_spectra=Dict("v1" => hbe_spectrum(6, 0.0, 0.5)))
        engine = CircuitDynamics._hb_engine(weak)
        n = length(c.unknown_names)
        full, base = copy(engine.rhs), zeros(length(engine.rhs))
        base[1:n] .= full[1:n]
        drive = full .- base
        setλ!(λ) = (engine.rhs .= base .+ λ .* drive)
        solver = CircuitDynamics._HBLinearSolver(:direct)
        x0 = hb_coordinates(hcat(complex.(op.state), zeros(ComplexF64, n, 6)))
        result, steps = CircuitDynamics._hb_arclength!(engine, solver, x0, 0.0, nothing, -1.0, setλ!, drive;
            tolerance=1e-10, maxiter=40, max_backtracks=20, steps=0, max_steps=200, reason="")
        @test steps > 1
        reference = solve_hb(weak; operating_point=op, continuation=:none)
        @test hb_coefficients(result.x, n, 6) ≈ reference.state rtol=1e-8 atol=1e-12
    end

    @testset "Scaling: 402 unknowns, 15 harmonics (Krylov, sparse storage)" begin
        c = hbe_ladder(200)
        n, h = length(c.unknown_names), 15
        @test n == 402
        problem = NonlinearHBProblem(c, 1e8, h; source_spectra=Dict("v1" => hbe_spectrum(h, 0.5, 0.2)))
        op = solve_dc(c)
        elapsed = @elapsed result = solve_hb(problem; operating_point=op, store_jacobian=:sparse)
        dense_bytes = 8 * (n * (2h + 1))^2
        stored_bytes = 12 * nnz(result.jacobian) + 8 * (size(result.jacobian, 2) + 1)
        println("HB_SCALING n=$n H=$h samples=$(problem.samples) time=$(round(elapsed; digits=2))s ",
            "iterations=$(result.iterations) gmres=$(result.linear_iterations) ",
            "jacobian_nnz=$(nnz(result.jacobian)) dense_GB=$(round(dense_bytes / 1e9; digits=2)) ",
            "sparse_MB=$(round(stored_bytes / 1e6; digits=1))")
        @test result.solver == :krylov
        @test result.converged && result.residual_norm <= result.tolerance
        @test result.jacobian isa SparseMatrixCSC
        @test stored_bytes < dense_bytes / 100
        engine = CircuitDynamics._hb_engine(problem)
        x = hb_coordinates(result.state)
        residual = similar(x)
        CircuitDynamics._hb_residual!(residual, engine, x; jacobian=true)
        @test norm(residual ./ repeat(c.row_scales, 2h + 1), Inf) <= result.tolerance
        v, y = randn(rng, length(x)), similar(x)
        CircuitDynamics._hb_jvp!(y, engine, v)
        @test norm(y - result.jacobian * v, Inf) <= 1e-10 * norm(y, Inf)
        timing_tests_enabled() && @test (@elapsed CircuitDynamics._hb_jvp!(y, engine, v)) < 0.1
    end

    @testset "In-place Jacobian assembly on a fixed pattern" begin
        same(A, B) = A.colptr == B.colptr && A.rowval == B.rowval && isequal(nonzeros(A), nonzeros(B))
        Lb, Cb, Rb = 1e-2, 1e-6, 50.0
        rlc(f) = fill(1 / (2π * im * f * Lb + 1 / (1 / Rb + 2π * im * f * Cb)), 1, 1)
        for (c, blocks) in ((cases[end][1], []), (cases[1][1], [LinearBlock(rlc, ["a"])]), (cases[2][1], []))
            h = 5
            f0 = c === cases[end][1] ? 1e8 : 1000.0
            problem = NonlinearHBProblem(c, f0, h; source_spectra=Dict("v1" => hbe_spectrum(h, 0.2, 0.1)),
                linear_blocks=blocks)
            engine = CircuitDynamics._hb_engine(problem)
            n, d = length(c.unknown_names), 2h + 1
            x0 = hb_coordinates(hcat(complex.((isempty(blocks) ? solve_dc(c) : solve_dc(c, blocks)).state), zeros(ComplexF64, n, h)))
            r = similar(x0)
            random_state() = x0 .+ 0.05 .* randn(rng, n * d) .* repeat(c.state_scales, d)
            in_place = 0
            previous = nothing
            for _ in 1:4
                version = engine.jac_version
                CircuitDynamics._hb_residual!(r, engine, random_state(); jacobian=true)
                # Reference: triplets + `sparse` at the same evaluation.
                t = CircuitDynamics._hb_assemble_triplets(CircuitDynamics._hb_jacobian_inputs(engine),
                    engine.conv_f, engine.conv_q, engine.conv_plan)
                reference = sparse(t.I, t.J, t.V, n * d, n * d)
                # Lazy-result snapshots assemble the same matrix after later evaluations.
                if previous !== nothing
                    @test same(CircuitDynamics._hb_assemble_snapshot(first(previous)), last(previous))
                end
                previous = (CircuitDynamics._hb_jacobian_snapshot(engine), reference)
                in_place += version == engine.structure_version
                J = CircuitDynamics._hb_assemble!(engine)
                @test same(J, reference)
                @test CircuitDynamics._hb_assemble!(engine) === J
                owned = CircuitDynamics._hb_assemble(engine)
                @test same(owned, J) && owned !== J
                fill!(nonzeros(owned), 0.0)
                @test same(J, reference)
            end
            @test in_place >= 2
        end
    end

    @testset "Converged-Jacobian singularity check" begin
        c, source, dc, amplitude = cases[1]
        h = 4
        problem = NonlinearHBProblem(c, 1000.0, h; source_spectra=Dict(source => hbe_spectrum(h, dc, amplitude)))
        op = solve_dc(c)
        # The converged check reuses the Newton factorization's symbolic analysis
        # (direct) and needs no sparse factorization when the Krylov certificate
        # passes (direct-sized Krylov solve).
        scales = repeat(c.row_scales, 2h + 1)
        options = CircuitDynamics._hb_newton_options(1e-10, 1e-8, 80, 40,
            norm(hb_coordinates(problem.source) ./ scales, Inf))
        x0 = hb_coordinates(hcat(complex.(op.state), zeros(ComplexF64, length(c.unknown_names), h)))
        for solver in (:direct, :krylov)
            engine = CircuitDynamics._hb_engine(problem)
            run = CircuitDynamics._hb_drive!(engine, x0; solver, continuation=:none, options...)
            @test run.iterations > 0
            before = run.linear.direct.factorizations
            reference = CircuitDynamics._hb_assemble_snapshot(CircuitDynamics._hb_jacobian_snapshot(engine))
            assembled = CircuitDynamics._hb_check_converged!(engine, run)
            if solver === :direct
                # The checked matrix is returned for reuse by the result Jacobian.
                @test assembled isa SparseMatrixCSC && assembled == reference
                @test run.linear.direct.symbolic_factorizations == 1
                @test run.linear.direct.factorizations == before + 1
            else
                @test assembled === nothing
                @test run.linear.direct.factorizations == 0
            end
        end

        # A genuinely singular converged Jacobian (floating R-C island: singular
        # DC block) is rejected on every path: direct, direct-sized Krylov
        # (certificate fails, factorization confirms) and Krylov-sized.
        island = hbe_diode("V1 s 0 DC 0\nR1 s a 100\nR9 x y 1\nC9 x 0 1e-9\nC8 y 0 1e-9")
        h = 3
        singular = NonlinearHBProblem(island, 1000.0, h; source_spectra=Dict("v1" => zeros(h + 1)))
        zero_state = zeros(ComplexF64, length(island.unknown_names), h + 1)
        for (solver, direct_limit) in ((:direct, 2000), (:krylov, 2000), (:krylov, 1))
            error = try
                solve_hb(singular; initial=zero_state, solver, direct_limit, continuation=:none)
                nothing
            catch err
                err
            end
            @test error isa NonlinearConvergenceError && error.reason == :singular
        end
        # The same island with a DC path is regular on every path.
        grounded = hbe_diode("V1 s 0 DC 0\nR1 s a 100\nR9 x y 1\nC9 x 0 1e-9\nC8 y 0 1e-9\nR8 y 0 1e3")
        regular = NonlinearHBProblem(grounded, 1000.0, h; source_spectra=Dict("v1" => zeros(h + 1)))
        for (solver, direct_limit) in ((:direct, 2000), (:krylov, 2000), (:krylov, 1))
            result = solve_hb(regular; initial=zero_state, solver, direct_limit, continuation=:none)
            @test result.iterations == 0 && result.converged
        end
    end
end

# ---------------------------------------------------------------------------
# Exact unknown elimination (`solve_hb(...; reduce=:auto)`)

const HBR = CircuitDynamics
const HBR_PHI = 3.29105976e-16

# User elements written with @device: a junction with a phase state (integral
# state, no branch current), an explicit-current branch, a branch whose current
# controls its own control flow (not eliminable) and a linear-flux inductor.
@device HBRJunction(p, n; Ic=1e-6, R=50.0, C=1e-12, phi=3.29105976e-16) energy=:passive begin
    d = state(:d, :voltage)
    v = V(p, n)
    I(p, n) <= Ic * sin(d) + v / R
    Q(p, n) <= C * v
    Q(d) <= phi * d
    I(d) <= -v
end
@device HBRBranch(p, n; G=1e-3, Is=1e-9, Vt=0.05) energy=:passive begin
    i = state(:i, :current)
    v = V(p, n)
    I(p, n) <= i
    I(i) <= Is * (exp(v / Vt) - 1) + G * v - i
end
@device HBRSwitchedBranch(p, n; G=1e-3) energy=:passive begin
    i = state(:i, :current)
    v = V(p, n)
    I(p, n) <= i
    I(i) <= (i > 0 ? G * v - i : G * v - 2i)
end
@device HBRInductor(p, n; L=1e-6) energy=:passive linear=false begin
    i = state(:i, :current)
    I(p, n) <= i
    Q(i) <= L * i
    I(i) <= -V(p, n)
end

function hbr_junctions(text; pins=[("a", "0")], critical_current=1e-6, resistance=50.0,
        capacitance=1e-12)
    registry = HBR.ModelRegistry()
    model = HBR.JosephsonJunction(; critical_current, resistance, capacitance, phi_bar=HBR_PHI)
    HBR.register_model!(registry, HBR.ModelDefinition("test.hbr_jj", 1, _ -> model;
        description="RCSJ", ports=[HBR.ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb], energy=:passive, validity="librating zero-well phase"))
    instances = [instantiate_model(registry, "test.hbr_jj", "xjj$i"; ports=Dict("branch" => pin))
        for (i, pin) in enumerate(pins)]
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances))
end

const HBR_LADDER = """
Iinput 0 a DC 0
Rleft a 0 50
Rright n5 0 50
Ccouple a n1 2e-12
C1 n1 0 100e-15
C2 n2 0 100e-15
C3 n3 0 100e-15
C4 n4 0 100e-15
C5 n5 0 100e-15
"""
hbr_ladder() = hbr_junctions(HBR_LADDER; pins=[("n$k", "n$(k+1)") for k in 1:4],
    critical_current=10e-6, resistance=1e8, capacitance=20e-15)

function hbr_mixed()
    return hbr_junctions("""
        Iinput 0 a DC 2e-7
        Vs s 0 DC 0
        Rs s c 50
        L1 a b 1e-9
        L2 d c 1.2e-9
        K1 L1 L2 0.2
        R1 c 0 80
        R2 d 0 60
        Hx e 0 Vs 10
        Re e 0 1
        """; pins=[("b", "0")])
end

function hbr_diodes()
    registry = load_model_catalog()
    parameters = Dict("saturation_current" => 1e-9, "thermal_voltage" => 0.026,
        "capacitance" => 1e-12, "transit_time" => 0.0)
    instances = [instantiate_model(registry, "nonlinear.diode", "xd$k"; parameters,
        ports=Dict("branch" => pin)) for (k, pin) in enumerate((("a", "0"), ("k", "0")))]
    text = "Vlo lo 0 DC 0\nVrf rf 0 DC 0\nRlo lo m 50\nRrf rf m 200\nLchk m 0 100n\nCdc m a 1n\n" *
        "Rif out 0 1k\nCif out 0 20p\nLif k out 1u\nRk a k 5"
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances))
end

function hbr_devices()
    text = "Iin 0 a DC 0\nR1 a b 20\nC1 b 0 5p\nR2 b 0 500\nR3 e 0 1k\nR4 f 0 1k"
    instances = [device_instance(HBRJunction(), "xj"; terminals=["a", "0"]),
        device_instance(HBRBranch(), "xb"; terminals=["b", "c"]),
        device_instance(HBRInductor(L=2e-8), "xl"; terminals=["c", "0"]),
        device_instance(HBRSwitchedBranch(), "xs"; terminals=["b", "e"]),
        device_instance(HBRInductor(L=3e-8), "xm"; terminals=["e", "f"])]
    return compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(text); instances))
end

hbr_names(c, indices) = sort(c.unknown_names[indices])
hbr_spectrum(h, values...) = ComplexF64[collect(values); zeros(h + 1 - length(values))]

# Full and reduced solves from the same initial state.
function hbr_pair(p; kwargs...)
    zero_state = zeros(ComplexF64, length(p.circuit.unknown_names), p.harmonics + 1)
    full = solve_hb(p; initial=zero_state, reduce=:none, kwargs...)
    reduced = solve_hb(p; initial=zero_state, reduce=:auto, kwargs...)
    return full, reduced
end

@testset "Exact HB unknown elimination" begin
    @testset "Eligibility is structural" begin
        ladder = hbr_ladder()
        plan = HBR._hb_reduction_plan(ladder)
        @test hbr_names(ladder, plan.current) == ["i:xjj$k" for k in 1:4]
        @test hbr_names(ladder, HBR._hb_reduced_states(plan)) == ["xjj$k.phase" for k in 1:4]
        @test all(G -> length(G) == 1, plan.groups) && plan.strict
        @test all(==(-1.0), plan.pivot)

        # Voltage-defined (V) and current-controlled (H) branches keep their
        # currents; coupled inductors form one group (inverse inductance matrix).
        mixed = hbr_mixed()
        plan = HBR._hb_reduction_plan(mixed)
        @test hbr_names(mixed, plan.current) == ["i:xjj1"]
        @test sort([hbr_names(mixed, G) for G in plan.groups]) == [["i:l1", "i:l2"], ["xjj1.phase"]]
        eliminated = vcat(plan.current, HBR._hb_reduced_states(plan))
        @test !any(in(eliminated), findall(in(["i:vs", "i:hx"]), mixed.unknown_names))
        coupled = plan.groups[findfirst(G -> length(G) == 2, plan.groups)]
        g = findfirst(G -> length(G) == 2, plan.groups)
        @test plan.charge[g] ≈ -[1e-9 0.2*sqrt(1.2e-18); 0.2*sqrt(1.2e-18) 1.2e-9]

        # Diode currents are explicit (traced through numeric conversions, so the
        # plan is not proven for every state); a nonlinear inductor is not.
        diodes = hbr_diodes()
        plan = HBR._hb_reduction_plan(diodes)
        @test hbr_names(diodes, plan.current) == ["i:xd1", "i:xd2"]
        @test hbr_names(diodes, HBR._hb_reduced_states(plan)) == ["i:lchk", "i:lif"]
        @test !plan.strict
        registry = load_model_catalog()
        kinetic = compile_models(ModelAssembly(registry, parse_netlist("I1 0 a DC 1e-4\nR1 a 0 10");
            instances=[instantiate_model(registry, "nonlinear.kinetic_inductor", "xk";
                ports=Dict("branch" => ("a", "0")))]))
        @test HBR._hb_reduction_plan(kinetic) === nothing

        # User @device elements: by structure, not by name.
        devices = hbr_devices()
        plan = HBR._hb_reduction_plan(devices)
        @test hbr_names(devices, plan.current) == ["xb.i"]
        @test hbr_names(devices, HBR._hb_reduced_states(plan)) == ["xj.d", "xl.i", "xm.i"]
        @test "xs.i" ∉ devices.unknown_names[vcat(plan.current, HBR._hb_reduced_states(plan))]
        @test plan.strict

        # Nothing to eliminate: no plan, and the reduced solve declines.
        rc = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 a 0 DC 1\nR1 a b 1\nC1 b 0 1")))
        @test HBR._hb_reduction_plan(rc) === nothing
        @test HBR._hb_reduced_engine(NonlinearHBProblem(rc, 1e3, 2)) === nothing
    end

    @testset "Reduced layout, k = 0 unknowns and closed-form harmonics" begin
        c = hbr_mixed()
        h, f0 = 5, 1e9
        p = NonlinearHBProblem(c, f0, h; source_spectra=Dict("iinput" => hbr_spectrum(h, 2e-7, 5e-8im)))
        e = HBR._hb_reduced_engine(p; threads=false)
        n = length(c.unknown_names)
        # The junction current is removed at every harmonic; the phase and the
        # coupled inductor currents keep only their DC component.
        @test e.n0 == n - 1 && e.n1 == n - 4
        @test e.N == e.n0 + 2h * e.n1 < n * (2h + 1)
        full, reduced = hbr_pair(p)
        @test reduced.iterations == full.iterations
        x = reduced.state
        phase = model_state(reduced, "xjj1.phase")
        vb = node_voltage(reduced, "b")
        ω = 2π * f0
        for k in 1:h
            @test phase[k + 1] ≈ vb[k + 1] / (im * k * ω * HBR_PHI) rtol=1e-12
        end
        # Coupled inductors: I = (jkωL)⁻¹ V with the 2×2 inductance matrix.
        M = 0.2 * sqrt(1e-9 * 1.2e-9)
        L = [1e-9 M; M 1.2e-9]
        i1, i2 = branch_current(reduced, "l1"), branch_current(reduced, "l2")
        v1 = node_voltage(reduced, "a") .- node_voltage(reduced, "b")
        v2 = node_voltage(reduced, "d") .- node_voltage(reduced, "c")
        floor = 1e-12 * abs(i1[2])     # harmonics above the fundamental are roundoff here
        for k in 1:h
            @test [i1[k + 1], i2[k + 1]] ≈ (im * k * ω * L) \ [v1[k + 1], v2[k + 1]] rtol=1e-10 atol=floor
        end
        @test abs(i1[2]) ≈ 5e-8 rtol=1e-12
        # DC components (phase, inductor currents) are unknowns of the reduced solve.
        @test real(phase[1]) ≈ real(model_state(full, "xjj1.phase")[1]) rtol=1e-12
        @test real(i1[1]) ≈ real(branch_current(full, "l1")[1]) rtol=1e-12
        @test abs(real(phase[1])) > 0.1
        # The reduced Jacobian is Ψ·J·Φ and the block solve is the full Newton solve.
        xs = hb_coordinates(reduced.state)
        r = similar(xs)
        HBR._hb_residual!(r, e, xs; jacobian=true)
        J = HBR._hb_assemble(e.full)
        @test Matrix(HBR._hb_assemble!(e)) ≈ Matrix(e.red.Psi * J * transpose(e.red.Phit)) rtol=1e-12 atol=1e-18
        b = randn(MersenneTwister(7), length(xs))
        for G in e.red.plan.groups, z in G, col in 1:2h
            b[col * n + z] = 0      # integral-state rows hold along the Newton path
        end
        for kind in (:direct, :krylov)
            ls = HBR._HBLinearSolver(kind; fallback_limit=0)
            dx = HBR._hb_linear_solve!(similar(b), e, ls, b, 1e-12)
            @test norm(J * dx - b) <= 1e-8 * norm(b)
        end
    end

    @testset "Reduced and full formulations agree in every result field" begin
        cases = [
            ("junction ladder", NonlinearHBProblem(hbr_ladder(), 5e9, 7;
                source_spectra=Dict("iinput" => hbr_spectrum(7, 0, 5e-7)))),
            ("mixed inductive", NonlinearHBProblem(hbr_mixed(), 1e9, 4;
                source_spectra=Dict("iinput" => hbr_spectrum(4, 2e-7, 5e-8im)))),
            ("diode mixer", NonlinearHBProblem(hbr_diodes(), 1e8, 9;
                source_spectra=Dict("vlo" => hbr_spectrum(9, 0, 0.4), "vrf" => hbr_spectrum(9, 0, 0, 0, 0, 0, 0.02)))),
            ("@device elements", NonlinearHBProblem(hbr_devices(), 5e9, 6;
                source_spectra=Dict("iin" => hbr_spectrum(6, 1e-7, 1.5e-7)))),
        ]
        for (name, p) in cases
            c = p.circuit
            h = p.harmonics
            scales = repeat(c.row_scales, 2h + 1)
            full, reduced = hbr_pair(p; atol=1e-12, rtol=1e-12)
            @test reduced.converged && full.converged
            @test reduced.iterations == full.iterations
            @test reduced.solver === full.solver
            @test reduced.tolerance == full.tolerance && reduced.samples == full.samples
            @test size(reduced.state) == size(full.state) == (length(c.unknown_names), h + 1)
            # Same Newton path: the states agree to roundoff (‖·‖∞ relative to ‖X‖∞).
            @test norm(reduced.state - full.state, Inf) <= 1e-10 * norm(full.state, Inf)
            @test norm((reduced.state - full.state) ./ c.state_scales, Inf) <= reduced.tolerance
            # Residual and Jacobian keep their full-formulation meaning: the residual
            # is the full FFT residual at the returned state.
            xs = hb_coordinates(reduced.state)
            reference = HBR._hb_residual!(similar(xs), HBR._hb_engine(p), xs)
            @test hb_coordinates(reduced.residual) == reference
            @test reduced.residual_norm == norm(reference ./ scales, Inf)
            @test reduced.residual_norm <= reduced.tolerance
            @test reduced.jacobian isa HBR._HBLazyJacobian
            @test size(reduced.jacobian) == size(full.jacobian)
            @test Matrix(reduced.jacobian) ≈ hb_jacobian(p, reduced.state) rtol=1e-9
            eager = solve_hb(p; initial=reduced.state, store_jacobian=:sparse)
            @test eager.jacobian isa SparseMatrixCSC && eager.iterations == 0
            @test eager.jacobian ≈ hb_jacobian(p, reduced.state) rtol=1e-9
            # Matrix-free GMRES and source continuation on the reduced operator.
            for kwargs in ((solver=:krylov, direct_limit=0), (continuation=:always,))
                a, b = hbr_pair(p; atol=1e-12, rtol=1e-12, kwargs...)
                @test b.iterations == a.iterations || abs(b.iterations - a.iterations) <= 1
                @test norm(b.state - a.state, Inf) <= 1e-6 * norm(a.state, Inf)
                @test b.residual_norm <= b.tolerance
            end
        end
        # Warm starts and harmonic-count continuation work in reduced coordinates.
        p = cases[2][2]
        stage = solve_hb(p; operating_point=:auto, harmonic_steps=:auto)
        @test norm(stage.state - solve_hb(p; operating_point=:auto, reduce=:none).state, Inf) <=
            1e-6 * norm(stage.state, Inf)
        # Integral-state harmonics of an initial guess are made consistent with its
        # voltages (a roundoff-level change for a converged state).
        restart = solve_hb(p; initial=stage)
        @test restart.iterations == 0
        @test norm(restart.state - stage.state, Inf) <= 1e-12 * norm(stage.state, Inf)
        inconsistent = copy(stage.state)
        inconsistent[findfirst(==("xjj1.phase"), p.circuit.unknown_names), 2:end] .*= 1.5
        @test norm(solve_hb(p; initial=inconsistent).state - stage.state, Inf) <= 1e-6 * norm(stage.state, Inf)
    end

    @testset "Opt-out keeps the full formulation" begin
        p = NonlinearHBProblem(hbr_ladder(), 5e9, 3; source_spectra=Dict("iinput" => hbr_spectrum(3, 0, 5e-7)))
        @test_throws ArgumentError solve_hb(p; operating_point=:auto, reduce=:always)
        @test_throws ArgumentError solve_hb(p; operating_point=:auto, reduce=true)
        x0 = zeros(ComplexF64, length(p.circuit.unknown_names), 4)
        options = HBR._hb_newton_options(1e-10, 1e-8, 80, 40,
            norm(hb_coordinates(p.source) ./ repeat(p.circuit.row_scales, 7), Inf))
        run = HBR._hb_drive!(HBR._hb_engine(p), hb_coordinates(x0); continuation=:auto, options...)
        none = solve_hb(p; initial=x0, reduce=:none)
        @test hb_coordinates(none.state) == run.x
        @test none.iterations == run.iterations
    end

    @testset "Singular and out-of-well states are still rejected" begin
        for (text, pins) in (("Iinput 0 a DC 0\nC1 a 0 1e-12\nC2 b 0 1e-12", [("a", "b")]),  # floating DC gauge
                             ("Iinput 0 a DC 1e-7\nL1 a 0 1e-9", [("a", "0")]),            # junction-inductor loop
                             ("Iinput 0 a DC 1e-7\nL1 a 0 1e-9\nL2 a 0 2e-9\nR1 a b 10", [("b", "0")]))  # inductor loop
            c = hbr_junctions(text; pins)
            p = NonlinearHBProblem(c, 1e9, 3; source_spectra=Dict("iinput" => hbr_spectrum(3, 0, 1e-8)))
            @test HBR._hb_reduction_plan(c) !== nothing
            zero_state = zeros(ComplexF64, length(c.unknown_names), 4)
            for reduce in (:auto, :none), solver in (:direct, :krylov)
                error = try
                    solve_hb(p; initial=zero_state, reduce, solver, continuation=:none,
                        direct_limit=solver === :direct ? 2000 : 0)
                    nothing
                catch err
                    err
                end
                @test error isa NonlinearConvergenceError && error.reason === :singular
            end
        end
        # A converged unstable (|δ₀| > π/2) branch fails the librating-phase check.
        c = hbr_junctions("Iinput 0 a DC 2e-7\nR1 a 0 1000")
        p = NonlinearHBProblem(c, 1e9, 3; source_spectra=Dict("iinput" => hbr_spectrum(3, 2e-7, 1e-9)))
        unstable = zeros(ComplexF64, length(c.unknown_names), 4)
        unstable[findfirst(==("xjj1.phase"), c.unknown_names), 1] = 3.0
        for reduce in (:auto, :none)
            @test_throws ArgumentError solve_hb(p; initial=unstable, reduce, continuation=:none)
        end
    end
end
