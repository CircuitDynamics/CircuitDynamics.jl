using SparseArrays
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

const _NDC_REGISTRY = load_model_catalog()

function _ndc_circuit(lines, diodes; parameters=Dict{String,Any}())
    netlist = parse_netlist(join(lines, "\n"))
    instances = [instantiate_model(_NDC_REGISTRY, "nonlinear.diode", "xd$k";
        parameters, ports=Dict("branch" => d)) for (k, d) in enumerate(diodes)]
    return compile_models(ModelAssembly(_NDC_REGISTRY, netlist; instances))
end
_ndc_chain(V, R, N) = _ndc_circuit(["V1 n0 0 DC $V", "R1 n0 n1 $R"],
    [("n$k", k == N ? "0" : "n$(k + 1)") for k in 1:N])
_ndc_anti(V, R) = _ndc_circuit(["V1 s 0 DC $V", "R1 s a $R"], [("a", "0"), ("0", "a")])
_ndc_bridge(V, RL) = _ndc_circuit(["V1 p 0 DC $V", "RL op on $RL"],
    [("p", "op"), ("0", "op"), ("on", "p"), ("on", "0")])

# Catalog diode: i = Is*(exp(v/(n*Vt)) - 1), Is=1e-12, Vt=0.02585, n=1.
_ndc_vd(i) = 0.02585 * log1p(i / 1e-12)
function _ndc_bisect(g, lo, hi)
    for _ in 1:400
        mid = (lo + hi) / 2
        (g(mid) > 0) == (g(hi) > 0) ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

# Independent check of the unperturbed DC equations and tolerance.
function _ndc_check_true_solution(c, op)
    rhs = sum(c.source_stamps[name] * value for (name, value) in op.sources)
    residual = nonlinear_residual(c, op.state, zeros(length(op.state)), rhs)
    @test op.residual ≈ residual atol = 1e-12
    @test norm(residual ./ c.row_scales, Inf) <= op.tolerance
    @test op.residual_norm <= op.tolerance
end

# Plain Newton fails on these cases only while the evaluator applies no junction
# limiting (baseline `limit_step!`); with SPICE limiting it may legitimately succeed.
function _ndc_limits(c)
    ev = NonlinearEvaluator(c)
    n = length(c.unknown_names)
    evaluate!(ev, zeros(n))
    trial = fill(50.0, n)
    return limit_step!(ev, trial, zeros(n))
end

@testset "Newton and DC robustness" begin
    @testset "update-norm convergence rejects tiny residual with large step" begin
        evaluate = x -> ([1e-12 * (x[1] - 1)], fill(1e-12, 1, 1))
        loose = CircuitDynamics._nl_newton(evaluate, [0.0], ones(1); analysis=:dc)
        @test loose.iterations == 0 && loose.x == [0.0]
        strict = CircuitDynamics._nl_newton(evaluate, [0.0], ones(1); analysis=:dc,
            xtol_abs=[1e-6], xtol_rel=1e-3)
        @test strict.x[1] ≈ 1 atol = 1e-6
        @test strict.iterations >= 1
        @test_throws NonlinearConvergenceError CircuitDynamics._nl_newton(evaluate, [0.0], ones(1);
            analysis=:dc, xtol_abs=[1e-6], maxiter=0)
        @test_throws DimensionMismatch CircuitDynamics._nl_newton(evaluate, [0.0], ones(1);
            analysis=:dc, xtol_abs=[1e-6, 1e-6])
    end

    @testset "limiting hook: limited iterations never converge" begin
        calls = Ref(0)
        limit = (xt, xo) -> begin
            calls[] += 1
            d = xt[1] - xo[1]
            abs(d) <= 1 && return false
            xt[1] = xo[1] + sign(d)
            true
        end
        evaluate = x -> ([x[1] - 5], ones(1, 1))
        unlimited = CircuitDynamics._nl_newton(evaluate, [0.0], ones(1); analysis=:dc, atol=4.5, rtol=0)
        @test unlimited.x == [5.0]
        limited = CircuitDynamics._nl_newton(evaluate, [0.0], ones(1); analysis=:dc, atol=4.5, rtol=0, limit)
        # x=1 already satisfies the loose residual test but came from a limited step.
        @test limited.x == [5.0]
        @test limited.iterations == 5
        @test calls[] == 5
    end

    @testset "limited steps are accepted like SPICE, never as converged" begin
        once = Ref(true)
        limit = (xt, xo) -> begin
            once[] || return false
            once[] = false
            xt[1] = xo[1] - 1   # pushes the iterate away (residual grows)
            true
        end
        result = CircuitDynamics._nl_newton(x -> ([x[1] - 5], ones(1, 1)), [0.0], ones(1);
            analysis=:dc, limit)
        @test result.x == [5.0]
        @test result.iterations == 2
    end

    @testset "modified Newton (jacobian_reuse) and shared linear cache" begin
        evaluate = x -> (x .^ 3 .+ 2x .- [1.0, 2.0, 3.0], Matrix(Diagonal(3x .^ 2 .+ 2)))
        cache = LinearSolveCache()
        full = CircuitDynamics._nl_newton(evaluate, zeros(3), ones(3); analysis=:td,
            atol=1e-13, rtol=0, linear_cache=cache)
        nfull = cache.factorizations
        reuse_cache = LinearSolveCache()
        reused = CircuitDynamics._nl_newton(evaluate, zeros(3), ones(3); analysis=:td,
            atol=1e-13, rtol=0, linear_cache=reuse_cache, jacobian_reuse=true)
        @test reused.x ≈ full.x rtol = 1e-12
        @test reused.residual_norm <= reused.tolerance
        @test reuse_cache.factorizations < nfull
    end

    @testset "zero-allocation in-place _nl_newton!" begin
        n = 200
        b = collect(range(0.5, 2.0; length=n))
        J0 = spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(2.0, n), 1 => fill(-1.0, n - 1))
        function residual!(r, x)
            @inbounds for i in 1:n
                left = i > 1 ? x[i-1] : 0.0
                right = i < n ? x[i+1] : 0.0
                r[i] = 2x[i] - left - right + 0.5x[i]^3 - b[i]
            end
            return r
        end
        function evaluate!(r, J, x)
            residual!(r, x)
            nz = nonzeros(J)
            rv = rowvals(J)
            @inbounds for j in 1:n, p in nzrange(J, j)
                nz[p] = rv[p] == j ? 2 + 1.5x[j]^2 : -1.0
            end
            return nothing
        end
        problem = CircuitDynamics.NewtonProblem(evaluate!, residual!, copy(J0), ones(n);
            limit=(xt, xo) -> false)
        ws = CircuitDynamics.NewtonWorkspace(n)
        cache = LinearSolveCache()
        xtol = fill(1e-12, n)
        run!(x) = CircuitDynamics._nl_newton!(problem, x; analysis=:dc, atol=1e-12, rtol=0,
            xtol_abs=xtol, linear_cache=cache, workspace=ws)
        measure(x, problem, cache, ws, xtol) = @allocated CircuitDynamics._nl_newton!(problem, x;
            analysis=:dc, atol=1e-12, rtol=0, xtol_abs=xtol, linear_cache=cache, workspace=ws)
        x = zeros(n)
        result = run!(x)
        @test result.residual_norm <= 1e-12
        @test result.iterations >= 3
        @test norm(residual!(zeros(n), x), Inf) <= 1e-12
        fill!(x, 0)
        measure(x, problem, cache, ws, xtol)
        fill!(x, 0)
        bytes = measure(x, problem, cache, ws, xtol)
        @test bytes == 0
        @test cache.symbolic_factorizations == 1
        # residual-only trials without Jacobian-capable trials
        p2 = CircuitDynamics.NewtonProblem(evaluate!, nothing, copy(J0), ones(n))
        y = zeros(n)
        r2 = CircuitDynamics._nl_newton!(p2, y; analysis=:dc, atol=1e-12, rtol=0)
        @test y ≈ x rtol = 1e-10
        @test r2.jacobian === p2.jacobian
    end

    @testset "DC on the evaluator: tolerances, metadata, compatibility" begin
        pars = Dict("saturation_current" => 1e-6, "thermal_voltage" => 0.1)
        c = _ndc_circuit(["V1 s 0 DC 0.2", "R1 s a 100"], [("a", "0")]; parameters=pars)
        op = solve_dc(c)
        @test op.strategy == :newton && op.stages == 0
        _ndc_check_true_solution(c, op)
        v = only(node_voltage(op, "a"))
        @test (0.2 - v) / 100 ≈ 1e-6 * expm1(v / 0.1) rtol = 1e-9
        legacy = NonlinearOperatingPoint(c, op.state, op.sources, op.residual,
            op.residual_norm, op.iterations, op.tolerance)
        @test legacy.strategy == :newton && legacy.stages == 0
        # explicit update tolerances and options
        tight = solve_dc(c; xtol_abs=fill(1e-15, length(op.state)), reltol=1e-12)
        @test tight.state ≈ op.state rtol = 1e-9
        @test solve_dc(c; jacobian_reuse=true).state ≈ op.state rtol = 1e-9
        shared = LinearSolveCache()
        solve_dc(c; linear_cache=shared)
        solve_dc(c; linear_cache=shared, sources=Dict("v1" => 0.3))
        @test shared.symbolic_factorizations <= 2
        @test_throws ArgumentError solve_dc(c; homotopy=:bogus)
        @test_throws ArgumentError solve_dc(c; homotopy=[:gmin, :gmin])
        @test_throws ArgumentError solve_dc(c; gmin_start=1e-12, gmin_min=1e-3)
        @test_throws DimensionMismatch solve_dc(c; xtol_abs=[1e-6])
        @test_throws ArgumentError solve_dc(c; maxiter=-1)
        @test_throws NonlinearConvergenceError solve_dc(c; maxiter=0, homotopy=:none)
    end

    @testset "hard DC cases need homotopy" begin
        Vt, Is = 0.02585, 1e-12
        cases = [
            ("10 series diodes, 20 V through 1 ohm", _ndc_chain(20.0, 1.0, 10),
                op -> begin
                    I = _ndc_bisect(i -> 20 - i - 10 * _ndc_vd(i), 0.0, 20.0)
                    @test only(branch_current(op, "r1")) ≈ I rtol = 1e-7
                    @test only(node_voltage(op, "n1")) ≈ 10 * _ndc_vd(I) rtol = 1e-7
                end),
            ("anti-parallel diodes, 5 V through 1 ohm", _ndc_anti(5.0, 1.0),
                op -> begin
                    g(v) = (5 - v) / 1 - (Is * expm1(v / Vt) - Is * expm1(-v / Vt))
                    @test only(node_voltage(op, "a")) ≈ _ndc_bisect(g, 0.0, 5.0) rtol = 1e-9
                end),
            ("diode bridge, 100 V into 10 ohm", _ndc_bridge(100.0, 10.0),
                op -> begin
                    I = _ndc_bisect(i -> 100 - 10i - 2 * _ndc_vd(i), 0.0, 10.0)
                    @test only(branch_current(op, "rl")) ≈ I rtol = 1e-7
                    @test only(node_voltage(op, "op", "on")) ≈ 10I rtol = 1e-7
                end),
        ]
        for (name, c, verify) in cases
            @testset "$name" begin
                if _ndc_limits(c)
                    plain = try
                        solve_dc(c; homotopy=:none)
                    catch e
                        e isa NonlinearConvergenceError || rethrow()
                        nothing
                    end
                    plain === nothing || verify(plain)
                else
                    @test_throws NonlinearConvergenceError solve_dc(c; homotopy=:none)
                end
                op = solve_dc(c)
                @test op.strategy in (:newton, :gmin, :source, :pseudo_transient)
                @test op.strategy != :newton || _ndc_limits(c)
                _ndc_check_true_solution(c, op)
                verify(op)
                println("DC_HOMOTOPY case=\"$name\" strategy=$(op.strategy) stages=$(op.stages)")
            end
        end
    end

    @testset "each homotopy strategy converges on its own" begin
        chain = _ndc_chain(20.0, 1.0, 10)
        I = _ndc_bisect(i -> 20 - i - 10 * _ndc_vd(i), 0.0, 20.0)
        for strategy in (:gmin, :source, :pseudo_transient)
            op = solve_dc(chain; homotopy=strategy)
            @test op.strategy == strategy || _ndc_limits(chain)
            op.strategy == :newton || @test op.stages > 0
            _ndc_check_true_solution(chain, op)
            @test only(branch_current(op, "r1")) ≈ I rtol = 1e-7
        end
        anti = _ndc_anti(30.0, 0.5)
        op = solve_dc(anti; homotopy=[:pseudo_transient, :gmin])
        _ndc_check_true_solution(anti, op)
        @test op.strategy in (:pseudo_transient, :newton)
        bridge = _ndc_bridge(100.0, 10.0)
        op = solve_dc(bridge; homotopy=:source)
        _ndc_check_true_solution(bridge, op)
        @test op.strategy in (:source, :newton)
    end

    @testset "sparse evaluator Jacobians (sparse-core contract)" begin
        c = _ndc_anti(5.0, 1.0)
        n = length(c.unknown_names)
        v = nonlinear_values(c, fill(0.1, n))
        function sparse_evaluator()
            ev = NonlinearEvaluator(c)
            ev.df isa SparseMatrixCSC && return ev
            # Baseline dense evaluator: emulate the sparse core with fixed patterns.
            return NonlinearEvaluator(c, zeros(n), zeros(n), sparse(v.dq), sparse(v.df), 0)
        end
        rhs = c.source_stamps["v1"] * 5.0
        ss = CircuitDynamics._DCSystem(sparse_evaluator(), rhs)
        sd = CircuitDynamics._DCSystem(c, rhs)
        @test ss.jacobian isa SparseMatrixCSC
        x = collect(range(0.1, 0.4; length=n))
        for s in (ss, sd)
            s.gmin, s.inv_tau, s.ptc_capacitance = 1e-3, 1e4, 1e-11
            s.xprev .= 0.05; s.qprev .= 1e-9
            _ = CircuitDynamics._dc_problem(s, c.row_scales)
            evaluate!(s.ev, x)
            CircuitDynamics._dc_fill_jacobian!(s.jacobian, s)
        end
        @test Matrix(ss.jacobian) ≈ Matrix(sd.jacobian) rtol = 1e-14
        rs, rd = zeros(n), zeros(n)
        CircuitDynamics._dc_residual!(rs, ss, x); CircuitDynamics._dc_residual!(rd, sd, x)
        @test rs ≈ rd rtol = 1e-14
        dense = solve_dc(c)
        for strategy in (:gmin, :source, :pseudo_transient)
            cache = LinearSolveCache()
            ev = sparse_evaluator()
            pattern = (copy(ev.df.colptr), copy(ev.df.rowval))
            op = solve_dc(c; homotopy=strategy, evaluator=ev, linear_cache=cache)
            @test (ev.df.colptr, ev.df.rowval) == pattern
            @test cache.sparse
            @test cache.symbolic_factorizations == 1
            @test op.state ≈ dense.state rtol = 1e-8
            _ndc_check_true_solution(c, op)
        end
        @test_throws ArgumentError solve_dc(c; evaluator=NonlinearEvaluator(_ndc_anti(1.0, 1.0)))
    end

    @testset "homotopy failures are typed and list every strategy" begin
        # Floating capacitor/resistor pair: no DC solution exists for its node voltages.
        registry = load_nonlinear_catalog()
        m = instantiate_model(registry, "nonlinear.capacitor", "xc";
            parameters=Dict("capacitance" => 1e-6, "cubic" => 0.0), ports=Dict("branch" => ("a", "b")))
        floating = compile_models(ModelAssembly(registry, parse_netlist("R1 a b 10"); instances=[m]))
        err = try
            solve_dc(floating)
            nothing
        catch e
            e
        end
        @test err isa NonlinearConvergenceError
        @test err.analysis == :dc && err.reason == :homotopy
        for name in ("newton", "gmin", "source", "pseudo_transient")
            @test occursin(name, err.message)
        end
        plain = try
            solve_dc(floating; homotopy=:none)
            nothing
        catch e
            e
        end
        @test plain isa NonlinearConvergenceError && plain.reason == :singular
        # An initial guess that overflows the device stays a typed failure.
        diode = _ndc_circuit(["V1 s 0 DC 0.2", "R1 s a 100"], [("a", "0")])
        @test_throws NonlinearConvergenceError solve_dc(diode; initial=fill(1000.0, 4))
    end

    @testset "DC speed on the diode ladder" begin
        function ladder(N)
            lines = ["V1 n0 0 DC 0.5"]
            for k in 1:N
                push!(lines, "R$k n$(k-1) n$k 10")
                push!(lines, "C$k n$k 0 1e-9")
            end
            return _ndc_circuit(lines, [("n$k", "0") for k in 1:N])
        end
        small = ladder(10)
        solve_dc(small)
        c = ladder(200)
        op = solve_dc(c)
        @test op.strategy == :newton
        _ndc_check_true_solution(c, op)
        if timing_tests_enabled()
            times = [(GC.gc(); @elapsed solve_dc(c)) for _ in 1:3]
            println("DC_LADDER unknowns=$(length(c.unknown_names)) iterations=$(op.iterations) ms=",
                round(1e3 * minimum(times), digits=1))
            # Baseline (dense SVD-checked Newton) took 0.711 s.
            @test minimum(times) < 0.711
        end
    end
end
