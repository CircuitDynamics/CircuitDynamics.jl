using SparseArrays

function at_circuit(text, models)
    registry = load_nonlinear_catalog()
    instances = [instantiate_model(registry, id, name; parameters, ports=Dict("branch"=>ports))
                 for (id, name, ports, parameters) in models]
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances))
end
const AT_LINEAR_CAP = Dict("capacitance"=>1e-6, "cubic"=>0.0)
at_maxerr(a, b) = maximum(abs, a .- b)
at_hit(points, t) = all(p -> any(s -> abs(s-p) <= 8eps(max(abs(p), 1e-30)), t), points)

@testset "Adaptive nonlinear transient" begin
    @testset "Source laws: PWL, EXP, SFFM, PULSE rate, callables" begin
        pwl = PWLSource([1e-3, 2e-3, 4e-3], [0.0, 1.0, -1.0])
        @test pwl(0.0) == 0.0 && pwl(1.5e-3) ≈ 0.5 && pwl(3e-3) ≈ 0.0 && pwl(9e-3) == -1.0
        @test CircuitDynamics._model_source_rate(pwl, 1.5e-3) ≈ 1000 && CircuitDynamics._model_source_rate(pwl, 3e-3) ≈ -1000
        @test CircuitDynamics._model_source_rate(pwl, 5e-3) == 0 && CircuitDynamics._model_source_rate(pwl, 0.0) == 0
        @test source_breakpoints(pwl, 0, 1) == [1e-3, 2e-3, 4e-3]
        tri = PWLSource([0, 1e-3, 2e-3], [0, 1, 0]; repeat=true)
        @test tri(2.5e-3) ≈ 0.5 && tri(3.5e-3) ≈ 0.5
        @test tri(4e-3) ≈ 0 atol=1e-12
        @test source_breakpoints(tri, 0, 4e-3) ≈ [0, 1e-3, 2e-3, 3e-3, 4e-3]
        @test_throws ArgumentError PWLSource([0, 1], [0, 1]; repeat=true)
        @test_throws ArgumentError PWLSource([0, 0], [0, 1])
        @test_throws ArgumentError PWLSource([0], [0])
        ex = ExpSource(0.1, 1.0, 1e-3, 2e-4, 3e-3, 5e-4)
        closed(t) = t < 1e-3 ? 0.1 : t < 3e-3 ? 0.1+0.9*(1-exp(-(t-1e-3)/2e-4)) :
            0.1+0.9*(1-exp(-(t-1e-3)/2e-4))-0.9*(1-exp(-(t-3e-3)/5e-4))
        for t in (0.0, 1.2e-3, 2.9e-3, 3.4e-3, 8e-3)
            @test ex(t) ≈ closed(t) atol=1e-14
            δ = 1e-9
            t > 0 && t ∉ (1e-3, 3e-3) &&
                @test CircuitDynamics._model_source_rate(ex, t) ≈ (ex(t+δ)-ex(t-δ))/2δ rtol=1e-5
        end
        @test source_breakpoints(ex, 0, 2e-3) == [1e-3]
        @test_throws ArgumentError ExpSource(0, 1, 2e-3, 1e-4, 1e-3, 1e-4)
        fm = SFFMSource(0.5, 0.2, 1e6, 2.0, 1e4)
        for t in (0.0, 3.3e-7, 2.1e-5)
            @test fm(t) ≈ 0.5+0.2*sin(2π*1e6*t+2*sin(2π*1e4*t))
            δ = 1e-13
            @test CircuitDynamics._model_source_rate(fm, t+1e-9) ≈ (fm(t+1e-9+δ)-fm(t+1e-9-δ))/2δ rtol=1e-4
        end
        @test isempty(source_breakpoints(fm, 0, 1))
        pulse = PulseSource(0, 2, 1e-3, 1e-4, 2e-4, 5e-4, 2e-3)
        @test CircuitDynamics._model_source_rate(pulse, 0.5e-3) == 0
        @test CircuitDynamics._model_source_rate(pulse, 1e-3) ≈ 2/1e-4
        @test CircuitDynamics._model_source_rate(pulse, 1.7e-3) ≈ -2/2e-4
        @test CircuitDynamics._model_source_rate(t -> sin(3t), 0.2) ≈ 3cos(0.6)
        float_only(t::Float64) = t^2
        @test CircuitDynamics._model_source_rate(float_only, 0.5) ≈ 1.0 rtol=1e-6
        @test_throws ArgumentError CircuitDynamics._model_source_rate(t -> NaN*t, 0.5)
    end

    rc = at_circuit("V1 s 0 DC 1\nR1 s a 1000", [("nonlinear.capacitor", "xmodel", ("a", "0"), AT_LINEAR_CAP)])
    rc_initial = Dict("xmodel.voltage"=>0.0)

    @testset "RC and RLC against closed forms" begin
        t = collect(range(0, 5e-3; length=1001))
        exact = 1 .- exp.(-t/1e-3)
        legacy = solve_transient(rc, t; initial=rc_initial, adaptive=false)
        @test legacy.steps >= 1000 && !legacy.adaptive && legacy.energy_tracking
        for (method, bound) in ((:trapezoidal, 1e-3), (:bdf2, 1e-3), (:trbdf2, 1e-3), (:backward_euler, 5e-3))
            r = solve_transient(rc, t; initial=rc_initial, method, reltol=1e-4, trtol=1)
            err = at_maxerr(node_voltage(r, "a"), exact)
            println("ADAPTIVE_RC_STEP method=$method err=$err steps=$(r.steps) rejected=$(r.rejected_steps)")
            @test err < bound
            @test r.adaptive && r.method == method && r.accepted_steps == r.steps
            @test r.rejected_steps == r.refinements && r.newton_iterations >= r.steps
            method == :backward_euler || @test r.steps < legacy.steps/8
        end
        # Default SPICE tolerances (reltol=1e-3, trtol=7): error within trtol*reltol.
        r = solve_transient(rc, t; initial=rc_initial)
        @test at_maxerr(node_voltage(r, "a"), exact) < 7e-3
        @test r.steps < 100

        # Sinusoidal RC from rest.
        f, τ = 1000.0, 1e-3
        ω = 2π*f
        ts = collect(range(0, 3e-3; length=301))
        k = 1/(1+(ω*τ)^2)
        sine = k*(cos.(ω*ts) .+ ω*τ*sin.(ω*ts)) .- k*exp.(-ts/τ)
        for method in (:trapezoidal, :bdf2, :trbdf2)
            r = solve_transient(rc, ts; initial=rc_initial, method, reltol=1e-4, trtol=1,
                waveforms=Dict("v1"=>SinusoidalSource(1.0, f)))
            @test at_maxerr(node_voltage(r, "a"), sine) < 1e-3
        end

        # Underdamped series RLC step (≈ five decaying periods).
        rlc = at_circuit("V1 s 0 DC 1\nR1 s m 10\nL1 m a 1m",
            [("nonlinear.capacitor", "xmodel", ("a", "0"), AT_LINEAR_CAP)])
        α, ω0 = 10/(2e-3), 1/sqrt(1e-3*1e-6)
        ωd = sqrt(ω0^2-α^2)
        tr = collect(range(0, 1e-3; length=201))
        ringing = 1 .- exp.(-α*tr).*(cos.(ωd*tr) .+ α/ωd*sin.(ωd*tr))
        init = Dict("xmodel.voltage"=>0.0, "l1"=>0.0)
        fixed = solve_transient(rlc, tr; initial=init, adaptive=false, maxstep=5e-7)
        for method in (:trapezoidal, :bdf2, :trbdf2)
            r = solve_transient(rlc, tr; initial=init, method, reltol=1e-5, trtol=1)
            err = at_maxerr(node_voltage(r, "a"), ringing)
            println("ADAPTIVE_RLC method=$method err=$err steps=$(r.steps)")
            @test err < 2e-3
            @test r.steps < fixed.steps/3
        end
        @test at_maxerr(branch_current(solve_transient(rlc, tr; initial=init, reltol=1e-5, trtol=1), "l1"),
            1e-6 .* (ω0^2/ωd) .* exp.(-α*tr) .* sin.(ωd*tr)) < 1e-4
    end

    @testset "Convergence order" begin
        # Per-step error control: global error ∝ tol^(p/(p+1)), so tightening
        # reltol 8x (order 2) or 4x (order 1) should cut the error about 4x / 2x.
        f = 1000.0
        ts = collect(range(0, 3e-3; length=301))
        law = Dict("v1"=>SinusoidalSource(1.0, f))
        ω, τ = 2π*f, 1e-3
        k = 1/(1+(ω*τ)^2)
        sine = k*(cos.(ω*ts) .+ ω*τ*sin.(ω*ts)) .- k*exp.(-ts/τ)
        err(method, reltol) = at_maxerr(node_voltage(solve_transient(rc, ts; initial=rc_initial,
            waveforms=law, method, reltol, trtol=1), "a"), sine)
        for method in (:trapezoidal, :bdf2, :trbdf2)
            ratio = err(method, 1e-4)/err(method, 1.25e-5)
            println("ADAPTIVE_ORDER method=$method ratio=$ratio")
            @test 2.5 < ratio < 7
        end
        ratio = err(:backward_euler, 1e-4)/err(:backward_euler, 2.5e-5)
        println("ADAPTIVE_ORDER method=backward_euler ratio=$ratio")
        @test 1.4 < ratio < 3
        # Fixed-step (legacy) halving shows the formal orders directly.
        fixed(method, h) = at_maxerr(node_voltage(solve_transient(rc, ts; initial=rc_initial,
            waveforms=law, method, adaptive=false, maxstep=h), "a"), sine)
        for method in (:trapezoidal, :bdf2, :trbdf2)
            ratio = fixed(method, 1e-5)/fixed(method, 5e-6)
            @test 3.3 < ratio < 4.7
        end
        ratio = fixed(:backward_euler, 1e-5)/fixed(:backward_euler, 5e-6)
        @test 1.7 < ratio < 2.3
    end

    @testset "Stiff parasitic: no ringing" begin
        stiff = at_circuit("V1 s 0 PULSE(0 1 1e-4 1e-5 1e-5 1e-3 3e-3)\nR1 s a 1000\nR2 a b 1\nCp b 0 1p",
            [("nonlinear.capacitor", "xmodel", ("a", "0"), AT_LINEAR_CAP)])
        init = Dict("xmodel.voltage"=>0.0, "cp"=>0.0)
        t = collect(range(0, 3e-3; length=301))
        reference = solve_transient(stiff, t; initial=init, adaptive=false, method=:trbdf2, maxstep=1e-6)
        for method in (:trapezoidal, :bdf2, :trbdf2)
            steps = solve_transient(stiff, t; initial=init, method, save_steps=true)
            # At every accepted step the 1 ps mode must sit at its quasi-static
            # value |vb-va| ≈ R2*Cp*|dva/dt| ≲ 1e-7 V: no step-to-step ringing.
            @test maximum(abs, node_voltage(steps, "b") .- node_voltage(steps, "a")) < 1e-8
            @test steps.steps < 200
            r = solve_transient(stiff, t; initial=init, method)
            @test at_maxerr(node_voltage(r, "a"), node_voltage(reference, "a")) < 7e-3
        end
    end

    @testset "Diode rectifier: PULSE, PWL and EXP drives vs fixed-step reference" begin
        rectifier(src) = at_circuit("V1 s 0 $src\nRs s d 10\nRl a 0 1k\nCl a 0 1u",
            [("nonlinear.diode", "xd", ("d", "a"), Dict())])
        t = collect(range(0, 2e-3; length=201))
        pulse = rectifier("PULSE(0 1 0 1e-4 1e-4 4e-4 1e-3)")   # netlist PULSE is accepted
        drives = [
            ("pulse", pulse, Dict()),
            ("pwl", rectifier("DC 0"), Dict("v1"=>PWLSource([0, 2e-4, 5e-4, 8e-4, 1e-3], [0, 1, 1, -0.5, 0]; repeat=true))),
            ("exp", rectifier("DC 0"), Dict("v1"=>ExpSource(0, 1, 1e-4, 1e-4, 1e-3, 2e-4))),
            ("callable", rectifier("DC 0"), Dict("v1"=>t -> 0.8*sin(2π*1e3*t)^2)),
        ]
        for (name, c, waveforms) in drives
            reference = solve_transient(c, t; waveforms, adaptive=false, maxstep=2e-7)
            default = solve_transient(c, t; waveforms)
            tight = solve_transient(c, t; waveforms, reltol=1e-5, trtol=1)
            e1 = at_maxerr(node_voltage(default, "a"), node_voltage(reference, "a"))
            e2 = at_maxerr(node_voltage(tight, "a"), node_voltage(reference, "a"))
            println("ADAPTIVE_RECTIFIER drive=$name default_err=$e1 steps=$(default.steps) ",
                "tight_err=$e2 steps=$(tight.steps) reference_steps=$(reference.steps)")
            @test e1 < 1.4e-2
            @test e2 < 1e-4
            @test tight.steps < reference.steps/10
            for k in (1, 201)   # samples on accepted steps are converged MNA states
                rhs = c.source_stamps["v1"]*default.sources["v1"][k]
                @test norm(nonlinear_residual(c, default.state[:, k], default.derivative[:, k], rhs) ./
                    c.row_scales, Inf) < 1e-6
            end
        end
    end

    @testset "Full-wave diode bridge with junction capacitance (round-off floor)" begin
        # Large load charge at tiny steps makes a*q and the history term cancel
        # far above the residual Newton can resolve; adaptive TD must still converge.
        text = "V1 a 0 DC 0\nRs a x 1\nRl p m 1k\nCl p m 1e-7\nRp p 0 1meg\nRm m 0 1meg"
        diode = Dict("saturation_current"=>1e-14, "thermal_voltage"=>0.02585,
            "capacitance"=>1e-12, "transit_time"=>0.0)
        c = at_circuit(text, [("nonlinear.diode", "xa", ("x", "p"), diode),
            ("nonlinear.diode", "xb", ("0", "p"), diode), ("nonlinear.diode", "xc", ("m", "x"), diode),
            ("nonlinear.diode", "xd", ("m", "0"), diode)])
        t = collect(range(0, 2e-5; length=101))
        waveforms = Dict("v1"=>SinusoidalSource(5.0, 1e5))
        reference = solve_transient(c, t; waveforms, adaptive=false, maxstep=2e-9)
        load(r) = node_voltage(r, "p") .- node_voltage(r, "m")
        for method in (:trapezoidal, :bdf2, :trbdf2, :backward_euler)
            result = solve_transient(c, t; waveforms, method)
            tight = solve_transient(c, t; waveforms, method, reltol=1e-5, trtol=1)
            e1, e2 = at_maxerr(load(result), load(reference)), at_maxerr(load(tight), load(reference))
            println("ADAPTIVE_BRIDGE method=$method default_err=$e1 steps=$(result.steps) tight_err=$e2")
            @test e1 < 0.05
            @test e2 < 2e-3
            @test result.steps < reference.steps/10
        end
    end

    @testset "Breakpoints, save_steps and forced outputs" begin
        law = PulseSource(0, 1, 2e-4, 1e-5, 3e-5, 2e-4, 1e-3)
        t = collect(range(0, 2e-3; length=11))
        corners = source_breakpoints(law, 0, 2e-3)
        r = solve_transient(rc, t; initial=rc_initial, waveforms=Dict("v1"=>law), save_steps=true,
            breakpoints=[1.234e-3])
        @test at_hit(corners, r.step_times) && at_hit([1.234e-3], r.step_times)
        @test issorted(r.time) && at_hit(t, r.time) && at_hit(r.step_times, r.time)
        @test length(r.time) == length(unique(r.time)) && size(r.state, 2) == length(r.time)
        @test r.step_times[1] == 0 && r.step_times[end] == t[end] && length(r.step_times) == r.steps+1
        plain = solve_transient(rc, t; initial=rc_initial, waveforms=Dict("v1"=>law))
        @test plain.time == t && isempty(plain.step_times)
        @test node_voltage(plain, "a") ≈ [node_voltage(r, "a")[findfirst(s->abs(s-τ)<=8eps(max(τ,1e-30)), r.time)] for τ in t] atol=5e-3
        forced = solve_transient(rc, t; initial=rc_initial, waveforms=Dict("v1"=>law),
            force_output_steps=true, save_steps=true)
        @test at_hit(t, forced.step_times) && at_hit(corners, forced.step_times)
        @test at_hit(t, forced.time)
        # Every step strictly inside a pulse edge: the 10 µs rise is resolved.
        @test count(s -> 2e-4 < s < 2.1e-4, r.step_times) >= 2
        @test_throws ArgumentError solve_transient(rc, t; initial=rc_initial, breakpoints=[5e-3])
        @test_throws ArgumentError solve_transient(rc, t; initial=rc_initial, method=:gear6)
        @test_throws ArgumentError solve_transient(rc, t; initial=rc_initial, waveforms=Dict("v1"=>true))
        @test_throws ArgumentError solve_transient(rc, t; initial=rc_initial, waveforms=Dict("v1"=>"PULSE"))
        @test_throws ArgumentError solve_transient(rc, t; initial=rc_initial, reltol=0)
        @test_throws NonlinearConvergenceError solve_transient(rc, t; initial=rc_initial,
            waveforms=Dict("v1"=>law), maxsteps=3)
    end

    @testset "Charge conservation on a floating nonlinear-capacitor node" begin
        C2, Cn, cubic = 1e-6, 1e-6, 2e-5
        c = at_circuit("V1 s 0 PULSE(0 1 1e-4 5e-5 5e-5 3e-4 1e-3)\nR1 s a 100\nC2 b 0 1u",
            [("nonlinear.capacitor", "xmodel", ("a", "b"), Dict("capacitance"=>Cn, "cubic"=>cubic))])
        t = collect(range(0, 2e-3; length=81))
        for method in (:trapezoidal, :bdf2, :trbdf2)
            r = solve_transient(c, t; initial=Dict("xmodel.voltage"=>0.0, "c2"=>0.0), method,
                force_output_steps=true)
            va, vb = node_voltage(r, "a"), node_voltage(r, "b")
            v = va .- vb
            charge = C2 .* vb .- (Cn .* v .+ cubic .* v.^3 ./ 3)
            # Discrete charge balance is exact for the stored charges; the
            # reported states differ only by O(|δ|²) Newton curvature terms.
            println("ADAPTIVE_CHARGE method=$method max_charge=$(maximum(abs, charge)) swing=$(C2*maximum(abs, vb))")
            @test maximum(abs, charge) < 2e-12
            @test maximum(abs, vb) > 0.1
        end
    end

    @testset "Nonlinear capacitor and RCSJ against harmonic balance" begin
        c = at_circuit("V1 s 0 DC 0.1\nR1 s a 100",
            [("nonlinear.capacitor", "xmodel", ("a", "0"), Dict("capacitance"=>1e-6, "cubic"=>2e-5))])
        op = solve_dc(c)
        f = 1000.0
        hb = solve_hb(NonlinearHBProblem(c, f, 17; source_spectra=Dict("v1"=>vcat([0.1, 0.15], zeros(16))));
            operating_point=op)
        times = collect(range(0, 10/f; length=1601))
        td = solve_transient(c, times; waveforms=Dict("v1"=>SinusoidalSource(0.3, f; offset=0.1)),
            reltol=1e-6, trtol=1)
        err = norm(node_voltage(td, "a")[end-159:end]-hb_waveform(hb, times[end-159:end])[2, :], Inf)
        println("ADAPTIVE_NLCAP_HB err=$err steps=$(td.steps)")
        @test err < 2e-5
        @test td.steps < 6400/2   # fixed-step reference in nonlinear_models.jl uses 6400

        jj = at_circuit("I1 0 a DC 0.3u", [("nonlinear.josephson_rcsj", "xmodel", ("a", "0"), Dict())])
        jop = solve_dc(jj)
        fj, amplitude = 3e9, 0.18e-6
        jhb = solve_hb(NonlinearHBProblem(jj, fj, 11; source_spectra=Dict("i1"=>vcat([0.3e-6, amplitude/2], zeros(10))));
            operating_point=jop)
        jt = collect(range(0, 60/fj; length=9601))
        jtd = solve_transient(jj, jt; waveforms=Dict("i1"=>SinusoidalSource(amplitude, fj; offset=0.3e-6)),
            reltol=1e-7, trtol=1, vntol=1e-12)   # µV junction: SPICE vntol=1µV would dominate
        periodic = hb_waveform(jhb, jt[end-159:end])
        perr = norm(model_state(jtd, "xmodel.phase")[end-159:end]-periodic[3, :], Inf)
        println("ADAPTIVE_RCSJ_HB phase_err=$perr steps=$(jtd.steps)")
        @test perr < 3e-5
        @test jtd.steps < 60*1280/2   # fixed-step reference uses 1280 steps per period
        phi = REDUCED_FLUX_QUANTUM
        for k in (1, 4000, 9601)
            @test abs(jtd.derivative[3, k]*phi-jtd.state[1, k]) < 1e-15
        end
    end

    @testset "Sparse corrector: one symbolic analysis, dense/sparse agreement" begin
        lines = ["V1 n0 0 DC 0.5"]
        for k in 1:12
            push!(lines, "R$k n$(k-1) n$k 10", "C$k n$k 0 1e-9")
        end
        diodes = [("nonlinear.diode", "xd$k", ("n$k", "0"), Dict()) for k in 1:12]
        ladder = at_circuit(join(lines, "\n"), diodes)
        t = collect(range(0, 2e-8; length=21))
        law = Dict("v1"=>SinusoidalSource(0.2, 1e8; offset=0.5))
        sparse_run = solve_transient(ladder, t; waveforms=law, sparse_jacobian=true, adaptive=false, maxstep=2e-10)
        dense_run = solve_transient(ladder, t; waveforms=law, sparse_jacobian=false, adaptive=false, maxstep=2e-10)
        @test sparse_run.state ≈ dense_run.state rtol=1e-9 atol=1e-12
        a1 = solve_transient(ladder, t; waveforms=law, sparse_jacobian=true)
        a2 = solve_transient(ladder, t; waveforms=law, sparse_jacobian=false)
        @test a1.state ≈ a2.state rtol=1e-6 atol=1e-6
        # Reference accuracy of the default adaptive run on this nonlinear ladder.
        @test at_maxerr(a1.state[1:13, :], sparse_run.state[1:13, :]) < 5e-3
        # The corrector keeps one sparsity pattern, i.e. one symbolic analysis.
        ev = NonlinearEvaluator(ladder)
        n = length(ladder.unknown_names)
        w = CircuitDynamics._TDCorrector(ladder, ev; sparse_jacobian=true, xtol_abs=fill(1e-6, n),
            rtol_abs=fill(1e-12, n), xtol_rel=1e-3, spice=true, maxiter=10, max_backtracks=8)
        @test w.J isa SparseMatrixCSC && nnz(w.J) < n^2/4
        for (scale, x) in ((1e9, a1.state[:, 3]), (3e9, a1.state[:, 9]), (2e8, a1.state[:, 21]))
            evaluate!(ev, x)
            factorize!(w.cache, CircuitDynamics._td_jacobian!(w, scale))
            J = scale .* Matrix(ev.dq) .+ Matrix(ev.df)
            b = J*ones(n)
            @test solve!(w.cache, b) ≈ ones(n) rtol=1e-8
        end
        @test w.cache.symbolic_factorizations == 1 && w.cache.factorizations == 3
        # Fewer steps than the fixed-step default (one step per output spacing would be 20).
        fine = solve_transient(ladder, collect(range(0, 2e-8; length=201)); waveforms=law)
        legacy = solve_transient(ladder, collect(range(0, 2e-8; length=201)); waveforms=law, adaptive=false)
        @test fine.steps < legacy.steps/2
        @test at_maxerr(fine.state[1:13, 1:10:end], sparse_run.state[1:13, :]) < 5e-3
    end

    @testset "Energy bookkeeping" begin
        t = collect(range(0, 5e-3; length=51))
        tracked = solve_transient(rc, t; initial=rc_initial, energy=true, reltol=1e-5, trtol=1)
        coarse = solve_transient(rc, t; initial=rc_initial)
        @test tracked.energy_tracking && !coarse.energy_tracking
        @test tracked.stored_energy ≈ 1e-6 .* node_voltage(tracked, "a").^2 ./ 2
        @test maximum(abs, tracked.energy_balance) < 1e-3*maximum(tracked.stored_energy)
        @test all(isfinite, coarse.energy_balance) && coarse.energy_balance[1] == 0
        @test maximum(abs, coarse.energy_balance) < 0.05*maximum(coarse.stored_energy)
        @test tracked.currents["r1"] ≈ -tracked.currents["v1"] rtol=1e-6 atol=1e-12
    end
end
