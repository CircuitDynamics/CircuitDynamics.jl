using Test
using LinearAlgebra
using CircuitDynamics

# Storage on source-determined nodes (capacitance directly across an ideal
# voltage source): the index-1 rate system is singular, the charge-form TD
# corrector is not. Initialization, stepping (adaptive and fixed) and the
# reported rates must work and agree with independent references.

const SL_REGISTRY = load_model_catalog()
sl_circuit(text, instances) = compile_models(ModelAssembly(SL_REGISTRY, parse_netlist(text); instances))
sl_cap(name, p, n; c=1e-9, cubic=1e-10) = instantiate_model(SL_REGISTRY, "nonlinear.capacitor", name;
    parameters=Dict("capacitance" => c, "cubic" => cubic), ports=Dict("branch" => (p, n)))
sl_diode(name, p, n; c=1e-12) = instantiate_model(SL_REGISTRY, "nonlinear.diode", name;
    parameters=Dict("capacitance" => c), ports=Dict("branch" => (p, n)))
sl_index(c, name) = findfirst(==(name), c.unknown_names)

# PULSE(0 v 1µs 100ns 100ns 2µs 5µs): value and slope away from the corners.
const SL_CORNERS = (1e-6, 1.1e-6, 3.1e-6, 3.2e-6)
sl_pulse(v, t) = t <= 1e-6 ? 0.0 : t <= 1.1e-6 ? v * (t - 1e-6) / 1e-7 : t <= 3.1e-6 ? v :
    t <= 3.2e-6 ? v * (1 - (t - 3.1e-6) / 1e-7) : 0.0
sl_slope(v, t) = 1e-6 < t < 1.1e-6 ? v / 1e-7 : 3.1e-6 < t < 3.2e-6 ? -v / 1e-7 : 0.0
sl_smooth(t, spacing) = all(c -> abs(t - c) > 2.5spacing, SL_CORNERS)

# Central differences of the reported states on interior samples.
sl_fd(r) = (r.state[:, 3:end] .- r.state[:, 1:end-2]) ./ (r.time[3:end] .- r.time[1:end-2])'

@testset "Storage on source-determined nodes (C-V loops)" begin
    rc = sl_circuit("V1 a 0 PULSE(0 1 1e-6 1e-7 1e-7 2e-6 5e-6)\nC1 a 0 1n\nR1 a b 1k", [sl_cap("xc", "b", "0")])
    diode = sl_circuit("V1 a 0 PULSE(0 0.7 1e-6 1e-7 1e-7 2e-6 5e-6)\nR1 a b 1k\nC2 b 0 1n",
        [sl_diode("xd", "a", "0")])
    t = collect(range(0, 5e-6; length=1001))
    spacing = t[2] - t[1]

    @testset "Initialization: state, no fabricated rate" begin
        for c in (rc, diode)
            init = initialize_nonlinear(c)
            @test init.derivative === nothing
            @test all(isfinite, init.state)
        end
        # Only a regular charge-form stepping matrix admits the fallback;
        # index-1 circuits keep their consistent rate.
        @test CircuitDynamics._nl_stepping_regular(NonlinearEvaluator(rc) |> ev -> evaluate!(ev, initialize_nonlinear(rc).state))
        regular = sl_circuit("V1 s 0 DC 1\nR0 s a 10\nC1 a 0 1n\nR1 a b 1k", [sl_cap("xc", "b", "0")])
        @test initialize_nonlinear(regular).derivative isa Vector{Float64}
    end

    @testset "PULSE drive: $(name), adaptive=$adaptive, $method" for (name, c, v, va) in
            (("C across V", rc, 1.0, "a"), ("diode junction C across V", diode, 0.7, "a")),
            (adaptive, method) in ((true, :trapezoidal), (true, :bdf2), (true, :trbdf2),
                                   (true, :backward_euler), (false, :trapezoidal), (false, :bdf2))
        kw = adaptive ? (;) : (; maxstep=5e-10)
        r = solve_transient(c, t; method, adaptive, kw...)
        tight = solve_transient(c, t; method=:trbdf2, reltol=1e-6)
        @test maximum(abs, node_voltage(r, va) .- sl_pulse.(v, t)) <= 1e-9
        smooth = [k for k in eachindex(t) if sl_smooth(t[k], spacing)]
        ia = sl_index(c, "v:$va")
        # The source-determined node's rate equals the source slope (piecewise
        # linear: exact for the interpolating polynomials between restarts).
        @test maximum(abs, r.derivative[ia, smooth] .- sl_slope.(v, t[smooth])) <= 1e-6 * v / 1e-7
        ib = sl_index(c, "v:b")
        scale_b = maximum(abs, tight.state[ib, :])
        # Backward Euler is first order (also its dense output).
        first_order = method == :backward_euler
        @test maximum(abs, r.state[ib, :] .- tight.state[ib, :]) <= (first_order ? 0.05 : 0.02) * scale_b
        # Rates agree with central differences of the reported states.
        fd = sl_fd(r)
        interior = [k for k in 2:length(t)-1 if sl_smooth(t[k], spacing)]
        rate_scale = maximum(abs, r.derivative[ib, interior])
        @test maximum(abs, r.derivative[ib, interior] .- fd[ib, interior .- 1]) <=
            (first_order ? 0.15 : 0.02) * rate_scale
        @test all(isfinite, r.derivative) && all(isfinite, r.energy_balance)
        if name == "C across V"
            # Capacitor current from the reported rate: C dV/dt.
            @test maximum(abs, r.currents["c1"][smooth] .- 1e-9 .* sl_slope.(v, t[smooth])) <= 1e-9
        end
    end

    @testset "Nonlinear capacitor across a sine source" begin
        c = sl_circuit("V1 a 0 DC 0.5\nR1 a b 1k", [sl_cap("xc", "a", "0"), sl_cap("xc2", "b", "0")])
        drive = Dict("v1" => SinusoidalSource(0.2, 1e6; offset=0.5))
        ts = collect(range(0, 5e-6; length=401))
        reference = solve_transient(c, ts; waveforms=drive, adaptive=false, maxstep=1e-11, method=:bdf2)
        exact_rate = [-0.2 * 2pi * 1e6 * sin(2pi * 1e6 * τ) for τ in ts]   # 0.5 + 0.2cos(ωt)
        ia, iv = sl_index(c, "v:a"), sl_index(c, "i:v1")
        for method in (:trapezoidal, :bdf2, :trbdf2)
            r = solve_transient(c, ts; waveforms=drive, method)
            println("SOURCE_LOOP_SINE method=$method steps=$(r.steps) " *
                "rate_err_va=$(maximum(abs, r.derivative[ia, :] .- exact_rate) / maximum(abs, exact_rate)) " *
                "state_err_iv=$(maximum(abs, r.state[iv, :] .- reference.state[iv, :]) / maximum(abs, reference.state[iv, :]))")
            @test maximum(abs, r.derivative[ia, :] .- exact_rate) <= 0.05maximum(abs, exact_rate)
            # The source current (C dV/dt through the nonlinear capacitor) is
            # under local-error control like any other current.
            @test maximum(abs, r.state[iv, :] .- reference.state[iv, :]) <= 0.03maximum(abs, reference.state[iv, :])
            if method != :trapezoidal   # trapezoidal source currents ring by one step
                fd = sl_fd(r)
                @test maximum(abs, r.derivative[iv, 2:end-1] .- fd[iv, :]) <= 0.15maximum(abs, fd[iv, :])
            end
        end
        # save_steps, forced output steps and threaded samples use the same rates.
        r = solve_transient(c, ts; waveforms=drive, method=:bdf2)
        saved = solve_transient(c, ts; waveforms=drive, method=:bdf2, save_steps=true)
        @test size(saved.derivative) == size(saved.state) && all(isfinite, saved.derivative)
        on_outputs = [findfirst(==(τ), saved.time) for τ in ts]
        @test saved.state[:, on_outputs] == r.state
        @test saved.derivative[:, on_outputs] == r.derivative
        @test solve_transient(c, ts; waveforms=drive, threaded=true).derivative ==
            solve_transient(c, ts; waveforms=drive, threaded=false).derivative
        forced = solve_transient(c, ts; waveforms=drive, force_output_steps=true)
        @test maximum(abs, forced.derivative[ia, :] .- exact_rate) <= 0.05maximum(abs, exact_rate)
    end

    # Ring-oscillator stand-in: ideal supply, nonlinear (voltage-dependent)
    # capacitances from the supply and between internal nodes forming loops
    # through the source (like MOS junction/overlap capacitances), a diode with
    # junction capacitance and resistive stages.
    ring = sl_circuit("VDD vdd 0 DC 1.8\nR1 vdd n1 1k\nR2 n1 n2 1k\nR3 n2 0 1k",
        [sl_cap("xc0", "vdd", "0"; c=1e-12, cubic=1e-13), sl_cap("xc1", "vdd", "n1"; c=1e-12, cubic=1e-13),
         sl_cap("xc2", "n1", "n2"; c=1e-12, cubic=1e-13), sl_diode("xd", "n2", "0")])
    tr = collect(range(0, 1e-8; length=201))
    iv(c, node) = sl_index(c, "v:$node")

    @testset "DC-op initialization with a state-dependent storage loop" begin
        init = initialize_nonlinear(ring)
        @test init.derivative === nothing
        op = solve_dc(ring)
        @test init.state ≈ op.state
        r = solve_transient(ring, tr)
        # Constant supply: the DC point is an equilibrium.
        @test maximum(abs, r.state .- op.state) <= 1e-9
        @test maximum(abs, r.derivative) <= 1e-3
    end

    @testset "SPICE .ic semantics: held node voltages, rest from DC" begin
        ic = Dict("v(n1)" => 1.8, "v(n2)" => 0.0)
        init = initialize_nonlinear(ring; initial=ic)
        x = init.state
        @test x[iv(ring, "n1")] ≈ 1.8 atol=1e-9
        @test abs(x[iv(ring, "n2")]) <= 1e-9
        @test x[iv(ring, "vdd")] ≈ 1.8 atol=1e-12
        # True constraints: the static residual is balanced by storage derivatives.
        ev = NonlinearEvaluator(ring); evaluate!(ev, x)
        _, rhs, _ = CircuitDynamics._nl_inputs(ring, CircuitDynamics._nl_laws(ring, Dict()), 0.0)
        @test CircuitDynamics._nl_range_residual(ev, rhs, ring.row_scales) <= 1e-6
        # Same holds through MNA unknown names; the supply hold is redundant.
        # (Currents of capacitor loops through the supply are not determined
        # by the state at t0, only node voltages/storage are compared.)
        same = initialize_nonlinear(ring; initial=Dict("v:n1" => 1.8, "v:n2" => 0.0, "v(vdd)" => 1.8))
        nodes = [iv(ring, n) for n in ("vdd", "n1", "n2")]
        @test same.state[nodes] ≈ x[nodes] atol=1e-12
        # Later samples depend on the initial charges (backward-Euler start),
        # the t0 loop currents only influence step selection.
        a1 = solve_transient(ring, tr; initial=ic)
        a2 = solve_transient(ring, tr; initial=Dict("v:n1" => 1.8, "v:n2" => 0.0, "v(vdd)" => 1.8))
        println("SOURCE_LOOP_IC_REDUNDANT_HOLD max_node_diff=$(maximum(abs, a1.state[nodes, :] .- a2.state[nodes, :]))")
        @test maximum(abs, a1.state[nodes, :] .- a2.state[nodes, :]) <= 2e-3
        for method in (:trapezoidal, :trbdf2), adaptive in (true, false)
            r = solve_transient(ring, tr; initial=ic, method, adaptive, (adaptive ? (;) : (; maxstep=2.5e-11))...)
            @test node_voltage(r, "n1")[1] ≈ 1.8 atol=1e-9
            @test node_voltage(r, "vdd") ≈ fill(1.8, length(tr)) atol=1e-9
            # Relaxes to the DC operating point.
            @test node_voltage(r, "n2")[end] ≈ node_voltage(solve_dc(ring), "n2") atol=1e-3
            fd = sl_fd(r)
            for node in ("n1", "n2")
                k = iv(ring, node)
                d = r.derivative[k, 2:end-1]
                @test maximum(abs, d .- fd[k, :]) <= 0.05maximum(abs, d)
            end
        end
        # A value contradicting the ideal supply cannot be held.
        @test_throws NonlinearConvergenceError initialize_nonlinear(ring; initial=Dict("v(vdd)" => 1.0))
        @test_throws NonlinearConvergenceError initialize_nonlinear(ring; initial=Dict("xc0.voltage" => 1.0))
        @test_throws ArgumentError initialize_nonlinear(ring; initial=Dict("v(nowhere)" => 1.0))
        @test_throws ArgumentError initialize_nonlinear(ring; initial=Dict())
    end

    @testset "Explicit storage dictionaries on source-determined storage" begin
        # Complete storage dictionary (KVL-consistent around the supply loop).
        full = Dict("xc0.voltage" => 1.8, "xc1.voltage" => 0.3, "xc2.voltage" => 1.0, "xd.voltage" => 0.5)
        init = initialize_nonlinear(ring; initial=full)
        x = init.state
        @test x[iv(ring, "n1")] ≈ 1.5 atol=1e-9
        @test x[iv(ring, "n2")] ≈ 0.5 atol=1e-9
        # Partial storage dictionary: equals the complete one with the DC-derived rest.
        partial = initialize_nonlinear(ring; initial=Dict("xc1.voltage" => 0.3, "xd.voltage" => 0.5))
        nodes = [iv(ring, n) for n in ("vdd", "n1", "n2")]
        @test partial.state[nodes] ≈ x[nodes] atol=1e-9
        r = solve_transient(ring, tr; initial=full)
        @test node_voltage(r, "n1")[1] ≈ 1.5 atol=1e-9
        @test all(isfinite, r.derivative)
        # C directly across the PULSE source (linear C): complete dictionary.
        init_rc = initialize_nonlinear(rc; initial=Dict("c1" => 0.0, "xc.voltage" => 0.2))
        @test init_rc.derivative === nothing
        @test init_rc.state[sl_index(rc, "v:b")] ≈ 0.2 atol=1e-12
        @test_throws NonlinearConvergenceError initialize_nonlinear(rc; initial=Dict("c1" => 0.5, "xc.voltage" => 0.2))
        r = solve_transient(rc, t; initial=Dict("xc.voltage" => 0.2))
        @test node_voltage(r, "b")[1] ≈ 0.2 atol=1e-12
        @test maximum(abs, node_voltage(r, "a") .- sl_pulse.(1.0, t)) <= 1e-9
    end

    @testset "Index-1 circuits: partial holds agree with the exact storage path" begin
        c = sl_circuit("V1 s 0 DC 1\nR0 s a 100\nC1 a 0 1n\nR1 a b 1k", [sl_cap("xc", "b", "0")])
        partial = initialize_nonlinear(c; initial=Dict("c1" => 0.25))
        vb = partial.state[sl_index(c, "v:b")]
        exact = initialize_nonlinear(c; initial=Dict("c1" => 0.25, "xc.voltage" => vb))
        @test partial.state ≈ exact.state atol=1e-12
        @test partial.derivative ≈ exact.derivative rtol=1e-9
        @test partial.state[sl_index(c, "v:a")] ≈ 0.25 atol=1e-12
    end
end
