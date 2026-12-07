using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
end

tdp_maxerr(a, b) = maximum(abs, a .- b)

@testset "TD performance paths keep accuracy" begin
    S = ScalingCircuits
    ladder = S.compile_scaling(S.diode_ladder(60))
    mesh = S.compile_scaling(S.diode_mesh(8))
    capacitor = S.compile_scaling(S.nonlinear_capacitor_ladder(40))

    @testset "jacobian_reuse matches full Newton within tolerance" begin
        for (c, sc, T) in ((ladder, S.diode_ladder(60), 1e-7), (mesh, S.diode_mesh(8), 2e-8),
                           (capacitor, S.nonlinear_capacitor_ladder(40), 2e-7))
            times = collect(range(0, T; length=41))
            drive = S.stimulus(sc)
            tight = solve_transient(c, times; waveforms=drive, reltol=1e-6, jacobian_reuse=:never)
            full = solve_transient(c, times; waveforms=drive, jacobian_reuse=:never)
            modified = solve_transient(c, times; waveforms=drive, jacobian_reuse=:always)
            auto = solve_transient(c, times; waveforms=drive)
            scale = maximum(abs, tight.state)
            e_full, e_mod = tdp_maxerr(full.state, tight.state), tdp_maxerr(modified.state, tight.state)
            println("TD_REUSE circuit=$(sc.name) n=$(length(c.unknown_names)) err_full=$e_full err_modified=$e_mod " *
                "iterations=$(full.newton_iterations)->$(modified.newton_iterations)")
            # Same global accuracy class as full Newton (error dominated by LTE control).
            @test e_mod <= 2e_full + 1e-3 * scale
            @test tdp_maxerr(modified.state, full.state) <= 1e-2 * scale
            # `:auto` reuses from 64 unknowns, otherwise it is full Newton.
            @test auto.state == (length(c.unknown_names) >= 64 ? modified.state : full.state)
            @test all(isfinite, modified.energy_balance)
        end
        @test_throws ArgumentError solve_transient(ladder, range(0, 1e-8; length=3); jacobian_reuse=:sometimes)
    end

    @testset "Exact discrete charge balance with reuse" begin
        # Floating nonlinear capacitor (as in adaptive_transient.jl) with modified Newton.
        registry = load_nonlinear_catalog()
        model = instantiate_model(registry, "nonlinear.capacitor", "xmodel";
            parameters=Dict("capacitance" => 1e-6, "cubic" => 2e-5), ports=Dict("branch" => ("a", "b")))
        c = compile_models(ModelAssembly(registry,
            parse_netlist("V1 s 0 PULSE(0 1 1e-4 5e-5 5e-5 3e-4 1e-3)\nR1 s a 100\nC2 b 0 1u");
            instances=[model]))
        t = collect(range(0, 2e-3; length=81))
        for method in (:trapezoidal, :bdf2, :trbdf2)
            r = solve_transient(c, t; initial=Dict("xmodel.voltage" => 0.0, "c2" => 0.0), method,
                force_output_steps=true, jacobian_reuse=:always)
            va, vb = node_voltage(r, "a"), node_voltage(r, "b")
            v = va .- vb
            charge = 1e-6 .* vb .- (1e-6 .* v .+ 2e-5 .* v .^ 3 ./ 3)
            println("TD_REUSE_CHARGE method=$method max_charge=$(maximum(abs, charge))")
            # Reported states carry the (tolerance-bounded) modified-Newton error;
            # the swing is 6.4e-7 C.
            @test maximum(abs, charge) < 1e-10
        end
    end

    @testset "Grouped energy/power and structured rates equal the reference forms" begin
        for c in (ladder, mesh, capacitor)
            x = solve_dc(c).state .+ 1e-3 .* sin.(1:length(c.unknown_names))
            w = CircuitDynamics._NLEnergyWorkspace(c)
            values = 0.3 .* (1:count(e -> e.kind in (:V, :I), c.netlist.elements))
            @test CircuitDynamics._nl_energy(w, x) ≈ CircuitDynamics._nl_energy(c, x) rtol=1e-12
            @test CircuitDynamics._nl_power(w, x, values) ≈ CircuitDynamics._nl_power(c, x, values) rtol=1e-12
            ev = NonlinearEvaluator(c)
            evaluate!(ev, x)
            n = length(x)
            rhs, rate = randn(n), randn(n)
            reference = CircuitDynamics._nl_rate_from!(ev, c, rhs, rate, LinearSolveCache())
            workspace = CircuitDynamics._NLRateWorkspace(c, ev)
            @test CircuitDynamics._nl_rate_from!(workspace, ev, rhs, rate) ≈ reference rtol=1e-9 atol=1e-9 * norm(reference, Inf)
            @test (@allocated CircuitDynamics._nl_rate_from!(workspace, ev, rhs, rate)) == 0
            @test workspace.cache.symbolic_factorizations == 1
        end
    end

    @testset "ThreadedEvaluator is bitwise identical to evaluate!" begin
        for c in (ladder, mesh, capacitor), tasks in (1, 3, 7)
            ev, tev = NonlinearEvaluator(c), ThreadedEvaluator(c; tasks)
            for k in 1:3
                x = solve_dc(c).state .+ 0.01k .* cos.(1:length(c.unknown_names))
                evaluate!(ev, x); evaluate!(tev, x)
                @test ev.q == tev.q && ev.f == tev.f
                @test nonzeros(ev.dq) == nonzeros(tev.dq) && nonzeros(ev.df) == nonzeros(tev.df)
                evaluate!(ev, x; jacobian=false); evaluate!(tev, x; jacobian=false)
                @test ev.q == tev.q && ev.f == tev.f
            end
            @test CircuitDynamics.threaded_active(tev) === true
            @test tev.evaluations == 6
            J1, J2 = jacobian_prototype(ev), jacobian_prototype(tev)
            @test combine_jacobian!(J1, ev, 2.0, 1.0) == combine_jacobian!(J2, tev, 2.0, 1.0)
        end
        # Nonfinite device output is reported as the serial evaluator's DomainError.
        tev = ThreadedEvaluator(ladder; tasks=4)
        x = solve_dc(ladder).state
        evaluate!(tev, x)
        bad = copy(x); bad[5] = 1e4
        @test_throws DomainError evaluate!(tev, bad)
        @test_throws DomainError evaluate!(NonlinearEvaluator(ladder), bad)
        # threaded=true runs the same arithmetic on one thread as well.
        times = collect(range(0, 1e-7; length=21))
        drive = S.stimulus(S.diode_ladder(60))
        @test solve_transient(ladder, times; waveforms=drive, threaded=true).state ==
            solve_transient(ladder, times; waveforms=drive, threaded=false).state
        @test_throws ArgumentError solve_transient(ladder, times; threaded=:sometimes)
        # Generic guards for evaluators with device bypass / other group types.
        @test CircuitDynamics._threaded_inactive(nothing) && CircuitDynamics._threaded_inactive((nothing, false, Any[]))
        @test !CircuitDynamics._threaded_inactive((nothing, true))
        @test CircuitDynamics._threaded_bypass_free(NonlinearEvaluator(ladder))
        @test !CircuitDynamics._threaded_group_supported(:not_a_device_group)
        @test CircuitDynamics._threaded_group_devices(:not_a_device_group) == 0
    end

    @testset "Device extension points (energy, dissipation, currents)" begin
        x = solve_dc(ladder).state
        @test CircuitDynamics._nl_device_energy(ladder, x) == 0.0
        @test CircuitDynamics._nl_device_dissipation(ladder, x) == 0.0
        currents = Dict{String,Vector{Float64}}()
        @test CircuitDynamics._nl_device_currents!(currents, ladder, zeros(1, 1), zeros(1, 1)) === currents
        r = solve_transient(ladder, range(0, 1e-8; length=5); waveforms=S.stimulus(S.diode_ladder(60)))
        @test Set(keys(r.currents)) == Set(vcat([e.name for e in ladder.netlist.elements],
            [b.instance.name for b in ladder.blocks]))
    end
end

@testset "sweep: ordered, serial semantics" begin
    netlist(r) = parse_netlist("V1 a 0 DC 1\nR1 a b $r\nR2 b 0 1000")
    divider(r) = real(solve_dc(compile_netlist(netlist(r))).state[2])
    values = [1e3, 2e3, 3e3, 5e3]
    expected = [1000 / (r + 1000) for r in values]
    @test sweep(divider, values; threads=false) ≈ expected
    @test sweep(divider, values) == sweep(divider, values; threads=false)
    @test sweep(divider, values; ntasks=3) isa Vector{Float64}
    grid = sweep(p -> p[1] * p[2], Iterators.product(1:3, 1:2); threads=false)
    @test size(grid) == (3, 2) && grid == [i * j for i in 1:3, j in 1:2]
    @test sweep(identity, Int[]) == Any[]
    calls = Ref(0)
    @test sweep((v, s) -> v + s, 1:4; threads=false, setup=() -> (calls[] += 1; 10)) == 11:14
    @test calls[] == 1
    err = try
        sweep(v -> v == 3 ? error("bad point") : v, 1:5; threads=false)
    catch e
        e
    end
    @test err isa SweepError && err.index == 3 && err.value == 3
    @test occursin("sweep point 3", sprint(showerror, err))
    @test_throws ArgumentError sweep(identity, 1:3; ntasks=0)
end

@testset "Precompile workload runs unguarded" begin
    @test CircuitDynamics._precompile_workload() === nothing
end
