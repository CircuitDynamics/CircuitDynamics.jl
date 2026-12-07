using Test
using CircuitDynamics
using SparseArrays

# Component unification (TODO/17): N-terminal device currents in SPICE result
# vectors, RF multiports in nonlinear assemblies, branch models in threaded
# evaluation.
@testset "Component unification (TODO/17)" begin
    @testset "SPICE vectors report N-terminal device currents" begin
        deck = """diode current
        V1 a 0 SIN(0 1 1meg)
        R1 a b 100
        D1 b 0 DX
        .model DX D(IS=1e-14)
        .tran 10n 2u
        .op
        .end
        """
        run = run_netlist(deck)
        tran = only(r for r in run.results if r.kind == :tran)
        @test "I(D1)" in tran.names
        instance = only(run.circuit.devices).instance
        keep = findall(t -> t in tran.scale, tran.solution.time)
        @test tran.vectors["i(d1)"] == tran.solution.currents["$instance.a"][keep]
        # KCL at an operating point: the diode carries R1's current.
        op = only(run_netlist("dc\nV1 a 0 DC 1\nR1 a b 100\nD1 b 0 DX\n.model DX D(IS=1e-14)\n.op\n.end\n").results)
        @test op.vectors["i(d1)"][1] > 1e-3
        @test op.vectors["i(d1)"] ≈ op.vectors["i(r1)"] rtol=1e-9

        bjt = """bjt currents
        VCC c 0 DC 5
        VB bb 0 DC 0.75
        RB bb b 1k
        Q1 c b 0 QN
        .model QN NPN(IS=1e-15 BF=100)
        .op
        .end
        """
        r = only(run_netlist(bjt).results)
        @test all(n -> n in r.names, ("Ic(Q1)", "Ib(Q1)", "Ie(Q1)"))
        ic, ib, ie = r.vectors["ic(q1)"][1], r.vectors["ib(q1)"][1], r.vectors["ie(q1)"][1]
        @test ic + ib + ie + r.vectors["is(q1)"][1] ≈ 0 atol=1e-15
        @test ib ≈ r.vectors["i(rb)"][1] rtol=1e-9
        @test ic/ib ≈ 100 rtol=0.05
    end

    @testset "Branch models run on the threaded terminal groups" begin
        reg = load_model_catalog()
        io = IOBuffer(); println(io, "V1 n1 0 DC 0.7")
        for k in 1:1100; println(io, "R$k n$k n$(k+1) 10\nC$k n$(k+1) 0 1p"); end
        base = parse_netlist(String(take!(io)))
        inst = [instantiate_model(reg, "nonlinear.diode", "xd$k"; ports=Dict("branch" => ("n$(k+1)", "0")),
            parameters=Dict("saturation_current" => 1e-14, "capacitance" => 1e-13)) for k in 1:1100]
        c = compile_nonlinear(ModelAssembly(reg, base; instances=inst))
        ev = NonlinearEvaluator(c)
        @test all(g -> g isa CircuitDynamics._TerminalGroup, ev.groups)
        @test all(CircuitDynamics._threaded_group_supported, ev.groups)
        tev = ThreadedEvaluator(NonlinearEvaluator(c); tasks=2)
        x = 0.01 .* sin.(1:length(c.unknown_names))
        evaluate!(tev, x)
        evaluate!(ev, x)
        @test tev.q == ev.q && tev.f == ev.f && nonzeros(tev.dq) == nonzeros(ev.dq) && nonzeros(tev.df) == nonzeros(ev.df)
        @test CircuitDynamics.threaded_active(tev) === true
    end

    @testset "Nonlinear TD latency options (bypass, partitioned solves)" begin
        reg = load_model_catalog()
        io = IOBuffer(); println(io, "V1 n1 0 DC 0")
        for k in 1:200; println(io, "R$k n$k n$(k+1) 100\nC$k n$(k+1) 0 1p"); end
        base = parse_netlist(String(take!(io)))
        inst = [instantiate_model(reg, "spice.diode", "xd$k"; terminals=["n$(k+1)", "0"],
            parameters=Dict("is" => 1e-14)) for k in 1:200]
        c = compile_nonlinear(ModelAssembly(reg, base; instances=inst))
        times = range(0, 2e-9, length=21)
        w = Dict("v1" => SinusoidalSource(0.9, 1e9))
        r0 = solve_transient(c, times; waveforms=w)
        rp = solve_transient(c, times; waveforms=w, partition=false)
        @test rp.state == r0.state
        rd = solve_transient(c, times; waveforms=w, partition=:domains, domain_size=64)
        @test maximum(abs, rd.state .- r0.state) <= 1e-6
        rb = solve_transient(c, times; waveforms=w, bypass=true)
        @test maximum(abs, rb.state .- r0.state) <= 1e-3
    end

    @testset "B sources: interpreted expressions, engine compiled once" begin
        # The interpreter equals the typed expression tree bitwise (values and duals).
        for expr in ("V(a,b)*2+exp(V(c))", "if(V(a)>0.1, tanh(V(a)/0.7), -V(b)^3) + limit(V(c),-1,1)",
                     "max(V(a),V(b))*min(V(b),V(c)) + atan2(V(a),1+V(c)^2) + u(V(a)-V(b))*sgn(V(c))")
            tree, nodes, _ = CircuitDynamics._compile_behavioral(expr)
            program = CircuitDynamics._bprogram(tree, collect(1:length(nodes)))
            for y in ([0.5, 0.25, 0.1], [-0.3, 0.2, 1.7], [0.05, -0.4, -2.0])
                sy = CircuitDynamics.SVector{3}(y)
                @test program(sy) === tree(sy)
                d = CircuitDynamics._terminal_duals(sy)
                @test program(d) == tree(d)
            end
        end
        # Every B source has the same kernel type for a given arity, so a new
        # expression neither changes the evaluator type nor recompiles the engine.
        d1 = behavioral_device(:I, "1m*tanh(V(a)/0.7)"; terminals=("a", "0"))
        d2 = behavioral_device(:I, "2m*V(a)+1u*exp(V(a))"; terminals=("a", "0"))
        @test typeof(d1) == typeof(d2)
        deck(expr) = "clip\nV1 in 0 SIN(0 2 1k)\nR1 in out 1k\nB1 out 0 I=$expr\n.tran 10u 1m\n.end\n"
        run_netlist(deck("1m*tanh(V(out)/0.7)"))
        unique = "1.25m*tanh(V(out)/0.61) + 3.7u*V(out)^3 + 1n*exp(V(out)/0.4)"
        t = @elapsed r = run_netlist(deck(unique))
        println("B_SOURCE_NEW_EXPRESSION first_run=$(round(t, digits=3)) s")
        @test t <= 0.3
        c = r.compiled
        ev = NonlinearEvaluator(c); x = 0.1 .* ones(length(c.unknown_names))
        evaluate!(ev, x)
        @test (@allocated evaluate!(ev, x)) == 0
    end

    @testset "Legacy two-terminal devices on the device framework" begin
        poly = PolynomialDevice([0.0, 2e-3, 1e-2, 5e-2]; charge_coefficients=[0.0, 2e-10, 0.0, 5e-11])
        dev = TerminalDevice(poly)
        v = device_values(dev, [0.3, -0.1])
        g, cap = device_conductance(poly, 0.4), device_capacitance(poly, 0.4)
        @test v.f == [device_current(poly, 0.4), -device_current(poly, 0.4)]
        @test v.q == [device_charge(poly, 0.4), -device_charge(poly, 0.4)]
        @test v.df == [g -g; -g g] && v.dq == [cap -cap; -cap cap]
        @test device_storage(dev).labels == ["v(p,n)"]
        @test isempty(device_storage(TerminalDevice(Diode(; saturation_current=1e-9))).labels)
        # In a circuit: DC equals the scalar KCL root (0.5-v)/100 = i(v).
        x = device_instance(dev, "xp"; terminals=["a", "0"], reservoir="poly")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 s 0 DC 0.5\nR1 s a 100");
            instances=[x]))
        va = 0.0
        for _ in 1:50
            va -= ((va-0.5)/100 + device_current(poly, va))/(1/100 + device_conductance(poly, va))
        end
        @test node_voltage(solve_dc(c; atol=1e-15, rtol=1e-14), "a")[1] ≈ va rtol=1e-12
        # The nodal HBProblem evaluates its HBBranch devices on the shared evaluator.
        y = zeros(ComplexF64, 1, 1, 4); y[1, 1, :] .= 0.01 .+ 0.002im .* (0:3)
        problem = HBProblem(1e6, 3, y, ComplexF64[1e-3 2e-3 0 0]; devices=[HBBranch(poly, 1)])
        ws = HBWorkspace(problem)
        CircuitDynamics._hb_prepare!(ws, problem)
        @test ws.engine.ev isa NonlinearEvaluator
        @test solve_hb(problem).converged
    end

    @testset "Frequency-domain LinearBlocks as circuit instances" begin
        registry = load_nonlinear_catalog()
        model = instantiate_model(registry, "nonlinear.diode", "xmodel";
            parameters=Dict("saturation_current" => 1e-6, "thermal_voltage" => 0.1,
                "capacitance" => 1e-6, "transit_time" => 1e-4), ports=Dict("branch" => ("a", "0")))
        L, C, R2 = 1e-2, 1e-6, 50.0
        rlc(f) = fill(1 / (2π * im * f * L + 1 / (1 / R2 + 2π * im * f * C)), 1, 1)
        block = LinearBlock(rlc, ["a"]; name="rlc")
        base = parse_netlist("V1 s 0 DC 0.3 AC 1\nR1 s a 100")
        plain = compile_models(ModelAssembly(registry, base; instances=[model]))
        owned = compile_models(ModelAssembly(registry, base; instances=[model, block]))
        @test only(owned.linear_blocks) === block
        @test isempty(plain.linear_blocks)
        @test solve_dc(owned).state == solve_dc(plain, [block]).state
        fr = Frequency(collect(range(0, 5000; length=9)))
        a_owned = node_voltage(solve_ac(owned, fr; operating_point=:auto), "a")
        @test a_owned == node_voltage(solve_ac(plain, fr; operating_point=:auto, linear_blocks=[block]), "a")
        # A block owned by the circuit is not embedded twice.
        @test node_voltage(solve_ac(owned, fr; operating_point=:auto, linear_blocks=[block]), "a") == a_owned
        spectra = Dict("v1" => [0.3, 0.15, 0.0, 0.0])
        h_owned = solve_hb(NonlinearHBProblem(owned, 1000.0, 3; source_spectra=spectra); operating_point=:auto)
        h_plain = solve_hb(NonlinearHBProblem(plain, 1000.0, 3; source_spectra=spectra, linear_blocks=[block]);
            operating_point=:auto)
        @test node_voltage(h_owned, "a") == node_voltage(h_plain, "a")
        # The block's node exists even when only the block touches it.
        only_block = compile_models(ModelAssembly(registry, base; instances=[model,
            LinearBlock(rlc, ["b"]; name="side")]))
        @test "v:b" in only_block.unknown_names
        @test_throws ArgumentError solve_transient(owned, [0.0, 1e-3])
        @test_throws ArgumentError compile_td(ModelAssembly(registry, base; instances=[model, block]);
            probes=[("voltage", "a", "0")])
        simplified = compile_models(ModelAssembly(registry, base; instances=[model, block]); simplify=true)
        @test solve_dc(simplified).state[findfirst(==("v:a"), simplified.unknown_names)] ≈
            solve_dc(owned).state[findfirst(==("v:a"), owned.unknown_names)] rtol=1e-12
    end
end
