using Test
using CircuitDynamics
using SparseArrays
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

# Component unification: N-terminal device currents in SPICE result
# vectors, RF multiports in nonlinear assemblies, branch models in threaded
# evaluation.
@device CUUserCap(p, n; C=1e-12) energy=:lossless begin
    Q(p, n) <= C*V(p, n)
end

@testset "Component unification" begin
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
        timing_tests_enabled() && @test t <= 0.3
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
        # The legacy protocol is Float64-only: dual states are rejected explicitly.
        @test_throws ArgumentError device_values(dev, [CircuitDynamics.ForwardDiff.Dual(0.3, 1.0), 0.0])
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

    @testset "Declared parameter tables are the single source" begin
        CD = CircuitDynamics
        reg = load_model_catalog()
        cases = (("spice.diode", SpiceDiode, CD._SPICE_DIODE_PARAMETERS, ["a", "k"]),
            ("spice.npn", (; kw...) -> SpiceBJT(; polarity=:npn, kw...), CD._SPICE_BJT_PARAMETERS, ["c", "b", "e"]),
            ("spice.pnp", (; kw...) -> SpiceBJT(; polarity=:pnp, kw...), CD._SPICE_BJT_PARAMETERS, ["c", "b", "e"]),
            ("spice.nmos", (; kw...) -> SpiceMOSFET(; polarity=:nmos, kw...), CD._SPICE_MOS_PARAMETERS, ["d", "g", "s", "b"]),
            ("spice.pmos", (; kw...) -> SpiceMOSFET(; polarity=:pmos, kw...), CD._SPICE_MOS_PARAMETERS, ["d", "g", "s", "b"]),
            ("spice.njf", (; kw...) -> SpiceJFET(; polarity=:njf, kw...), CD._SPICE_JFET_PARAMETERS, ["d", "g", "s"]),
            ("spice.pjf", (; kw...) -> SpiceJFET(; polarity=:pjf, kw...), CD._SPICE_JFET_PARAMETERS, ["d", "g", "s"]))
        for (id, ctor, specs, terminals) in cases
            definition = reg.definitions[(id, 1)]
            @test [p.name for p in definition.parameters] == [string(k) for k in keys(specs)]
            @test [p.default for p in definition.parameters] == [Float64(s.default) for s in values(specs)]
            @test [p.unit for p in definition.parameters] == [Symbol(s.unit) for s in values(specs)]
            # Catalog instance with defaults == constructor defaults.
            m = instantiate_model(reg, id, "xdev"; terminals)
            @test m.implementation.parameters == ctor().parameters
            for (name, s) in pairs(specs)
                if haskey(s, :lower)
                    @test_throws ArgumentError ctor(; name => (get(s, :strict_lower, false) ? s.lower : s.lower - 1))
                end
                if haskey(s, :upper)
                    @test_throws ArgumentError ctor(; name => (get(s, :strict_upper, false) ? s.upper : s.upper + 1))
                end
                @test_throws ArgumentError ctor(; name => NaN)
            end
            @test_throws ArgumentError ctor(; undeclared_parameter=1.0)
        end
        for (id, ctor, specs) in (("nonlinear.josephson_rcsj", JosephsonJunction, SuperconductingDevices._RCSJ_PARAMETERS),
                (("nonlinear.kinetic_inductor", KineticInductor, SuperconductingDevices._KINETIC_INDUCTOR_PARAMETERS)),
                ("nonlinear.capacitor", NonlinearCapacitor, CD._NONLINEAR_CAPACITOR_PARAMETERS),
                ("electrical.lossy_capacitor", LossyCapacitor, CD._LOSSY_CAPACITOR_PARAMETERS))
            definition = reg.definitions[(id, 1)]
            @test [(p.name, p.default) for p in definition.parameters] ==
                [(string(k), Float64(s.default)) for (k, s) in pairs(specs)]
            @test_throws ArgumentError ctor(; undeclared_parameter=1.0)
        end
        @test [p.name for p in reg.definitions[("nonlinear.diode", 1)].parameters][1:3] ==
            string.(collect(keys(CD._DIODE_LAW_PARAMETERS)))
        d = Diode()
        @test (d.saturation_current, d.thermal_voltage, d.ideality) ==
            Tuple(Float64(s.default) for s in values(CD._DIODE_LAW_PARAMETERS))
        @test_throws ArgumentError DiodeModel(; capacitance=-1.0)
        # SPICE device parameters may carry forward-AD tangents (TerminalDevice
        # parameters are scalar generic); bounds are checked on the primal.
        vte = CD._SPICE_VT
        dis = CD.ForwardDiff.derivative(is -> device_values(SpiceDiode(; is), [0.6, 0.0]).f[1], 1e-14)
        @test dis ≈ expm1(0.6/vte) rtol=1e-12
        dbf = CD.ForwardDiff.derivative(bf -> device_values(SpiceBJT(; bf), [1.0, 0.7, 0.0, 0.0]).f[2], 100.0)
        @test isfinite(dbf) && dbf < 0
        @test_throws ArgumentError SpiceDiode(; is=CD.ForwardDiff.Dual(-1.0, 1.0))
        @test_throws ArgumentError SpiceDiode(; is=CD.ForwardDiff.Dual(1e-14, NaN))
    end

    @testset "One junction law in every SPICE device" begin
        law = CircuitDynamics._shockley_current
        for nvt in (0.025852, 1.5*0.025852), v in (-3.0, -0.1, 1e-9, 0.2, 0.7, 5.0)
            @test law(1e-14, nvt, v) === 1e-14*expm1(v/nvt)
            d = CircuitDynamics._terminal_duals(CircuitDynamics.SVector(v))
            @test law(1e-14, nvt, d[1]) === 1e-14*expm1(d[1]/nvt)
        end
        # Finite beyond the exp overflow when the current itself is representable.
        @test isinf(1e-16*expm1(18.0/0.025)) && isfinite(law(1e-16, 0.025, 18.0))
        @test law(1e-16, 0.025, 18.0) ≈ exp(log(1e-16)+18.0/0.025) rtol=1e-12
    end

    @testset "SPICE X lines bind registered model ids" begin
        rc(cap) = "rc\nV1 in 0 PULSE(0 1 0 1n 1n 5n 20n)\nR1 in out 1k\n$cap\n.tran 0.1n 20n\n.end\n"
        # Same (nonlinear, adaptive) engine as the bound instances.
        reference = run_netlist(rc("C1 out 0 1p"); engine=:nonlinear)["tran"]["V(out)"]
        # Catalog meta model (port pairs) and a user @device (terminals) by id.
        @test run_netlist(rc("XC1 out 0 electrical.capacitor c=1p"))["tran"]["V(out)"] ≈ reference rtol=1e-12
        reg = load_model_catalog()
        register_device!(reg, CUUserCap; id="user.capacitor", units=Dict("c" => :farad))
        @test run_netlist(rc("XC1 out 0 user.capacitor c=1p"); registry=reg)["tran"]["V(out)"] ≈ reference rtol=1e-12
        sub = rc(".subckt cap a b\nXC a b user.capacitor c=1p\n.ends\nXU out 0 cap")
        @test run_netlist(sub; registry=reg)["tran"]["V(out)"] ≈ reference rtol=1e-12
        # A SPICE device by id equals the D card with the same parameters.
        diode(card) = "d\nV1 a 0 SIN(0 2 1meg)\nR1 a b 100\n$card\n.model dm d(is=1e-14 cjo=2p)\n.tran 10n 2u\n.end\n"
        dref = run_netlist(diode("D1 b 0 dm"))["tran"]
        dx = run_netlist(diode("XD1 b 0 spice.diode is=1e-14 cjo=2p"))["tran"]
        @test dx["V(b)"] == dref["V(b)"]
        @test dx["I(XD1)"] == dref["I(D1)"]
        @test_throws ArgumentError run_netlist(rc("XC1 out 0 user.capacitor c=1p"))   # not registered
        @test_throws ArgumentError run_netlist(rc("XC1 out 0 electrical.capacitor q=1p"))
        @test_throws ArgumentError run_netlist(rc("XC1 out 0 0 electrical.capacitor c=1p"))
        @test_throws ArgumentError run_netlist(rc("XC1 out 0 nosuchsubckt"))
    end

    @testset "One registration and instantiation path for every realization kind" begin
        reg = ModelRegistry()
        # Device definitions register through register_model! like port models.
        dev = ModelDefinition("user.cap_device", 1, p -> CUUserCap(; C=p["c"]); description="cap",
            validity="linear", energy=:lossless, terminals=["p", "n"], capabilities=[:dc, :ac, :td, :hb],
            parameters=[ModelParameter("c", :farad, 1e-12; lower=0, strict_lower=true)])
        register_model!(reg, dev)
        m = instantiate_model(reg, "user.cap_device", "xc"; terminals=["a", "0"], parameters=Dict("c" => 2e-12))
        @test m.implementation isa TerminalDevice && m.terminals == ["a", "0"]
        @test m.implementation.parameters.C == 2e-12
        @test_throws ArgumentError instantiate_model(reg, "user.cap_device", "xc"; ports=Dict("branch" => ("a", "0")))
        @test_throws ArgumentError instantiate_model(reg, "user.cap_device", "xc"; terminals=["a", "0"], reduce=true)
        # Kind/binding mismatches are rejected at registration.
        bad_device = ModelDefinition("user.bad_device", 1, p -> NonlinearCapacitor(); description="bad",
            validity="bad", energy=:lossless, terminals=["p", "n"])
        @test_throws ArgumentError register_model!(reg, bad_device)
        bad_port = ModelDefinition("user.bad_port", 1, p -> CUUserCap(); description="bad",
            validity="bad", energy=:lossless, ports=[ModelPort("branch", "p", "n")])
        @test_throws ArgumentError register_model!(reg, bad_port)
        reducible_device = ModelDefinition("user.reducible_device", 1, p -> CUUserCap(); description="d",
            validity="d", energy=:lossless, terminals=["p", "n"], reducible=true)
        @test_throws ArgumentError register_model!(reg, reducible_device)
        # Catalog loading registers devices and port models the same way.
        cat = load_model_catalog()
        @test cat.definitions[("spice.diode", 1)].terminals == ["a", "k"]
        @test isempty(cat.definitions[("electrical.capacitor", 1)].terminals)
    end

    @testset "Meta components and .subckt share one elaboration path" begin
        text = """
        .subckt rc in out ref params: R=2k C=1u
        R1 in internal {R / 2}
        R2 internal out {R / 2}
        C1 out ref {C}
        .ends rc
        .subckt pair in left right ref params: R=1k C=1u
        .param SECOND={2 * R}
        Xleft in left ref rc R={R} C={C}
        Xright in right ref rc R={SECOND} C={C * 2}
        .ends pair
        .param BASE=1k
        Xpair drive left right 0 pair R={BASE * 2} C=1u
        Vdrive drive 0 DC 1 AC 1 PULSE(0 1 1n 1n 1n 5n 20n)
        """
        meta = flatten_netlist(parse_netlist(text))
        spice = spice_circuit("deck\n" * text).netlist
        key(e) = (e.name, e.kind, e.positive, e.negative, e.value, e.dc, e.ac, string(e.waveform))
        @test key.(meta.elements) == key.(spice.elements)
        @test "r:xpair/xleft/r1" in [e.name for e in meta.elements]
        # The hierarchical language stays arithmetic-only on the shared path.
        @test_throws ArgumentError flatten_netlist(parse_netlist(".param A={sin(1)}\nR1 a 0 {A}"))
        @test spice_circuit("deck\n.param A={sin(1)}\nR1 a 0 {A}").netlist.elements[1].value ≈ sin(1)
        # Catalog meta instances (general path: a nested library component) elaborate the same way.
        lib = ComponentLibrary([MetaComponent("cell", ["p", "n"], "R1 p mid {r}\nC1 mid n {c}";
            parameters=Dict("r" => 10.0, "c" => 1e-9))])
        h = HierarchicalNetlist([ComponentInstance("x1", "cell", ["a", "0"]; parameters=Dict("r" => 20))];
            components=lib)
        flat = flatten_netlist(h)
        @test [(e.name, e.positive, e.negative, e.value) for e in flat.elements] ==
            [("r:x1/r1", "a", "x1:mid", 20.0), ("c:x1/c1", "x1:mid", "0", 1e-9)]
    end

    @testset "Hotspot initial point from the engine's own initialization" begin
        include(joinpath(@__DIR__, "..", "..", "examples", "snspd_netlist.jl"))
        circuit, model, _ = Base.invokelatest(snspd_readout_circuit)
        times = [0, 0.1e-9, 0.5e-9]
        laws = Dict("ibias" => 18e-6, "iphoton" => 0)
        # DC point with the hotspot as its initial (zero) resistance: the bias
        # flows through the wire.
        dc = solve_transient(circuit, times; waveforms=laws, nanowires=Dict("lwire" => model))
        @test branch_current(dc, "lwire")[1] ≈ 18e-6 rtol=1e-9
        # Exact storage initialization: listed values held, unlisted storage at zero.
        held = solve_transient(circuit, times; waveforms=laws, nanowires=Dict("lwire" => model),
            initial=Dict("lwire" => 5e-6))
        @test branch_current(held, "lwire")[1] ≈ 5e-6 rtol=1e-9
        @test_throws ArgumentError solve_transient(circuit, times; waveforms=laws,
            nanowires=Dict("lwire" => model), initial=Dict("nosuch" => 1.0))
        # One switching/retrapping definition for the reference helpers and the device.
        m = MovingBoundaryNanowire()
        s = moving_boundary_scales(m)
        @test SuperconductingDevices._mb_switch_guard(nextfloat(s.Isw), 0.0, s.Isw, 10) > 0
        @test moving_boundary_transition(m, MovingBoundaryState(), nextfloat(s.Isw)).event == :switch
        @test SuperconductingDevices._mb_retrap_guard(prevfloat(s.Ihs), s.Ihs) > 0
    end
end

