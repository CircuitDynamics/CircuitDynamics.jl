using SparseArrays
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

include(joinpath(@__DIR__, "..", "..", "benchmark", "output_selection.jl"))

_sel_rel(a, b) = maximum(abs.(a .- b)) / max(maximum(abs.(a)), floatmin())

"""Optimized linear system equals the full one restricted to the kept unknowns, entry by entry."""
function _sel_restriction_equal(full::LinearCircuit, small::LinearCircuit)
    names(c) = vcat(["v:$n" for n in c.nodes], ["i:$b" for b in c.branches])
    index = Dict(n => k for (k, n) in enumerate(names(full)))
    map = [index[n] for n in names(small)]
    return Matrix(full.K[map, map]) == Matrix(small.K) && Matrix(full.E[map, map]) == Matrix(small.E) &&
        all(name -> full.source_stamps[name][map] == small.source_stamps[name], keys(small.source_stamps))
end

"""Optimized nonlinear equations evaluated on the restriction of a full state equal the full rows."""
function _sel_nonlinear_rows(full::CompiledNonlinearCircuit, small::CompiledNonlinearCircuit, x)
    index = Dict(n => k for (k, n) in enumerate(full.unknown_names))
    map = [index[n] for n in small.unknown_names]
    ef, es = NonlinearEvaluator(full), NonlinearEvaluator(small)
    evaluate!(ef, x)
    evaluate!(es, x[map])
    rows = ef.f[map] == es.f && ef.q[map] == es.q
    jac = Matrix(ef.df)[map, map] == Matrix(es.df) && Matrix(ef.dq)[map, map] == Matrix(es.dq)
    return rows && jac
end

function _sel_buffer_load(n)
    elements = NetlistElement[
        NetlistElement("v1", :V, "in", "0"; dc=1, ac=1, waveform=PulseSource(0, 1, 1e-9, 1e-9, 1e-9, 5e-9, 20e-9)),
        NetlistElement("r1", :R, "in", "a"; value=50), NetlistElement("c1", :C, "a", "0"; value=1e-12),
        NetlistElement("e1", :E, "b", "0"; value=2.0, control_positive="a", control_negative="0")]
    for k in 1:n
        push!(elements, NetlistElement("rl$k", :R, k == 1 ? "b" : "l$(k-1)", "l$k"; value=10),
            NetlistElement("cl$k", :C, "l$k", "0"; value=1e-12))
    end
    return Netlist(elements)
end

@testset "Output selection: exact and reduced optimization" begin
    @testset "VCVS buffer driving a large RC load (linear, one-way)" begin
        netlist = _sel_buffer_load(200)
        optimized, rec = optimize_for_selection(netlist, ["a"], String[])
        @test optimized isa Netlist
        @test Set(e.name for e in optimized.elements) == Set(["v1", "r1", "c1"])
        @test rec.report.original_unknowns == 205 && rec.report.optimized_unknowns == 3
        @test "e1" in rec.report.pruned_elements && "l200" in rec.report.pruned_nodes
        @test rec.level == :exact && occursin("pruned", sprint(show, rec))
        full, small = compile_netlist(netlist), compile_netlist(optimized)
        @test _sel_restriction_equal(full, small)
        f = Frequency([0.0, 1e6, 1e9, 1e10])
        @test _sel_rel(node_voltage(solve_ac(full, f), "a"), node_voltage(solve_ac(small, f), "a")) <= 1e-12
        @test node_voltage(solve_dc(full), "a") ≈ node_voltage(solve_dc(small), "a") rtol=1e-14
        times = range(0, 20e-9; length=101)
        tf, ts = solve_transient(full, times), solve_transient(small, times)
        @test _sel_rel(node_voltage(tf, "a"), node_voltage(ts, "a")) <= 1e-12
        @test _sel_rel(branch_current(tf, "v1"), branch_current(ts, "v1")) <= 1e-12
        selected = reconstruct(rec, ts)
        @test selected isa SelectedResult
        @test rec(ts).result === ts
        @test node_voltage(selected, "a") == node_voltage(ts, "a")
        @test node_voltage(selected, "0", "a") == -node_voltage(ts, "a")
        @test branch_current(selected, "r1") == branch_current(ts, "r1")
        @test selected.time == ts.time
        @test_throws ArgumentError node_voltage(selected, "l7")
        @test_throws ArgumentError branch_current(selected, "rl3")
        @test occursin("pruned", sprint(showerror, try node_voltage(selected, "l7") catch e; e end))
        # Selecting the end of the load keeps everything: input returned unchanged.
        same, rec2 = optimize_for_selection(netlist, ["l200"], String[])
        @test same === netlist
        @test rec2.report.pruned_unknowns == 0
        # The compiled LinearCircuit input gives a LinearCircuit; :none is the identity.
        compiled, _ = optimize_for_selection(full, ["a"], String[])
        @test compiled isa LinearCircuit && size(compiled.K, 1) == 3
        none, rec3 = optimize_for_selection(netlist, ["a"], String[]; level=:none)
        @test none === netlist && rec3.level == :none
    end

    @testset "Controlled sources, couplings and lines" begin
        # G output split by the cone: the pruned terminal is grounded (exact).
        text = """
        V1 in 0 DC 1 AC 1
        R1 in a 100
        R2 a 0 100
        G1 a b in 0 1m
        R3 b 0 1k
        C3 b 0 1p
        Vs in s 0
        F1 0 f vs 2
        Rf f 0 10
        H1 h 0 vs 50
        Rh h 0 10
        """
        netlist = parse_netlist(text)
        optimized, rec = optimize_for_selection(netlist, ["a"], String[])
        names = Set(e.name for e in optimized.elements)
        @test "g1" in names && !("r3" in names) && !("f1" in names) && !("h1" in names)
        g = only(e for e in optimized.elements if e.name == "g1")
        @test g.negative == "0" && g.control_positive == "in"
        full, small = compile_netlist(netlist), compile_netlist(optimized)
        f = Frequency([0.0, 1e8])
        @test _sel_rel(node_voltage(solve_ac(full, f), "a"), node_voltage(solve_ac(small, f), "a")) <= 1e-12
        # Observing the F output keeps its controlling source branch.
        kept, _ = optimize_for_selection(netlist, ["f"], String[])
        @test Set(e.name for e in kept.elements) ⊇ Set(["f1", "vs", "rf", "v1"])
        @test node_voltage(solve_dc(compile_netlist(kept)), "f") ≈ node_voltage(solve_dc(full), "f") rtol=1e-14
        # Mutual coupling is bidirectional: the secondary stays.
        coupled = parse_netlist("""
        V1 in 0 DC 0 AC 1
        R1 in a 50
        L1 a 0 1u
        L2 b 0 1u
        K1 L1 L2 0.5
        R2 b 0 50
        Rx b x 10
        Cx x 0 1p
        """)
        kept, krec = optimize_for_selection(coupled, ["a"], String[])
        @test Set(e.name for e in kept.elements) ⊇ Set(["l2", "k1", "r2"])
        @test krec.report.pruned_unknowns == 0 || kept === coupled
        # Transmission lines couple both ports conservatively.
        line = Netlist([NetlistElement("v1", :V, "in", "0"; dc=1, ac=1), NetlistElement("r1", :R, "in", "a"; value=50),
            NetlistElement("t1", :T, "a", "0"; value=50, delay=1e-9, control_positive="b", control_negative="0"),
            NetlistElement("r2", :R, "b", "0"; value=50)])
        kept, _ = optimize_for_selection(line, ["a"], String[])
        @test kept === line
    end

    @testset "Diode rectifier with monitoring network (nonlinear, one-way buffers)" begin
        registry = load_model_catalog()
        base = Netlist([
            NetlistElement("v1", :V, "in", "0"; ac=1, waveform=SinusoidalSource(2.0, 1e6)),
            NetlistElement("r1", :R, "in", "a"; value=50), NetlistElement("c1", :C, "k", "0"; value=10e-9),
            NetlistElement("rl", :R, "k", "0"; value=1e3),
            NetlistElement("e1", :E, "m", "0"; value=1.0, control_positive="k", control_negative="0"),
            NetlistElement("rm1", :R, "m", "m1"; value=100), NetlistElement("cm1", :C, "m1", "0"; value=1e-9),
            NetlistElement("rm2", :R, "m1", "m2"; value=100), NetlistElement("cm2", :C, "m2", "0"; value=1e-9),
            NetlistElement("rb", :R, "bo", "bl"; value=1e3), NetlistElement("cb", :C, "bl", "0"; value=1e-12)])
        buffer = behavioral_device(:V, "3*V(k)"; terminals=("bo", "0"))
        instances = [instantiate_model(registry, "spice.diode", "xd"; terminals=["a", "k"],
                parameters=Dict("is" => 1e-14)),
            device_instance(buffer, "xbuf"; reservoir="xbuf")]
        assembly = ModelAssembly(registry, base; instances)
        optimized, rec = optimize_for_selection(assembly, ["k"], ["xd"])
        @test optimized isa ModelAssembly
        @test Set(rec.report.pruned_elements) == Set(["e1", "rm1", "rm2", "cm1", "cm2", "rb", "cb", "xbuf"])
        full, small = compile_nonlinear(assembly), compile_nonlinear(optimized)
        @test length(small.unknown_names) == 4 < length(full.unknown_names)
        tight = (; reltol=1e-12, vntol=1e-15, abstol=1e-18)
        op = solve_dc(full; tight...)
        @test _sel_nonlinear_rows(full, small, op.state)
        @test _sel_nonlinear_rows(full, small, op.state .+ 0.01 .* sin.(1:length(op.state)))
        @test node_voltage(solve_dc(small; tight...), "k") ≈ node_voltage(op, "k") rtol=1e-12
        times = range(0, 3e-6; length=151)
        fixed = (; adaptive=false, maxstep=1e-8)
        tf, ts = solve_transient(full, times; fixed...), solve_transient(small, times; fixed...)
        @test _sel_rel(node_voltage(tf, "k"), node_voltage(ts, "k")) <= 1e-8
        @test _sel_rel(tf.currents["xd.a"], ts.currents["xd.a"]) <= 1e-6
        # Adaptive TD keeps error control on every retained state; removed states
        # no longer limit the step, so the difference is the integration error.
        reference = solve_transient(full, times; reltol=1e-7)
        adaptive = solve_transient(small, times; reltol=1e-5)
        @test _sel_rel(node_voltage(reference, "k"), node_voltage(adaptive, "k")) <= 1e-3
        # Compiled input in, compiled circuit out.
        compiled, _ = optimize_for_selection(full, ["k"], String[])
        @test compiled isa CompiledNonlinearCircuit && compiled.unknown_names == small.unknown_names
        # AC on the optimized circuit at the same operating point.
        f = Frequency([1e3, 1e6])
        ac_full = solve_ac(full, f; operating_point=op)
        ac_small = solve_ac(small, f; operating_point=solve_dc(small; tight...))
        @test _sel_rel(node_voltage(ac_full, "k"), node_voltage(ac_small, "k")) <= 1e-8
    end

    @testset "Bidirectional coupling: nothing pruned, correctness either way" begin
        registry = load_model_catalog()
        lines = ["VDD vdd 0 DC 3", "VIN in 0 DC 0.4 AC 1"]
        instances = ModelInstance[]
        previous = "in"
        for k in 1:12
            push!(lines, "R$k vdd n$k 10k")
            push!(instances, instantiate_model(registry, "spice.nmos", "xm$k"; terminals=["n$k", previous, "0", "0"],
                parameters=Dict("vto" => 0.8, "kp" => 2e-5, "w" => 10e-6, "l" => 1e-6)))
            previous = "n$k"
        end
        chain = ModelAssembly(registry, parse_netlist(join(lines, "\n")); instances)
        optimized, rec = optimize_for_selection(chain, ["n2"], String[])
        # Non-folded device footprints are coupled in all directions (conservative).
        full = compile_nonlinear(chain)
        small = compile_nonlinear(optimized)
        @test node_voltage(solve_dc(small), "n2") ≈ node_voltage(solve_dc(full), "n2") rtol=1e-9
        @test rec.report.pruned_unknowns == 0 || _sel_nonlinear_rows(full, small, solve_dc(full).state)
        # A resistive feedback loop: one strongly connected component.
        loop = parse_netlist("""
        V1 in 0 DC 1
        R1 in a 1k
        E1 b 0 a 0 0.5
        R2 b a 2k
        R3 b c 1k
        C3 c 0 1p
        """)
        kept, lrec = optimize_for_selection(loop, ["a"], String[])
        @test Set(e.name for e in kept.elements) ⊇ Set(["e1", "r2"])
        @test !("c3" in Set(e.name for e in kept.elements)) || lrec.report.pruned_unknowns == 0
        @test node_voltage(solve_dc(compile_netlist(kept)), "a") ≈ node_voltage(solve_dc(compile_netlist(loop)), "a") rtol=1e-13
        # Resistive load directly on the observed node is bidirectional.
        direct = parse_netlist("V1 in 0 DC 1\nR1 in a 1k\nR2 a b 1k\nC2 b 0 1p\nR3 b 0 1k")
        kept, _ = optimize_for_selection(direct, ["a"], String[]; condense=false)
        @test Set(e.name for e in kept.elements) == Set(["v1", "r1", "r2", "c2", "r3"])
    end

    @testset "Keep-set exact simplification and resistive condensation" begin
        netlist = resistive_grid(16)
        observe = ["n8_8", "n16_16"]
        optimized, rec = optimize_for_selection(netlist, observe, ["rl"]; fill_budget=1.0, max_degree=16)
        @test rec.report.simplification.condensed_nodes > 0
        @test rec.report.optimized_unknowns < rec.report.original_unknowns
        @test all(e -> e.kind != :R || e.value > 0, optimized.elements)
        full, small = compile_netlist(netlist), compile_netlist(optimized)
        f = Frequency([0.0, 1e8, 1e10])
        times = range(0, 20e-9; length=81)
        for node in observe
            @test _sel_rel(node_voltage(solve_ac(full, f), node), node_voltage(solve_ac(small, f), node)) <= 1e-12
            @test _sel_rel(node_voltage(solve_transient(full, times), node),
                node_voltage(solve_transient(small, times), node)) <= 1e-12
        end
        @test _sel_rel(branch_current(solve_dc(full), "rl"), branch_current(solve_dc(small), "rl")) <= 1e-12
        selected = reconstruct(rec, solve_dc(small))
        present = Set(n for e in optimized.elements for n in (e.positive, e.negative))
        removed = first(n for n in ("n$(i)_$(j)" for i in 1:16 for j in 1:16) if !(n in present))
        @test_throws ArgumentError node_voltage(selected, removed)
        @test occursin("simplification", sprint(showerror, try node_voltage(selected, removed) catch e; e end))
        plain, prec = optimize_for_selection(netlist, observe, String[]; condense=false)
        @test prec.report.simplification === nothing || prec.report.simplification.condensed_nodes == 0
    end

    @testset "optimize=:reduced: PRIMA port blocks within tolerance" begin
        netlist, observe = selection_rc_mesh(24)
        @test_throws ArgumentError optimize_for_selection(netlist, observe, String[]; level=:reduced)
        reduced, rec = optimize_for_selection(netlist, observe, String[]; level=:reduced,
            tolerance=1e-3, bandwidth=2e9)
        @test reduced isa ModelAssembly
        block = only(rec.report.blocks)
        @test block.passivity == :passive && block.validation_ratio <= 1
        @test Set(block.ports) == Set(vcat(observe, ["s"]))
        @test block.internal_nodes > 500 && block.order < 40
        @test isempty(rec.report.unreduced)
        @test occursin("PRIMA", sprint(show, rec))
        small = compile_nonlinear(reduced)
        @test length(small.unknown_names) < 50
        full = compile_netlist(netlist)
        f = Frequency(collect(range(1e7, 2e9; length=9)))
        ac_full = solve_ac(full, f)
        ac_small = solve_ac(small, f; operating_point=solve_dc(small))
        for node in observe
            @test _sel_rel(node_voltage(ac_full, node), node_voltage(ac_small, node)) <= 1e-2
        end
        times = range(0, 10e-9; length=101)
        reference = solve_transient(compile_nonlinear(ModelAssembly(ModelRegistry(), netlist)), times; adaptive=false)
        approximate = solve_transient(small, times; adaptive=false)
        for node in observe
            @test _sel_rel(node_voltage(reference, node), node_voltage(approximate, node)) <= 5e-3
        end
        selected = reconstruct(rec, approximate)
        @test node_voltage(selected, observe[1]) == node_voltage(approximate, observe[1])
        @test_throws ArgumentError node_voltage(selected, "g3_3")
        @test occursin("PRIMA", sprint(showerror, try node_voltage(selected, "g3_3") catch e; e end))
        # Options object form; an impossible tolerance keeps the subnetwork exact.
        strict, srec = optimize_for_selection(netlist, observe, String[]; level=:reduced,
            tolerance=ReductionOptions(rtol=1e-12, atol=1e-18, bandwidth=1e11, max_order=4))
        @test isempty(srec.report.blocks) && length(srec.report.unreduced) == 1
        @test strict isa Netlist
    end

    @testset "Selection validation" begin
        netlist = _sel_buffer_load(3)
        @test_throws ArgumentError optimize_for_selection(netlist, ["nowhere"], String[])
        @test_throws ArgumentError optimize_for_selection(netlist, String[], ["rx"])
        @test_throws ArgumentError optimize_for_selection(netlist, String[], String[])
        @test_throws ArgumentError optimize_for_selection(netlist, ["a"], String[]; level=:approximate)
        @test_throws ArgumentError optimize_for_selection(42, ["a"], String[])
        rf = load_model_catalog()
        attenuator = instantiate_model(rf, "rf.attenuator", "xa"; ports=Dict("input" => ("a", "0"), "output" => ("b", "0")))
        @test_throws ArgumentError optimize_for_selection(ModelAssembly(rf, netlist; instances=[attenuator]), ["a"], String[])
    end

    @testset "Speedups for selected outputs" begin
        assembly = buffered_diode_chain(300)
        optimized, rec = optimize_for_selection(assembly, ["o10"], String[])
        @test rec.report.optimized_unknowns <= 35 && rec.report.original_unknowns > 900
        full, small = compile_nonlinear(assembly), compile_nonlinear(optimized)
        times = range(0, 2e-6; length=101)
        run(c) = solve_transient(c, times; adaptive=false, maxstep=1e-8)
        @test _sel_rel(node_voltage(run(full), "o10"), node_voltage(run(small), "o10")) <= 1e-7
        if timing_tests_enabled()
            t_full = minimum(@elapsed(run(full)) for _ in 1:2)
            t_small = minimum(@elapsed(run(small)) for _ in 1:3)
            @test t_full / t_small >= 5
        end
        netlist, observe = selection_rc_mesh(60)
        reduced, _ = optimize_for_selection(netlist, observe, String[]; level=:reduced, tolerance=1e-3, bandwidth=2e9)
        linear, block = compile_netlist(netlist), compile_nonlinear(reduced)
        mesh_times = range(0, 10e-9; length=101)
        solve_transient(linear, mesh_times); solve_transient(block, mesh_times; adaptive=false)
        if timing_tests_enabled()
            t_full = minimum(@elapsed(solve_transient(linear, mesh_times)) for _ in 1:2)
            t_small = minimum(@elapsed(solve_transient(block, mesh_times; adaptive=false)) for _ in 1:3)
            @test t_full / t_small >= 5
        end
    end

    @testset "save + optimize in solve_transient and run_netlist" begin
        # Linear engine: same grid, same equations → bitwise/round-off.
        netlist = _sel_buffer_load(200)
        circuit = compile_netlist(netlist)
        times = range(0, 20e-9; length=101)
        save = ["V(a)", "I(r1)"]
        reference = solve_transient(circuit, times; save)
        exact = solve_transient(circuit, times; save, optimize=:exact)
        @test exact isa SelectedResult
        @test exact.reconstruction.report.optimized_unknowns == 3
        @test _sel_rel(node_voltage(reference, "a"), node_voltage(exact, "a")) <= 1e-12
        @test _sel_rel(branch_current(reference, "r1"), branch_current(exact, "r1")) <= 1e-12
        @test exact.time == reference.time
        @test_throws ArgumentError node_voltage(exact, "l100")
        @test solve_transient(circuit, times; save, optimize=:none) isa TransientResult
        @test solve_transient(circuit, times; optimize=:exact) isa TransientResult  # save=:all: nothing to optimize
        @test_throws ArgumentError solve_transient(circuit, times; save, optimize=:fast)
        @test_throws ArgumentError solve_transient(circuit, times; save=["V(nowhere)"], optimize=:exact)
        @test_throws ArgumentError solve_transient(circuit, times; save, optimize=:reduced)
        # Waveform overrides and initial storage of pruned elements are irrelevant and dropped.
        laws = Dict("v1" => SinusoidalSource(0.5, 1e8))
        @test _sel_rel(node_voltage(solve_transient(circuit, times; save, waveforms=laws), "a"),
            node_voltage(solve_transient(circuit, times; save, waveforms=laws, optimize=:exact), "a")) <= 1e-12
        init = Dict("c1" => 0.2, "cl7" => 0.5)
        @test _sel_rel(node_voltage(solve_transient(circuit, times; save, initial=init), "a"),
            node_voltage(solve_transient(circuit, times; save, initial=init, optimize=:exact), "a")) <= 1e-12

        # :reduced on the linear engine: PRIMA block, general engine on the same fixed grid.
        mesh, observe = selection_rc_mesh(24)
        mesh_circuit = compile_netlist(mesh)
        mesh_times = range(0, 10e-9; length=101)
        msave = ["V($(observe[1]))", "V($(observe[2]))"]
        full = solve_transient(mesh_circuit, mesh_times; save=msave)
        reduced = solve_transient(mesh_circuit, mesh_times; save=msave, optimize=:reduced, tolerance=1e-3, bandwidth=2e9)
        @test only(reduced.reconstruction.report.blocks).passivity == :passive
        for node in observe
            @test _sel_rel(node_voltage(full, node), node_voltage(reduced, node)) <= 5e-3
        end
        options = ReductionOptions(rtol=1e-3, atol=1e-9, bandwidth=2e9, max_order=64, validation_points=12)
        @test _sel_rel(node_voltage(full, observe[1]),
            node_voltage(solve_transient(mesh_circuit, mesh_times; save=msave, optimize=:reduced, tolerance=options), observe[1])) <= 5e-3

        # General engine: fixed steps with tight Newton tolerances agree to round-off;
        # adaptive runs keep error control on every retained state.
        assembly = buffered_diode_chain(60)
        chain = compile_nonlinear(assembly)
        ctimes = range(0, 2e-6; length=101)
        tight = (; adaptive=false, maxstep=1e-8, atol=1e-14, rtol=1e-13)
        a = solve_transient(chain, ctimes; save=["V(o10)", "I(xd10)"], tight...)
        b = solve_transient(chain, ctimes; save=["V(o10)", "I(xd10)"], optimize=:exact, tight...)
        @test b.result isa NonlinearTransientResult
        @test _sel_rel(node_voltage(a, "o10"), node_voltage(b, "o10")) <= 1e-12
        @test length(b.reconstruction.report.pruned_elements) > 100
        reference = solve_transient(chain, ctimes; save=["V(o10)"], reltol=1e-7)
        adaptive = solve_transient(chain, ctimes; save=["V(o10)"], optimize=:exact, reltol=1e-5)
        @test _sel_rel(node_voltage(reference, "o10"), node_voltage(adaptive, "o10")) <= 1e-3
        state = solve_dc(chain).state
        guess = solve_transient(chain, ctimes; save=["V(o10)"], optimize=:exact, guess=state, tight...)
        @test _sel_rel(node_voltage(a, "o10"), node_voltage(guess, "o10")) <= 1e-12
        @test_throws ArgumentError solve_transient(chain, ctimes; save=["V(o10)"], optimize=:reduced)

        # SPICE decks: .save/.meas select, `optimize` keyword optimizes.
        linear_deck = """
        * buffered RC
        V1 in 0 PULSE(0 1 1n 1n 1n 5n 20n)
        R1 in a 50
        C1 a 0 1p
        E1 b 0 a 0 2
        R2 b c 100
        C2 c 0 1p
        R3 c d 100
        C3 d 0 1p
        .tran 0.2n 20n
        .save V(a) I(R1)
        .end
        """
        r0, r1 = run_netlist(linear_deck), run_netlist(linear_deck; optimize=:exact)
        @test r1.compiled isa LinearCircuit && size(r1.compiled.K, 1) < size(r0.compiled.K, 1)
        @test r0.results[1].names == r1.results[1].names
        @test r0.results[1].vectors["v(a)"] == r1.results[1].vectors["v(a)"]
        @test r0.results[1].vectors["i(r1)"] == r1.results[1].vectors["i(r1)"]
        diode_deck = """
        * rectifier with a buffered monitor
        V1 in 0 SIN(0 1 1MEG)
        R1 in a 50
        D1 a k DX
        C1 k 0 10n
        RL k 0 1k
        E1 m 0 k 0 1
        RM m m1 100
        CM m1 0 1n
        .model DX D(IS=1e-14)
        .op
        .tran 10n 2u
        .save V(k) I(D1)
        .meas tran vmax MAX V(k)
        .end
        """
        tranopts = (; adaptive=false, maxstep=1e-8, atol=1e-14, rtol=1e-13)
        d0 = run_netlist(diode_deck; tran=tranopts)
        d1 = run_netlist(diode_deck; tran=tranopts, optimize=:exact)
        @test length(d1.compiled.unknown_names) < length(d0.compiled.unknown_names)
        @test d0.results[2].names == d1.results[2].names
        @test _sel_rel(d0.results[2].vectors["v(k)"], d1.results[2].vectors["v(k)"]) <= 1e-12
        @test _sel_rel(d0.results[2].vectors["i(d1)"], d1.results[2].vectors["i(d1)"]) <= 1e-9
        @test d0.results[1].vectors["v(k)"] ≈ d1.results[1].vectors["v(k)"] rtol=1e-9
        @test d0.measurements["vmax"][1] ≈ d1.measurements["vmax"][1] rtol=1e-12
        # .meas quantities are kept even when not saved.
        meas_only = replace(diode_deck, ".save V(k) I(D1)" => ".save I(D1)")
        m1 = run_netlist(meas_only; tran=tranopts, optimize=:exact)
        @test m1.measurements["vmax"][1] ≈ d0.measurements["vmax"][1] rtol=1e-12
        @test_throws ArgumentError run_netlist(diode_deck; optimize=:reduced)
        @test_throws ArgumentError run_netlist(diode_deck; optimize=:fast)
    end

    @testset "End-to-end speedups through save/optimize" begin
        chain = compile_nonlinear(buffered_diode_chain(1000))
        times = range(0, 3e-6; length=301)
        save = ["V(o10)"]
        full() = solve_transient(chain, times; save)
        optimized() = solve_transient(chain, times; save, optimize=:exact)
        full(); optimized()
        if timing_tests_enabled()
            t_full = minimum(@elapsed(full()) for _ in 1:2)
            t_opt = minimum(@elapsed(optimized()) for _ in 1:3)
            @test t_full / t_opt >= 10
        end
        mesh, observe = selection_rc_mesh(100)
        circuit = compile_netlist(mesh)
        long = range(0, 100e-9; length=3001)
        msave = ["V($(observe[1]))", "V($(observe[2]))"]
        warm = range(0, 1e-9; length=3)
        solve_transient(circuit, warm; save=msave)
        solve_transient(circuit, warm; save=msave, optimize=:reduced, bandwidth=2e9)
        if timing_tests_enabled()
            t_full = @elapsed solve_transient(circuit, long; save=msave)
            t_red = @elapsed solve_transient(circuit, long; save=msave, optimize=:reduced, bandwidth=2e9)
            @test t_full / t_red >= 1.3   # includes the PRIMA reduction itself
        end
    end
end
