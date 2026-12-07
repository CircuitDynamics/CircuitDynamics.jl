using SparseArrays

# Maximum deviation of every original observable, relative to the largest
# magnitude of that observable class (voltages; currents) in the full result.
function _topology_mismatch(full, reduced, netlist)
    nodes = unique(filter(!=("0"), vcat([e.positive for e in netlist.elements], [e.negative for e in netlist.elements])))
    vscale = maximum(n -> maximum(abs, node_voltage(full, n)), nodes)
    iscale = maximum(e -> maximum(abs, branch_current(full, e.name)), netlist.elements)
    verr = maximum(n -> maximum(abs, node_voltage(full, n) - node_voltage(reduced, n)), nodes)
    ierr = maximum(e -> maximum(abs, branch_current(full, e.name) - branch_current(reduced, e.name)), netlist.elements)
    return verr / vscale, ierr / iscale
end

function _resistive_grid(side; seed=7)
    rng = MersenneTwister(seed)
    node(i, j) = "n$(i)_$(j)"
    elements = NetlistElement[
        NetlistElement("v1", :V, "s", "0"; dc=1, ac=1, waveform=PulseSource(0, 1, 1e-9, 1e-9, 1e-9, 5e-9, 20e-9)),
        NetlistElement("rs", :R, "s", node(1, 1); value=5)]
    for i in 1:side, j in 1:side
        i < side && push!(elements, NetlistElement("rx$(i)_$j", :R, node(i, j), node(i + 1, j); value=1 + rand(rng)))
        j < side && push!(elements, NetlistElement("ry$(i)_$j", :R, node(i, j), node(i, j + 1); value=1 + rand(rng)))
    end
    push!(elements, NetlistElement("cl", :C, node(side, side), "0"; value=1e-12),
        NetlistElement("rl", :R, node(side, side), "0"; value=50),
        NetlistElement("lm", :L, node(side ÷ 2, side ÷ 2), "0"; value=1e-9),
        NetlistElement("rg", :R, node(side ÷ 2, 1), "0"; value=20),
        NetlistElement("i1", :I, node(1, side), "0"; dc=1e-3, ac=0.5))
    return Netlist(elements)
end

@testset "Exact topology preprocessing and resistive condensation" begin
    @testset "Shorts, series, parallel, dangling and floating parts" begin
        netlist = parse_netlist("""
        V1 in 0 DC 1 AC 1
        R1 in a 10
        R2 a b 20
        R3 b c 30
        C1 c 0 1n
        C2 0 c 2n
        Vm c d 0
        R4 d 0 100
        R5 d e 5
        R6 e f 5
        C3 f g 3p
        L1 c h 1u
        R7 c h 2k
        Rh h 0 50
        Vz h k 0
        Rk k 0 75
        I1 k 0 DC 1m AC 0.2
        Rx x y 10
        Ry y x 20
        Cz y z 1p
        """)
        simplified, map = simplify_netlist(netlist)
        report = map.report
        @test report.exact
        @test report.merged_shorts == 2
        @test report.series_resistors >= 2
        @test report.parallel >= 2
        @test report.dangling >= 2
        @test report.series_resistors + report.dangling == 5
        @test report.floating == [["x", "y", "z"]]
        @test report.floating_elements == 3
        @test report.simplified_elements < report.original_elements
        @test report.simplified_nodes < report.original_nodes
        @test !any(e -> e.name in ("vm", "vz", "rx", "ry", "cz", "r5", "r6", "c3"), simplified.elements)
        @test any(e -> e.name == "r1#m" && e.value == 60.0, simplified.elements)
        @test any(e -> e.name == "c1#m" && e.value ≈ 3e-9, simplified.elements)
        @test occursin("elements", sprint(show, map))
        # The original is singular only because of the floating x-y-z island.
        @test_throws CircuitSolveError solve_dc(compile_netlist(netlist))
        island = Netlist(filter(e -> !(e.name in ("rx", "ry", "cz")), netlist.elements))
        # The dangling C3 leaves node g without a DC reference in the original;
        # removal gives its f -> 0 limit V(g) = V(f). Compare DC without it.
        @test_throws CircuitSolveError solve_dc(compile_netlist(island))
        no_c3 = Netlist(filter(e -> e.name != "c3", island.elements))
        dc = reconstruct(map, solve_dc(compile_netlist(simplified)))
        @test node_voltage(dc, "g") == node_voltage(dc, "f")
        @test branch_current(dc, "c3") == [0.0]
        for (analysis, reference) in ((c -> solve_dc(c), no_c3),
                (c -> solve_ac(c, Frequency([1e3, 1e6, 1e8, 1e9])), island))
            full = analysis(compile_netlist(reference))
            reduced = reconstruct(map, analysis(compile_netlist(simplified)))
            verr, ierr = _topology_mismatch(full, reduced, reference)
            @test verr <= 1e-12
            @test ierr <= 1e-12
            @test branch_current(reduced, "vm") ≈ branch_current(full, "vm") rtol=1e-12
            @test branch_current(reduced, "vz") ≈ branch_current(full, "vz") rtol=1e-12
            @test node_voltage(reduced, "f", "a") ≈ node_voltage(full, "f", "a") rtol=1e-12
        end
        times = range(0, 2e-6; length=101)
        waveform = Dict("v1" => PulseSource(0, 1, 1e-7, 1e-7, 1e-7, 5e-7, 2e-6))
        full = solve_transient(compile_netlist(island), times; waveforms=waveform, initial=Dict())
        reduced = reconstruct(map, solve_transient(compile_netlist(simplified), times;
            waveforms=waveform, initial=Dict()))
        verr, ierr = _topology_mismatch(full, reduced, island)
        @test verr <= 1e-12
        @test ierr <= 1e-12
        @test reduced.result isa TransientResult
        @test_throws ArgumentError node_voltage(reduced, "x")
        @test_throws ArgumentError branch_current(reduced, "cz")
        @test_throws ArgumentError node_voltage(reduced, "nowhere")
        @test_throws ArgumentError branch_current(reduced, "nothing")
        # Removed names are rejected, not silently ignored, by the simplified circuit.
        @test_throws ArgumentError solve_transient(compile_netlist(simplified), times;
            waveforms=Dict("vm" => 1.0))
    end

    @testset "Pinned nodes, protected elements and unsafe merges" begin
        netlist = parse_netlist("""
        V1 s 0 DC 1 AC 1
        R1 s a 10
        R2 a b 10
        R3 b 0 10
        Vs1 b c 0
        Rc c 0 5
        L1 c d 1u
        Vd d c 0
        Rd d 0 5
        Va e c 0
        Vb c e 0
        Re e 0 9
        """)
        kept, map = simplify_netlist(netlist; keep=["a", "r3"])
        names = Set(e.name for e in kept.elements)
        @test "r3" in names
        @test any(e -> "a" in (e.positive, e.negative), kept.elements)
        @test !("vs1" in names)
        # A short across an inductor or a loop of shorts is an ideal loop: untouched.
        @test "vd" in names && "l1" in names
        @test "va" in names && "vb" in names
        @test map.report.merged_shorts == 1
        # Those ideal loops make the original singular at every frequency, so
        # check the exact recovery on the safe part only.
        safe = Netlist(filter(e -> !(e.name in ("vd", "va", "vb")), netlist.elements))
        safe_kept, safe_map = simplify_netlist(safe; keep=["a"])
        frequency = Frequency([0.0, 1e5, 1e7])
        full = solve_ac(compile_netlist(safe), frequency)
        reduced = reconstruct(safe_map, solve_ac(compile_netlist(safe_kept), frequency))
        verr, ierr = _topology_mismatch(full, reduced, safe)
        @test verr <= 1e-12
        @test ierr <= 1e-12
        @test branch_current(reduced, "vs1") ≈ branch_current(full, "vs1") rtol=1e-12
        @test_throws ArgumentError simplify_netlist(netlist; keep=["nonexistent"])
        @test_throws ArgumentError simplify_netlist(netlist; fill_budget=-1)
        @test_throws ArgumentError simplify_netlist(netlist; max_degree=0)
        # reducible=false elements and their nodes are untouched.
        protected = Netlist([NetlistElement("v1", :V, "s", "0"; dc=1),
            NetlistElement("r1", :R, "s", "m"; value=1, reducible=false),
            NetlistElement("r2", :R, "m", "0"; value=1, reducible=false)])
        same, _ = simplify_netlist(protected; condense=true)
        @test [e.name for e in same.elements] == ["v1", "r1", "r2"]
        # Port nodes are pinned.
        ported = Netlist([NetlistElement("v1", :V, "s", "0"; dc=1),
            NetlistElement("r1", :R, "s", "m"; value=1), NetlistElement("r2", :R, "m", "0"; value=1)];
            ports=[NetlistPort("p1", "m")])
        pinned, _ = simplify_netlist(ported)
        @test length(pinned.elements) == 3
        # Excited sources are never treated as shorts.
        driven = parse_netlist("V1 s 0 DC 1\nV2 s a DC 0 AC 1\nR1 a 0 10")
        @test length(simplify_netlist(driven)[1].elements) == 3
        @test_throws ArgumentError simplify_netlist(parse_netlist("Rx x y 1\nRy y x 2"))
    end

    @testset "Parallel inductors and capacitors share currents exactly" begin
        netlist = parse_netlist("""
        V1 s 0 DC 0 AC 1
        R1 s a 50
        L1 a b 1u
        L2 b a 3u
        C1 b 0 1p
        C2 b 0 4p
        R2 b 0 100
        """)
        simplified, map = simplify_netlist(netlist)
        @test count(e -> e.kind == :L, simplified.elements) == 1
        @test count(e -> e.kind == :C, simplified.elements) == 1
        frequency = Frequency([1e6, 1e7, 1e8])
        full = solve_ac(compile_netlist(netlist), frequency)
        reduced = reconstruct(map, solve_ac(compile_netlist(simplified), frequency))
        for name in ("l1", "l2", "c1", "c2", "r1", "v1")
            @test branch_current(reduced, name) ≈ branch_current(full, name) rtol=1e-12
        end
        @test branch_current(reduced, "l2") ≈ -branch_current(reduced, "l1") / 3 rtol=1e-12
    end

    @testset "Resistive static condensation (Schur complement as resistors)" begin
        netlist = _resistive_grid(14)
        resistors = count(e -> e.kind == :R, netlist.elements)
        for (max_degree, fill_budget) in ((8, 0.5), (40, 2.0))
            simplified, map = simplify_netlist(netlist; condense=true, max_degree, fill_budget)
            report = map.report
            @test report.condensed_nodes > 0
            @test report.schur_resistors > 0
            @test report.simplified_nodes < report.original_nodes
            @test count(e -> e.kind == :R, simplified.elements) <= floor(Int, (1 + fill_budget) * resistors)
            @test all(e -> e.kind != :R || (isfinite(e.value) && e.value > 0), simplified.elements)
            # C/L/source/probe nodes are never eliminated.
            remaining = Set(vcat([e.positive for e in simplified.elements], [e.negative for e in simplified.elements]))
            @test all(in(remaining), ("n14_14", "n7_7", "n1_14", "s"))
            for analysis in (c -> solve_dc(c), c -> solve_ac(c, Frequency([1e6, 1e9, 1e10])))
                full = analysis(compile_netlist(netlist))
                reduced = reconstruct(map, analysis(compile_netlist(simplified)))
                verr, ierr = _topology_mismatch(full, reduced, netlist)
                @test verr <= 1e-12
                @test ierr <= 1e-12
            end
            times = range(0, 20e-9; length=81)
            full = solve_transient(compile_netlist(netlist), times)
            reduced = reconstruct(map, solve_transient(compile_netlist(simplified), times))
            verr, ierr = _topology_mismatch(full, reduced, netlist)
            @test verr <= 1e-12
            @test ierr <= 1e-12
        end
        # The fill budget bounds condensation: zero growth still removes degree ≤ 2 stars.
        tight, tight_map = simplify_netlist(netlist; condense=true, fill_budget=0.0)
        @test count(e -> e.kind == :R, tight.elements) <= resistors
        # A probed (kept) node survives condensation and its voltage stays exact.
        kept, kept_map = simplify_netlist(netlist; keep=["n5_9"], condense=true, max_degree=40, fill_budget=2.0)
        @test any(e -> "n5_9" in (e.positive, e.negative), kept.elements)
        @test node_voltage(solve_dc(compile_netlist(kept)), "n5_9") ≈
            node_voltage(solve_dc(compile_netlist(netlist)), "n5_9") rtol=1e-12
        # The condensed netlist is an ordinary Netlist for the other analyses.
        simplified, _ = simplify_netlist(netlist; condense=true, max_degree=40, fill_budget=2.0)
        probes = [("voltage", "n14_14", "0")]
        full = compile_td(netlist; probes)
        small = compile_td(simplified; probes)
        @test td_transfer(small, [0.0, 1e8, 1e9]) ≈ td_transfer(full, [0.0, 1e8, 1e9]) rtol=1e-11
        @test solve_dc(compile_models(ModelAssembly(load_model_catalog(), simplified))).state isa AbstractMatrix
    end

    @testset "compile_models(simplify=true) keeps device terminals" begin
        registry = load_nonlinear_catalog()
        base = parse_netlist("""
        V1 s 0 DC 0.4
        R1 s a 50
        R2 a b 50
        R3 b c 50
        Vm c d 0
        C1 d 0 1n
        C2 d 0 1n
        R4 d 0 1k
        Rdangle d q 7
        """)
        diode = instantiate_model(registry, "nonlinear.diode", "xd";
            parameters=Dict("saturation_current" => 1e-9, "thermal_voltage" => 0.025),
            ports=Dict("branch" => ("b", "0")))
        assembly = ModelAssembly(registry, base; instances=[diode])
        full = compile_models(assembly)
        small = compile_models(assembly; simplify=true)
        @test compile_models(assembly; simplify=false).unknown_names == full.unknown_names
        @test length(small.unknown_names) < length(full.unknown_names)
        @test "v:b" in small.unknown_names
        dc_full, dc_small = solve_dc(full), solve_dc(small)
        @test node_voltage(dc_small, "b") ≈ node_voltage(dc_full, "b") rtol=1e-10
        @test branch_current(dc_small, "xd") ≈ branch_current(dc_full, "xd") rtol=1e-10
        times = range(0, 2e-6; length=41)
        laws = Dict("v1" => SinusoidalSource(0.2, 1e6; offset=0.4))
        # Fixed steps: adaptive control would see different state vectors.
        td_full = solve_transient(full, times; waveforms=laws, adaptive=false, maxstep=1e-8)
        td_small = solve_transient(small, times; waveforms=laws, adaptive=false, maxstep=1e-8)
        @test node_voltage(td_small, "b") ≈ node_voltage(td_full, "b") rtol=1e-8 atol=1e-12
        kept = compile_models(assembly; simplify=true, keep=["a"])
        @test "v:a" in kept.unknown_names
        @test_throws ArgumentError compile_models(assembly; simplify=true, keep=["nowhere"])
        @test_throws ArgumentError compile_models(assembly; keep=["a"])
    end
end
