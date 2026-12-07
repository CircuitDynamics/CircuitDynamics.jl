using Test
using LinearAlgebra
using CircuitDynamics

@testset "Reusable hierarchical component definitions" begin
    cell = MetaComponent("RC_Cell", ["in", "out", "return"],
        "Rseries in out {R}\nCshunt out return {C}";
        parameters=Dict("R"=>1000, "C"=>"1u"), symbol="rc_cell")
    library = ComponentLibrary([cell])
    @test cell.name == "rc_cell"
    @test cell.symbol == "rc_cell"
    @test_throws ArgumentError register_component!(library, cell)
    @test register_component!(library, cell; replace=true) === library
    instance = ComponentInstance("Xleft", cell,
        Dict("OUT"=>"left", "in"=>"drive", "return"=>"gnd"); parameters=Dict("R"=>2000))
    @test instance.nodes == ["drive", "left", "0"]
    @test_throws ArgumentError ComponentInstance("Xbad", cell, Dict("in"=>"a", "out"=>"b"))
    @test_throws ArgumentError ComponentInstance("Xbad", cell,
        Dict("in"=>"a", "IN"=>"b", "out"=>"c", "return"=>"0"))
    @test_throws ArgumentError ComponentInstance("Rbad", cell, ["a", "b", "0"])
    @test_throws ArgumentError MetaComponent("bad", ["a", "A"], "R1 a A 1")
    @test_throws ArgumentError MetaComponent("bad", ["a", "gnd"], "R1 a gnd 1")
    @test_throws ArgumentError MetaComponent("bad", ["a"], "R1 a 0 1"; parameters=Dict("x"=>Inf))
    @test_throws ArgumentError MetaComponent("bad", ["a"], "R1 a 0 1"; parameters=Dict("x"=>true))
    @test_throws ArgumentError MetaComponent("bad", ["a"], "R1 a 0 1"; parameters=Dict("x"=>1im))
    @test_throws ArgumentError MetaComponent("bad", ["a"], "R1 a 0 1"; parameters=Dict("x-y"=>1))
    @test_throws ArgumentError MetaComponent("empty", ["a"], ""; symbol="empty_box")
    @test_throws ArgumentError MetaComponent("empty", ["a"], ".param R=1")
    @test_throws ArgumentError MetaComponent("bad", ["a"], "R1 a 0 1"; symbol="")
    @test_throws ArgumentError ComponentInstance("X1", "bad;model", ["a", "0"])
    @test_throws ArgumentError ComponentInstance("X1", "bad", ["a", "0"];
        parameters=Dict("R"=>"1}\nVextra a 0 1\n.param R={1"))
    hierarchy = HierarchicalNetlist([
        NetlistElement("Vdrive", :V, "drive", "0"; dc=1, ac=1), instance,
        ComponentInstance("Xright", cell, ["drive", "right", "0"];
            parameters=Dict("C"=>2e-6))]; components=library, title="Reusable RC pair")
    flat = flatten_netlist(hierarchy)
    @test flat.title == "Reusable RC pair"
    @test length(flat.elements) == 5
    @test [e.value for e in flat.elements[2:end]] ≈ [2000, 1e-6, 1000, 2e-6]
    @test flat.elements[2].name == "r:xleft/rseries"
    @test flat.elements[3].negative == "0"
    library.components["rc_cell"].pins[1] = "changed"
    @test hierarchy.components.components["rc_cell"].pins == ["in", "out", "return"]
    text = netlist_text(hierarchy)
    @test occursin(".subckt rc_cell in out return", text)
    @test occursin("xleft drive left 0 rc_cell", text)
    roundtrip = compile_netlist(parse_netlist(text))
    original = compile_netlist(hierarchy)
    @test roundtrip.nodes == original.nodes
    @test roundtrip.K ≈ original.K
    @test roundtrip.E ≈ original.E
    flat.elements[1] = NetlistElement("Vother", :V, "drive", "0"; dc=7)
    @test first(flatten_netlist(hierarchy).elements).dc == 1
end

@testset "Hierarchy parameter scopes, arithmetic and namespace isolation" begin
    text = """
    .title Nested cells
    .param BASE=1k C0=1u gain=2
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
    Xpair drive left right 0 pair R={BASE * gain} C={C0}
    Vdrive drive 0 DC 1 AC {gain / 2} {90 - 90}
    .end
    """
    hierarchy = parse_netlist(text)
    @test hierarchy isa HierarchicalNetlist
    circuit = compile_netlist(hierarchy)
    @test "xpair/xleft:internal" in circuit.nodes
    @test "xpair/xright:internal" in circuit.nodes
    @test length(flatten_netlist(hierarchy).elements) == 7
    @test flatten_netlist(hierarchy).elements[1].value == 1000
    @test flatten_netlist(hierarchy).elements[4].value == 2000
    frequency = Frequency([0, 10, 100, 1000])
    ac = solve_ac(hierarchy, frequency)
    @test node_voltage(ac, "left") ≈ 1 ./ (1 .+ 2pi*im .* frequency.hz .* 0.002)
    @test node_voltage(ac, "right") ≈ 1 ./ (1 .+ 2pi*im .* frequency.hz .* 0.008)
    @test node_voltage(solve_dc(hierarchy), "left") ≈ [1]
    @test branch_current(ac, "r:xpair/xleft/r1") ≈ branch_current(ac, "r:xpair/xleft/r2")
    overridden = parse_netlist(text; parameters=Dict("BASE"=>500))
    @test flatten_netlist(overridden).elements[1].value == 500
    exported = parse_netlist(netlist_text(overridden))
    @test compile_netlist(exported).K ≈ compile_netlist(overridden).K
    @test compile_netlist(exported).E ≈ compile_netlist(overridden).E
    @test_throws ArgumentError compile_netlist(parse_netlist(text; parameters=Dict("TYPO"=>1)))
    for (expression, expected) in [
        ("2^3^2", 512), ("-2^2 + 10", 6), ("2^-2", 0.25), ("(2 + 3)*4", 20),
        ("1MEG / 2k", 500), ("1D3*1m", 1), ("pi^2", pi^2), ("+3--2", 5)]
        flat = flatten_netlist(parse_netlist(".param R={$expression}\nR1 a 0 {R}"))
        @test only(flat.elements).value ≈ expected
    end
    dependency = parse_netlist(".param A={B*2} B=50\nR1 a 0 {A}")
    @test only(flatten_netlist(dependency).elements).value == 100
    continuation = parse_netlist(".param R=1k\n+ C=1u\nR1 in out {R}\nC1 out 0 {C}\nV1 in 0 1")
    @test length(flatten_netlist(continuation).elements) == 3
    mktemp() do path, io
        write(io, text)
        close(io)
        @test compile_netlist(path).K ≈ circuit.K
        @test read_netlist(path) isa HierarchicalNetlist
    end
end

@testset "Same elaborated equations across analysis backends" begin
    hierarchy = parse_netlist("""
    .subckt lowpass in out ref params: R=1k C=1u
    R1 in out {R}
    C1 out ref {C}
    .ends
    Vdrive in 0 DC 1 AC 1
    Xfilter in out 0 lowpass
    """)
    direct = parse_netlist("Vdrive in 0 DC 1 AC 1\nR1 in out 1k\nC1 out 0 1u")
    frequency = Frequency([0, 1, 10, 100, 1000])
    @test node_voltage(solve_dc(hierarchy), "out") ≈ node_voltage(solve_dc(direct), "out")
    @test node_voltage(solve_ac(hierarchy, frequency), "out") ≈ node_voltage(solve_ac(direct, frequency), "out")
    harmonics = solve_harmonics(hierarchy, 100, 3)
    @test node_voltage(harmonics, "out") ≈ node_voltage(solve_harmonics(direct, 100, 3), "out")
    hb = solve_hb(HBProblem(100, 3, hierarchy; nodes=["out"]))
    @test hb.converged
    @test hb.voltage[1, :] ≈ node_voltage(harmonics, "out") atol=1e-12
    times = collect(range(0, 0.01; length=501))
    td = solve_transient(hierarchy, times; initial=Dict("c:xfilter/c1"=>0))
    reference = solve_transient(direct, times; initial=Dict("c1"=>0))
    @test node_voltage(td, "out") ≈ node_voltage(reference, "out") atol=1e-12
    @test maximum(abs, node_voltage(td, "out") - (1 .- exp.(-times ./ 1e-3))) < 1.3e-5
    @test branch_current(td, "r:xfilter/r1") ≈ branch_current(reference, "r1")
    pulse = PulseSource(0, 1, 1e-3, 1e-4, 1e-4, 2e-3, 1)
    emitter = MetaComponent("emitter", ["out", "ref"], "V1 out ref PULSE({low} {high} {delay} {rise} {fall} {width} {period})";
        parameters=Dict("low"=>0, "high"=>1, "delay"=>1e-3, "rise"=>1e-4,
                        "fall"=>1e-4, "width"=>2e-3, "period"=>1))
    pulse_hierarchy = HierarchicalNetlist([
        ComponentInstance("Xdrive", emitter, ["in", "0"]),
        "R1 in out 1k", "C1 out 0 1u"]; components=ComponentLibrary([emitter]))
    primitive = Netlist([NetlistElement("V1", :V, "in", "0"; waveform=pulse),
        NetlistElement("R1", :R, "in", "out"; value=1000),
        NetlistElement("C1", :C, "out", "0"; value=1e-6)])
    @test node_voltage(solve_transient(pulse_hierarchy, times), "out") ≈
          node_voltage(solve_transient(primitive, times), "out") atol=1e-12
    serialized = HierarchicalNetlist(primitive.elements)
    @test only(filter(e -> e.kind == :V, flatten_netlist(serialized).elements)).waveform.high == 1
    source_override = solve_transient(pulse_hierarchy, times; waveforms=Dict("v:xdrive/v1"=>0))
    @test maximum(abs, node_voltage(source_override, "out")) == 0
    @test node_voltage(solve_dc(pulse_hierarchy), "out") == [0]
    passive = parse_netlist("""
    .subckt pad a b ref params: R=50
    R1 a b {R}
    R2 b ref {2*R}
    .ends pad
    X1 in out 0 pad
    .port input in 0 50
    .port output out 0 75
    """)
    direct_rf = parse_netlist("R1 in out 50\nR2 out 0 100\n.port input in 0 50\n.port output out 0 75")
    @test netlist_network(passive, frequency).s ≈ netlist_network(direct_rf, frequency).s atol=1e-13
    @test evaluate_network(compile_network(passive, ["input"]), frequency).s ≈
          evaluate_network(compile_network(direct_rf, ["input"]), frequency).s atol=1e-13
    @test_throws ArgumentError symbolic_circuit(hierarchy)
    @test_throws ArgumentError sciml_circuit(hierarchy, (0.0, 1.0))
end

@testset "Explicit malformed, unresolved and unsupported hierarchy diagnostics" begin
    for text in [
        ".subckt missing p\nR1 p 0 1",
        ".ends",
        ".subckt a p\nR1 p 0 1\n.ends b\nX1 out a",
        ".subckt a p\n.subckt b q\n.ends\n.ends\nX1 out a",
        ".subckt a p\nR1 p 0 1\n.end\nX1 out a",
        ".subckt a p\nR1 p 0 1\n.ends\n.subckt a q\nR1 q 0 2\n.ends\nX1 out a",
        ".param R=1\n.end\nR1 a 0 {R}",
        "+ .param R=1\nR1 a 0 {R}",
        ".param R={1 + 2\nR1 a 0 {R}",
        ".param R=1", ".subckt a p\nR1 p 0 1\n.ends"]
        @test_throws ArgumentError parse_netlist(text)
    end
    for text in [
        "X1 a unknown",
        ".subckt a p q\nR1 p q 1\n.ends\nX1 out a",
        ".subckt a p\nX1 p a\n.ends\nX1 out a",
        ".subckt a p\nX1 p b\n.ends\n.subckt b p\nX1 p a\n.ends\nX1 out a",
        ".subckt a p params: R=1\nR1 p 0 {R}\n.ends\nX1 out a TYPO=2",
        ".param R={MISSING}\nR1 out 0 {R}",
        ".param A={B} B={A}\nR1 out 0 {A}",
        ".param A={1/0}\nR1 out 0 {A}",
        ".param A={(-1)^0.5}\nR1 out 0 {A}",
        ".param A={2(3)}\nR1 out 0 {A}",
        ".param A={sin(1)}\nR1 out 0 {A}",
        ".param A={run(`anything`)}\nR1 out 0 {A}",
        ".param A={1e308*1e308}\nR1 out 0 {A}",
        ".param A=1 A=2\nR1 out 0 {A}",
        ".param A=1\n.param A=2\nR1 out 0 {A}",
        ".subckt a p params: R=1\n.param R=2\nR1 p 0 {R}\n.ends\nX1 out a",
        ".subckt a p\nD1 p 0 model\n.ends\nX1 out a",
        ".subckt a p\n.port inner p 0\nR1 p 0 1\n.ends\nX1 out a",
        ".param R=1\nR1 x1:internal 0 {R}",
        ".subckt a p\nR1 p 0 1\n.ends\nX1 a a\nx1 b a",
        ".param R=1\nV1 a 0 PULSE(0 1 1n 1n 1n 1n {bad})",
        ".param R=1\nR1 a 0 {R}\n.tran 1n 1u"]
        @test_throws ArgumentError compile_netlist(parse_netlist(text))
    end
    unresolved = parse_netlist("Xplaceholder out 0 future_model")
    @test unresolved isa HierarchicalNetlist
    error = try
        compile_netlist(unresolved)
    catch exception
        exception
    end
    @test occursin("unresolved meta-component 'future_model'", sprint(showerror, error))
    @test occursin("top level line 1", sprint(showerror, error))
    small = parse_netlist(".subckt a p\nR1 p 0 1\nR2 p 0 2\n.ends\nX1 out a")
    @test_throws ArgumentError flatten_netlist(small; maxelements=1)
    @test_throws ArgumentError flatten_netlist(small; maxdepth=true)
    nested = parse_netlist(".subckt a p\nX1 p b\n.ends\n.subckt b p\nR1 p 0 1\n.ends\nX1 out a")
    @test_throws ArgumentError flatten_netlist(nested; maxdepth=1)
    @test length(flatten_netlist(nested; maxdepth=2).elements) == 1
end

@testset "Reusable RC and hybridized tank example regressions" begin
    include(joinpath(@__DIR__, "..", "..", "examples", "metacomponents.jl"))
    data = MetaComponentsExample.comparison_data(; resonator_samples=100)
    @test data.rc_ac_error < 1e-12
    @test data.rc_td_error < 1e-12
    @test data.hb_error < 1e-12
    @test data.ac_error < 1e-9
    @test data.td_error < 1e-10
    @test maximum(abs, node_voltage(data.td, "right")) > 0.8
    @test "l:xright/xcore/lstore" in [e.name for e in data.td.circuit.netlist.elements]
    @test "c:xslow/xcore/cshunt" in [e.name for e in data.rc_td.circuit.netlist.elements]
    roundtrip = compile_netlist(parse_netlist(netlist_text(data.resonator.hierarchy)))
    @test roundtrip.K ≈ data.td.circuit.K
    @test roundtrip.E ≈ data.td.circuit.E
    figure = MetaComponentsExample.comparison_plot(data)
    @test startswith(figure, "<svg")
    @test occursin("Flat cross", figure)
    @test occursin("Flat fast", figure)
    @test !occursin(r"NaN|Inf", figure)
end
