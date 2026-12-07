@testset "Opaque metacomponent netlists" begin
    text = """
    .title Two reusable tanks
    .param coupling=10f
    Xleft input 0 TaNk params: R=200 L={2 * inductance}
    Xright output 0 tank
    Ccouple input output {coupling}
    Vdrive input 0 AC 1
    .subckt Tank Positive Negative params: R=100 L=1u
    + C=1p
    R1 Positive Negative {R}
    L1 Positive Negative {L}
    C1 Positive Negative {C}
    .param internal=2
    Xnested Positive Negative OtherModel
    .ends tAnK
    .end
    """
    netlist = parse_netlist(text)
    @test netlist.title == "Two reusable tanks"
    @test length(netlist.components) == 4
    @test getfield.(netlist.components, :kind) == [:X, :X, :C, :V]
    @test netlist.components[1].name == "Xleft"
    @test netlist.components[1].model == "tank"
    @test netlist.components[1].nodes == ["input", "0"]
    @test netlist.components[1].value == "TaNk params: R=200 L={2 * inductance}"
    @test netlist.components[1].line == 3
    @test netlist.components[3].model === nothing
    definition = netlist.subcircuits["tank"]
    @test definition isa Subcircuit
    @test definition.name == "Tank"
    @test definition.pins == ["Positive", "Negative"]
    @test definition.parameters == "params: R=100 L=1u C=1p"
    @test definition.line == 7
    @test getfield.(definition.body, :text) == [
        "R1 Positive Negative {R}", "L1 Positive Negative {L}", "C1 Positive Negative {C}",
        ".param internal=2", "Xnested Positive Negative OtherModel",
    ]
    @test getfield.(definition.body, :line) == collect(9:13)
    @test [d.text for d in netlist.directives] == [".param coupling=10f"]
    graph = circuit_graph(netlist)
    @test graph.nets == ["input", "output", "0"]
    @test sum(length, values(graph.incidence)) == 8
    @test read_netlist(IOBuffer(text)).subcircuits["tank"].pins == definition.pins
    @test Netlist("", Component[], Directive[], Port[]).subcircuits == Dict{String,Subcircuit}()
    @test Component("R1", :R, ["a", "b"], "1", 1).model === nothing

    for strategy in (:auto, :flat, :hierarchical)
        schematic = layout_schematic(netlist; strategy)
        @test validate_schematic(schematic)
        @test all(route -> stress_connected(schematic, route), schematic.routes)
        @test length(schematic.placements) == 4
        @test schematic.placements[1].symbol.name == "Tank"
        @test [pin.name for pin in schematic.placements[1].symbol.pins] == definition.pins
        @test [pin.order for pin in schematic.placements[1].symbol.pins] == [1, 2]
        svg = render_svg(schematic)
        @test occursin("TaNk params: R=200", svg)
        @test occursin(">Positive</text>", svg)
        @test occursin(">Negative</text>", svg)
        @test length(collect(eachmatch(r"data-component=", svg))) == 4
        @test !occursin("data-component=\"Xnested\"", svg)
        @test !occursin("data-component=\"R1\"", svg)
        @test occursin(".subckt Tank Positive Negative params: R=100 L=1u C=1p", svg)
        @test occursin("Xnested Positive Negative OtherModel", svg)
    end
    @test all(block -> block.kind == :opaque, block_hierarchy(netlist).blocks)

    unknown = parse_netlist("X1 a b c Missing params: scale = {a > b}")
    @test unknown.components[1].nodes == ["a", "b", "c"]
    @test unknown.components[1].model == "missing"
    schematic = layout_schematic(unknown)
    @test [pin.name for pin in schematic.placements[1].symbol.pins] == ["pin1", "pin2", "pin3"]
    @test occursin("missing (unresolved)", render_svg(schematic))
    @test !occursin("<script", render_svg(schematic))
    for (name, params) in [("Bare", "R=10 L = 2u"), ("Quoted", "params: label=\"a;b\"") ]
        parsed = parse_netlist(".subckt $name in out $params\nR1 in out 1\n.ends\nX1 a b $name")
        @test parsed.subcircuits[lowercase(name)].parameters == params
    end
    # No internal card validation/expansion, external I/O, or simulation occurs.
    opaque_body = parse_netlist(".subckt opaque p n\n.include nonexistent.cir\nAunsupported p n model\n.title Internal\n.ends\nX1 a b opaque")
    @test length(opaque_body.components) == 1
    @test opaque_body.title == ""
    @test length(opaque_body.subcircuits["opaque"].body) == 3

    for card in ("X1 a Unknown", "X1 0 Unknown", "X1 a a Unknown", "X1 0 0 Unknown")
        @test validate_schematic(layout_schematic(parse_netlist(card)))
    end

    errors = [
        ("X1 a b known\n.subckt known p\n.ends", 1, "requires 1 terminals"),
        (".subckt known p n\n.ends\nX1 a known", 3, "requires 2 terminals"),
        (".subckt known p n\nR1 p n 1", 1, "missing .ends"),
        (".subckt known p n\n.end", 2, "must close"),
        (".subckt known p n\n.ends different\nX1 a b known", 2, "does not match"),
        (".ends known\nR1 a b 1", 1, "unmatched .ends"),
        (".subckt one p n\n.subckt two p n\n.ends\n.ends\nX1 a b one", 2, "nested"),
        (".subckt one p n\n.ends\n.subckt ONE p n\n.ends\nX1 a b one", 3, "duplicate subcircuit"),
        (".subckt one p P\n.ends\nX1 a b one", 1, "duplicate formal"),
        (".subckt one params: R=1\n.ends\nX1 a one", 1, "at least one formal"),
        ("X1 a known params:", 1, "requires named"),
        ("X1 a known params: R=", 1, "missing its value"),
        ("X1 a known params: R=1 bare", 1, "named parameter"),
        ("X1 a known params: R=1 r=2", 1, "duplicate parameter"),
        ("X1 a known params: R= C=1", 1, "missing a valid"),
        ("X1 a {known}", 1, "model name"),
        ("X1 a known\nx1 b known", 2, "duplicate element"),
        ("X1 a known\n.end\n.subckt known p\n.ends", 3, "after .end"),
        (".subckt one p\n.ends one extra\nX1 a one", 2, "at most"),
    ]
    for (input, line, message) in errors
        error = try
            parse_netlist(input)
            nothing
        catch caught
            caught isa NetlistParseError || rethrow()
            caught
        end
        @test error isa NetlistParseError
        if error isa NetlistParseError
            @test error.line == line
            @test occursin(message, error.message)
        end
    end
    @test parse_netlist("X1 a b").components[1].nodes == ["a"]
    @test_throws NetlistParseError parse_netlist("X1 a")
    @test_throws NetlistParseError parse_netlist(".subckt only p\n.ends")
end

@testset "Model-specific schematic symbols" begin
    symbol = CircuitSymbol("author-owned tank symbol", [
        SymbolPin("p", 1, (-4.0, 0.0)), SymbolPin("n", 2, (4.0, 0.0)),
    ], [SymbolPrimitive(:rectangle, [-3.0, -2.0, 3.0, 2.0], ""),
        SymbolPrimitive(:line, [-4.0, 0.0, -3.0, 0.0], ""),
        SymbolPrimitive(:line, [3.0, 0.0, 4.0, 0.0], "")])
    text = ".subckt Tank p n params: R=100\nR1 p n {R}\n.ends\nX1 in out TaNk\nR1 out 0 50\nV1 in 0 AC 1"
    mappings = Dict{Union{Symbol,String},CircuitSymbol}("tank" => symbol, :R => native_symbol(:R))
    for strategy in (:auto, :flat, :hierarchical)
        schematic = layout_schematic(parse_netlist(text); symbols=mappings, strategy)
        @test schematic.placements[1].symbol.name == symbol.name
        @test [p.point for p in schematic.placements[1].symbol.pins] == [p.point .* 2 for p in symbol.pins]
        @test validate_schematic(schematic)
        @test all(route -> stress_connected(schematic, route), schematic.routes)
        @test occursin("data-component=\"X1\"", netlist_to_svg(text; symbols=mappings, strategy))
    end
    @test layout_schematic(parse_netlist("X1 a b Tank"); symbols=mappings,
        style=SchematicStyle(component_scale=1, font_scale=1)).placements[1].symbol === symbol
    @test_throws r"lowercase" layout_schematic(parse_netlist(text); symbols=Dict("Tank" => symbol))
    @test_throws r"CircuitSymbol" layout_schematic(parse_netlist(text); symbols=Dict("tank" => nothing))
    wrong_count = Dict("tank" => native_symbol(:M, 4))
    @test_throws r"has 4 pins, netlist has 2" layout_schematic(parse_netlist(text); symbols=wrong_count)
    reversed_order = CircuitSymbol("reordered", reverse(symbol.pins), symbol.primitives)
    schematic = layout_schematic(parse_netlist(text); symbols=Dict("tank" => reversed_order))
    @test schematic.placements[1].pins[1][1] < schematic.placements[1].pins[2][1]
    bad_order = CircuitSymbol("bad", [
        SymbolPin("p", 2, (-4.0, 0.0)), SymbolPin("n", 3, (4.0, 0.0)),
    ], symbol.primitives)
    @test_throws r"contiguous from 1" layout_schematic(parse_netlist(text); symbols=Dict("tank" => bad_order))
    # A long model name and pin names must still render inside the box.
    named = parse_netlist(".subckt LongMetaComponentName LongPositivePin LongNegativePin\n.ends\nX1 a b LongMetaComponentName")
    @test validate_schematic(layout_schematic(named))
    @test occursin("LongPositivePin", render_svg(layout_schematic(named)))
    four_pin = parse_netlist(".subckt Amp signal reference supply return\n.ends\nXamp in 0 supply 0 Amp\nVpower supply 0 5\nVsignal in 0 AC 1")
    @test layout_schematic(four_pin).placements[1].symbol.pins[4].name == "return"
    @test validate_schematic(layout_schematic(four_pin; strategy=:hierarchical))
    @test sum(length(r.terminals) for r in layout_schematic(four_pin).routes) == 8
end
