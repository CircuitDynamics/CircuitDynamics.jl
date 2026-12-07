@testset "Flat display-only SPICE parser" begin
    @testset "Supported card kinds and preserved tails" begin
        text = """
        RLoad IN GND {resistance * 2}
        L1 in Mid 1uH
        C1 MID 0 2.2p
        VBias Supply 0 DC 5 AC 1
        I1 0 In PULSE(0 1m 1n 1n 1n 5n 10n)
        D1 MID 0 Dmodel AREA=2
        Q1 C B E Qmodel OFF AREA=2
        M1 D G S Body Nmodel W=1u L=100n
        J1 Drain Gate Source Jmodel
        E1 Out 0 In Mid  3
        G1 Out GND In Mid {gm}
        F1 Out 0 VBias  2
        H1 Out 0 VBias {transresistance}
        B1 Out 0 V={if(V(In)>1, 2, 0)}
        T1 In 0 Out GND Z0=50 TD=1n
        .end
        """
        netlist = parse_netlist(text)
        @test length(netlist.components) == 15
        @test getfield.(netlist.components, :kind) ==
            [:R, :L, :C, :V, :I, :D, :Q, :M, :J, :E, :G, :F, :H, :B, :T]
        @test length.(getfield.(netlist.components, :nodes)) ==
            [2, 2, 2, 2, 2, 2, 3, 4, 3, 4, 4, 2, 2, 2, 4]
        @test netlist.components[1].name == "RLoad"
        @test netlist.components[1].nodes == ["in", "0"]
        @test netlist.components[1].value == "{resistance * 2}"
        @test netlist.components[4].value == "DC 5 AC 1"
        @test netlist.components[5].value == "PULSE(0 1m 1n 1n 1n 5n 10n)"
        @test netlist.components[6].value == "Dmodel AREA=2"
        @test netlist.components[7].value == "Qmodel OFF AREA=2"
        @test netlist.components[8].nodes == ["d", "g", "s", "body"]
        @test netlist.components[10].value == "3"
        @test netlist.components[12].value == "VBias  2"
        @test netlist.components[13].value == "VBias {transresistance}"
        @test netlist.components[14].value == "V={if(V(In)>1, 2, 0)}"
        @test netlist.components[15].nodes == ["in", "0", "out", "0"]
        @test isempty(netlist.directives)
    end

    @testset "Comments, continuation, Unicode, and physical lines" begin
        netlist = parse_netlist("""
        * full line comment
          * indented comment
        RΩ NÖDE GNd {first;
        * a comment between continuations
        + nested({second; third})} ; remove this

        V1 NÖDE 0 "source; \\"quoted\\" text"
        + AC  1 ; strip this too
        B1 NÖDE 0 V='a; b'
        ; comment only
        .end
          * trailing comment
        ; trailing comment
        """)
        @test netlist.components[1].name == "RΩ"
        @test netlist.components[1].nodes == ["nöde", "0"]
        @test netlist.components[1].value == "{first; nested({second; third})}"
        @test netlist.components[1].line == 3
        @test netlist.components[2].value == "\"source; \\\"quoted\\\" text\" AC  1"
        @test netlist.components[2].line == 7
        @test netlist.components[3].value == "V='a; b'"
        quoted = parse_netlist("V1 a 0 \"first;\n+ second; third\" ; ignored")
        @test quoted.components[1].value == "\"first; second; third\""
        @test parse_netlist("R1 a b 1\n+;empty continuation").components[1].value == "1"
        @test parse_netlist("R1 a b 1\r\n.end\r\n").components[1].line == 1
    end

    @testset "Explicit titles and ports" begin
        netlist = parse_netlist("R1 In 0 1k\n.title Actual title\n.port RF IN GND 50\n.port Out IN 0")
        @test netlist.title == "Actual title"
        @test length(netlist.components) == 1
        @test netlist.components[1].line == 1
        @test isempty(netlist.directives)
        @test length(netlist.ports) == 2
        @test netlist.ports[1].name == "RF"
        @test netlist.ports[1].nodes == ("in", "0")
        @test netlist.ports[1].value == "50"
        @test netlist.ports[1].line == 3
        @test netlist.ports[2].value == ""
        @test parse_netlist(".port P A B {reference + 1}\nR1 A B 1").ports[1].value ==
            "{reference + 1}"
        titled = parse_netlist("R-looking arbitrary title; preserved\nR1 a 0 1"; title_line=true)
        @test titled.title == "R-looking arbitrary title; preserved"
        @test titled.components[1].line == 2
        @test parse_netlist("Rtitle a b 10\nR1 a b 1"; title_line=true).title == "Rtitle a b 10"
        @test length(parse_netlist("Rtitle a b 10\nR1 a b 1").components) == 2
        @test parse_netlist("\nR1 a b 1"; title_line=true).title == ""
        @test parse_netlist("* Heading\nR1 a b 1"; title_line=true).title == "* Heading"
        @test parse_netlist("Initial\n.title Override\nR1 a b 1"; title_line=true).title == "Override"
    end

    @testset "Retained display metadata" begin
        metadata = [
            ".param R=1k", ".params C=1p", ".model Di D(Is=1e-14)",
            ".ac dec 10 1 1G", ".tran 1n 1u", ".op", ".options reltol=1e-3",
            ".option numdgt=6", ".save V(a)", ".plot V(a)", ".print V(a)",
            ".meas ac gain MAX V(a)", ".measure tran peak MAX V(a)", ".ic V(a)=0",
            ".nodeset V(a)=1", ".temp 27", ".global VDD", ".backanno",
            ".step param R list 1k 2k", ".dc V1 0 1 .1", ".noise V(a) V1 dec 10 1 1G",
            ".four 1k V(a)", ".fourier 1k V(a)", ".sens V(a)", ".tf V(a) V1",
            ".pz 1 0 2 0 vol pz", ".disto dec 10 1 1G", ".width out=80",
            ".probe V(a)", ".func resistance(x) {x*2}", ".csparam R=1k",
        ]
        netlist = parse_netlist("R1 a 0 1k\n" * join(metadata, "\n") * "\n.end")
        @test getfield.(netlist.directives, :text) == metadata
        @test getfield.(netlist.directives, :line) == collect(2:length(metadata) + 1)
        continued = parse_netlist("R1 a 0 1\n.PARAM A={1;\n+ 2} B=\"a;b\" ; comment")
        @test continued.directives[1].text == ".PARAM A={1; 2} B=\"a;b\""
        @test continued.directives[1].line == 2
    end

    @testset "Actionable line errors" begin
        function parser_error(text; kwargs...)
            try
                parse_netlist(text; kwargs...)
                return nothing
            catch error
                error isa NetlistParseError || rethrow()
                return error
            end
        end
        duplicates = [
            ("R1 a 0 1\n* comment\nr1 a 0 2", 3, "duplicate element"),
            ("R1 a 0 1\n.port RF a 0\n.port rf a 0 50", 3, "duplicate port"),
        ]
        for (text, line, message) in duplicates
            error = parser_error(text)
            @test error isa NetlistParseError
            @test error.line == line
            @test occursin(message, error.message)
            @test occursin("line", sprint(showerror, error))
        end
        for directive in [".include other.cir", ".inc other.cir", ".lib file section",
                ".connect a b", ".alias a b",
                ".unknown a b", ".if x", ".alter", ".control"]
            error = parser_error("R1 a 0 1\n" * directive)
            @test error isa NetlistParseError
            @test error.line == 2
            @test occursin("unsupported", error.message)
            @test occursin("flatten", error.message)
        end
        for card in ["K1 L1 L2 .9", "S1 a b c d model",
                "W1 a b V1 model", "O1 a b c d model", "A1 a b model", "Z1 a b model"]
            error = parser_error("R1 a 0 1\n" * card)
            @test error isa NetlistParseError
            @test error.line == 2
            @test occursin("unsupported", error.message)
        end
        for card in ["R1 a 0", "L1 a", "C1 a 0", "V1 a 0", "I1 a 0",
                "D1 a 0", "Q1 c b e", "M1 d g s body", "J1 d g s",
                "E1 a 0 c 0", "G1 a 0 c 0", "F1 a 0 V1", "H1 a 0 V1",
                "B1 a 0", "T1 a 0 b 0"]
            @test parser_error(card) isa NetlistParseError
        end
        for card in ["Q1 c b e substrate Qmodel", "Q1 c b e 0 Qmodel",
                "Q1 c b e Qmodel 2", "Q1 c b e Qmodel {area}"]
            error = parser_error(card)
            @test error isa NetlistParseError
            @test occursin("ambiguous Q", error.message)
            @test occursin("AREA=", error.message)
            @test occursin("substrate", error.message)
        end
        q = parse_netlist("Q1 c b e model area = {2 * a} TEMP= 27 OFF M =2")
        @test q.components[1].nodes == ["c", "b", "e"]
        @test q.components[1].value == "model area = {2 * a} TEMP= 27 OFF M =2"
        @test parser_error("Q1 c b e model AREA=") isa NetlistParseError
        for card in ["E1 a 0 POLY(2) c 0 d 0 1", "G1 a 0 POLY(1) c 0 1",
                "F1 a 0 POLY(2) V1 V2 1", "H1 a 0 POLY(2) V1 V2 1",
                "E1 a 0 VALUE = {V(c)}", "G1 a 0 TABLE {V(c)} (0,0) (1,1)"]
            @test parser_error(card) isa NetlistParseError
        end
        for malformed in [".port p a", ".port p a b 50 extra", ".title", ".end argument"]
            @test parser_error("R1 a 0 1\n" * malformed) isa NetlistParseError
        end
        for (text, line) in [
                ("+ orphan\nR1 a 0 1", 1),
                ("R1 a 0 1\n.end\nR2 b 0 1", 3),
                ("R1 a 0 1\n.end\n+ AC 1", 3),
                ("R1 a 0 1\n.end\n.param x=1", 3),
                ("R1 a 0 1\n.end\n.end", 3),
                ("R1 a 0 {unterminated\n+ value", 1),
                ("R1 a 0 1\n+ {unterminated", 2),
                ("R1 a 0 \"unterminated", 1),
                ("R1 a 0 1\n+ }", 2),
            ]
            error = parser_error(text)
            @test error isa NetlistParseError
            @test error.line == line
        end
        for text in ["", "\n* comments only\n", ".param R=1k\n.end",
                ".port P a 0\n.end", "Title"]
            @test parser_error(text; title_line=text == "Title") isa NetlistParseError
        end
    end

    @testset "Path and stream reading" begin
        stream = IOBuffer("Heading\nR1 a 0 1")
        @test read_netlist(stream; title_line=true).title == "Heading"
        @test isopen(stream)
        path = joinpath(@__DIR__, "parser-read-netlist-test-$(getpid()).cir")
        ispath(path) && error("refusing to overwrite existing parser test fixture: $path")
        try
            write(path, "Heading\nR1 a GND 1\n.end")
            netlist = read_netlist(path; title_line=true)
            @test netlist.title == "Heading"
            @test netlist.components[1].nodes == ["a", "0"]
            @test netlist.components[1].line == 2
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "Deterministic bipartite incidence" begin
        netlist = parse_netlist("""
        R1 Z GND 1
        R2 A a 2
        E1 Z 0 A 0 3
        Q1 A Z z model
        .port P PortOnly GND
        """)
        graph = circuit_graph(netlist)
        @test graph.netlist === netlist
        @test graph.nets == ["a", "portonly", "z", "0"]
        @test graph.incidence["a"] == [(2, 1), (2, 2), (3, 3), (4, 1)]
        @test graph.incidence["z"] == [(1, 1), (3, 1), (4, 2), (4, 3)]
        @test graph.incidence["0"] == [(1, 2), (3, 2), (3, 4)]
        @test isempty(graph.incidence["portonly"])
        @test sum(length, values(graph.incidence)) ==
            sum(length(component.nodes) for component in netlist.components)
        @test circuit_graph(netlist).nets == graph.nets
        @test circuit_graph(netlist).incidence == graph.incidence
        @test circuit_graph(parse_netlist("R1 z a 1")).nets == ["a", "z"]
    end
end
