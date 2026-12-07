using Test

@testset "NetlistSchematics symbols" begin
    @testset "Independent native geometry" begin
        for kind in (:R, :L, :C, :V, :I, :D)
            symbol = native_symbol(kind)
            @test symbol isa CircuitSymbol
            @test symbol.name == String(kind)
            @test [pin.order for pin in symbol.pins] == [1, 2]
            @test [pin.point for pin in symbol.pins] == [(-4.0, 0.0), (4.0, 0.0)]
            @test all(primitive -> primitive.kind in (:line, :rectangle, :circle, :arc, :text),
                      symbol.primitives)
            @test all(primitive -> all(isfinite, primitive.coords), symbol.primitives)
            @test_throws ArgumentError native_symbol(kind, 3)
        end
        @test length(filter(p -> p.kind == :arc, native_symbol(:L).primitives)) == 4
        @test any(p -> p.kind == :circle, native_symbol(:V).primitives)
        @test any(p -> p.kind == :circle, native_symbol(:I).primitives)
        voltage = native_symbol(:V)
        polarity = filter(p -> p.kind == :text, voltage.primitives)
        @test [p.text for p in polarity] == ["+", "-"]
        @test [p.coords for p in polarity] == [[-1.25, 0.0], [1.25, 0.0]]
        @test all(p -> sum(abs2, p.coords) < 4, polarity)
        @test [pin.name for pin in voltage.pins] == ["+", "-"]
        @test length(filter(p -> p.kind == :line, voltage.primitives)) == 2
        for (kind, count, names) in (
            (:Q, 3, ["C", "B", "E"]), (:Q, 4, ["C", "B", "E", "S"]),
            (:M, 4, ["D", "G", "S", "B"]), (:J, 3, ["D", "G", "S"]),
            (:E, 4, ["+", "-", "control+", "control-"]),
            (:G, 4, ["+", "-", "control+", "control-"]),
            (:F, 2, ["+", "-"]), (:H, 2, ["+", "-"]), (:B, 2, ["+", "-"]),
            (:T, 4, ["primary+", "primary-", "secondary+", "secondary-"]),
        )
            symbol = native_symbol(kind, count)
            @test [pin.order for pin in symbol.pins] == collect(1:count)
            @test [pin.name for pin in symbol.pins] == names
            @test length(unique(pin.point for pin in symbol.pins)) == count
            @test all(pin -> all(isinteger, pin.point), symbol.pins)
            @test all(pin -> abs(pin.point[1]) == 5, symbol.pins)
            @test any(p -> p.kind == :text && occursin("$kind (generic)", p.text),
                      symbol.primitives)
            box = only(filter(p -> p.kind == :rectangle, symbol.primitives)).coords
            @test all(pin -> box[2] < pin.point[2] < box[4], symbol.pins)
        end
        @test native_symbol(:Q, 7).pins[end].name == "pin7"
        @test length(native_symbol(:M, 1).pins) == 1
        @test_throws ArgumentError native_symbol(:R, 0)
        @test_throws ArgumentError native_symbol(:Q, -1)
        @test_throws ArgumentError native_symbol(:Q, 1025)
        @test [p.name for p in native_symbol(:X).pins] == ["pin1", "pin2"]
    end

    # Synthetic geometry, deliberately unlike any installed vendor symbol.
    fixture = """
    Version 4
    SymbolType CELL
    LINE Normal 16 24 80 24
    RECTANGLE Normal 72 32 24 16
    CIRCLE Normal 32 16 48 32 0
    ARC Normal 48 16 64 32 48 24 64 24
    TEXT 40 24 Center 2 Author-owned <symbol> label
    WINDOW 0 800 800 Left 2
    SYMATTR Prefix R
    SYMATTR Description A synthetic test fixture
    PIN 80 24 NONE 0
    PINATTR PinName right terminal
    PINATTR SpiceOrder 2
    PINATTR Description Right-side metadata
    PIN 16 24 NONE 0
    PINATTR PinName left terminal
    PINATTR SpiceOrder 1
    """
    @testset "ASY normalization and order" begin
        symbol = read_asy(IOBuffer(fixture); name="synthetic", source="fixture")
        @test symbol.name == "synthetic"
        @test [pin.order for pin in symbol.pins] == [1, 2]
        @test [pin.name for pin in symbol.pins] == ["left terminal", "right terminal"]
        @test [pin.point for pin in symbol.pins] == [(-4.0, 0.0), (4.0, 0.0)]
        @test [p.kind for p in symbol.primitives] == [:line, :rectangle, :circle, :arc, :text]
        @test symbol.primitives[1].coords == [-4.0, 0.0, 4.0, 0.0]
        @test symbol.primitives[2].coords == [-3.0, -1.0, 3.0, 1.0]
        @test symbol.primitives[3].coords == [-2.0, -1.0, 0.0, 1.0]
        @test symbol.primitives[4].coords == [0.0, -1.0, 2.0, 1.0, 0.0, 0.0, 2.0, 0.0]
        @test symbol.primitives[5].coords == [-1.0, 0.0]
        @test symbol.primitives[5].text == "Author-owned <symbol> label"
        @test length(symbol.primitives) == 5
        @test read_asy(IOBuffer("\ufeff" * replace(fixture, "\n" => "\r\n"))).pins[1].point ==
              (-4.0, 0.0)
        fractional = """
        Version 4
        SymbolType CELL
        LINE Normal 1 0 17 0
        PIN 1 0 NONE 0
        PINATTR SpiceOrder 1
        PIN 17 0 NONE 0
        PINATTR SpiceOrder 2
        """
        shifted = read_asy(IOBuffer(fractional))
        @test [pin.point for pin in shifted.pins] == [(-0.875, 0.0), (1.125, 0.0)]
        @test shifted.pins[1].name == "1"
        @test shifted.primitives[1].coords == [-0.875, 0.0, 1.125, 0.0]
    end

    @testset "Actionable ASY validation" begin
        invalid = [
            ("", "header"),
            (replace(fixture, "Version 4" => "Version 3"), "Version 4"),
            (replace(fixture, "SymbolType CELL" => "SymbolType BLOCK"), "SymbolType CELL"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal 16 24 80"), "LINE"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal NaN 24 80 24"), "finite"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal Inf 24 80 24"), "finite"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal -Inf 24 80 24"), "finite"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal nope 24 80 24"), "finite"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal 8000001 24 80 24"), "bound"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Wide 16 24 80 24"), "mode"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal 16 24 80 24 2"), "style"),
            (replace(fixture, "LINE Normal 16 24 80 24" => "LINE Normal 16 24 16 24"), "distinct"),
            (replace(fixture, "CIRCLE Normal 32 16 48 32 0" => "CIRCLE Normal 32 16 32 32"), "bounding box"),
            (replace(fixture, "RECTANGLE Normal 72 32 24 16" => "RECTANGLE Normal 72 32 24 32"), "bounding box"),
            (replace(fixture, "ARC Normal 48 16 64 32 48 24 64 24" =>
                              "ARC Normal 48 16 64 32 48 24"), "ARC"),
            (replace(fixture, "ARC Normal 48 16 64 32 48 24 64 24" =>
                              "ARC Normal 48 16 64 32 56 24 64 24"), "direction"),
            (fixture * "POLYGON Normal 0 0 8 8\n", "POLYGON"),
            (fixture * "Version 4\n", "unsupported statement"),
            (replace(fixture, "PINATTR SpiceOrder 2" => "PINATTR SpiceOrder 1"), "duplicate"),
            (replace(fixture, "PINATTR SpiceOrder 2" => "PINATTR SpiceOrder 3"), "contiguous"),
            (replace(fixture, "PINATTR SpiceOrder 2" => ""), "missing"),
            (replace(fixture, "PINATTR SpiceOrder 2" => "PINATTR SpiceOrder 0"), "SpiceOrder"),
            (replace(fixture, "PINATTR SpiceOrder 2" => "PINATTR SpiceOrder 1.5"), "SpiceOrder"),
            (replace(fixture, "PINATTR SpiceOrder 2" => "PINATTR SpiceOrder 999999999999999999999"), "SpiceOrder"),
            (replace(fixture, "PINATTR SpiceOrder 2" => "PINATTR SpiceOrder 2\nPINATTR SpiceOrder 2"), "duplicate"),
            (replace(fixture, "SymbolType CELL" => "SymbolType CELL\nPINATTR PinName orphan"), "follow a PIN"),
            ("Version 4\nSymbolType CELL\nLINE Normal 0 0 8 8\n", "at least one PIN"),
            (replace(fixture, "PIN 80 24 NONE 0" => "PIN 80 24 NONE"), "PIN"),
            (replace(fixture, "PIN 80 24 NONE 0" => "PIN 80 NaN NONE 0"), "finite"),
            (replace(fixture, "PIN 80 24 NONE 0" => "PIN 80 24 mystery 0"), "alignment"),
            (replace(fixture, "TEXT 40 24 Center 2 Author-owned <symbol> label" => "TEXT 40 24 Center 2"), "TEXT"),
            (replace(fixture, "TEXT 40 24 Center 2" => "TEXT 40 24 Center 9"), "text size"),
            (replace(fixture, "WINDOW 0 800 800 Left 2" => "WINDOW 0 800 Left 2"), "WINDOW"),
            (replace(fixture, "SYMATTR Prefix R" => "SYMATTR Prefix"), "SYMATTR"),
        ]
        for (input, message) in invalid
            error = try
                read_asy(IOBuffer(input); source="synthetic.asy")
                nothing
            catch exception
                exception
            end
            @test error isa ArgumentError
            rendered = sprint(showerror, error)
            @test occursin("ASY synthetic.asy:", rendered)
            @test occursin(message, rendered)
        end
    end

    @testset "Explicit local file loading" begin
        directory = joinpath(@__DIR__, ".symbols-fixtures")
        @test !ispath(directory)
        mkdir(directory)
        try
            for filename in ("res.asy", "ind.asy", "cap.asy", "voltage.asy",
                             "current.asy", "diode.asy", "custom.asy")
                write(joinpath(directory, filename), fixture)
            end
            @test read_asy(joinpath(directory, "custom.asy")).name == "custom"
            loaded = load_ltspice_symbols(directory)
            @test loaded isa Dict{Symbol,CircuitSymbol}
            @test Set(keys(loaded)) == Set((:R, :L, :C, :V, :I, :D))
            @test loaded[:R].name == "res"
            @test only(load_ltspice_symbols(directory; mapping=Dict(:Q => "custom.asy"))).first == :Q
            @test isempty(load_ltspice_symbols(directory; mapping=Dict{Symbol,String}()))
            @test_throws ArgumentError read_asy(joinpath(directory, "absent.asy"))
            @test_throws ArgumentError load_ltspice_symbols(joinpath(directory, "absent"))
            @test_throws ArgumentError load_ltspice_symbols(directory; mapping=Dict(:R => "absent.asy"))
            @test_throws ArgumentError load_ltspice_symbols(directory; mapping=Dict("R" => "res.asy"))
            @test_throws ArgumentError load_ltspice_symbols(directory; mapping=Dict(:R => 5))
            rm(joinpath(directory, "res.asy"))
            @test_throws ArgumentError load_ltspice_symbols(directory)
            write(joinpath(directory, "res.asy"), "Version 3\n")
            @test_throws ArgumentError load_ltspice_symbols(directory)
        finally
            rm(directory; recursive=true)
        end
    end
end
