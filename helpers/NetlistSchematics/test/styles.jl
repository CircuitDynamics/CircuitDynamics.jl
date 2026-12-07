@testset "Schematic styling" begin
    text = "V1 input 0 AC 1\nR1 input out 50\nC1 out 0 1p"
    schematic = layout_schematic(parse_netlist(text))
    @test SchematicStyle().lw == 3*1.8
    @test SchematicStyle().font_scale == 2
    @test occursin(".component-name{font-size:26.0px}", render_svg(schematic))
    @test occursin(".component-value,.symbol-text{font-size:24.0px}", render_svg(schematic))
    @test occursin(".net-label,.port{font-size:22.0px}", render_svg(schematic))
    @test occursin(".wire,.symbol{stroke-width:5.4}", render_svg(schematic))
    @test occursin(".wire,.symbol{stroke-width:10.8}", render_svg(schematic; grid_size=24))

    style = SchematicStyle(color="#123456", lw=4, text_color="navy",
        net_label_color="purple", background="#f0f0f0", opacity=0.8)
    elements = Dict("r1" => ElementStyle(color="red", lw=7, text_color="maroon", opacity=0.4),
                    "V1" => ElementStyle(text_color="orange"))
    nets = Dict("OUT" => ElementStyle(color="green", lw=8, text_color="olive", opacity=0.6),
                "0" => ElementStyle(color="gray", lw=3))
    svg = render_svg(schematic; style, element_styles=elements, net_styles=nets)
    @test occursin(".wire,.symbol{stroke-width:4.0}", svg)
    @test occursin("fill=\"#f0f0f0\"", svg)
    resistor = match(r"<g data-component=\"R1\".*?</g>"s, svg).match
    source = match(r"<g data-component=\"V1\".*?</g>"s, svg).match
    capacitor = match(r"<g data-component=\"C1\".*?</g>"s, svg).match
    @test occursin("stroke:red;stroke-width:7.0", resistor)
    @test occursin("opacity=\"0.4\"", resistor)
    @test occursin("stroke:#123456;stroke-width:4.0", source)
    @test occursin("class=\"symbol-text\" style=\"fill:orange;font-size:24.0px\"", source)
    @test occursin("stroke:#123456;stroke-width:4.0", capacitor)
    @test occursin("opacity=\"0.8\"", capacitor)
    @test occursin(r"<text class=\"component-name\" style=\"fill:maroon;font-size:26.0px\"[^>]*>R1</text>", svg)
    @test occursin(r"<text class=\"net-label\" style=\"fill:olive\"[^>]*>out</text>", svg)
    @test occursin("data-net=\"out\" style=\"stroke:green;stroke-width:8.0\" opacity=\"0.6\"", svg)
    @test occursin("class=\"symbol ground\" style=\"stroke:gray;stroke-width:3.0\"", svg)
    @test occursin("stroke:red;stroke-width:14.0",
        render_svg(schematic; style, element_styles=elements, grid_size=24))
    @test svg == netlist_to_svg(text; style, element_styles=elements, net_styles=nets)
    io = IOBuffer()
    write_svg(io, schematic; style, element_styles=elements, net_styles=nets)
    @test String(take!(io)) == svg
    mktempdir() do directory
        path = joinpath(directory, "styled.svg")
        write_svg(path, schematic; style, element_styles=elements, net_styles=nets)
        @test read(path, String) == svg
    end
    @test validate_schematic(schematic)

    crossing = layout_schematic(parse_netlist(tank_tree(2)); strategy=:flat)
    @test hierarchy_crossings(crossing) > 0
    allnets = Dict(net => ElementStyle(color="red", lw=8, opacity=0.6) for net in crossing.graph.nets)
    crossed_svg = render_svg(crossing; style, net_styles=allnets)
    bridges = collect(eachmatch(r"<path class=\"wire bridge\"[^>]*/>", crossed_svg))
    @test !isempty(bridges)
    @test all(bridge -> occursin("stroke:red;stroke-width:8.0", bridge.match) &&
              occursin("opacity=\"0.6\"", bridge.match), bridges)
    @test occursin("style=\"stroke:#f0f0f0;stroke-width:11.2\"", crossed_svg)
    junctions = collect(eachmatch(r"<circle class=\"junction\"[^>]*/>", crossed_svg))
    @test !isempty(junctions)
    @test all(j -> occursin("r=\"6.4\"", j.match) &&
              occursin("style=\"fill:red\"", j.match), junctions)

    opaque = layout_schematic(parse_netlist(".subckt Box in out\n.ends Box\nX1 a b Box"))
    opaque_svg = render_svg(opaque; element_styles=Dict("x1" => ElementStyle(
        color="#abc", text_color="teal", lw=6)))
    @test occursin("stroke:#abc;stroke-width:6.0", opaque_svg)
    @test occursin("class=\"symbol-text\" style=\"fill:teal;font-size:24.0px\"", opaque_svg)

    for bad in (0, -1, Inf, NaN, "wide")
        @test_throws ArgumentError SchematicStyle(lw=bad)
        @test_throws ArgumentError ElementStyle(lw=bad)
    end
    for bad in (-0.1, 1.1, Inf, NaN, "opaque")
        @test_throws ArgumentError SchematicStyle(opacity=bad)
        @test_throws ArgumentError ElementStyle(opacity=bad)
    end
    for bad in ("unknowncolor", "#12", "#12345g", "red;fill:blue", "\"><script>", 42)
        @test_throws ArgumentError SchematicStyle(color=bad)
        @test_throws ArgumentError SchematicStyle(background=bad)
        @test_throws ArgumentError SchematicStyle(text_color=bad)
        @test_throws ArgumentError ElementStyle(color=bad)
    end
    @test SchematicStyle(color="RED", opacity=0).color == "RED"
    @test_throws ArgumentError render_svg(schematic; element_styles=Dict("missing" => ElementStyle()))
    @test_throws ArgumentError render_svg(schematic; net_styles=Dict("missing" => ElementStyle()))
    @test_throws ArgumentError render_svg(schematic; element_styles=Dict("R1" => 7))
    @test_throws ArgumentError render_svg(schematic; net_styles=Dict(:out => ElementStyle()))
    @test_throws ArgumentError render_svg(schematic; element_styles=["R1"])
    @test_throws ArgumentError render_svg(schematic;
        element_styles=Dict("R1" => ElementStyle(), "r1" => ElementStyle()))
    @test_throws ArgumentError render_svg(schematic;
        style=SchematicStyle(lw=floatmax(Float64)), grid_size=24)

    large_style = SchematicStyle(component_scale=3, font_scale=2)
    sizes = Dict("R1" => ElementStyle(component_scale=2, font_scale=1.75))
    large = layout_schematic(parse_netlist(text); style=large_style, element_styles=sizes)
    large_svg = render_svg(large)
    @test validate_schematic(large)
    @test occursin(".component-value,.symbol-text{font-size:24.0px}", large_svg)
    @test occursin("fill:#172b3e;font-size:21.0px", large_svg)
    @test large_svg == netlist_to_svg(text; style=large_style, element_styles=sizes)
    @test all(p -> all(pin -> all(isinteger, pin), p.pins), large.placements)
    @test large.placements[2].symbol.component_scale == 2
    @test large.placements[1].symbol.component_scale == 3
    @test large.placements[2].symbol.font_scale == 1.75
    @test NetlistSchematics._label_bounds(large.graph.netlist.components[1],
        large.placements[1].label, 2)[3] >
        NetlistSchematics._label_bounds(large.graph.netlist.components[1],
        large.placements[1].label, 1)[3]
    @test_throws r"new layout_schematic" render_svg(schematic; style=SchematicStyle(font_scale=3))
    @test_throws r"scale changes require" render_svg(schematic;
        element_styles=Dict("R1" => ElementStyle(component_scale=3)))
    for bad in (0, -1, 1.5, 9, Inf)
        @test_throws ArgumentError SchematicStyle(component_scale=bad)
        @test_throws ArgumentError ElementStyle(component_scale=bad)
    end
    for bad in (0, -1, 0.1, 5, NaN, Inf)
        @test_throws ArgumentError SchematicStyle(font_scale=bad)
        @test_throws ArgumentError ElementStyle(font_scale=bad)
    end
    @test_throws r"net_styles cannot" render_svg(schematic;
        net_styles=Dict("out" => ElementStyle(font_scale=2)))
    @test occursin("font-size:48.0px",
        netlist_to_svg("R1 a b 1k"; style=SchematicStyle(font_scale=4, component_scale=4)))
    label_component = Component("R1", :R, ["a", "b"], "1k", 1)
    @test NetlistSchematics._label_bounds(label_component, (0, 0), 2) == (0, -2, 4, 4)
    multiline = Component("R1", :R, ["a", "b"], repeat("a", 48), 1)
    @test NetlistSchematics._label_bounds(multiline, (0, 0), 2) == (0, -2, 33, 7)
    @test NetlistSchematics._text_pitch(2) == 3
    compact_text = "Vdrive source 0 AC 1\nRsource source input 50\nLres input output 1u\nCres output 0 1p\nRload output 0 100"
    compact = layout_schematic(parse_netlist(compact_text))
    @test sum(length(r.edges) for r in compact.routes) <= 0.9*83
    @test validate_schematic(compact)
    @test occursin("font-size:26.0px", render_svg(compact))
    @test compact.bounds[4]-compact.bounds[2] <= 0.95*62
    for font_scale in (1.5, 2, 3, 4)
        short = layout_schematic(parse_netlist("R1 out 0 1k"); style=SchematicStyle(; font_scale))
        @test validate_schematic(short)
        @test occursin(">out</text>", render_svg(short))
    end
end
