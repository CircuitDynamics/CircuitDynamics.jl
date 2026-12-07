@testset "SVG output" begin
    text = ".title A & B <test>\nV1 input 0 AC 1\nR1 input out {gain<2}\nC1 out 0 1p"
    schematic = layout_schematic(parse_netlist(text))
    svg = render_svg(schematic)
    @test startswith(svg, "<svg ")
    @test occursin("A &amp; B &lt;test&gt;", svg)
    @test occursin("{gain&lt;2}", svg)
    @test occursin("data-component=\"R1\"", svg)
    @test occursin("data-net=\"out\"", svg)
    @test occursin("class=\"symbol ground\"", svg)
    @test !occursin("<script", svg)
    @test svg == netlist_to_svg(text)
    @test occursin("id=\"grid\"", render_svg(schematic; show_grid=true))
    @test_throws ArgumentError render_svg(schematic; grid_size=NaN)
    @test_throws ArgumentError render_svg(schematic; grid_size=0)
    @test occursin(".component-value,.symbol-text{font-size:48.0px}",
        render_svg(schematic; grid_size=24))
    @test occursin(".wire,.symbol{stroke-width:10.8}", render_svg(schematic; grid_size=24))
    io = IOBuffer()
    @test write_svg(io, schematic) === io
    @test String(take!(io)) == svg
    mktempdir() do directory
        path = joinpath(directory, "schematic.svg")
        @test write_svg(path, schematic) == path
        @test read(path, String) == svg
    end
    junction = render_svg(layout_schematic(parse_netlist("R1 a 0 1\nL1 a 0 1u\nC1 a 0 1p")))
    @test occursin("class=\"junction\"", junction)
    port = render_svg(layout_schematic(parse_netlist("R1 out 0 1k\n.port RF out 0 50")))
    @test occursin("Port RF: out / 0  50", port)
end
