using NetlistSchematics

netlist = parse_netlist("""
.title Styled RLC schematic
Vdrive source 0 AC 1
Rsource source input 50
Lres input output 1u
Cres output 0 1p
Rload output 0 100
.end
""")

style = SchematicStyle(color="#25364a", lw=5.4, text_color="#25364a",
                       net_label_color="#436071", background="#f6f8fa")
element_styles = Dict(
    "Rsource" => ElementStyle(color="#cf5c36", text_color="#a13b20", lw=7),
    "Lres" => ElementStyle(color="#296eb4", text_color="#205487"),
    "Cres" => ElementStyle(color="#14866d", text_color="#116b57"),
)
net_styles = Dict(
    "source" => ElementStyle(color="#cf5c36"),
    "output" => ElementStyle(color="#14866d", text_color="#116b57", lw=6),
    "0" => ElementStyle(color="#667482", lw=4),
)

schematic = layout_schematic(netlist; style, element_styles)
output = joinpath(@__DIR__, "output", "styled_rlc.svg")
mkpath(dirname(output))
write_svg(output, schematic; style, element_styles, net_styles)
println("Styled schematic: $output")
