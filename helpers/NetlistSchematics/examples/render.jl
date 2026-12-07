using NetlistSchematics

output = joinpath(@__DIR__, "output")
mkpath(output)
netlists = normpath(joinpath(@__DIR__, "..", "..", "..", "examples", "netlists"))
cases = [
    ("driven_rlc", "rlc_driven.cir"),
    ("parallel_rlc", "parallel_rlc.cir"),
    ("coupled_resonators", "coupled_resonators.cir"),
    ("snspd_readout", "snspd_readout.cir"),
]
symbol_sets = ["native" => Dict{Symbol,CircuitSymbol}()]
isempty(ARGS) || push!(symbol_sets, "ltspice" => load_ltspice_symbols(only(ARGS)))

html = IOBuffer()
print(html, """<!doctype html><html lang="en"><meta charset="utf-8">
<title>Netlist to schematic gallery</title>
<style>body{font-family:system-ui,sans-serif;margin:32px;color:#172b3e;background:#eef3f6}
h1{margin-bottom:8px}section{background:white;border:1px solid #cedbe3;border-radius:8px;
padding:20px;margin:24px 0;overflow:auto}object{display:block;max-width:100%;height:auto}
code{font-size:13px}</style>
<h1>Netlist to schematic</h1>
<p>Automatic graph placement and rectangular-grid routing. Dots join wires; bridges do not.
All ground flags are the same net. Device values are displayed, not simulated.</p>""")
for (style, symbols) in symbol_sets, (name, filename) in cases
    netlist = read_netlist(joinpath(netlists, filename))
    schematic = layout_schematic(netlist; symbols)
    svgname = "$(name)_$(style).svg"
    write_svg(joinpath(output, svgname), schematic)
    print(html, "<section><h2>$name &middot; $style symbols</h2><p><code>$filename</code></p><object type=\"image/svg+xml\" data=\"$svgname\"></object></section>")
    println("Rendered $svgname: $(length(netlist.components)) components, $(length(schematic.routes)) nets")
end
print(html, "</html>\n")
gallery = joinpath(output, "gallery.html")
write(gallery, String(take!(html)))
println("Gallery: $gallery")
