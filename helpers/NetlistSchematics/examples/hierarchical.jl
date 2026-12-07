include("stress.jl")
include("hierarchical_cases.jl")
using .HierarchicalCases

function external_crossings(schematic)
    occupied = NetlistSchematics._WireOccupancy()
    for route in schematic.routes
        NetlistSchematics._occupy!(occupied, route.net, route.edges)
    end
    return count(collect(occupied)) do (point, owners)
        length(owners) > 1 && !any(schematic.blocks) do block
            b = block.bounds
            block.block.kind in (:cyclic, :opaque) &&
                b[1] <= point[1] <= b[3] && b[2] <= point[2] <= b[4]
        end
    end
end

function hierarchy_example(name, title, text, style, symbols, strategy, output)
    filename = "$(name)_$(style)_$(strategy)"
    netlist = parse_netlist(".title $title\n$text\n.end")
    status, message = "passed", ""
    components = length(netlist.components)
    block_count = crossings = outside = svg_bytes = grid_width = grid_height = grid_area = wire_length = 0
    seconds = 0.0
    try
        measurement = @timed layout_schematic(netlist; symbols, strategy)
        schematic = measurement.value
        grid_width = schematic.bounds[3]-schematic.bounds[1]
        grid_height = schematic.bounds[4]-schematic.bounds[2]
        grid_area = grid_width*grid_height
        seconds = measurement.time
        crossings, _, wire_length = route_metrics(schematic)
        outside = strategy == :flat ? crossings : external_crossings(schematic)
        block_count = length(schematic.blocks)
        svg = render_svg(schematic; show_blocks=true)
        svg_bytes = sizeof(svg)
        write(joinpath(output, "$filename.svg"), svg)
    catch error
        error isa RoutingError || rethrow()
        status, message = "failed", sprint(showerror, error)
        println(stderr, "$filename FAILED: $message")
    end
    println("$filename: $status, $components components, $block_count blocks, ",
        "$crossings crossings ($outside outside cores)")
    flush(stdout)
    return (; name, title, style, strategy, filename, status, message, components,
        block_count, crossings, external_crossings=outside, grid_width, grid_height, grid_area, wire_length,
        layout_seconds=seconds, svg_bytes)
end

function hierarchy_report(results, output)
    columns = (:name, :style, :strategy, :status, :components, :block_count, :crossings,
        :external_crossings, :grid_width, :grid_height, :grid_area, :wire_length, :layout_seconds, :svg_bytes, :message)
    open(joinpath(output, "results.csv"), "w") do io
        println(io, join(string.(columns), ","))
        for row in results
            println(io, join([_csv(getproperty(row, column)) for column in columns], ","))
        end
    end
    open(joinpath(output, "gallery.html"), "w") do io
        print(io, """<!doctype html><html lang="en"><meta charset="utf-8">
        <title>Hierarchical circuit layout comparisons</title>
        <style>body{font-family:system-ui,sans-serif;margin:28px;background:#eef3f6;color:#172b3e}
        section{background:white;border:1px solid #cedbe3;border-radius:8px;padding:20px;margin:24px 0}
        .panels{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:18px}
        .drawing{height:550px;overflow:auto;border:1px solid #d7e2e8;padding:8px}
        .drawing img{display:block;max-width:100%;max-height:530px;width:auto;height:auto}
        .drawing.natural img{max-width:none;max-height:none}
        button{margin:8px 8px 8px 0;padding:6px 12px}a{color:#246980}
        .failed{color:#a52a24}table{border-collapse:collapse;background:white}
        th,td{padding:8px;border:1px solid #cedbe3}</style>
        <h1>Hierarchical, block-aware circuit layout</h1>
        <p>Parallel branches and local ground-connected groups are arranged inside dashed
        blocks. Cyclic cores keep their own layout; connecting trees use compact subtree bands
        and geometry-sized spacing instead of wide fixed columns. Compared with the
        original renderer, symbols default to 2x size, fonts to 2x, and line widths to 3x.
        Text rows and routing gutters are compact while preserving label and ground-flag clearance.
        No electrical elements are merged or removed. Dots connect wires; bridges do not.</p>
        <p>Fit shows the whole drawing. Use 100% and scroll to read component labels.
        The largest 252-component case is rendered hierarchically only.
        Cyclic cores can retain internal crossings.</p>
        <p><a href="results.csv">Measurements CSV</a></p>
        <table><tr><th>Case</th><th>Symbols</th><th>Strategy</th><th>Components</th>
        <th>Blocks</th><th>Crossings</th><th>Outside cores</th><th>Grid size</th><th>Wire length</th><th>Layout s</th><th>Status</th></tr>""")
        for r in results
            print(io, "<tr><td>", _escape(r.name), "</td><td>", _escape(r.style), "</td><td>",
                _escape(r.strategy), "</td><td>$(r.components)</td><td>$(r.block_count)</td>",
                "<td>$(r.crossings)</td><td>$(r.external_crossings)</td>",
                "<td>$(r.grid_width) x $(r.grid_height)</td>",
                "<td>$(r.wire_length)</td>",
                "<td>$(round(r.layout_seconds; digits=3))</td><td>", _escape(r.status), "</td></tr>")
        end
        print(io, "</table>")
        keys = unique([(r.name, r.title, r.style) for r in results])
        for (name, title, style) in keys
            print(io, "<section><h2>", _escape(title), " · ", _escape(style), "</h2>",
                "<p><a href=\"", _escape(name), ".cir\">Original netlist</a></p><div class=\"panels\">")
            for r in filter(r -> r.name == name && r.style == style, results)
                print(io, "<div class=\"panel\"><h3>", _escape(r.strategy), "</h3>")
                if r.status == "passed"
                    print(io, "<p>$(r.crossings) crossings; $(r.external_crossings) outside cores; ",
                        "$(r.block_count) layout blocks.</p>",
                        "<p>Grid bounds: $(r.grid_width) x $(r.grid_height) cells.</p>",
                        "<p>Wire length: $(r.wire_length) grid units.</p>",
                        "<button type=\"button\" onclick=\"this.closest('.panel').querySelector('.drawing').classList.remove('natural')\">Fit</button>",
                        "<button type=\"button\" onclick=\"this.closest('.panel').querySelector('.drawing').classList.add('natural')\">100%</button>",
                        "<a href=\"", _escape(r.filename), ".svg\">Open SVG</a>",
                        "<div class=\"drawing\"><img src=\"", _escape(r.filename),
                        ".svg\" alt=\"", _escape("$title, $(r.strategy) layout"), "\"></div>")
                else
                    print(io, "<p class=\"failed\">", _escape(r.message), "</p>")
                end
                print(io, "</div>")
            end
            print(io, "</div></section>")
        end
        print(io, "</html>\n")
    end
end

function main_hierarchical(args)
    output = joinpath(@__DIR__, "output", "hierarchical")
    styles = ["native" => Dict{Symbol,CircuitSymbol}()]
    isempty(args) || push!(styles, "ltspice" => load_ltspice_symbols(only(args)))
    mkpath(output)
    results = NamedTuple[]
    for (name, title, text) in hierarchical_cases()
        write(joinpath(output, "$name.cir"), ".title $title\n$text\n.end\n")
        strategies = name == "tank_tree_5" ? (:hierarchical,) : (:flat, :hierarchical)
        for (style, symbols) in styles, strategy in strategies
            push!(results, hierarchy_example(name, title, text, style, symbols, strategy, output))
            hierarchy_report(results, output)
        end
    end
    println("Gallery: ", joinpath(output, "gallery.html"))
    return any(r -> r.strategy == :hierarchical && r.status != "passed", results) ? 1 : 0
end

exit(main_hierarchical(ARGS))
