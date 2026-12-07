using NetlistSchematics
include("stress_cases.jl")
using .SchematicStressCases

function route_metrics(schematic)
    vertices = Dict{NTuple{2,Int},Dict{String,Set{NTuple{2,Int}}}}()
    for route in schematic.routes, (a, b) in route.edges
        push!(get!(get!(vertices, a, Dict{String,Set{NTuple{2,Int}}}()), route.net,
                   Set{NTuple{2,Int}}()), (b[1]-a[1], b[2]-a[2]))
        push!(get!(get!(vertices, b, Dict{String,Set{NTuple{2,Int}}}()), route.net,
                   Set{NTuple{2,Int}}()), (a[1]-b[1], a[2]-b[2]))
    end
    crossings = count(owners -> length(owners) == 2, values(vertices))
    bends = 0
    for owners in values(vertices), directions in values(owners)
        if length(directions) == 2
            a, b = collect(directions)
            a != (-b[1], -b[2]) && (bends += 1)
        end
    end
    return crossings, bends, sum(length(r.edges) for r in schematic.routes)
end

_escape(value) = replace(string(value), '&' => "&amp;", '<' => "&lt;",
                         '>' => "&gt;", '"' => "&quot;")
_csv(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

function run_case(name, title, text, symbols, output; max_search=200_000)
    text = ".title $title\n$text\n.end\n"
    write(joinpath(output, "$name.cir"), text)
    parse_measurement = @timed parse_netlist(text)
    netlist = parse_measurement.value
    graph = circuit_graph(netlist)
    started = time_ns()
    layout_seconds = render_seconds = 0.0
    allocated = 0
    crossings = bends = edges = width = height = svg_bytes = 0
    phase = "layout"
    status, message = "passed", ""
    try
        layout_measurement = @timed layout_schematic(netlist; symbols, max_search)
        schematic = layout_measurement.value
        layout_seconds = layout_measurement.time
        allocated += layout_measurement.bytes
        validate_schematic(schematic)
        crossings, bends, edges = route_metrics(schematic)
        width = schematic.bounds[3]-schematic.bounds[1]
        height = schematic.bounds[4]-schematic.bounds[2]
        phase = "render"
        render_measurement = @timed render_svg(schematic)
        svg = render_measurement.value
        render_seconds = render_measurement.time
        allocated += render_measurement.bytes
        svg_bytes = sizeof(svg)
        write(joinpath(output, "$name.svg"), svg)
    catch error
        error isa RoutingError || rethrow()
        status = "failed"
        message = "$phase: $(sprint(showerror, error))"
        println(stderr, "$name FAILED: $message")
        phase == "layout" && (layout_seconds = (time_ns()-started)/1e9)
        phase == "render" && (render_seconds = (time_ns()-started)/1e9-layout_seconds)
    end
    return (; name, title, max_search, components=length(netlist.components), nets=length(graph.nets),
        pins=sum(length(c.nodes) for c in netlist.components), status,
        parse_seconds=parse_measurement.time, layout_seconds, render_seconds,
        allocated_mb=status == "passed" ? allocated/2.0^20 : missing,
        crossings, bends, edges, width, height, svg_bytes, message)
end

function write_report(results, output)
    columns = (:name, :components, :nets, :pins, :status, :max_search, :parse_seconds, :layout_seconds,
               :render_seconds, :allocated_mb, :crossings, :bends, :edges, :width,
               :height, :svg_bytes, :message)
    open(joinpath(output, "results.csv"), "w") do io
        println(io, join(string.(columns), ","))
        for result in results
            println(io, join([_csv(getproperty(result, column)) for column in columns], ","))
        end
    end
    open(joinpath(output, "gallery.html"), "w") do io
        print(io, """<!doctype html><html lang="en"><meta charset="utf-8">
        <title>Large netlist schematic stress tests</title>
        <style>body{font-family:system-ui,sans-serif;margin:28px;background:#eef3f6;color:#172b3e}
        table{border-collapse:collapse;background:white}th,td{padding:8px;border:1px solid #cedbe3}
        section{background:white;padding:20px;margin:24px 0;border-radius:8px}
        .drawing{overflow:auto;max-height:650px;border:1px solid #cedbe3}
        object{display:block}code{font-family:ui-monospace,monospace}.failed{color:#a52a24}
        a{color:#246980}</style><h1>Large netlist stress tests</h1>
        <p>Generated flat SPICE circuits, not simulation results. Native symbols unless noted.
        Timings exclude a small warm-up, but may include specialization/GC.
        Allocations are total allocated bytes, not peak RAM. Failed allocations are not measured.
        Dimensions are grid cells; zero dimensions mean no layout was produced.
        Drawings keep their original scale: scroll or open an SVG and zoom.</p>
        <p><a href="results.csv">Download measurements CSV</a></p>
        <table><thead><tr><th>Case</th><th>Components</th><th>Nets</th><th>Status</th>
        <th>Layout s</th><th>SVG s</th><th>Allocated MiB</th><th>Crossings</th>
        <th>Grid size</th><th>SVG KiB</th></tr></thead><tbody>""")
        for r in results
            print(io, "<tr><td><a href=\"#", _escape(r.name), "\">", _escape(r.name),
                "</a></td><td>$(r.components)</td><td>$(r.nets)</td><td>", _escape(r.status),
                "</td><td>$(round(r.layout_seconds; digits=3))</td><td>$(round(r.render_seconds; digits=3))",
                "</td><td>$(ismissing(r.allocated_mb) ? "not measured" : round(r.allocated_mb; digits=1))</td><td>$(r.crossings)</td>",
                "<td>$(r.width) × $(r.height)</td><td>$(round(r.svg_bytes/1024; digits=1))</td></tr>")
        end
        print(io, "</tbody></table>")
        for r in results
            print(io, "<section id=\"", _escape(r.name), "\"><h2>", _escape(r.title),
                "</h2><p>Search budget: $(r.max_search) states per attempt.</p><p><a href=\"",
                _escape(r.name), ".cir\">Netlist</a>")
            if r.status == "passed"
                print(io, " · <a href=\"", _escape(r.name), ".svg\">Open full SVG</a></p>",
                    "<div class=\"drawing\"><object type=\"image/svg+xml\" data=\"",
                    _escape(r.name), ".svg\"></object></div>")
                if r.name == "tree_5" && isfile(joinpath(output, "tree_5_before.svg"))
                    before = read(joinpath(output, "tree_5_before.svg"), String)
                    old_crossings = length(collect(eachmatch(r"class=\"wire bridge\"", before))) ÷ 2
                    print(io, "<p>Tree placement comparison: $old_crossings crossings before, ",
                        "$(r.crossings) after. <a href=\"tree_5_before.svg\">Original drawing</a> · ",
                        "<a href=\"tree_5.svg\">Tree-aware drawing</a>. The new layout uses taller ",
                        "subtree bands rather than a long, flattened strip.</p>")
                end
            else
                print(io, "</p><p class=\"failed\">", _escape(r.message), "</p>")
            end
            print(io, "</section>")
        end
        print(io, "</html>\n")
    end
end

function main(args)
    output = joinpath(@__DIR__, "output", "stress")
    symbols = Dict{Symbol,CircuitSymbol}()
    max_search = 200_000
    selected = String[]
    for argument in args
        if startswith(argument, "--output=")
            output = abspath(split(argument, '='; limit=2)[2])
        elseif startswith(argument, "--symbols=")
            symbols = load_ltspice_symbols(split(argument, '='; limit=2)[2])
        elseif startswith(argument, "--max-search=")
            max_search = parse(Int, split(argument, '='; limit=2)[2])
            max_search > 0 || throw(ArgumentError("max-search must be positive"))
        else
            push!(selected, argument)
        end
    end
    cases = stress_cases()
    unknown = setdiff(selected, first.(cases))
    isempty(unknown) || throw(ArgumentError("unknown cases: $(join(unknown, ", "))"))
    isempty(selected) || filter!(case -> first(case) in selected, cases)
    mkpath(output)
    render_svg(layout_schematic(parse_netlist(ladder(2)); symbols))
    results = NamedTuple[]
    for (name, title, text) in cases
        println("Starting $name")
        flush(stdout)
        result = run_case(name, title, text, symbols, output; max_search)
        push!(results, result)
        write_report(results, output)
        println("$name: $(result.status), $(result.components) components, ",
            "$(round(result.layout_seconds; digits=3)) s layout, ",
            "$(round(result.render_seconds; digits=3)) s SVG, $(result.crossings) crossings")
        flush(stdout)
    end
    println("Report: ", joinpath(output, "gallery.html"))
    return any(r -> r.status != "passed", results) ? 1 : 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
