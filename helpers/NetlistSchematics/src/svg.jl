_xml(value) = replace(string(value), '&' => "&amp;", '<' => "&lt;",
                      '>' => "&gt;", '"' => "&quot;", '\'' => "&apos;")
_num(value) = string(round(Float64(value); digits=4))

function _netlist_metadata(netlist)
    lines = [d.text for d in netlist.directives]
    for definition in sort!(collect(values(netlist.subcircuits)); by=d -> (d.line, lowercase(d.name)))
        header = ".subckt $(definition.name) $(join(definition.pins, " "))"
        isempty(definition.parameters) || (header *= " " * definition.parameters)
        push!(lines, header)
        append!(lines, [d.text for d in definition.body])
        push!(lines, ".ends $(definition.name)")
    end
    return join(lines, "\n")
end

function _primitive_svg(io, primitive, scale; rotation=0, text_color="#172b3e", font_scale=1.0)
    c = primitive.coords .* scale
    kind = primitive.kind
    if kind == :line
        print(io, "<path d=\"M", _num(c[1]), " ", _num(c[2]), " L", _num(c[3]), " ", _num(c[4]), "\"/>")
    elseif kind in (:rectangle, :circle)
        x, y = min(c[1], c[3]), min(c[2], c[4])
        w, h = abs(c[3]-c[1]), abs(c[4]-c[2])
        if kind == :rectangle
            print(io, "<rect x=\"$(_num(x))\" y=\"$(_num(y))\" width=\"$(_num(w))\" height=\"$(_num(h))\"/>")
        else
            print(io, "<ellipse cx=\"$(_num(x+w/2))\" cy=\"$(_num(y+h/2))\" rx=\"$(_num(w/2))\" ry=\"$(_num(h/2))\"/>")
        end
    elseif kind == :arc
        cx, cy = (c[1]+c[3])/2, (c[2]+c[4])/2
        rx, ry = abs(c[3]-c[1])/2, abs(c[4]-c[2])/2
        rx > 0 && ry > 0 || throw(ArgumentError("symbol arc must have nonzero radii"))
        # ASY arcs run counterclockwise on screen; supplied points select angles
        # on the bounding ellipse and need not lie precisely on that ellipse.
        a = atan((c[6]-cy)/ry, (c[5]-cx)/rx)
        b = atan((c[8]-cy)/ry, (c[7]-cx)/rx)
        sweep = mod(a-b, 2pi)
        sweep > 0 || throw(ArgumentError("symbol arc has coincident endpoint angles"))
        x1, y1 = cx+rx*cos(a), cy+ry*sin(a)
        x2, y2 = cx+rx*cos(b), cy+ry*sin(b)
        print(io, "<path d=\"M$(_num(x1)) $(_num(y1)) A$(_num(rx)) $(_num(ry)) 0 $(Int(sweep > pi)) 0 $(_num(x2)) $(_num(y2))\"/>")
    elseif kind == :text
        print(io, "<text class=\"symbol-text\" style=\"fill:$text_color;font-size:$(_num(scale*font_scale))px\" x=\"$(_num(c[1]))\" y=\"$(_num(c[2]))\" transform=\"rotate($(-rotation) $(_num(c[1])) $(_num(c[2])))\">", _xml(primitive.text), "</text>")
    else
        throw(ArgumentError("unsupported SVG symbol primitive '$kind'"))
    end
end

function _net_labels(schematic, occupied; font_scale=schematic.style.font_scale)
    blocked, _, _, _ = _routing_geometry(schematic.graph, schematic.placements; blocks=schematic.blocks)
    unavailable = union(blocked, Set(keys(occupied)))
    labels = Tuple{String,GridPoint,NTuple{4,Int}}[]
    for route in schematic.routes
        route.net == "0" && continue
        isempty(route.terminals) && continue
        width = max(3, ceil(Int, length(route.net)*0.62font_scale))
        halfheight = ceil(Int, font_scale)
        points = sort!(unique([point for edge in route.edges for point in edge]); by=p -> (p[2], p[1]))
        isempty(points) && append!(points, route.terminals)
        found = false
        for point in points
            for (dx, dy) in ((1, -3), (-width-1, -3), (1, 2), (-width-1, 2),
                             (3, -1), (-width-3, -1), (3, 2), (-width-3, 2),
                             (1, 5), (-width-1, 5), (1, -5), (-width-1, -5),
                             (1, halfheight+6), (-width-1, halfheight+6),
                             (1, -halfheight-6), (-width-1, -halfheight-6))
                anchor = _add(point, (dx, dy))
                box = (anchor[1], anchor[2]-halfheight, anchor[1]+width, anchor[2]+halfheight)
                cells = [(x, y) for x in box[1]:box[3] for y in box[2]:box[4]]
                if all(cell -> !(cell in unavailable), cells) &&
                   schematic.bounds[1] < box[1] && box[3] < schematic.bounds[3] &&
                   schematic.bounds[2]+max(6, ceil(Int, 1.5font_scale)+3) < box[2] &&
                   box[4] < schematic.bounds[4]
                    push!(labels, (route.net, anchor, box))
                    union!(unavailable, cells)
                    found = true
                    break
                end
            end
            found && break
        end
        found || throw(RoutingError("cannot place a readable label for net '$(route.net)'; use show_net_labels=false"))
    end
    return labels
end

"""
    render_svg(schematic; grid_size=12, show_grid=false, show_net_labels=true,
               show_blocks=false, style=SchematicStyle(),
               element_styles=Dict(), net_styles=Dict())

Self-contained SVG with component values, net labels, local ground flags,
junction dots, and explicit bridges at nonconnecting crossings.
Colors and stroke weights can be changed after layout. Component/font scales
must match the layout settings; use layout_schematic or netlist_to_svg to reflow.
Override keys are case-insensitive; unknown names and invalid styles are rejected.
"""
function render_svg(schematic::Schematic; grid_size::Real=12, show_grid::Bool=false,
                    show_net_labels::Bool=true, show_blocks::Bool=false,
                    style::SchematicStyle=schematic.style,
                    element_styles=schematic.element_styles,
                    net_styles=Dict{String,ElementStyle}())
    isfinite(grid_size) && grid_size >= 4 || throw(ArgumentError("grid_size must be finite and at least 4"))
    validate_schematic(schematic)
    scale = Float64(grid_size)
    isfinite(scale) || throw(ArgumentError("grid_size exceeds the supported SVG numeric range"))
    components = _element_styles(element_styles,
        [c.name for c in schematic.graph.netlist.components], style, "element_styles")
    nets = _element_styles(net_styles, schematic.graph.nets, style, "net_styles";
                           text_color=style.net_label_color)
    default_component = _resolve_style(style, ElementStyle())
    default_net = _resolve_style(style, ElementStyle(); text_color=style.net_label_color)
    component_style(name) = get(components, lowercase(name), default_component)
    net_style(name) = get(nets, name, default_net)
    style.font_scale == schematic.style.font_scale ||
        throw(ArgumentError("font_scale changes require a new layout_schematic call with that style"))
    for p in schematic.placements
        name = schematic.graph.netlist.components[p.component].name
        appearance = component_style(name)
        appearance.component_scale == p.symbol.component_scale &&
            appearance.font_scale == p.symbol.font_scale ||
            throw(ArgumentError("$name: component/font scale changes require layout_schematic(...; style, element_styles)"))
    end
    all(s -> isfinite(s.lw*scale/12), [default_component; collect(values(components)); collect(values(nets))]) ||
        throw(ArgumentError("scaled line width exceeds the supported SVG numeric range"))
    b = schematic.bounds
    portlines = ["$(p.name): $(p.nodes[1]) / $(p.nodes[2])  $(p.value)" for p in schematic.graph.netlist.ports]
    fs = style.font_scale
    pitch = _text_pitch(fs)
    width, height = (b[3]-b[1])*scale, (b[4]-b[2]+pitch*length(portlines))*scale
    title = isempty(schematic.graph.netlist.title) ? "Netlist schematic" : schematic.graph.netlist.title
    width = max(width, (length(title)*0.95fs+4)*scale,
                isempty(portlines) ? 0 : (maximum(length, portlines)*0.62fs+8)*scale)
    occupied = _WireOccupancy()
    for route in schematic.routes
        _occupy!(occupied, route.net, route.edges)
    end
    crossings = Set(point for (point, owners) in occupied if length(owners) == 2)
    io = IOBuffer()
    print(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$(_num(width))\" height=\"$(_num(height))\" viewBox=\"$(_num(b[1]*scale)) $(_num(b[2]*scale)) $(_num(width)) $(_num(height))\" role=\"img\" aria-labelledby=\"schematic-title schematic-desc\">")
    print(io, "<title id=\"schematic-title\">", _xml(title), "</title><desc id=\"schematic-desc\">Graph-derived circuit schematic. Dots join wires; bridges do not. All ground flags denote net 0.</desc>")
    print(io, "<metadata>", _xml(_netlist_metadata(schematic.graph.netlist)), "</metadata>")
    print(io, """<style>
    .wire,.symbol{fill:none;stroke:$(style.color);stroke-linecap:round;stroke-linejoin:round}
    text{font-family:ui-monospace,Menlo,Consolas,monospace;fill:$(style.text_color);stroke:none}
    .component-name{font-weight:700;font-size:13px}.component-value{font-size:12px}
    .net-label{fill:$(style.net_label_color);font-size:11px}.symbol-text{font-size:12px;text-anchor:middle;dominant-baseline:middle}
    .heading{font-family:system-ui,sans-serif;font-size:18px;font-weight:600}
    .junction{fill:$(style.color)}.port{font-size:11px}
    </style>""")
    print(io, "<style>.wire,.symbol{stroke-width:$(_num(style.lw*scale/12))}.component-name{font-size:$(_num(13scale*fs/12))px}.component-value,.symbol-text{font-size:$(_num(scale*fs))px}.net-label,.port{font-size:$(_num(11scale*fs/12))px}.heading{font-size:$(_num(1.5scale*fs))px}</style>")
    print(io, "<rect x=\"$(_num(b[1]*scale))\" y=\"$(_num(b[2]*scale))\" width=\"$(_num(width))\" height=\"$(_num(height))\" fill=\"$(style.background)\"/>")
    if show_grid
        print(io, "<defs><pattern id=\"grid\" width=\"$(_num(scale))\" height=\"$(_num(scale))\" patternUnits=\"userSpaceOnUse\"><circle cx=\"0\" cy=\"0\" r=\"0.7\" fill=\"#dfe8ed\"/></pattern></defs>")
        print(io, "<rect x=\"$(_num(b[1]*scale))\" y=\"$(_num(b[2]*scale))\" width=\"$(_num(width))\" height=\"$(_num(height))\" fill=\"url(#grid)\"/>")
    end
    if show_blocks
        for placement in schematic.blocks
            block, box = placement.block, placement.bounds
            x, y = box[1]*scale, box[2]*scale
            w, h = (box[3]-box[1])*scale, (box[4]-box[2])*scale
            print(io, "<g data-block=\"$(block.id)\"><title>", _xml(join(
                [schematic.graph.netlist.components[i].name for i in block.components], ", ")),
                "</title><rect x=\"$(_num(x))\" y=\"$(_num(y))\" width=\"$(_num(w))\" height=\"$(_num(h))\" fill=\"none\" stroke=\"#96adb9\" stroke-width=\"$(_num(style.lw*scale/21.6))\" stroke-dasharray=\"$(_num(5scale/12)) $(_num(4scale/12))\" opacity=\"$(_num(style.opacity))\"/>",
                "<text x=\"$(_num(x+scale))\" y=\"$(_num(y+2.5scale))\" style=\"font-size:$(_num(0.85scale))px;fill:#577282\">",
                _xml("$(block.kind) #$(block.id) ($(length(block.components)))"), "</text></g>")
        end
    end
    print(io, "<text class=\"heading\" x=\"$(_num((b[1]+2)*scale))\" y=\"$(_num((b[2]+max(3, ceil(Int, 1.5fs)+1))*scale))\">", _xml(title), "</text>")
    for route in schematic.routes
        appearance = net_style(route.net)
        print(io, "<g class=\"wire\" data-net=\"", _xml(route.net),
            "\" style=\"$(_stroke_style(appearance, scale))\" opacity=\"$(_num(appearance.opacity))\"><title>Net ",
            _xml(route.net), "</title><path d=\"")
        for (a, z) in route.edges
            x1, y1 = a .* scale
            x2, y2 = z .* scale
            if a[1] == z[1]
                a in crossings && (y1 += sign(z[2]-a[2])*0.65scale)
                z in crossings && (y2 += sign(a[2]-z[2])*0.65scale)
            end
            print(io, "M$(_num(x1)) $(_num(y1)) L$(_num(x2)) $(_num(y2)) ")
        end
        print(io, "\"/></g>")
    end
    for point in sort!(collect(crossings))
        x, y = point .* scale
        net = only(name for (name, directions) in occupied[point] if 2 in directions && 4 in directions)
        appearance = net_style(net)
        mask_width = (appearance.lw+3.2)*scale/12
        print(io, "<path class=\"wire bridge-mask\" d=\"M$(_num(x)) $(_num(y-0.65scale)) Q$(_num(x+0.9scale)) $(_num(y)) $(_num(x)) $(_num(y+0.65scale))\" style=\"stroke:$(style.background);stroke-width:$(_num(mask_width))\"/>")
        print(io, "<path class=\"wire bridge\" data-bridge-net=\"", _xml(net), "\" d=\"M$(_num(x)) $(_num(y-0.65scale)) Q$(_num(x+0.9scale)) $(_num(y)) $(_num(x)) $(_num(y+0.65scale))\" style=\"$(_stroke_style(appearance, scale))\" opacity=\"$(_num(appearance.opacity))\"/>")
    end
    for (point, owners) in occupied
        if length(owners) == 1 && length(only(values(owners))) >= 3
            appearance = net_style(only(keys(owners)))
            radius = max(0.25scale, 0.8appearance.lw*scale/12)
            print(io, "<circle class=\"junction\" cx=\"$(_num(point[1]*scale))\" cy=\"$(_num(point[2]*scale))\" r=\"$(_num(radius))\" style=\"fill:$(appearance.color)\" opacity=\"$(_num(appearance.opacity))\"/>")
        end
    end
    for point in schematic.grounds
        x, y = point .* scale
        appearance = net_style("0")
        print(io, "<g class=\"symbol ground\" style=\"$(_stroke_style(appearance, scale))\" opacity=\"$(_num(appearance.opacity))\"><title>Ground: net 0</title><path d=\"M$(_num(x)) $(_num(y)) v$(_num(scale)) m$(_num(-1.5scale)) 0 h$(_num(3scale)) m$(_num(-2.5scale)) $(_num(0.65scale)) h$(_num(2scale)) m$(_num(-1.5scale)) $(_num(0.65scale)) h$(_num(scale))\"/></g>")
    end
    for p in schematic.placements
        c = schematic.graph.netlist.components[p.component]
        appearance = component_style(c.name)
        print(io, "<g data-component=\"", _xml(c.name), "\" opacity=\"$(_num(appearance.opacity))\"><title>", _xml("$(c.name) $(join(c.nodes, " ")) $(c.value)"), "</title>")
        print(io, "<g class=\"symbol\" style=\"$(_stroke_style(appearance, scale))\" transform=\"translate($(_num(p.origin[1]*scale)) $(_num(p.origin[2]*scale))) rotate($(p.rotation))\">")
        for primitive in p.symbol.primitives
            _primitive_svg(io, primitive, scale; rotation=p.rotation,
                text_color=appearance.text_color, font_scale=p.symbol.font_scale)
        end
        print(io, "</g>")
        x, y = p.label .* scale
        print(io, "<text class=\"component-name\" style=\"$(_text_style(appearance));font-size:$(_num(13scale*appearance.font_scale/12))px\" x=\"$(_num(x))\" y=\"$(_num(y))\">", _xml(c.name), "</text>")
        for (i, line) in enumerate(_value_lines(c.value))
            print(io, "<text class=\"component-value\" style=\"$(_text_style(appearance));font-size:$(_num(scale*appearance.font_scale))px\" x=\"$(_num(x))\" y=\"$(_num(y+_text_pitch(appearance.font_scale)*i*scale))\">", _xml(line), "</text>")
        end
        print(io, "</g>")
    end
    if show_net_labels
        for (net, anchor, _) in _net_labels(schematic, occupied; font_scale=fs)
            appearance = net_style(net)
            print(io, "<text class=\"net-label\" style=\"$(_text_style(appearance))\" opacity=\"$(_num(appearance.opacity))\" x=\"$(_num(anchor[1]*scale))\" y=\"$(_num(anchor[2]*scale))\">", _xml(net), "</text>")
        end
    end
    for (i, line) in enumerate(portlines)
        print(io, "<text class=\"port\" x=\"$(_num((b[1]+2)*scale))\" y=\"$(_num((b[4]+pitch*i-1)*scale))\">Port ", _xml(line), "</text>")
    end
    print(io, "</svg>\n")
    return String(take!(io))
end

function write_svg(io::IO, schematic::Schematic; kwargs...)
    write(io, render_svg(schematic; kwargs...))
    return io
end
function write_svg(path::AbstractString, schematic::Schematic; kwargs...)
    svg = render_svg(schematic; kwargs...)
    open(path, "w") do io
        write(io, svg)
    end
    return path
end

"""Render netlist text (not a filename); use read_netlist for files."""
function netlist_to_svg(text::AbstractString; title_line::Bool=false,
                        symbols=Dict{Symbol,CircuitSymbol}(), max_search::Integer=200_000,
                        strategy::Symbol=:auto,
                        style::SchematicStyle=SchematicStyle(),
                        element_styles=Dict{String,ElementStyle}(),
                        kwargs...)
    return render_svg(layout_schematic(parse_netlist(text; title_line);
        symbols, max_search, strategy, style, element_styles); kwargs...)
end
