const _STEPS = ((1, 0), (0, 1), (-1, 0), (0, -1))
_add(a::GridPoint, b::GridPoint) = (a[1] + b[1], a[2] + b[2])
_edge(a::GridPoint, b::GridPoint) = isless(a, b) ? (a, b) : (b, a)
_distance(a::GridPoint, b::GridPoint) = abs(a[1] - b[1]) + abs(a[2] - b[2])

function _rotate(point, rotation)
    x, y = point
    rotation == 0 && return (x, y)
    rotation == 90 && return (-y, x)
    rotation == 180 && return (-x, -y)
    rotation == 270 && return (y, -x)
    throw(ArgumentError("rotation must be 0, 90, 180, or 270"))
end

function _symbol_bounds(symbol, rotation)
    points = Tuple{Float64,Float64}[_rotate(pin.point, rotation) for pin in symbol.pins]
    for primitive in symbol.primitives
        coords = primitive.coords
        for i in 1:2:length(coords)
            push!(points, _rotate((coords[i], coords[i+1]), rotation))
        end
    end
    isempty(points) && throw(ArgumentError("symbol $(symbol.name) has no geometry"))
    return (floor(Int, minimum(first, points)), floor(Int, minimum(last, points)),
            ceil(Int, maximum(first, points)), ceil(Int, maximum(last, points)))
end

function _value_lines(value::String; width=24)
    isempty(value) && return String[]
    chars = collect(value)
    return [String(chars[i:min(i+width-1, end)]) for i in 1:width:length(chars)]
end

_text_pitch(font_scale) = ceil(Int, 1.5font_scale)
_text_descent(font_scale) = ceil(Int, 0.5font_scale)

function _label_bounds(component, label, font_scale=1.0)
    lines = [component.name; _value_lines(component.value)]
    width = max(4, ceil(Int, maximum(length, lines) * 0.68font_scale))
    return (label[1], label[2]-ceil(Int, font_scale), label[1]+width,
            label[2]+_text_pitch(font_scale)*(length(lines)-1)+_text_descent(font_scale))
end

function _placement(index, component, symbol, origin, rotation)
    length(symbol.pins) == length(component.nodes) ||
        throw(ArgumentError("$(component.name): symbol $(symbol.name) has $(length(symbol.pins)) pins, netlist has $(length(component.nodes))"))
    sort([pin.order for pin in symbol.pins]) == collect(1:length(component.nodes)) ||
        throw(ArgumentError("$(component.name): symbol pin order must be contiguous from 1"))
    pins = GridPoint[]
    for pin in sort(symbol.pins; by=p -> p.order)
        x, y = _rotate(pin.point, rotation)
        isinteger(x) && isinteger(y) ||
            throw(ArgumentError("$(component.name): symbol pin $(pin.order) is off the routing grid"))
        push!(pins, (origin[1]+Int(x), origin[2]+Int(y)))
    end
    allunique(pins) || throw(ArgumentError("$(component.name): symbol pins occupy the same grid point"))
    b = _symbol_bounds(symbol, rotation)
    bounds = (b[1]+origin[1], b[2]+origin[2], b[3]+origin[1], b[4]+origin[2])
    vertical = length(pins) == 2 && abs(pins[1][2]-pins[2][2]) > abs(pins[1][1]-pins[2][1])
    fs = symbol.font_scale
    label = vertical ? (bounds[3]+3, origin[2]-ceil(Int, 2fs)) :
            (bounds[1], bounds[2]-_text_pitch(fs)*length(_value_lines(component.value))-_text_descent(fs)-2)
    return Placement(index, symbol, origin, rotation, pins, bounds, label)
end

_overlap(a, b; gap=2) =
    a[1] <= b[3]+gap && b[1] <= a[3]+gap && a[2] <= b[4]+gap && b[2] <= a[4]+gap

function _occupied_bounds(placement, component)
    b, l = placement.bounds, _label_bounds(component, placement.label, placement.symbol.font_scale)
    return (min(b[1], l[1]), min(b[2], l[2]), max(b[3], l[3]), max(b[4], l[4]))
end

function _net_order(graph)
    adjacency = Dict(net => Set{String}() for net in graph.nets if net != "0")
    for component in graph.netlist.components
        nodes = unique(filter(!=("0"), component.nodes))
        for a in nodes, b in nodes
            a != b && push!(adjacency[a], b)
        end
    end
    preferred = String[]
    for port in graph.netlist.ports, net in port.nodes
        net != "0" && push!(preferred, net)
    end
    for component in graph.netlist.components
        if component.kind in (:V, :I)
            append!(preferred, filter(!=("0"), component.nodes))
        end
    end
    append!(preferred, sort(collect(keys(adjacency)); by=n -> (length(adjacency[n]), n)))
    groups = Vector{Vector{String}}()
    seen = Set{String}()
    for root in preferred
        root in seen && continue
        queue = [root]
        push!(seen, root)
        for net in queue
            for other in sort(collect(adjacency[net]))
                if !(other in seen)
                    push!(seen, other)
                    push!(queue, other)
                end
            end
        end
        push!(groups, queue)
    end
    return groups
end

function _tree_placements(graph, group, members, chosen, primary_rotations, base_y)
    components = graph.netlist.components
    adjacency = Dict(net => Tuple{String,Int}[] for net in group)
    shunts = Dict(net => Int[] for net in group)
    edge_count = 0
    for index in members
        c = components[index]
        length(c.nodes) == 2 && c.kind != :X || return nothing
        a, b = c.nodes
        if a == "0" || b == "0"
            net = a == "0" ? b : a
            net == "0" && return nothing
            push!(shunts[net], index)
        elseif a == b
            return nothing
        else
            push!(adjacency[a], (b, index))
            push!(adjacency[b], (a, index))
            edge_count += 1
        end
    end
    root = first(group)
    edge_count == length(group)-1 || return nothing
    (length(adjacency[root]) > 1 || any(neighbors -> length(neighbors) > 2, values(adjacency))) ||
        return nothing

    parent = Dict(root => "")
    children = Dict(net => Tuple{String,Int}[] for net in group)
    depth = Dict(root => 0)
    order = [root]
    for net in order
        for (other, index) in sort(adjacency[net]; by=last)
            other == parent[net] && continue
            haskey(parent, other) && return nothing
            parent[other] = net
            depth[other] = depth[net]+1
            push!(children[net], (other, index))
            push!(order, other)
        end
    end
    length(order) == length(group) || return nothing
    any(net -> net != root && !isempty(children[net]) && !isempty(shunts[net]), group) &&
        return nothing

    horizontal_gap, row_gap = 24, 20
    for index in members
        c = components[index]
        p = _placement(index, c, chosen[index], (0, 0), primary_rotations[index])
        b = _occupied_bounds(p, c)
        horizontal_gap = max(horizontal_gap, b[3]-b[1]+8)
        row_gap = max(row_gap, max(b[4], p.bounds[4]+7)-b[2]+3)
    end
    isodd(horizontal_gap) && (horizontal_gap += 1)
    isodd(row_gap) && (row_gap += 1)

    leaf_start = Dict{String,Int}()
    low, high = Dict{String,Int}(), Dict{String,Int}()
    stack = [root]
    cursor = base_y
    while !isempty(stack)
        net = pop!(stack)
        if isempty(children[net])
            rows = max(1, length(shunts[net]))
            leaf_start[net] = cursor
            low[net], high[net] = cursor, cursor+(rows-1)*row_gap
            cursor += rows*row_gap
        else
            append!(stack, [child for (child, _) in reverse(children[net])])
        end
    end
    for net in reverse(order)
        if !isempty(children[net])
            low[net] = minimum(low[child] for (child, _) in children[net])
            high[net] = maximum(high[child] for (child, _) in children[net])
        end
    end
    centers = Dict(net => (low[net]+high[net]) ÷ 2 for net in group)
    placements = Placement[]
    for net in order
        for (child, index) in children[net]
            c = components[index]
            rotation = mod(primary_rotations[index] + (c.nodes[1] == net ? 0 : 180), 360)
            origin = (depth[net]*horizontal_gap+horizontal_gap÷2, centers[child])
            push!(placements, _placement(index, c, chosen[index], origin, rotation))
        end
        for (row, index) in enumerate(shunts[net])
            c = components[index]
            if net == root
                rotation = mod(primary_rotations[index] + (c.nodes[1] == "0" ? 270 : 90), 360)
                origin = (-row*horizontal_gap, centers[net]+10)
            else
                rotation = mod(primary_rotations[index] + (c.nodes[1] == "0" ? 180 : 0), 360)
                origin = (depth[net]*horizontal_gap+horizontal_gap÷2,
                          leaf_start[net]+(row-1)*row_gap)
            end
            push!(placements, _placement(index, c, chosen[index], origin, rotation))
        end
    end
    return placements
end

function _primary_rotation(symbol)
    length(symbol.pins) == 2 || return 0
    pins = sort(symbol.pins; by=p -> p.order)
    dx = pins[2].point[1]-pins[1].point[1]
    dy = pins[2].point[2]-pins[1].point[2]
    return abs(dx) >= abs(dy) ? (dx >= 0 ? 0 : 180) : (dy >= 0 ? 270 : 90)
end

function _clear_component_row(index, component, symbol, origin, rotation,
                              placements, components; upward, gap)
    function row_bounds(p, c)
        box = _occupied_bounds(p, c)
        # Ground flags extend below the symbol's own bounds.
        bottom = "0" in c.nodes ? max(box[4], p.bounds[4]+8) : box[4]
        return (box[1], box[2], box[3], bottom)
    end
    trial = _placement(index, component, symbol, origin, rotation)
    while true
        box = row_bounds(trial, component)
        conflicts = [row_bounds(p, components[p.component]) for p in placements
                     if _overlap(row_bounds(p, components[p.component]), box; gap)]
        isempty(conflicts) && return trial
        dy = upward ? minimum(b -> b[2], conflicts)-box[4]-gap-1 :
                      maximum(b -> b[4], conflicts)-box[2]+gap+1
        trial = _placement(index, component, symbol, _add(trial.origin, (0, dy)), rotation)
    end
end

function _place_components(graph, symbols; tree_layout=true)
    components = graph.netlist.components
    chosen = [_component_symbol(c, graph.netlist, symbols) for c in components]
    primary_rotations = _primary_rotation.(chosen)
    groups = _net_order(graph)
    # Components with only ground pins remain visible rather than disappearing.
    any(c -> all(==("0"), c.nodes), components) && push!(groups, ["0"])
    placements = Placement[]
    base_y = 0
    for group in groups
        members = findall(c -> any(n -> n in group, filter(!=("0"), c.nodes)) ||
                         (group == ["0"] && all(==("0"), c.nodes)), components)
        isempty(members) && continue
        tree = tree_layout ? _tree_placements(graph, group, members, chosen, primary_rotations, base_y) : nothing
        if tree !== nothing
            append!(placements, tree)
            base_y = maximum(p -> _occupied_bounds(p, components[p.component])[4], tree)+32
            continue
        end
        shunts = Dict(net => Int[] for net in group)
        series = Int[]
        for index in members
            c = components[index]
            nodes = unique(filter(!=("0"), c.nodes))
            if c.kind != :X && length(c.nodes) == 2 && length(nodes) <= 1
                push!(shunts[isempty(nodes) ? "0" : only(nodes)], index)
            else
                push!(series, index)
            end
        end
        centers = Dict{String,Int}()
        shunt_positions = Dict{Int,Int}()
        cursor = 0
        for net in group
            start = cursor
            for index in shunts[net]
                c = components[index]
                rotation = mod(primary_rotations[index] + (c.nodes[1] == "0" ? 270 : 90), 360)
                trial = _placement(index, c, chosen[index], (cursor, base_y+15), rotation)
                occupied = _occupied_bounds(trial, c)
                shunt_positions[index] = cursor
                cursor += occupied[3]-occupied[1]+6
            end
            centers[net] = isempty(shunts[net]) ? cursor : (start+shunt_positions[last(shunts[net])]) ÷ 2
            cursor += 14
        end
        group_placements = Placement[]
        for index in series
            c = components[index]
            xs = [centers[n] for n in c.nodes if n != "0"]
            x = isempty(xs) ? 0 : (minimum(xs)+maximum(xs)) ÷ 2
            reversed = length(c.nodes) == 2 && c.nodes[1] != "0" && c.nodes[2] != "0" &&
                       centers[c.nodes[1]] > centers[c.nodes[2]]
            rotation = mod(primary_rotations[index] + (reversed ? 180 : 0), 360)
            trial = _clear_component_row(index, c, chosen[index], (x, base_y), rotation,
                group_placements, components; upward=true, gap=5)
            push!(group_placements, trial)
        end
        for net in group, index in shunts[net]
            c = components[index]
            rotation = mod(primary_rotations[index] + (c.nodes[1] == "0" ? 270 : 90), 360)
            trial = _clear_component_row(index, c, chosen[index],
                (shunt_positions[index], base_y+15), rotation, group_placements, components;
                upward=false, gap=4)
            push!(group_placements, trial)
        end
        append!(placements, group_placements)
        base_y = maximum(p -> _occupied_bounds(p, components[p.component])[4], group_placements)+32
    end
    return sort!(placements; by=p -> p.component)
end

function _pin_lead(placement, pin)
    b = placement.bounds
    distances = (abs(pin[1]-b[3]), abs(pin[2]-b[4]), abs(pin[1]-b[1]), abs(pin[2]-b[2]))
    direction = _STEPS[argmin(distances)]
    endpoint = direction[1] == 1 ? (b[3]+2, pin[2]) :
               direction[1] == -1 ? (b[1]-2, pin[2]) :
               direction[2] == 1 ? (pin[1], b[4]+2) : (pin[1], b[2]-2)
    points = [pin]
    while last(points) != endpoint
        push!(points, _add(last(points), direction))
    end
    return points
end

function _routing_geometry(graph, placements; blocks=BlockPlacement[])
    blocked = Set{GridPoint}()
    labels = Set{GridPoint}()
    corridors = Dict{GridPoint,String}()
    leads = Dict(net => Vector{Vector{GridPoint}}() for net in graph.nets)
    grounds = GridPoint[]
    for p in placements
        c = graph.netlist.components[p.component]
        b = p.bounds
        for x in b[1]-1:b[3]+1, y in b[2]-1:b[4]+1
            push!(blocked, (x, y))
        end
        b = _label_bounds(c, p.label, p.symbol.font_scale)
        for x in b[1]:b[3], y in b[2]:b[4]
            push!(labels, (x, y))
        end
    end
    for p in placements
        c = graph.netlist.components[p.component]
        for (pin, net) in zip(p.pins, c.nodes)
            lead = _pin_lead(p, pin)
            if net == "0"
                # Ground flags are equivalent net labels, not a global wire bus.
                tip = last(lead)
                if length(lead) > 1 && lead[end][2] < lead[end-1][2]
                    side = p.bounds[1]-3
                    while last(lead)[1] > side
                        push!(lead, _add(last(lead), (-1, 0)))
                    end
                    while last(lead)[2] < p.bounds[4]+4
                        push!(lead, _add(last(lead), (0, 1)))
                    end
                    tip = last(lead)
                elseif length(lead) > 1 && lead[end][1] != lead[end-1][1]
                    # Side-facing ground pins share a local bus below the body.
                    while last(lead)[2] < p.bounds[4]+4
                        push!(lead, _add(last(lead), (0, 1)))
                    end
                    tip = last(lead)
                end
                push!(grounds, tip)
            end
            for point in lead
                point in labels && throw(RoutingError("$(c.name): pin escape intersects a component label"))
                haskey(corridors, point) && corridors[point] != net &&
                    throw(RoutingError("$(c.name): pin escapes of different nets overlap"))
                corridors[point] = net
                delete!(blocked, point)
            end
            push!(leads[net], lead)
        end
    end
    union!(blocked, labels)
    unique!(grounds)
    for point in grounds, dx in -2:2, dy in 1:3
        push!(blocked, (point[1]+dx, point[2]+dy))
    end
    for block in blocks
        b = block.bounds
        for x in b[1]+1:b[3]-1, y in b[2]+1:b[2]+3
            push!(blocked, (x, y))
        end
        for (net, point) in block.ports
            point in blocked && throw(RoutingError("block $(block.block.id): port '$net' intersects a symbol or label"))
            haskey(corridors, point) && corridors[point] != net &&
                throw(RoutingError("block $(block.block.id): ports of different nets overlap"))
            corridors[point] = net
        end
    end
    return blocked, corridors, leads, grounds
end

const _WireOccupancy = Dict{GridPoint,Dict{String,Set{Int}}}
function _occupy!(occupied, net, edges)
    for (a, b) in edges
        direction = findfirst(==((b[1]-a[1], b[2]-a[2])), _STEPS)
        direction === nothing && throw(RoutingError("route edge is not a unit grid step"))
        opposite = mod1(direction+2, 4)
        push!(get!(Set{Int}, get!(Dict{String,Set{Int}}, occupied, a), net), direction)
        push!(get!(Set{Int}, get!(Dict{String,Set{Int}}, occupied, b), net), opposite)
    end
end
_path_edges(points) = [_edge(points[i], points[i+1]) for i in 1:length(points)-1]

function _has_foreign(occupied, point, net)
    owners = get(occupied, point, nothing)
    owners === nothing && return false
    return any(!=(net), keys(owners))
end

function _crossable(occupied, point, net, direction)
    owners = get(occupied, point, nothing)
    owners === nothing && return true
    for (owner, directions) in owners
        owner == net && continue
        straight = length(directions) == 2 &&
                   ((1 in directions && 3 in directions) || (2 in directions && 4 in directions))
        straight && !(direction in directions) || return false
    end
    return true
end

function _heap_push!(heap, item)
    push!(heap, item)
    i = length(heap)
    while i > 1
        parent = i ÷ 2
        isless(heap[parent], item) && break
        heap[i] = heap[parent]
        i = parent
    end
    heap[i] = item
end
function _heap_pop!(heap)
    result = first(heap)
    tail = pop!(heap)
    isempty(heap) && return result
    i = 1
    while 2i <= length(heap)
        child = 2i
        child < length(heap) && isless(heap[child+1], heap[child]) && (child += 1)
        isless(tail, heap[child]) && break
        heap[i] = heap[child]
        i = child
    end
    heap[i] = tail
    return result
end

function _find_path(start, targets, net, blocked, corridors, occupied, bounds, budget,
                    regions=nothing, allowed=nothing, gateways=nothing)
    State = NTuple{3,Int}
    initial = (start[1], start[2], 0)
    costs = Dict(initial => 0)
    previous = Dict{State,State}()
    heap = Tuple{Int,Int,Int,State}[]
    counter = 1
    heuristic(point) = minimum(target -> _distance(point, target), targets)
    h = heuristic(start)
    _heap_push!(heap, (h, h, counter, initial))
    expanded = Set{State}()
    while !isempty(heap)
        _, _, _, state = _heap_pop!(heap)
        state in expanded && continue
        push!(expanded, state)
        length(expanded) > budget && return nothing
        point = (state[1], state[2])
        foreign = _has_foreign(occupied, point, net)
        if point in targets && !foreign
            path = GridPoint[point]
            while haskey(previous, state)
                state = previous[state]
                push!(path, (state[1], state[2]))
            end
            return reverse!(path)
        end
        for (direction, step) in enumerate(_STEPS)
            foreign && state[3] != direction && continue
            next = _add(point, step)
            bounds[1] <= next[1] <= bounds[3] && bounds[2] <= next[2] <= bounds[4] || continue
            next in blocked && continue
            haskey(corridors, next) && corridors[next] != net && continue
            regions !== nothing && haskey(regions, next) && !(net in allowed[regions[next]]) && continue
            gateways !== nothing && haskey(regions, next) && !(next in gateways) && continue
            _crossable(occupied, next, net, direction) || continue
            next_foreign = _has_foreign(occupied, next, net)
            newstate = (next[1], next[2], direction)
            cost = costs[state] + 1 + (state[3] in (0, direction) ? 0 : 5) + (next_foreign ? 12 : 0)
            if cost < get(costs, newstate, typemax(Int))
                costs[newstate] = cost
                previous[newstate] = state
                counter += 1
                h = heuristic(next)
                # Prefer progress to the goal on equal-cost A* plateaus.
                _heap_push!(heap, (cost+h, h, counter, newstate))
            end
        end
    end
    return nothing
end

function _block_regions(blocks)
    regions = Dict{GridPoint,Int}()
    allowed = Dict{Int,Set{String}}()
    for placement in blocks
        id = placement.block.id
        allowed[id] = Set(placement.block.nets)
        b = placement.bounds
        for x in b[1]:b[3], y in b[2]:b[4]
            point = (x, y)
            haskey(regions, point) && throw(RoutingError("layout blocks overlap at $point"))
            regions[point] = id
        end
    end
    return regions, allowed
end

function _route_nets(graph, placements; max_search, blocks=BlockPlacement[])
    isempty(blocks) || return _route_hierarchical_nets(graph, placements, blocks; max_search)
    blocked, corridors, leads, grounds = _routing_geometry(graph, placements)
    occupied = _WireOccupancy()
    for net in graph.nets, lead in leads[net]
        _occupy!(occupied, net, _path_edges(lead))
    end
    allpoints = [point for net in graph.nets for lead in leads[net] for point in lead]
    append!(allpoints, collect(blocked))
    extent = (minimum(first, allpoints), minimum(last, allpoints),
              maximum(first, allpoints), maximum(last, allpoints))
    ordered = sort(filter(!=("0"), graph.nets); by=n -> (-length(leads[n]), n))
    routes = NetRoute[]
    for net in ordered
        branches = leads[net]
        if isempty(branches)
            push!(routes, NetRoute(net, Tuple{GridPoint,GridPoint}[], GridPoint[]))
            continue
        end
        edges = Set{Tuple{GridPoint,GridPoint}}(edge for lead in branches for edge in _path_edges(lead))
        tree = Set(first(branches))
        for lead in branches[2:end]
            start = last(lead)
            targets = Set(point for point in tree if !_has_foreign(occupied, point, net))
            path = nothing
            for margin in (12, 24, 48, 96)
                bounds = (extent[1]-margin, extent[2]-margin, extent[3]+margin, extent[4]+margin)
                path = _find_path(start, targets, net, blocked, corridors, occupied, bounds, max_search)
                path === nothing || break
            end
            path === nothing && throw(RoutingError("cannot route net '$net' within search budget $max_search; simplify the circuit or increase max_search"))
            added = _path_edges(path)
            union!(edges, added)
            _occupy!(occupied, net, added)
            union!(tree, path, lead)
        end
        push!(routes, NetRoute(net, sort!(collect(edges)), [first(lead) for lead in leads[net]]))
    end
    if haskey(leads, "0")
        edges = unique([edge for lead in leads["0"] for edge in _path_edges(lead)])
        push!(routes, NetRoute("0", sort!(edges), [first(lead) for lead in leads["0"]]))
    end
    return routes, grounds
end

"""
    layout_schematic(netlist; symbols=Dict(), max_search=200_000, strategy=:auto)

Choose block-aware placement for parallel groups and mixed core/tree circuits,
simple tree placement for eligible acyclic circuits, and general placement otherwise.
Use :flat for the original placement or :hierarchical to force block layout.
Ground uses local flags; different nets may cross only straight through.
This is a deterministic heuristic, not an optimal schematic reconstruction.
`style` and per-component `element_styles` apply symbol/font scaling before
placement and routing; export retains those settings.
"""
function layout_schematic(netlist::Netlist; symbols=Dict{Symbol,CircuitSymbol}(), max_search::Integer=200_000,
                          strategy::Symbol=:auto, style::SchematicStyle=SchematicStyle(),
                          element_styles=Dict{String,ElementStyle}())
    max_search > 0 || throw(ArgumentError("max_search must be positive"))
    strategy in (:auto, :flat, :hierarchical) ||
        throw(ArgumentError("strategy must be :auto, :flat, or :hierarchical"))
    _validate_symbol_mappings(symbols)
    overrides = _element_styles(element_styles, [c.name for c in netlist.components], style, "element_styles")
    symbols = _StyledSymbols(symbols, _resolve_style(style, ElementStyle()), overrides)
    graph = circuit_graph(netlist)
    if strategy == :flat
        placements = _place_components(graph, symbols; tree_layout=false)
        blocks = BlockPlacement[]
    else
        placements, blocks = _hierarchical_placements(block_hierarchy(netlist), symbols;
                                                     force=strategy == :hierarchical)
    end
    routes, grounds = _route_nets(graph, placements; max_search, blocks)
    points = [point for route in routes for edge in route.edges for point in edge]
    append!(points, [pin for p in placements for pin in p.pins])
    boxes = [_occupied_bounds(p, netlist.components[p.component]) for p in placements]
    append!(boxes, [block.bounds for block in blocks])
    top_margin = style.font_scale > 1 ? max(14, ceil(Int, 6style.font_scale)+2) : 8
    bounds = (min(minimum(first, points), minimum(b -> b[1], boxes))-6,
              min(minimum(last, points), minimum(b -> b[2], boxes))-top_margin,
              max(maximum(first, points), maximum(b -> b[3], boxes))+6,
              max(maximum(last, points), maximum(b -> b[4], boxes))+8)
    saved_styles = Dict(lowercase(name) => override for (name, override) in element_styles)
    schematic = Schematic(graph, placements, routes, grounds, bounds, blocks, style, saved_styles)
    validate_schematic(schematic)
    return schematic
end

function _route_adjacency(edges)
    adjacency = Dict{GridPoint,Vector{GridPoint}}()
    for (a, b) in edges
        push!(get!(Vector{GridPoint}, adjacency, a), b)
        push!(get!(Vector{GridPoint}, adjacency, b), a)
    end
    return adjacency
end

_reachable(edges, start) = _reachable(_route_adjacency(edges), start)
function _reachable(adjacency::Dict{GridPoint,Vector{GridPoint}}, start)
    seen = Set([start])
    queue = [start]
    for point in queue, other in get(adjacency, point, GridPoint[])
        if !(other in seen)
            push!(seen, other)
            push!(queue, other)
        end
    end
    return seen
end

"""Check all pin coverage, per-net connectivity, obstacles, and crossing semantics."""
function validate_schematic(schematic::Schematic)
    graph, placements, routes = schematic.graph, schematic.placements, schematic.routes
    sort([p.component for p in placements]) == collect(eachindex(graph.netlist.components)) ||
        throw(RoutingError("placement must cover each component exactly once"))
    Set(route.net for route in routes) == Set(graph.nets) &&
        allunique([route.net for route in routes]) ||
        throw(RoutingError("routes must cover every graph net exactly once"))
    for p in placements
        c = graph.netlist.components[p.component]
        expected = _placement(p.component, c, p.symbol, p.origin, p.rotation)
        p.pins == expected.pins && p.bounds == expected.bounds ||
            throw(RoutingError("$(c.name): placement geometry does not match its symbol"))
    end
    for i in eachindex(placements), j in i+1:length(placements)
        a, b = placements[i], placements[j]
        _overlap(_occupied_bounds(a, graph.netlist.components[a.component]),
                 _occupied_bounds(b, graph.netlist.components[b.component]); gap=0) &&
            throw(RoutingError("component bodies or labels overlap"))
    end
    _validate_blocks(schematic)
    blocked, corridors, leads, grounds = _routing_geometry(graph, placements; blocks=schematic.blocks)
    regions, allowed = _block_regions(schematic.blocks)
    local_bounds = _local_net_bounds(graph, schematic.blocks)
    by_block = Dict(b.block.id => b for b in schematic.blocks)
    Set(grounds) == Set(schematic.grounds) || throw(RoutingError("ground flags do not match ground pins"))
    occupied = _WireOccupancy()
    for route in routes
        expected = [first(lead) for lead in leads[route.net]]
        sort(expected) == sort(route.terminals) || throw(RoutingError("net $(route.net) has missing or extra terminals"))
        allunique(route.edges) || throw(RoutingError("net $(route.net) contains duplicate edges"))
        _occupy!(occupied, route.net, route.edges)
        for (a, b) in route.edges
            owner_a, owner_b = get(regions, a, 0), get(regions, b, 0)
            if owner_a != owner_b
                for (owner, point) in ((owner_a, a), (owner_b, b))
                    owner == 0 && continue
                    ports = by_block[owner].ports
                    haskey(ports, route.net) && ports[route.net] == point ||
                        throw(RoutingError("net $(route.net) crosses block $owner away from its port"))
                end
            end
        end
        for (a, b) in route.edges, point in (a, b)
            point in blocked && throw(RoutingError("net $(route.net) intersects a symbol or label"))
            haskey(corridors, point) && corridors[point] != route.net &&
                throw(RoutingError("net $(route.net) touches another net's pin"))
            haskey(regions, point) && !(route.net in allowed[regions[point]]) &&
                throw(RoutingError("net $(route.net) crosses an unrelated layout block"))
            if haskey(local_bounds, route.net)
                b = local_bounds[route.net]
                b[1] <= point[1] <= b[3] && b[2] <= point[2] <= b[4] ||
                    throw(RoutingError("internal net $(route.net) leaves its layout block"))
            end
        end
        if isempty(expected)
            isempty(route.edges) || throw(RoutingError("port-only net $(route.net) has spurious wires"))
            continue
        end
        if route.net == "0"
            adjacency = _route_adjacency(route.edges)
            seen = Set{GridPoint}()
            for terminal in expected
                terminal in seen && continue
                reachable = _reachable(adjacency, terminal)
                any(in(reachable), grounds) || throw(RoutingError("ground terminal has no ground flag"))
                union!(seen, reachable)
            end
        else
            reached = _reachable(route.edges, first(expected))
            all(in(reached), expected) || throw(RoutingError("net $(route.net) is disconnected"))
            all(edge -> edge[1] in reached && edge[2] in reached, route.edges) ||
                throw(RoutingError("net $(route.net) has disconnected wire fragments"))
            for block in schematic.blocks
                haskey(block.ports, route.net) && !(block.ports[route.net] in reached) &&
                    throw(RoutingError("net $(route.net) does not reach block $(block.block.id)'s port"))
            end
        end
    end
    for (point, owners) in occupied
        length(owners) <= 2 || throw(RoutingError("more than two nets cross at $point"))
        if length(owners) == 2
            directions = collect(values(owners))
            Set(directions) == Set([Set((1, 3)), Set((2, 4))]) ||
                throw(RoutingError("ambiguous electrical crossing at $point"))
            haskey(corridors, point) && throw(RoutingError("wire crossing at a terminal lead"))
        end
    end
    return true
end
