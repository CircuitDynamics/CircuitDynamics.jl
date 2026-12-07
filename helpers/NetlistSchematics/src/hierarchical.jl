struct _BlockTemplate
    placements::Vector{Placement}
    bounds::NTuple{4,Int}
    ports::Dict{String,GridPoint}
end

function _subset_placements(graph, indices, symbols; tree_layout=false)
    components = graph.netlist.components[indices]
    nodes = Set(net for c in components for net in c.nodes)
    ports = filter(p -> all(n -> n in nodes, p.nodes), graph.netlist.ports)
    netlist = Netlist(graph.netlist.title, components, Directive[], ports, graph.netlist.subcircuits)
    local_placements = _place_components(circuit_graph(netlist), symbols; tree_layout)
    return [_placement(indices[p.component], graph.netlist.components[indices[p.component]],
                       p.symbol, p.origin, p.rotation) for p in local_placements]
end

function _template_bounds(placements, components)
    boxes = [_occupied_bounds(p, components[p.component]) for p in placements]
    return (minimum(b -> b[1], boxes)-4, minimum(b -> b[2], boxes)-6,
            maximum(b -> b[3], boxes)+4,
            max(maximum(b -> b[4], boxes)+4, maximum(p -> p.bounds[4]+8, placements)))
end

function _block_template(hierarchy, block, symbols, parent_net, port_order)
    components = hierarchy.graph.netlist.components
    chosen = [_component_symbol(components[i], hierarchy.graph.netlist, symbols) for i in block.components]
    placements = Placement[]
    if block.kind in (:bridge, :parallel)
        left = parent_net === nothing ? first(block.ports) : parent_net
        for (row, index) in enumerate(block.components)
            c, symbol = components[index], chosen[row]
            rotation = mod(_primary_rotation(symbol)+(c.nodes[1] == left ? 0 : 180), 360)
            y = 0
            trial = _placement(index, c, symbol, (0, y), rotation)
            if !isempty(placements)
                bottom = maximum(p -> _occupied_bounds(p, components[p.component])[4], placements)
                y = bottom+4-_occupied_bounds(trial, c)[2]
                trial = _placement(index, c, symbol, (0, y), rotation)
            end
            push!(placements, trial)
        end
        b = _template_bounds(placements, components)
        y = (first(placements).origin[2]+last(placements).origin[2]) ÷ 2
        right = only(filter(!=(left), block.ports))
        return _BlockTemplate(placements, b, Dict(left => (b[1], y), right => (b[3], y)))
    elseif block.kind == :ground
        cursor = 0
        for (row, index) in enumerate(block.components)
            c, symbol = components[index], chosen[row]
            rotation = mod(_primary_rotation(symbol)+(c.nodes[1] == "0" ? 270 : 90), 360)
            p = _placement(index, c, symbol, (cursor, 0), rotation)
            push!(placements, p)
            box = _occupied_bounds(p, c)
            cursor += box[3]-box[1]+4
        end
        b = _template_bounds(placements, components)
        net = only(block.ports)
        tips = [last(_pin_lead(p, pin)) for p in placements for
                (pin, n) in zip(p.pins, components[p.component].nodes) if n == net]
        y = minimum(last, tips)-2
        b = (b[1], min(b[2], y-4), b[3], b[4])
        return _BlockTemplate(placements, b, Dict(net => (b[1], y)))
    else
        placements = _subset_placements(hierarchy.graph, block.components, symbols)
        b = _template_bounds(placements, components)
        needed = 8length(port_order)+12
        if b[4]-b[2] < needed
            extra = needed-(b[4]-b[2])
            b = (b[1], b[2], b[3], b[4]+extra)
        end
        anchors = Dict{String,GridPoint}()
        if parent_net !== nothing
            anchors[parent_net] = (b[1], (b[2]+b[4]) ÷ 2)
        end
        for (i, net) in enumerate(port_order)
            anchors[net] = (b[3], b[2]+6+8(i-1))
        end
        return _BlockTemplate(placements, b, anchors)
    end
end

function _effective_ports(hierarchy, block)
    metadata = Set(net for port in hierarchy.graph.netlist.ports for net in port.nodes)
    return filter(block.ports) do net
        block.kind in (:bridge, :parallel, :ground) ||
            length(hierarchy.incidence[net]) > 1 || net in metadata
    end
end

function _hierarchy_needed(hierarchy, group)
    blocks = hierarchy.blocks[group]
    any(b -> b.kind == :parallel, blocks) && return true
    structural = filter(b -> b.kind in (:bridge, :parallel), blocks)
    isempty(structural) && return false
    any(b -> b.kind == :cyclic, blocks) && return true
    roots = _net_order(hierarchy.graph)
    nets = Set(net for block in blocks for net in block.nets if net != "0")
    root = first(first(filter(g -> !isdisjoint(g, nets), roots)))
    degree(net) = count(b -> net in b.ports, structural)
    branched = degree(root) > 1 || any(net -> degree(net) > 2, nets)
    for block in blocks
        block.kind == :ground || continue
        net = only(block.ports)
        length(block.components) > 1 && (degree(net) >= 2 || branched) && return true
        net == root && continue
        branched && degree(net) >= 2 && return true
    end
    return false
end

function _macro_group_layout(hierarchy, group, symbols, base_y)
    block_count = length(hierarchy.blocks)
    nets = sort!(unique([net for id in group for net in _effective_ports(hierarchy, hierarchy.blocks[id])]))
    net_ids = Dict(net => block_count+i for (i, net) in enumerate(nets))
    id_nets = Dict(id => net for (net, id) in net_ids)
    adjacency = Dict(id => Int[] for id in [group; collect(values(net_ids))])
    for id in group, net in _effective_ports(hierarchy, hierarchy.blocks[id])
        push!(adjacency[id], net_ids[net])
        push!(adjacency[net_ids[net]], id)
    end
    cyclic = filter(id -> hierarchy.blocks[id].kind == :cyclic, group)
    if !isempty(cyclic)
        root = first(sort(cyclic; by=id -> (-length(hierarchy.blocks[id].components), id)))
    elseif isempty(nets)
        root = first(group)
    else
        preferred = _net_order(hierarchy.graph)
        root_net = first(net for part in preferred for net in part if net in nets)
        root = net_ids[root_net]
    end
    parent = Dict(root => 0)
    children = Dict(id => Int[] for id in keys(adjacency))
    order = [root]
    for id in order
        for other in sort(adjacency[id])
            other == parent[id] && continue
            haskey(parent, other) && throw(RoutingError("block decomposition is not a forest"))
            parent[other] = id
            push!(children[id], other)
            push!(order, other)
        end
    end
    length(order) == length(adjacency) || throw(RoutingError("block group is disconnected"))

    templates = Dict{Int,_BlockTemplate}()
    widths, heights = Dict{Int,Int}(), Dict{Int,Int}()
    for id in order
        if id <= block_count
            parent_net = parent[id] == 0 ? nothing : id_nets[parent[id]]
            port_order = [id_nets[child] for child in children[id]]
            template = _block_template(hierarchy, hierarchy.blocks[id], symbols, parent_net, port_order)
            templates[id] = template
            widths[id] = template.bounds[3]-template.bounds[1]
            heights[id] = template.bounds[4]-template.bounds[2]
        else
            widths[id], heights[id] = 4, 4
        end
    end
    spans = Dict{Int,Int}()
    for id in reverse(order)
        child_span = sum((spans[child] for child in children[id]); init=0) +
                     4max(0, length(children[id])-1)
        spans[id] = max(heights[id]+4, child_span)
    end
    centers = Dict(root => base_y+spans[root]÷2)
    starts = Dict(root => base_y)
    for id in order
        total = sum((spans[child] for child in children[id]); init=0) +
                4max(0, length(children[id])-1)
        cursor = starts[id]+(spans[id]-total)÷2
        for child in children[id]
            starts[child] = cursor
            centers[child] = cursor+spans[child]÷2
            cursor += spans[child]+4
        end
    end
    xs = Dict(root => widths[root]÷2)
    # A wide terminal block must not widen every column in other subtrees.
    for id in order[2:end]
        ancestor = parent[id]
        xs[id] = xs[ancestor]+cld(widths[ancestor], 2)+cld(widths[id], 2)+5
    end
    placements, block_placements = Placement[], BlockPlacement[]
    for id in group
        template = templates[id]
        b = template.bounds
        dx = xs[id]-(b[1]+b[3])÷2
        dy = centers[id]-(b[2]+b[4])÷2
        for p in template.placements
            c = hierarchy.graph.netlist.components[p.component]
            push!(placements, _placement(p.component, c, p.symbol, _add(p.origin, (dx, dy)), p.rotation))
        end
        bounds = (b[1]+dx, b[2]+dy, b[3]+dx, b[4]+dy)
        anchors = Dict(net => _add(point, (dx, dy)) for (net, point) in template.ports)
        push!(block_placements, BlockPlacement(hierarchy.blocks[id], bounds, anchors))
    end
    return placements, block_placements, base_y+spans[root]+16
end

function _hierarchical_placements(hierarchy, symbols; force=false)
    needed = [force || _hierarchy_needed(hierarchy, group) for group in hierarchy.groups]
    any(needed) || return _place_components(hierarchy.graph, symbols), BlockPlacement[]
    placements, blocks = Placement[], BlockPlacement[]
    base_y = 0
    for (group, use_hierarchy) in zip(hierarchy.groups, needed)
        if use_hierarchy
            ps, bs, base_y = _macro_group_layout(hierarchy, group, symbols, base_y)
            append!(placements, ps)
            append!(blocks, bs)
        else
            indices = sort!([i for id in group for i in hierarchy.blocks[id].components])
            ps = _subset_placements(hierarchy.graph, indices, symbols; tree_layout=true)
            top = minimum(p -> _occupied_bounds(p, hierarchy.graph.netlist.components[p.component])[2], ps)
            for p in ps
                c = hierarchy.graph.netlist.components[p.component]
                push!(placements, _placement(p.component, c, p.symbol, _add(p.origin, (0, base_y-top)), p.rotation))
            end
            base_y = maximum(p -> _occupied_bounds(p, hierarchy.graph.netlist.components[p.component])[4],
                             placements)+16
        end
    end
    return sort!(placements; by=p -> p.component), sort!(blocks; by=b -> b.block.id)
end

function _local_net_bounds(graph, blocks)
    owners = Dict(index => block for block in blocks for index in block.block.components)
    bounds = Dict{String,NTuple{4,Int}}()
    for net in graph.nets
        net == "0" && continue
        terminals = graph.incidence[net]
        isempty(terminals) && continue
        all(terminal -> haskey(owners, terminal[1]), terminals) || continue
        owner = owners[first(terminals)[1]]
        if !haskey(owner.ports, net) &&
           all(terminal -> owners[terminal[1]].block.id == owner.block.id, terminals)
            bounds[net] = owner.bounds
        end
    end
    return bounds
end

function _channel_path(start, target, channel, net, blocked, corridors, occupied, regions, allowed)
    points = GridPoint[start]
    for corner in ((channel, start[2]), (channel, target[2]), target)
        while last(points) != corner
            point = last(points)
            step = (sign(corner[1]-point[1]), sign(corner[2]-point[2]))
            next = _add(point, step)
            next in blocked && return nothing
            haskey(corridors, next) && corridors[next] != net && return nothing
            haskey(regions, next) && next != target && return nothing
            _has_foreign(occupied, next, net) && return nothing
            push!(points, next)
        end
    end
    return points
end

function _route_hierarchical_nets(graph, placements, blocks; max_search)
    blocked, corridors, leads, grounds = _routing_geometry(graph, placements; blocks)
    regions, allowed = _block_regions(blocks)
    occupied = _WireOccupancy()
    edges = Dict(net => Set{Tuple{GridPoint,GridPoint}}(
        edge for lead in leads[net] for edge in _path_edges(lead)) for net in graph.nets)
    for net in graph.nets
        _occupy!(occupied, net, edges[net])
    end
    component_owners = Dict(index => b.block.id for b in blocks for index in b.block.components)
    pin_owners = Dict(pin => component_owners[p.component] for p in placements
                      if haskey(component_owners, p.component) for pin in p.pins)
    local_trees = Dict{Tuple{String,Int},Set{GridPoint}}()
    # Complete internal wiring before using boundary ports for inter-block routing.
    for b in blocks, net in filter(!=("0"), b.block.nets)
        branches = filter(lead -> get(pin_owners, first(lead), 0) == b.block.id, leads[net])
        isempty(branches) && continue
        tree = haskey(b.ports, net) ? Set([b.ports[net]]) : Set(first(branches))
        for lead in branches
            start = last(lead)
            path = _find_path(start, tree, net, blocked, corridors, occupied, b.bounds,
                              max_search, regions, allowed)
            path === nothing && throw(RoutingError("cannot route net '$net' inside block $(b.block.id) within search budget $max_search"))
            added = _path_edges(path)
            union!(edges[net], added)
            _occupy!(occupied, net, added)
            union!(tree, path, lead)
        end
        local_trees[(net, b.block.id)] = tree
    end
    allpoints = [point for lead_group in values(leads) for lead in lead_group for point in lead]
    append!(allpoints, collect(blocked))
    append!(allpoints, [point for b in blocks for point in values(b.ports)])
    extent = (minimum(first, allpoints), minimum(last, allpoints),
              maximum(first, allpoints), maximum(last, allpoints))
    routes = NetRoute[]
    ordered = sort(filter(!=("0"), graph.nets); by=n -> (-length(leads[n]), n))
    for net in ordered
        roots = Tuple{GridPoint,Set{GridPoint}}[]
        owners = [b for b in blocks if haskey(b.ports, net)]
        for b in owners
            push!(roots, (b.ports[net], local_trees[(net, b.block.id)]))
        end
        for lead in leads[net]
            haskey(pin_owners, first(lead)) || push!(roots, (last(lead), Set(lead)))
        end
        if !isempty(roots)
            target, initial_tree = first(roots)
            tree = copy(initial_tree)
            connected = Set([target])
            gateways = Set(point for (point, _) in roots)
            simple = length(owners) > 1 && length(owners) == length(roots) &&
                     all(b -> b.block.kind in (:bridge, :parallel, :ground), owners)
            left = [b.ports[net][1] for b in owners if b.ports[net][1] == b.bounds[1]]
            right = [b.ports[net][1] for b in owners if b.ports[net][1] == b.bounds[3]]
            channel = isempty(right) ? (isempty(left) ? target[1] : minimum(left)-4) :
                      isempty(left) ? maximum(right)+4 : (maximum(right)+minimum(left))÷2
            for (start, branch_tree) in roots[2:end]
                if start in connected
                    union!(tree, branch_tree)
                    continue
                end
                path = simple ? _channel_path(start, target, channel, net, blocked,
                    corridors, occupied, regions, allowed) : nothing
                if path === nothing
                    for margin in (12, 24, 48, 96)
                        bounds = (extent[1]-margin, extent[2]-margin, extent[3]+margin, extent[4]+margin)
                        goals = isempty(owners) ? tree : connected
                        path = _find_path(start, goals, net, blocked, corridors, occupied, bounds,
                                          max_search, regions, allowed, isempty(owners) ? nothing : gateways)
                        path === nothing || break
                    end
                end
                path === nothing && throw(RoutingError("cannot connect layout blocks on net '$net' within search budget $max_search"))
                added = _path_edges(path)
                union!(edges[net], added)
                _occupy!(occupied, net, added)
                union!(tree, path, branch_tree)
                union!(connected, intersect(Set(path), gateways))
            end
        end
        push!(routes, NetRoute(net, sort!(collect(edges[net])), [first(lead) for lead in leads[net]]))
    end
    if haskey(leads, "0")
        push!(routes, NetRoute("0", sort!(collect(edges["0"])), [first(lead) for lead in leads["0"]]))
    end
    return routes, grounds
end

function _validate_blocks(schematic)
    components = schematic.graph.netlist.components
    allunique([p.block.id for p in schematic.blocks]) || throw(RoutingError("duplicate layout block IDs"))
    owned = Set{Int}()
    by_component = Dict(p.component => p for p in schematic.placements)
    for placement in schematic.blocks
        block, b = placement.block, placement.bounds
        block.id > 0 || throw(RoutingError("layout block IDs must be positive"))
        block.kind in (:bridge, :parallel, :ground, :cyclic, :opaque) ||
            throw(RoutingError("unsupported layout block kind $(block.kind)"))
        b[1] < b[3] && b[2] < b[4] || throw(RoutingError("invalid block bounds"))
        isempty(block.components) && throw(RoutingError("layout block has no components"))
        actual_nets = Set{String}()
        for index in block.components
            haskey(by_component, index) || throw(RoutingError("layout block contains an unknown component"))
            index in owned && throw(RoutingError("component belongs to multiple layout blocks"))
            push!(owned, index)
            union!(actual_nets, components[index].nodes)
            box = _occupied_bounds(by_component[index], components[index])
            b[1] <= box[1] <= box[3] <= b[3] && b[2]+4 <= box[2] <= box[4] <= b[4] ||
                throw(RoutingError("component or label lies outside its layout block"))
        end
        actual_nets == Set(block.nets) || throw(RoutingError("layout block net membership is inconsistent"))
        for (net, point) in placement.ports
            net in block.ports && net in actual_nets && net != "0" ||
                throw(RoutingError("layout block exposes an invalid port"))
            b[1] <= point[1] <= b[3] && b[2]+4 <= point[2] <= b[4] ||
                throw(RoutingError("layout block port lies outside its routing boundary"))
        end
    end
    return true
end
