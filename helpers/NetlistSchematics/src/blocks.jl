_block_sorted_nets(nets) =
    sort!(unique!(collect(String, nets)); by=net -> (net == "0", net))

function _block_regions(graph::CircuitGraph)
    visited = Set{String}()
    regions = Vector{Vector{Int}}()
    for start in graph.nets
        (start == "0" || start in visited) && continue
        push!(visited, start)
        pending = [start]
        components = Set{Int}()
        while !isempty(pending)
            net = pop!(pending)
            for (index, _) in graph.incidence[net]
                index in components && continue
                push!(components, index)
                for neighbor in graph.netlist.components[index].nodes
                    (neighbor == "0" || neighbor in visited) && continue
                    push!(visited, neighbor)
                    push!(pending, neighbor)
                end
            end
        end
        isempty(components) || push!(regions, sort!(collect(components)))
    end
    return regions
end

function _block_biconnected_edges(edges::Vector{Tuple{String,String}})
    adjacency = Dict{String,Vector{Tuple{String,Int}}}()
    for (index, (a, b)) in enumerate(edges)
        push!(get!(adjacency, a, Tuple{String,Int}[]), (b, index))
        push!(get!(adjacency, b, Tuple{String,Int}[]), (a, index))
    end
    for neighbors in values(adjacency)
        sort!(neighbors)
    end
    discovery = Dict{String,Int}()
    low = Dict{String,Int}()
    edge_stack = Int[]
    regions = Vector{Vector{Int}}()
    clock = 0

    for start in sort!(collect(keys(adjacency)))
        haskey(discovery, start) && continue
        clock += 1
        discovery[start] = low[start] = clock
        # Explicit DFS frames avoid call-stack limits on long chains.
        frames = [(start, 0, 1)]
        while !isempty(frames)
            net, parent_edge, position = frames[end]
            if position > length(adjacency[net])
                pop!(frames)
                parent_edge == 0 && continue
                parent = frames[end][1]
                low[parent] = min(low[parent], low[net])
                if low[net] >= discovery[parent]
                    region = Int[]
                    while true
                        last_edge = pop!(edge_stack)
                        push!(region, last_edge)
                        last_edge == parent_edge && break
                    end
                    push!(regions, sort!(region))
                end
                continue
            end
            frames[end] = (net, parent_edge, position + 1)
            neighbor, edge = adjacency[net][position]
            edge == parent_edge && continue
            if !haskey(discovery, neighbor)
                push!(edge_stack, edge)
                clock += 1
                discovery[neighbor] = low[neighbor] = clock
                push!(frames, (neighbor, edge, 1))
            elseif discovery[neighbor] < discovery[net]
                push!(edge_stack, edge)
                low[net] = min(low[net], discovery[neighbor])
            end
        end
    end

    return regions
end

function _block_groups(blocks::Vector{CircuitBlock}, incidence::Dict{String,Vector{Int}})
    visited = falses(length(blocks))
    visited_nets = Set{String}()
    groups = Vector{Vector{Int}}()
    for block in blocks
        visited[block.id] && continue
        visited[block.id] = true
        pending = [block.id]
        group = Int[]
        while !isempty(pending)
            id = pop!(pending)
            push!(group, id)
            for net in blocks[id].ports
                net in visited_nets && continue
                push!(visited_nets, net)
                for neighbor in incidence[net]
                    visited[neighbor] && continue
                    visited[neighbor] = true
                    push!(pending, neighbor)
                end
            end
        end
        push!(groups, sort!(group))
    end
    return groups
end

"""
    block_hierarchy(netlist::Netlist) -> BlockHierarchy
    block_hierarchy(graph::CircuitGraph) -> BlockHierarchy

Partition original component indices into deterministic, display-only blocks.
Ground never connects structural regions: shunts at each non-ground net form
one `:ground` block. Parallel non-ground edges are collapsed before computing
biconnected regions, yielding `:bridge`, `:parallel`, or `:cyclic` blocks.
Cyclic blocks expose only nets shared with other components or `.port` metadata;
their internal nets remain in `nets`, with empty hierarchy incidence if unexposed.

A region containing an X instance or a card with other than two pins is a single `:opaque` block
exposing all its non-ground nets. Tied two-pin cards are local `:opaque` blocks;
all-ground cards share one portless `:opaque` block. Port-only nets have empty
incidence and create no blocks. `groups` connects blocks through exposed nets,
including singleton portless blocks. No cards, values, or net names are changed.
"""
block_hierarchy(netlist::Netlist) = block_hierarchy(circuit_graph(netlist))

function block_hierarchy(graph::CircuitGraph)
    netlist = graph.netlist
    blocks = CircuitBlock[]
    metadata_nets = Set(net for port in netlist.ports for net in port.nodes if net != "0")

    function add_block(kind::Symbol, indices; cyclic::Bool=false)
        components = sort!(collect(Int, indices))
        nets = _block_sorted_nets(net for index in components
            for net in netlist.components[index].nodes)
        ports = filter(!=("0"), nets)
        if cyclic
            owned = Set(components)
            filter!(net -> net in metadata_nets ||
                any(pin -> !(pin[1] in owned), graph.incidence[net]), ports)
        end
        push!(blocks, CircuitBlock(0, kind, components, nets, ports))
    end

    for region in _block_regions(graph)
        if any(index -> length(netlist.components[index].nodes) != 2 ||
                        netlist.components[index].kind == :X, region)
            add_block(:opaque, region)
            continue
        end
        ground = Dict{String,Vector{Int}}()
        parallel = Dict{Tuple{String,String},Vector{Int}}()
        for index in region
            a, b = netlist.components[index].nodes
            if a == b
                add_block(:opaque, [index])
            elseif a == "0" || b == "0"
                net = a == "0" ? b : a
                push!(get!(ground, net, Int[]), index)
            else
                pair = isless(a, b) ? (a, b) : (b, a)
                push!(get!(parallel, pair, Int[]), index)
            end
        end
        for net in sort!(collect(keys(ground)))
            add_block(:ground, ground[net])
        end
        edges = sort!(collect(keys(parallel)))
        for edge_region in _block_biconnected_edges(edges)
            components = [index for edge in edge_region for index in parallel[edges[edge]]]
            kind = length(edge_region) > 1 ? :cyclic :
                length(components) > 1 ? :parallel : :bridge
            add_block(kind, components; cyclic=kind == :cyclic)
        end
    end

    ground_only = findall(component -> all(==("0"), component.nodes), netlist.components)
    isempty(ground_only) || add_block(:opaque, ground_only)
    sort!(blocks; by=block -> (Tuple(block.nets), String(block.kind),
        Tuple(sort!([netlist.components[index].name for index in block.components])),
        Tuple(block.components)))
    blocks = [CircuitBlock(id, block.kind, block.components, block.nets, block.ports)
        for (id, block) in enumerate(blocks)]
    incidence = Dict(net => Int[] for net in graph.nets if net != "0")
    for block in blocks, net in block.ports
        push!(incidence[net], block.id)
    end
    return BlockHierarchy(graph, blocks, incidence, _block_groups(blocks, incidence))
end
