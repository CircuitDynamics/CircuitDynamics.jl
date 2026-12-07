include(joinpath(@__DIR__, "..", "examples", "stress_cases.jl"))
using .SchematicStressCases

function stress_connected(schematic, route)
    isempty(route.terminals) && return isempty(route.edges)
    adjacency = Dict{NTuple{2,Int},Vector{NTuple{2,Int}}}()
    for (a, b) in route.edges
        push!(get!(Vector{NTuple{2,Int}}, adjacency, a), b)
        push!(get!(Vector{NTuple{2,Int}}, adjacency, b), a)
    end
    starts = route.net == "0" ? route.terminals : [first(route.terminals)]
    flags = Set(schematic.grounds)
    for start in starts
        queue = [start]
        seen = Set(queue)
        grounded = false
        for point in queue
            if route.net == "0" && point in flags
                grounded = true
                break
            end
            for next in get(adjacency, point, NTuple{2,Int}[])
                if !(next in seen)
                    push!(seen, next)
                    push!(queue, next)
                end
            end
        end
        if route.net == "0"
            grounded || return false
        else
            all(pin -> pin in seen, route.terminals) || return false
            all(edge -> edge[1] in seen && edge[2] in seen, route.edges) || return false
        end
    end
    return true
end

@testset "Large flat netlists" begin
    fixtures = [
        ("1538-component ladder", ladder(512), 1538, 1026),
        ("97-component mesh", mesh(6), 97, 37),
        ("129-component shared bus", fanout(64), 129, 66),
        ("37-component CMOS ring", mos_ring(12), 37, 14),
        ("95-component branching tree", tree(5), 95, 64),
        ("500-component disconnected banks", disconnected(10, 16), 500, 331),
    ]
    for (name, text, component_count, net_count) in fixtures
        @testset "$name" begin
            netlist = parse_netlist(text)
            schematic = layout_schematic(netlist)
            @test length(netlist.components) == component_count
            @test length(schematic.placements) == component_count
            @test length(schematic.routes) == net_count
            @test validate_schematic(schematic)
            expected = Dict(net => NTuple{2,Int}[] for net in schematic.graph.nets)
            for placement in schematic.placements
                component = netlist.components[placement.component]
                for (net, pin) in zip(component.nodes, placement.pins)
                    push!(expected[net], pin)
                end
            end
            @test all(route -> sort(route.terminals) == sort(expected[route.net]), schematic.routes)
            @test all(route -> stress_connected(schematic, route), schematic.routes)
            if name in ("129-component shared bus", "95-component branching tree")
                occupied = NetlistSchematics._WireOccupancy()
                for route in schematic.routes
                    NetlistSchematics._occupy!(occupied, route.net, route.edges)
                end
                @test count(owners -> length(owners) > 1, values(occupied)) == 0
            end
            svg = render_svg(schematic)
            @test length(collect(eachmatch(r"data-component=", svg))) == component_count
            @test length(collect(eachmatch(r"data-net=", svg))) == net_count
        end
    end
    @test length(parse_netlist(ladder(4096)).components) == 12_290
    @test_throws RoutingError layout_schematic(parse_netlist(fanout(4)); max_search=1)
end

@testset "Tree-aware placement" begin
    fixtures = [
        tree(3),
        tree(5),
        fanout(8),
        "I1 0 root 1m\nR1 a root 1k\nR2 root b 2k\nR3 c a 3k\nR4 a d 4k\nC1 c 0 1p\nC2 d 0 1p\nC3 b 0 1p",
        "V1 root 0 1\nR1 root a 1k\nR2 root b 1k\nC1 a 0 1p\nL1 a 0 1u\nC2 b 0 1p",
        tree(3) * "\n" * ladder(3; prefix="separate_"),
    ]
    for text in fixtures
        netlist = parse_netlist(text)
        schematic = layout_schematic(netlist)
        @test validate_schematic(schematic)
        @test all(route -> stress_connected(schematic, route), schematic.routes)
        occupied = NetlistSchematics._WireOccupancy()
        for route in schematic.routes
            NetlistSchematics._occupy!(occupied, route.net, route.edges)
        end
        @test count(owners -> length(owners) > 1, values(occupied)) == 0
        @test !occursin("class=\"wire bridge\"", render_svg(schematic))
        again = layout_schematic(netlist)
        @test [(p.origin, p.rotation) for p in again.placements] ==
              [(p.origin, p.rotation) for p in schematic.placements]
        @test [r.edges for r in again.routes] == [r.edges for r in schematic.routes]
    end
    cyclic = parse_netlist("V1 root 0 1\nR1 root a 1k\nR2 root b 1k\nR3 a b 1k")
    @test validate_schematic(layout_schematic(cyclic))
    internal_shunt = parse_netlist(tree(3) * "\nCinternal n2 0 1p")
    @test validate_schematic(layout_schematic(internal_shunt))
end

function probe_empty_grid(occupied)
    for i in 1:10_000
        NetlistSchematics._has_foreign(occupied, (i, i), "a")
        NetlistSchematics._crossable(occupied, (i, i), "a", 1)
    end
    return nothing
end

@testset "Routing search scaling" begin
    N = NetlistSchematics
    occupied = N._WireOccupancy()
    probe_empty_grid(occupied)
    @test (@allocated probe_empty_grid(occupied)) <= 1024
    path = N._find_path((0, 0), Set([(100, 100)]), "a", Set{NTuple{2,Int}}(),
        Dict{NTuple{2,Int},String}(), occupied, (-1, -1, 101, 101), 1000)
    @test path !== nothing
    if path !== nothing
        @test length(path) == 201
        steps = [(b[1]-a[1], b[2]-a[2]) for (a, b) in zip(path, path[2:end])]
        @test count(i -> steps[i] != steps[i+1], 1:length(steps)-1) == 1
    end
end
