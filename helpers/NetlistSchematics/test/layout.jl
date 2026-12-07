@testset "Graph layout and routing" begin
    fixtures = [
        "V1 source 0 AC 1\nR1 source input 50\nR2 input mid 5\nL1 mid cap 1u\nC1 cap out 1p\nR3 out 0 50",
        "R1 a 0 1k\nL1 a 0 1u\nC1 a 0 1p",
        "R1 a b 10\nR2 a c 20\nR3 b c 30\nR4 c d 40\nR5 d a 50",
        "R1 a b 1\nR2 c d 2",
        "R1 a a 1k",
        "R1 0 0 1k",
        "R1 a b 1k\n.port unconnected unused 0",
        "M1 out gate 0 0 NMOS\nR1 out vdd 1k\nV1 vdd 0 5\nV2 gate 0 2",
    ]
    for text in fixtures
        schematic = layout_schematic(parse_netlist(text))
        @test validate_schematic(schematic)
        @test length(schematic.placements) == length(schematic.graph.netlist.components)
        @test sum(length(r.terminals) for r in schematic.routes) ==
              sum(length(c.nodes) for c in schematic.graph.netlist.components)
        @test all(edge -> abs(edge[1][1]-edge[2][1])+abs(edge[1][2]-edge[2][2]) == 1,
                  [edge for route in schematic.routes for edge in route.edges])
        again = layout_schematic(parse_netlist(text))
        @test [(p.origin, p.rotation) for p in schematic.placements] ==
              [(p.origin, p.rotation) for p in again.placements]
        @test [r.edges for r in schematic.routes] == [r.edges for r in again.routes]
    end
    @test_throws ArgumentError layout_schematic(parse_netlist("R1 a b 1"); max_search=0)
    @test_throws ArgumentError layout_schematic(parse_netlist("R1 a b 1");
        symbols=Dict(:R => native_symbol(:M, 4)))
    schematic = layout_schematic(parse_netlist("R1 a b 1\nR2 b 0 2"))
    route = first(filter(r -> r.net == "b", schematic.routes))
    broken = NetRoute(route.net, Tuple{NTuple{2,Int},NTuple{2,Int}}[], route.terminals)
    routes = [r.net == "b" ? broken : r for r in schematic.routes]
    @test_throws RoutingError validate_schematic(Schematic(schematic.graph, schematic.placements,
        routes, schematic.grounds, schematic.bounds))

    examples = joinpath(@__DIR__, "..", "..", "..", "examples", "netlists")
    for filename in ("rlc_driven.cir", "rlc_resonator.cir", "parallel_rlc.cir",
                     "coupled_resonators.cir", "snspd_readout.cir")
        @test validate_schematic(layout_schematic(read_netlist(joinpath(examples, filename))))
    end
    nonplanar = join(["R$(i)_$(j) a$i b$j 1k" for i in 1:3 for j in 1:3], "\n")
    @test validate_schematic(layout_schematic(parse_netlist(nonplanar)))

    # A vertical imported symbol must become horizontal on a series branch.
    vertical = CircuitSymbol("vertical", [
        SymbolPin("a", 1, (0.0, -4.0)), SymbolPin("b", 2, (0.0, 4.0)),
    ], [SymbolPrimitive(:line, [0.0, -4.0, 0.0, 4.0], "")])
    oriented = layout_schematic(parse_netlist("V1 a 0 1\nR1 a b 1k");
        symbols=Dict(:R => vertical))
    resistor = only(filter(p -> p.component == 2, oriented.placements))
    @test resistor.pins[1][2] == resistor.pins[2][2]
    @test resistor.pins[1][1] < resistor.pins[2][1]
end

@testset "Crossings are not electrical junctions" begin
    N = NetlistSchematics
    graph = circuit_graph(parse_netlist("R1 a b 1k\nR2 c d 2k"))
    placements = [N._placement(i, c, native_symbol(:R), (0, 24(i-1)), 0)
                  for (i, c) in enumerate(graph.netlist.components)]
    _, _, leads, grounds = N._routing_geometry(graph, placements)
    function grid_path(corners)
        points = [first(corners)]
        for target in corners[2:end]
            while last(points) != target
                p = last(points)
                step = (sign(target[1]-p[1]), sign(target[2]-p[2]))
                @assert step[1] == 0 || step[2] == 0
                push!(points, N._add(p, step))
            end
        end
        return points
    end
    paths = Dict("a" => grid_path([(-6, 0), (-12, 0), (-12, 8), (15, 8)]),
                 "c" => grid_path([(-6, 24), (-8, 24), (-8, 5)]))
    routes = [NetRoute(net, sort!(unique([N._path_edges(only(leads[net]));
                N._path_edges(get(paths, net, NTuple{2,Int}[]))])),
                [first(only(leads[net]))]) for net in graph.nets]
    schematic = Schematic(graph, placements, routes, grounds, (-20, -20, 30, 40))
    @test validate_schematic(schematic)
    @test occursin("class=\"wire bridge\"", render_svg(schematic))
    occupied = N._WireOccupancy()
    for route in routes
        N._occupy!(occupied, route.net, route.edges)
    end
    @test count(owners -> length(owners) == 2, values(occupied)) == 1
    @test Set(keys(occupied[(-8, 8)])) == Set(["a", "c"])

    bad_c = NetRoute("c", sort!(unique([N._path_edges(only(leads["c"]));
        N._path_edges(grid_path([(-6, 24), (-8, 24), (-8, 8)]))])), [first(only(leads["c"]))])
    bad_routes = [r.net == "c" ? bad_c : r for r in routes]
    @test_throws RoutingError validate_schematic(Schematic(graph, placements, bad_routes,
        grounds, schematic.bounds))
end
