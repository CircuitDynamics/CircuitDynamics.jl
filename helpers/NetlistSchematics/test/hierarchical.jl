include(joinpath(@__DIR__, "..", "examples", "hierarchical_cases.jl"))
using .HierarchicalCases

function hierarchy_crossings(schematic; external=false)
    occupied = NetlistSchematics._WireOccupancy()
    for route in schematic.routes
        NetlistSchematics._occupy!(occupied, route.net, route.edges)
    end
    points = [point for (point, owners) in occupied if length(owners) > 1]
    if external
        filter!(points) do point
            !any(schematic.blocks) do block
                b = block.bounds
                block.block.kind in (:cyclic, :opaque) &&
                    b[1] <= point[1] <= b[3] && b[2] <= point[2] <= b[4]
            end
        end
    end
    return length(points)
end

@testset "Hierarchical block-aware layout" begin
    baseline_sizes = Dict("parallel_rlc" => (138, 154), "tank_tree_3" => (481, 856),
        "tank_tree_5" => (737, 3616), "parallel_tree_3" => (322, 896),
        "cyclic_tree_3" => (660, 912), "shared_core" => (380, 122))
    previous_wire_lengths = Dict("parallel_rlc" => 246, "tank_tree_3" => 2752,
        "tank_tree_5" => 15696, "parallel_tree_3" => 3145,
        "cyclic_tree_3" => 3483, "shared_core" => 726)
    legacy_style = SchematicStyle(component_scale=1, font_scale=1)
    for (name, _, text) in hierarchical_cases()
        @testset "$name" begin
            netlist = parse_netlist(text)
            schematic = layout_schematic(netlist; style=legacy_style)
            @test validate_schematic(schematic)
            @test length(schematic.placements) == length(netlist.components)
            @test sum(length(r.terminals) for r in schematic.routes) ==
                  sum(length(c.nodes) for c in netlist.components)
            @test all(route -> stress_connected(schematic, route), schematic.routes)
            @test !isempty(schematic.blocks)
            old_width, old_height = baseline_sizes[name]
            width, height = schematic.bounds[3]-schematic.bounds[1],
                            schematic.bounds[4]-schematic.bounds[2]
            @test width <= 0.6old_width
            @test height <= 0.8old_height
            @test width*height <= 0.4old_width*old_height
            @test sort([i for b in schematic.blocks for i in b.block.components]) ==
                  collect(eachindex(netlist.components))
            @test hierarchy_crossings(schematic; external=true) == 0
            local_bounds = NetlistSchematics._local_net_bounds(schematic.graph, schematic.blocks)
            @test all(schematic.routes) do route
                !haskey(local_bounds, route.net) || all(route.edges) do edge
                    b = local_bounds[route.net]
                    all(point -> b[1] <= point[1] <= b[3] && b[2] <= point[2] <= b[4], edge)
                end
            end
            if !startswith(name, "cyclic") && name != "shared_core"
                @test hierarchy_crossings(schematic) == 0
            end
            svg = render_svg(schematic; show_blocks=true)
            @test length(collect(eachmatch(r"data-component=", svg))) == length(netlist.components)
            @test length(collect(eachmatch(r"data-block=", svg))) == length(schematic.blocks)
            @test !occursin("data-block=", render_svg(schematic))
            @test occursin("data-block=", netlist_to_svg(text; strategy=:hierarchical, show_blocks=true))
            again = layout_schematic(netlist; style=legacy_style)
            @test [(p.origin, p.rotation) for p in again.placements] ==
                  [(p.origin, p.rotation) for p in schematic.placements]
            @test [r.edges for r in again.routes] == [r.edges for r in schematic.routes]
            readable = layout_schematic(netlist)
            @test validate_schematic(readable)
            @test hierarchy_crossings(readable; external=true) == 0
            @test occursin("font-size:24.0px", render_svg(readable; show_blocks=true))
            @test all(p -> p.symbol.component_scale == 2 && p.symbol.font_scale == 2, readable.placements)
            @test sum(length(r.edges) for r in readable.routes) <= 0.95previous_wire_lengths[name]
            symbol_span(s) = sum(max(p.bounds[3]-p.bounds[1], p.bounds[4]-p.bounds[2]) for p in s.placements)
            wire_ratio(s) = sum(length(r.edges) for r in s.routes)/symbol_span(s)
            @test wire_ratio(readable) <= (name == "shared_core" ? 0.95 : 0.7)*wire_ratio(schematic)
        end
    end
    small = parse_netlist(tank_tree(2))
    @test isempty(layout_schematic(small; strategy=:flat).blocks)
    @test_throws ArgumentError layout_schematic(small; strategy=:unknown)
    disconnected = parse_netlist(tank_tree(2) * "\nRseparate x y 1k")
    mixed = layout_schematic(disconnected)
    @test validate_schematic(mixed)
    @test length(mixed.placements) == length(disconnected.components)
    @test !isempty(mixed.blocks)
    mixed_cycle = layout_schematic(parse_netlist(tank_tree(2) *
        "\nRplain1 x y 1k\nRplain2 y z 1k\nRplain3 z x 1k"))
    @test validate_schematic(mixed_cycle)
    @test all(route -> stress_connected(mixed_cycle, route), mixed_cycle.routes)
    grouped = layout_schematic(small)
    first_block = first(grouped.blocks)
    moved_ports = copy(first_block.ports)
    net = first(keys(moved_ports))
    point = moved_ports[net]
    moved_ports[net] = (point[1], point[2]+1)
    altered = BlockPlacement(first_block.block, first_block.bounds, moved_ports)
    altered_blocks = [b.block.id == first_block.block.id ? altered : b for b in grouped.blocks]
    bad_ports = Schematic(grouped.graph, grouped.placements, grouped.routes,
        grouped.grounds, grouped.bounds, altered_blocks)
    @test_throws r"away from its port" validate_schematic(bad_ports)
    tied = layout_schematic(parse_netlist("R1 a a 1k"); strategy=:hierarchical)
    @test validate_schematic(tied)
    ground = layout_schematic(parse_netlist("R1 0 0 1k"); strategy=:hierarchical)
    @test validate_schematic(ground)
    opaque = layout_schematic(parse_netlist("M1 out gate 0 0 NMOS\nV1 gate 0 1"); strategy=:hierarchical)
    @test validate_schematic(opaque)
    @test any(b -> b.block.kind == :opaque, opaque.blocks)
    @test isempty(layout_schematic(parse_netlist(ladder(8))).blocks)
    vertical_symbols = Dict{Symbol,CircuitSymbol}()
    for kind in (:R, :L, :C, :V)
        native = native_symbol(kind)
        pins = [SymbolPin(p.name, p.order, NetlistSchematics._rotate(p.point, 90)) for p in native.pins]
        primitives = SymbolPrimitive[]
        for primitive in native.primitives
            coords = Float64[]
            for i in 1:2:length(primitive.coords)
                append!(coords, NetlistSchematics._rotate(
                    (primitive.coords[i], primitive.coords[i+1]), 90))
            end
            push!(primitives, SymbolPrimitive(primitive.kind, coords, primitive.text))
        end
        vertical_symbols[kind] = CircuitSymbol("vertical $kind", pins, primitives)
    end
    imported = layout_schematic(parse_netlist(tank_tree(3)); symbols=vertical_symbols)
    @test validate_schematic(imported)
    @test hierarchy_crossings(imported) == 0
    @test all(route -> stress_connected(imported, route), imported.routes)
    @test imported.bounds[3]-imported.bounds[1] < 260
    @test imported.bounds[4]-imported.bounds[2] < 0.8*856
    long_labels = parse_netlist("""
    Vlongsource input 0 AC 1
    Rlong_parallel_one input out {resistance_with_a_long_parameter_name}
    Llong_parallel_two input out {inductance_with_a_long_parameter_name}
    Clong_parallel_three input out {capacitance_with_a_long_parameter_name}
    Rlong_load out 0 {another_long_parameter_name}
    """)
    labeled = layout_schematic(long_labels; strategy=:hierarchical)
    @test validate_schematic(labeled)
    @test all(route -> stress_connected(labeled, route), labeled.routes)
    @test hierarchy_crossings(labeled) == 0
    @test occursin("data-component=\"Rlong_parallel_one\"", render_svg(labeled; show_blocks=true))
end
