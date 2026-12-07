@testset "Layout-only block hierarchy" begin
    function block_signature(hierarchy)
        return [(block.id, block.kind, copy(block.components), copy(block.nets),
            copy(block.ports)) for block in hierarchy.blocks]
    end

    function check_hierarchy(netlist; forest=true)
        graph = circuit_graph(netlist)
        hierarchy = block_hierarchy(graph)
        @test hierarchy.graph === graph
        @test hierarchy.graph.netlist === netlist
        @test getfield.(hierarchy.blocks, :id) == collect(1:length(hierarchy.blocks))
        owned = [index for block in hierarchy.blocks for index in block.components]
        @test sort(owned) == collect(eachindex(netlist.components))
        @test length(unique(owned)) == length(owned)
        @test Set(keys(hierarchy.incidence)) == Set(filter(!=("0"), graph.nets))
        @test !haskey(hierarchy.incidence, "0")
        metadata = Set(net for port in netlist.ports for net in port.nodes if net != "0")
        for block in hierarchy.blocks
            @test !isempty(block.components)
            @test issorted(block.components)
            nets = sort!(unique!([net for index in block.components
                for net in netlist.components[index].nodes]); by=net -> (net == "0", net))
            @test block.nets == nets
            @test issorted(block.ports)
            @test length(unique(block.ports)) == length(block.ports)
            @test all(net -> net != "0" && net in block.nets, block.ports)
            if block.kind == :cyclic
                external = [net for net in block.nets if net != "0" &&
                    (net in metadata || any(pin -> !(pin[1] in block.components),
                        graph.incidence[net]))]
                @test block.ports == external
            end
        end
        for (net, blocks) in hierarchy.incidence
            @test blocks == [block.id for block in hierarchy.blocks if net in block.ports]
        end
        @test sort!([id for group in hierarchy.groups for id in group]) ==
            collect(1:length(hierarchy.blocks))
        @test all(issorted, hierarchy.groups)
        @test issorted(first.(hierarchy.groups))
        for group in hierarchy.groups
            group_nets = Set(net for id in group for net in hierarchy.blocks[id].ports)
            @test all(net -> all(id -> id in group, hierarchy.incidence[net]), group_nets)
            # A connected bipartite block/net graph is a tree iff E = V - 1.
            if forest
                edges = sum(length(hierarchy.blocks[id].ports) for id in group)
                @test edges == length(group) + length(group_nets) - 1
            end
        end
        repeated = block_hierarchy(netlist)
        @test block_signature(repeated) == block_signature(hierarchy)
        @test repeated.incidence == hierarchy.incidence
        @test repeated.groups == hierarchy.groups
        return hierarchy
    end

    @testset "Pure RC tree and parallel RLC pair" begin
        tree = parse_netlist("R1 A B 1k\nC1 b c 1n\nR2 b d {r}\nC2 d e 2n")
        hierarchy = check_hierarchy(tree)
        @test length(hierarchy.blocks) == 4
        @test all(block -> block.kind == :bridge, hierarchy.blocks)
        @test all(block -> length(block.ports) == 2, hierarchy.blocks)
        @test length(hierarchy.incidence["b"]) == 3
        @test hierarchy.groups == [collect(1:4)]

        parallel = parse_netlist("R1 A B {r * 2}\nL1 b a 1u\nC1 a b 3p")
        values_before = [(component.name, copy(component.nodes), component.value, component.line)
            for component in parallel.components]
        hierarchy = check_hierarchy(parallel)
        @test length(hierarchy.blocks) == 1
        block = only(hierarchy.blocks)
        @test block.kind == :parallel
        @test block.components == [1, 2, 3]
        @test block.nets == block.ports == ["a", "b"]
        @test [(component.name, component.nodes, component.value, component.line)
            for component in parallel.components] == values_before
    end

    @testset "Tree of local grounded RLC tanks" begin
        netlist = parse_netlist("""
        Rlink1 a b 1
        Rlink2 b c 2
        Rlink3 b d 3
        Ra a 0 10
        La 0 a 1u
        Ca a GND 1p
        Rb b 0 20
        Lb b 0 2u
        Cb 0 b 2p
        Rc c 0 30
        Lc c 0 3u
        Cc c 0 3p
        Rd d 0 40
        Ld d 0 4u
        Cd d 0 4p
        """)
        hierarchy = check_hierarchy(netlist)
        tanks = filter(block -> block.kind == :ground, hierarchy.blocks)
        @test length(tanks) == 4
        @test count(block -> block.kind == :bridge, hierarchy.blocks) == 3
        @test getfield.(tanks, :ports) == [["a"], ["b"], ["c"], ["d"]]
        @test getfield.(tanks, :components) == [collect(4:6), collect(7:9),
            collect(10:12), collect(13:15)]
        @test all(block -> "0" in block.nets, tanks)
        @test length(hierarchy.incidence["b"]) == 4
        @test hierarchy.groups == [collect(1:7)]
    end

    @testset "Cyclic core with bridges, trees, parallel edges, and internal shunts" begin
        hierarchy = check_hierarchy(parse_netlist("""
        R1 a b 1
        R2 b c 2
        R3 c a 3
        Cparallel b a 1n
        R4 a left 4
        R5 left leaf 5
        R6 c right 6
        Lshunt b 0 1u
        Cshunt b 0 2p
        """))
        core = only(filter(block -> block.kind == :cyclic, hierarchy.blocks))
        @test core.components == [1, 2, 3, 4]
        @test core.nets == ["a", "b", "c"]
        @test core.ports == ["a", "b", "c"]
        @test count(block -> block.kind == :bridge, hierarchy.blocks) == 3
        @test only(filter(block -> block.kind == :ground, hierarchy.blocks)).components ==
            [8, 9]
        @test length(hierarchy.groups) == 1

        hierarchy = check_hierarchy(parse_netlist(
            "R1 a b 1\nR2 b c 2\nR3 c a 3\nR4 a tail 4"))
        core = only(filter(block -> block.kind == :cyclic, hierarchy.blocks))
        @test core.nets == ["a", "b", "c"]
        @test core.ports == ["a"]
        @test isempty(hierarchy.incidence["b"])
        @test isempty(hierarchy.incidence["c"])
    end

    @testset "Two cyclic cores share an articulation" begin
        hierarchy = check_hierarchy(parse_netlist("""
        R1 a b 1
        R2 b joint 2
        R3 joint a 3
        R4 joint c 4
        R5 c d 5
        R6 d joint 6
        """))
        @test length(hierarchy.blocks) == 2
        @test all(block -> block.kind == :cyclic, hierarchy.blocks)
        @test getfield.(hierarchy.blocks, :components) == [[1, 2, 3], [4, 5, 6]]
        @test all(block -> block.ports == ["joint"], hierarchy.blocks)
        @test hierarchy.incidence["joint"] == [1, 2]
        @test hierarchy.groups == [[1, 2]]
    end

    @testset "Disconnected circuits and portless cyclic blocks" begin
        hierarchy = check_hierarchy(parse_netlist("""
        R1 a b 1
        R2 b c 2
        R3 c a 3
        R4 x y 4
        R5 y 0 5
        R6 isolated 0 6
        R7 elsewhere 0 7
        """))
        core = only(filter(block -> block.kind == :cyclic, hierarchy.blocks))
        @test isempty(core.ports)
        @test [core.id] in hierarchy.groups
        @test length(hierarchy.groups) == 4
        @test all(net -> isempty(hierarchy.incidence[net]), ["a", "b", "c"])
        @test length(hierarchy.incidence["y"]) == 2
    end

    @testset "Multi-terminal regions retain the opaque fallback" begin
        netlist = parse_netlist("""
        M1 drain gate source GND NM W=1u L=1n
        R1 gate input 1k
        C1 drain 0 1p
        L1 source 0 1u
        R2 input 0 2k
        R3 drain gate 3k
        R4 drain drain 4k
        R5 other separate 5k
        """)
        hierarchy = check_hierarchy(netlist)
        opaque = only(filter(block -> block.kind == :opaque, hierarchy.blocks))
        @test opaque.components == collect(1:7)
        @test opaque.nets == ["drain", "gate", "input", "source", "0"]
        @test opaque.ports == ["drain", "gate", "input", "source"]
        @test count(block -> block.kind == :ground, hierarchy.blocks) == 0
        @test count(block -> block.kind == :bridge, hierarchy.blocks) == 1
        @test length(hierarchy.groups) == 2

        tied_mos = check_hierarchy(parse_netlist("M1 a a a 0 model\nR1 a b 1\nC1 b 0 1p"))
        @test only(tied_mos.blocks).kind == :opaque
        @test only(tied_mos.blocks).components == [1, 2, 3]
        @test only(tied_mos.blocks).ports == ["a", "b"]
    end

    @testset "Repeated pins are not ground branches" begin
        hierarchy = check_hierarchy(parse_netlist("""
        R1 a b 1
        R2 a a {same_node}
        C1 a a 1p
        L1 b 0 1u
        R3 lonely lonely 3
        """))
        locals = filter(block -> block.kind == :opaque, hierarchy.blocks)
        @test getfield.(locals, :components) == [[3], [2], [5]]
        @test getfield.(locals, :ports) == [["a"], ["a"], ["lonely"]]
        @test all(block -> !("0" in block.nets), locals)
        @test count(block -> block.kind == :ground, hierarchy.blocks) == 1
        @test length(hierarchy.incidence["a"]) == 3
        @test length(hierarchy.groups) == 2

        hierarchy = check_hierarchy(parse_netlist(
            "R1 a b 1\nR2 b c 2\nR3 c a 3\nC1 b b 1p"))
        core = only(filter(block -> block.kind == :cyclic, hierarchy.blocks))
        @test core.ports == ["b"]
    end

    @testset "Ground-only and port-only cards never create ghost devices" begin
        hierarchy = check_hierarchy(parse_netlist(
            "R1 0 GND 1\nC1 GND 0 1p\nM1 0 0 0 0 model\n.port P ONLY GND"))
        block = only(hierarchy.blocks)
        @test block.kind == :opaque
        @test block.components == [1, 2, 3]
        @test block.nets == ["0"]
        @test isempty(block.ports)
        @test hierarchy.incidence == Dict("only" => Int[])
        @test hierarchy.groups == [[1]]

        hierarchy = check_hierarchy(Netlist("", Component[], Directive[],
            [Port("P", ("a", "0"), "", 1), Port("Q", ("b", "a"), "", 2)]))
        @test isempty(hierarchy.blocks)
        @test isempty(hierarchy.groups)
        @test hierarchy.incidence == Dict("a" => Int[], "b" => Int[])
        hierarchy = check_hierarchy(Netlist("", Component[], Directive[],
            [Port("P", ("0", "0"), "", 1)]))
        @test isempty(hierarchy.incidence)
        @test isempty(hierarchy.blocks)
        @test isempty(check_hierarchy(Netlist("", Component[], Directive[], Port[])).blocks)
    end

    @testset "Metadata exposes cyclic internal nodes, not ground" begin
        hierarchy = check_hierarchy(parse_netlist("""
        R1 A B 1
        R2 B C 2
        R3 C A 3
        .port Inside B GND 50
        .port Differential C A
        .port Unused nowhere 0
        """))
        core = only(hierarchy.blocks)
        @test core.kind == :cyclic
        @test core.ports == ["a", "b", "c"]
        @test core.nets == ["a", "b", "c"]
        @test hierarchy.incidence["nowhere"] == Int[]
        @test hierarchy.groups == [[1]]
    end

    @testset "Component permutations preserve named block identities" begin
        netlist = parse_netlist("""
        R1 a b 1
        R2 b c 2
        R3 c a 3
        C1 b a 1p
        R4 a x 4
        C2 b 0 2p
        L1 b 0 1u
        R5 x x 5
        R6 elsewhere 0 6
        """)
        original = check_hierarchy(netlist)
        permutation = [9, 4, 7, 2, 8, 1, 6, 3, 5]
        reordered = Netlist(netlist.title, netlist.components[permutation],
            netlist.directives, netlist.ports)
        shuffled = check_hierarchy(reordered)
        named_signature(hierarchy) = [(block.id, block.kind, block.nets, block.ports,
            sort!([hierarchy.graph.netlist.components[index].name
                for index in block.components])) for block in hierarchy.blocks]
        @test named_signature(original) == named_signature(shuffled)
        @test original.incidence == shuffled.incidence
        @test original.groups == shuffled.groups
    end

    @testset "Long trees do not depend on the recursion limit" begin
        components = [Component("R$(index)", :R, [string(index), string(index + 1)],
            "1", index) for index in 1:10_000]
        hierarchy = block_hierarchy(Netlist("", components, Directive[], Port[]))
        @test length(hierarchy.blocks) == length(components)
        @test all(block -> block.kind == :bridge, hierarchy.blocks)
        @test only(hierarchy.groups) == collect(1:length(components))
        @test sort!([index for block in hierarchy.blocks for index in block.components]) ==
            collect(eachindex(components))
    end
end
