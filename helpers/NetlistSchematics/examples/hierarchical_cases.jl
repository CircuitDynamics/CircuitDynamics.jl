module HierarchicalCases

export tank_tree, parallel_branch_tree, cyclic_with_tree, hierarchical_cases

function tank_tree(depth::Integer; driven=true)
    1 <= depth <= 7 || throw(ArgumentError("tank tree depth must be in 1:7"))
    lines = driven ? ["Vdrive n1 0 AC 1"] : String[]
    for node in 1:2^(depth+1)-1
        append!(lines, ["R$node n$node 0 100k", "L$node n$node 0 1u", "C$node n$node 0 1p"])
    end
    for parent in 1:2^depth-1, child in (2parent, 2parent+1)
        push!(lines, "Ccouple$child n$parent n$child 10f")
    end
    return join(lines, "\n")
end

function parallel_branch_tree(depth::Integer)
    1 <= depth <= 7 || throw(ArgumentError("parallel tree depth must be in 1:7"))
    lines = ["Vdrive n1 0 AC 1"]
    for parent in 1:2^depth-1, child in (2parent, 2parent+1)
        append!(lines, ["R$child n$parent n$child 100k",
                        "L$child n$parent n$child 1u",
                        "C$child n$parent n$child 1p"])
    end
    for leaf in 2^depth:2^(depth+1)-1
        push!(lines, "Rload$leaf n$leaf 0 50")
    end
    return join(lines, "\n")
end

function cyclic_with_tree(depth::Integer)
    core = "Vcore core_a 0 AC 1\nRcore1 core_a core_b 100\nRcore2 core_b core_c 150\nRcore3 core_c core_a 200\nRjoin core_b n1 50"
    return core * "\n" * tank_tree(depth; driven=false)
end

hierarchical_cases() = [
    ("parallel_rlc", "Parallel RLC between two nets",
        "Vdrive input 0 AC 1\nR1 input output 100k\nL1 input output 1u\nC1 input output 1p\nRload output 0 50"),
    ("tank_tree_3", "Depth-3 tree of parallel RLC tanks", tank_tree(3)),
    ("tank_tree_5", "Depth-5 tree of parallel RLC tanks", tank_tree(5)),
    ("parallel_tree_3", "Tree of parallel RLC branch blocks", parallel_branch_tree(3)),
    ("cyclic_tree_3", "Cyclic core with an attached tree of RLC tanks", cyclic_with_tree(3)),
    ("shared_core", "Two cyclic cores sharing an articulation net",
        "Vdrive a 0 AC 1\nR1 a b 1k\nR2 b c 1k\nR3 c a 1k\nR4 c d 1k\nR5 d e 1k\nR6 e c 1k\nR7 e output 50\nR8 output 0 100k\nL1 output 0 1u\nC1 output 0 1p"),
]

end
