module SchematicStressCases

export ladder, tree, mesh, fanout, mos_ring, complete_bipartite, disconnected, stress_cases

function ladder(stages::Integer; prefix="")
    stages > 0 || throw(ArgumentError("ladder stages must be positive"))
    p = prefix
    lines = ["V$(p)drive $(p)n0 0 AC 1"]
    for i in 1:stages
        append!(lines, [
            "R$(p)$i $(p)n$(i-1) $(p)r$i 10",
            "L$(p)$i $(p)r$i $(p)n$i 1u",
            "C$(p)$i $(p)n$i 0 10p",
        ])
    end
    push!(lines, "R$(p)load $(p)n$stages 0 50")
    return join(lines, "\n")
end

function tree(depth::Integer)
    1 <= depth <= 10 || throw(ArgumentError("tree depth must be in 1:10"))
    lines = ["Vdrive n1 0 AC 1"]
    for parent in 1:2^depth-1, child in (2parent, 2parent+1)
        push!(lines, "R$child n$parent n$child 100")
    end
    for leaf in 2^depth:2^(depth+1)-1
        push!(lines, "C$leaf n$leaf 0 1n")
    end
    return join(lines, "\n")
end

function mesh(side::Integer)
    side >= 2 || throw(ArgumentError("mesh side must be at least 2"))
    lines = ["Vdrive n1_1 0 AC 1"]
    for row in 1:side, column in 1:side
        node = "n$(row)_$column"
        column < side && push!(lines, "Rh$(row)_$column $node n$(row)_$(column+1) 1k")
        row < side && push!(lines, "Rv$(row)_$column $node n$(row+1)_$column 1k")
        push!(lines, "C$(row)_$column $node 0 10p")
    end
    return join(lines, "\n")
end

function fanout(branches::Integer)
    branches > 0 || throw(ArgumentError("fanout branches must be positive"))
    lines = ["Vdrive bus 0 AC 1"]
    for i in 1:branches
        append!(lines, ["R$i bus out$i 100", "C$i out$i 0 10p"])
    end
    return join(lines, "\n")
end

function mos_ring(stages::Integer)
    stages >= 3 || throw(ArgumentError("MOS ring requires at least three stages"))
    lines = ["Vdd vdd 0 1.8", ".model NDEV NMOS", ".model PDEV PMOS"]
    for i in 1:stages
        output = mod1(i+1, stages)
        append!(lines, [
            "Mp$i n$output n$i vdd vdd PDEV L=1u W=4u",
            "Mn$i n$output n$i 0 0 NDEV L=1u W=2u",
            "C$i n$output 0 10f",
        ])
    end
    return join(lines, "\n")
end

function complete_bipartite(side::Integer)
    side >= 2 || throw(ArgumentError("bipartite side must be at least 2"))
    return join(["R$(i)_$j a$i b$j 1k" for i in 1:side for j in 1:side], "\n")
end

function disconnected(banks::Integer, stages::Integer)
    banks > 0 || throw(ArgumentError("bank count must be positive"))
    return join([ladder(stages; prefix="bank$(i)_") for i in 1:banks], "\n")
end

stress_cases() = [
    ("ladder_20", "20-stage RLC ladder", ladder(20)),
    ("ladder_64", "64-stage RLC ladder", ladder(64)),
    ("ladder_256", "256-stage RLC ladder", ladder(256)),
    ("ladder_512", "512-stage RLC ladder", ladder(512)),
    ("tree_5", "Depth-5 binary RC tree", tree(5)),
    ("mesh_6", "6 by 6 RC mesh", mesh(6)),
    ("mesh_10", "10 by 10 RC mesh", mesh(10)),
    ("fanout_64", "64-way shared drive bus", fanout(64)),
    ("fanout_128", "128-way shared drive bus", fanout(128)),
    ("mos_ring_12", "12-stage CMOS ring (display only)", mos_ring(12)),
    ("mos_ring_32", "32-stage CMOS ring (display only)", mos_ring(32)),
    ("bipartite_6", "Nonplanar K6,6 resistor graph", complete_bipartite(6)),
    ("banks_10", "10 disconnected 16-stage ladders", disconnected(10, 16)),
]

end
