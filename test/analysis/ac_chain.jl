@testset "Chain AC fast path" begin
    CD = CircuitDynamics
    function sweep(deck, chain)
        CD._CHAIN_AC[] = chain
        try
            return run_netlist(deck)["ac"].vectors
        finally
            CD._CHAIN_AC[] = true
        end
    end
    decks = Dict(
        "ladder" => "* ladder\nV1 src 0 AC 1\nRS src n0 50\n" *
            join(("L$k n$k n$(k + 1) 100n\nC$k n$(k + 1) 0 40p\n" for k in 0:19)) *
            "RL n20 0 50\n.ac dec 20 1e5 1e9\n.end\n",
        "sources and parallel" => "* t\nV1 a 0 AC 1\nR1 a b 10\nL1 b c 1u\nC1 c 0 1n\nC2 c 0 2n\nR2 c d 5\n" *
            "I1 d 0 AC 0.01\nL2 d 0 2u\nV2 e 0 AC 2\nR3 e d 7\n.ac dec 10 1e5 1e8\n.end\n",
        "two chains" => "* t\nV1 a 0 AC 1\nR1 a b 10\nC1 b 0 1n\nV2 x 0 AC 1\nR2 x y 10\nL1 y 0 1u\n" *
            ".ac dec 10 1e5 1e8\n.end\n",
    )
    for (name, deck) in decks
        fast, general = sweep(deck, true), sweep(deck, false)
        @test Set(keys(fast)) == Set(keys(general))
        scale = maximum(maximum(abs.(v)) for v in values(general))
        @test maximum(maximum(abs.(fast[k] .- general[k])) for k in keys(general)) <= 1e-9 * scale
    end

    # A mesh (not a path) and a controlled source use the general solver.
    mesh = "* mesh\nV1 a 0 AC 1\nR1 a b 1\nR2 b c 1\nR3 c a 1\nR4 b 0 1\nR5 c 0 1\n.ac lin 3 1e3 1e4\n.end\n"
    @test sweep(mesh, true) == sweep(mesh, false)

    @testset "lazy element currents" begin
        deck = decks["sources and parallel"]
        ac = run_netlist(deck)["ac"]
        @test !isempty(ac.vectors.pending)                       # nothing computed yet
        n = length(ac.vectors)
        current = ac["I(L1)"]
        @test length(ac.vectors) == n && length(ac.vectors.pending) < n
        # Values match a fully materialised result, and iteration computes everything.
        eager = Dict(ac.vectors)
        @test isempty(ac.vectors.pending)
        @test eager["i(l1)"] == current
    end
end
