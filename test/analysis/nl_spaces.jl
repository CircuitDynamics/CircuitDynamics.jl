using Test
using LinearAlgebra
using Random
using SparseArrays
using CircuitDynamics

# The structure-exploiting dynamic/algebraic split (peeling, QR-reduced cores,
# certified ranks) against the dense per-component SVD reference
# (`structured=false`): identical ranks and spans; bases differ only by an
# orthogonal change.

nls_orth(M) = (F = svd(Matrix(M)); F.U[:, F.S .> 1e-12*maximum(F.S; init=0.0)])
# Sine of the largest principal angle between the column spans of A and B.
function nls_sin(A, B)
    QA, QB = nls_orth(A), nls_orth(B)
    size(QA, 2) == size(QB, 2) || return Inf
    size(QA, 2) == 0 && return 0.0
    return opnorm(QA - QB*(QB'*QA))
end
function nls_rowscale(dq)
    s = vec(maximum(abs, Matrix(dq); dims=2, init=0.0))
    s[s .== 0] .= 1
    return s
end
# Row metric of the split: per-row scales, or with `row_groups` the per-unit
# maximum over each component (the metric `_nl_group_left_basis` uses).
function nls_metric(dq, row_groups)
    s = nls_rowscale(dq)
    row_groups === nothing && return Diagonal(s)
    w = copy(s)
    for rows in first(CircuitDynamics._nl_components(sparse(dq))), i in rows
        w[i] = maximum(s[j] for j in rows if row_groups[j] == row_groups[i])
    end
    return Diagonal(w)
end
# Largest σ1/σr over the components of dq in metric w (columns normalized): the
# conditioning that bounds how far two backward-stable splits may differ.
function nls_kappa(dq, w)
    B = Matrix(w) \ Matrix(dq)
    B = B ./ max.(maximum(abs, B; dims=1, init=0.0), floatmin())
    κ = 1.0
    rows, cols = CircuitDynamics._nl_components(sparse(dq))
    for (r, c) in zip(rows, cols)
        isempty(c) && continue
        sv = svdvals(B[r, c])
        k = count(>(64eps()*size(dq, 1)*sv[1]), sv)
        k > 0 && (κ = max(κ, sv[1]/sv[k]))
    end
    return κ
end

function nls_check(S, dq; row_groups=nothing, dense_limit=CircuitDynamics._NL_DENSE_SPACE_LIMIT)
    S, dq = sparse(S), sparse(dq)
    ref = CircuitDynamics._nl_spaces(S, dq; row_groups, dense_limit, structured=false)
    new = CircuitDynamics._nl_spaces(S, dq; row_groups, dense_limit)
    @test all(size(new[k]) == size(ref[k]) for k in 1:3)
    size(new[1], 2) > 0 && @test Matrix(new[1])'*Matrix(new[1]) ≈ I atol=1e-12
    w = nls_metric(dq, row_groups)
    n = size(dq, 1)
    tol = max(1e-10, 64n*eps()*nls_kappa(dq, w))
    @test nls_sin(new[1], ref[1]) <= 1e-10
    @test nls_sin((new[2]*w)', (ref[2]*w)') <= tol
    @test nls_sin((new[3]*w)', (ref[3]*w)') <= tol
    size(dq, 2) > 0 && @test norm(Matrix(new[3])*Matrix(dq)) <= 1e-10*max(1, norm(abs.(Matrix(new[3]))*abs.(Matrix(dq))))
    @test rank(Matrix(vcat(new[2], new[3])*w)) == n
    return new, ref
end

function nls_dq(c; states=0, rng=Random.default_rng())
    n = length(c.unknown_names)
    ev = NonlinearEvaluator(c)
    evaluate!(ev, zeros(n))
    cols = [sparse(ev.dq)]
    for _ in 1:states
        evaluate!(ev, 0.1 .* randn(rng, n) .* c.state_scales)
        push!(cols, sparse(ev.dq))
    end
    return reduce(hcat, cols)
end

function nls_jj_ladder(cells; coupling=true)
    registry = load_nonlinear_catalog()
    lines = ["Iinput 0 1 DC 0", "Rport1 1 0 50", "Rport2 $(cells+2) 0 50", "Ccouple 1 2 2p"]
    instances = ModelInstance[]
    for j in 1:cells
        push!(instances, instantiate_model(registry, "nonlinear.josephson_rcsj", "xjj$j";
            parameters=Dict("critical_current"=>10e-6, "resistance"=>100e6, "capacitance"=>20e-15),
            ports=Dict("branch"=>(string(j+1), string(j+2)))))
    end
    for node in 2:cells+2
        push!(lines, "Cg$node $node 0 100f")
        coupling && node < cells+2 && push!(lines, "Cc$node $node $(node+1) 5f")
    end
    return compile_nonlinear(ModelAssembly(registry, parse_netlist(join(lines, "\n")); instances))
end

function nls_cmos_ring(stages; tox=false)
    io = IOBuffer()
    println(io, "* ring")
    println(io, ".model nm NMOS(level=1 vto=0.7 kp=110u gamma=0.4 phi=0.7 lambda=0.04$(tox ? " tox=20n" : "") cgso=0.3n cgdo=0.3n cgbo=0.1n)")
    println(io, ".model pm PMOS(level=1 vto=-0.7 kp=50u gamma=0.5 phi=0.7 lambda=0.05$(tox ? " tox=20n" : "") cgso=0.3n cgdo=0.3n cgbo=0.1n)")
    println(io, "VDD vdd 0 3.3")
    for k in 1:stages
        out = k == stages ? 1 : k + 1
        println(io, "MN$k r$out r$k 0 0 nm L=2u W=4u")
        println(io, "MP$k r$out r$k vdd vdd pm L=2u W=8u")
        tox || println(io, "CL$k r$out 0 20f")
    end
    println(io, ".tran 1n 10n\n.end")
    return spice_compile(spice_circuit(String(take!(io))))
end

# Random storage matrix with planted structure (ground capacitors: singleton
# rows; floating capacitors and capacitor loops: dependent rows; isolated
# unknowns) and a charge Jacobian of equal rank (dq = P·S·[I R], P of full
# column rank), with widely varying row scales.
function nls_random_case(rng, n; loops=true, wide=false)
    rows = Vector{Vector{Pair{Int,Float64}}}()
    nodes = randperm(rng, n)[1:max(2, n ÷ 2)]
    for a in nodes
        rand(rng) < 0.5 && push!(rows, [a => 10.0^(-14 + 3rand(rng))])
    end
    for _ in 1:n
        a, b = rand(rng, nodes, 2)
        a == b && continue
        c = 10.0^(-15 + 4rand(rng))
        push!(rows, [a => c, b => -c])
    end
    if loops && length(nodes) >= 3
        a, b, d = nodes[1:3]
        for (u, v) in ((a, b), (b, d), (d, a))
            push!(rows, [u => 1e-12, v => -1e-12])
        end
    end
    I_, J_, V_ = Int[], Int[], Float64[]
    for (k, r) in enumerate(rows), (j, v) in r
        push!(I_, k); push!(J_, j); push!(V_, v)
    end
    S = sparse(I_, J_, V_, length(rows), n)
    k = size(S, 1)
    m = n + k ÷ 3
    P = spzeros(m, k)
    for (t, i) in enumerate(randperm(rng, m)[1:min(k, m)])
        P[i, t] = 10.0^(3rand(rng))
    end
    for _ in 1:k
        P[rand(rng, 1:m), rand(rng, 1:k)] += randn(rng)
    end
    dq0 = P*S
    dq = wide ? hcat(dq0, dq0*sprandn(rng, n, 2n, 0.05)) : dq0
    # Square n×n charge Jacobian: keep the first n rows of dq (rank must still match).
    dq = dq[1:n, :]
    return dropzeros!(S), dropzeros!(dq)
end

@testset "Structured nonlinear space decomposition" begin
    @testset "Josephson ladders" begin
        for cells in (4, 16, 64), coupling in (false, true)
            c = nls_jj_ladder(cells; coupling)
            n = length(c.unknown_names)
            new, ref = nls_check(c.storage, nls_dq(c); row_groups=c.row_units)
            @test size(new[1], 2) == size(c.dynamic, 2)
            @test Matrix(c.dynamic*c.dynamic') ≈ Matrix(new[1]*new[1]') atol=1e-10
        end
    end

    @testset "CMOS rings (sampled device columns)" begin
        rng = MersenneTwister(11)
        for stages in (5, 11, 21), tox in (false, true)
            c = nls_cmos_ring(stages; tox)
            nls_check(c.storage, nls_dq(c; states=2, rng); row_groups=c.row_units)
        end
    end

    @testset "Random structured circuits" begin
        rng = MersenneTwister(7)
        checked = 0
        for trial in 1:60
            n = rand(rng, 4:40)
            S, dq = nls_random_case(rng, n; loops=isodd(trial), wide=trial % 3 == 0)
            # Rank-consistent cases only; mismatches are covered by the error test.
            rank(Matrix(S)) == rank(Matrix(dq)) || continue
            groups = rand(rng, (:volt, :ampere), n)
            nls_check(S, dq; row_groups=isodd(trial) ? groups : nothing)
            checked += 1
        end
        @test checked >= 20
    end

    @testset "Peeled blocks with coupled pivots match the dense rank" begin
        # Row 1 peels (singleton column 1) and couples into a nearly
        # dependent 2×2 core whose smallest singular value is swept across
        # the rank tolerance; decisions must equal the dense ones.
        n = 5
        for δ in 64eps()*n .* (0.01, 0.5, 1.0, 2.0, 4.0, 50.0, 1e6), x in (1.0, 1e3)
            dq = sparse([1.0 x 0 0; 0 1 1 0; 0 1 1+δ 0; 0 0 0 1; 0 0 0 0])
            dense_ok(r) = try
                CircuitDynamics._nl_spaces(sparse(1.0I, r, n), dq; structured=false)
                true
            catch err
                err isa CircuitSolveError || rethrow()
                false
            end
            r = findfirst(dense_ok, 1:4)
            @test r !== nothing
            S = sparse(1.0I, r, n)
            new = CircuitDynamics._nl_spaces(S, dq)
            old = CircuitDynamics._nl_spaces(S, dq; structured=false)
            @test size(new[2]) == size(old[2]) && size(new[3]) == size(old[3])
            @test nls_sin(new[3]', old[3]') <= 1e-8
        end
        # Certificate internals: a coupled near-singular pivot is marginal.
        B = sparse([1.0 1e8; 0 1.0])
        f = CircuitDynamics._nl_fast_block(B; left=true, force=true)
        @test CircuitDynamics._nl_fast_rank(f, 1e-9, 1e-9) == -1
        f = CircuitDynamics._nl_fast_block(sparse([2.0 0.5; 0 1.0]); left=true, force=true)
        @test length(f.pivots) + CircuitDynamics._nl_fast_rank(f, 1e-12, 1e-12) == 2
    end

    @testset "Rank mismatch raises the same error" begin
        S = sparse([1.0 0 0; 0 1.0 0])
        dq = sparse([1.0 0 0; 0 0 0; 0 0 0])
        @test_throws CircuitSolveError CircuitDynamics._nl_spaces(S, dq; structured=false)
        @test_throws CircuitSolveError CircuitDynamics._nl_spaces(S, dq)
        # Peelable but rank deficient charge block (duplicate rows).
        dq = sparse([1.0 2.0 0; 1.0 2.0 0; 0 0 0])
        S = sparse([1.0 0 0; 0 1.0 0; 0 0 1.0])
        @test_throws CircuitSolveError CircuitDynamics._nl_spaces(S, dq; structured=false)
        @test_throws CircuitSolveError CircuitDynamics._nl_spaces(S, dq)
    end

    @testset "Large components and dense_limit" begin
        c = nls_jj_ladder(16)
        dq = nls_dq(c)
        nls_check(c.storage, dq; row_groups=c.row_units, dense_limit=1)
        nls_check(c.storage, dq; row_groups=c.row_units, dense_limit=8)
    end
end
