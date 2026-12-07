using SparseArrays

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
end

# Tridiagonal (RC-ladder-like) conductance matrix with a gmin-level diagonal.
_lat_line(n; g=1.0, gmin=1e-3) = spdiagm(-1 => fill(-g, n - 1), 0 => fill(2g + gmin, n), 1 => fill(-g, n - 1))

# Grid conductance matrix (m×m nodes).
function _lat_mesh(m)
    n = m * m
    id(i, j) = (j - 1) * m + i
    I, J, V = Int[], Int[], Float64[]
    for j in 1:m, i in 1:m
        k = id(i, j)
        push!(I, k); push!(J, k); push!(V, 1e-3)
        for (a, b) in ((i + 1, j), (i, j + 1))
            (a <= m && b <= m) || continue
            l = id(a, b)
            append!(I, [k, l, k, l]); append!(J, [k, l, l, k]); append!(V, [1.0, 1.0, -1.0, -1.0])
        end
    end
    return sparse(I, J, V, n, n)
end

# Scale the stored diagonal entries of `unknowns` in place.
function _lat_scale_diagonal!(A, unknowns, factor)
    for k in unknowns
        r = nzrange(A, k)
        A.nzval[r[searchsortedfirst(rowvals(A)[r], k)]] *= factor
    end
    return A
end

@testset "Partitioned latency-aware linear solves" begin
    _lat_alloc_factor(cache, A) = @allocated factorize!(cache, A)
    _lat_alloc_solve(x, cache, b) = @allocated solve!(x, cache, b)

    @testset "version-independent dense LAPACK getrf (Julia 1.10+)" begin
        rng = MersenneTwister(110)
        for T in (Float64, ComplexF64), n in (1, 7, 32)
            A = randn(rng, T, n, n) + n * I
            F = copy(A); ipiv = zeros(LinearAlgebra.BlasInt, n)
            @test CircuitDynamics._ls_getrf!(F, ipiv) == 0
            R = lu(A; check=false)
            @test F == R.factors
            @test ipiv == R.ipiv
            F .= A
            @test (@allocated CircuitDynamics._ls_getrf!(F, ipiv)) == 0
        end
        S = [1.0 2.0; 2.0 4.0]
        @test CircuitDynamics._ls_getrf!(copy(S), zeros(LinearAlgebra.BlasInt, 2)) > 0
        @test_throws DimensionMismatch CircuitDynamics._ls_getrf!(zeros(3, 3), zeros(LinearAlgebra.BlasInt, 2))
        # The dense cache path uses it and stays allocation-free when warm.
        D = randn(rng, 20, 20) + 20I
        c = factorize!(LinearSolveCache(), D)
        @test (@allocated factorize!(c, D)) == 0
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), S)
    end

    @testset "disabled partition is the unchanged monolithic path (bitwise)" begin
        rng = MersenneTwister(15)
        A = sprand(rng, 400, 400, 0.01) + 5I
        Z = A + im * sprand(rng, 400, 400, 0.01)
        D = randn(rng, 20, 20) + 20I
        for M in (A, Z, D, Matrix(A))
            b = randn(rng, eltype(M), size(M, 1))
            x0 = solve!(factorize!(LinearSolveCache(), M), b)
            x1 = solve!(factorize!(LinearSolveCache(partition=false), M), b)
            x2 = with_linear_solve_options(partition=false) do
                solve!(factorize!(LinearSolveCache(), M), b)
            end
            @test x1 == x0
            @test x2 == x0
        end
        c = LinearSolveCache()
        @test c.partition === :none
        @test partition_statistics(factorize!(c, A)).active === :none
        @test_throws ArgumentError LinearSolveCache(partition=:metis)
        @test_throws ArgumentError LinearSolveCache(partition=true, domain_size=1)
        @test_throws ArgumentError LinearSolveCache(partition=true, latency_tol=-1)
        @test_throws ArgumentError with_linear_solve_options(() -> 1; bogus=1)
        # Task-local defaults: nested scopes, explicit keywords win.
        with_linear_solve_options(partition=:btf, domain_size=32) do
            @test LinearSolveCache().partition === :btf
            @test LinearSolveCache().domain_size == 32
            @test LinearSolveCache(partition=false).partition === :none
            with_linear_solve_options(partition=:domains) do
                @test LinearSolveCache().partition === :domains
                @test LinearSolveCache().domain_size == 32
            end
            @test LinearSolveCache().partition === :btf
        end
        @test LinearSolveCache().partition === :none
        @test occursin("partition=domains", sprint(show, LinearSolveCache(partition=:domains)))
    end

    @testset "BTF on the value pattern (stored zeros excluded)" begin
        rng = MersenneTwister(7)
        n = 300
        L = tril(sprand(rng, n, n, 0.02), -1) + spdiagm(0 => 1 .+ rand(rng, n))
        # Symmetric *stored* pattern (upper entries stored as explicit zeros),
        # lower-triangular *values*: structural BTF sees one irreducible block.
        li, lj, lv = findnz(L)
        A = sparse(vcat(li, lj), vcat(lj, li), vcat(lv, zero(lv)), n, n)
        nnz(A) > nnz(L) || error("fixture must store explicit zeros")
        A ≈ L || error("fixture values must stay lower triangular")
        b = randn(rng, n)
        cache = LinearSolveCache(partition=:btf)
        x = solve!(factorize!(cache, A), b)
        @test norm(A * x - b) <= 1e-12 * norm(b)
        s = partition_statistics(cache)
        @test s.active === :btf
        @test s.blocks == n                # every block 1×1 on the value pattern
        @test s.partition_updates == 0
        # A stored zero becoming nonzero across blocks forces a new partition.
        A2 = copy(A)
        q = findfirst(k -> iszero(nonzeros(A2)[k]), eachindex(nonzeros(A2)))
        nonzeros(A2)[q] = 0.5
        x2 = solve!(factorize!(cache, A2), b)
        @test norm(A2 * x2 - b) <= 1e-12 * norm(b)
        s2 = partition_statistics(cache)
        @test s2.partition_updates == 1
        @test s2.blocks < n
        @test x2 ≈ Matrix(A2) \ b rtol = 1e-10
        # Values flowing back to zero keep the (still valid) coarser partition.
        x3 = solve!(factorize!(cache, A), b)
        @test x3 ≈ x rtol = 1e-12
        @test partition_statistics(cache).partition_updates == 1
        # Irreducible matrices fall back to the monolithic path.
        c1 = LinearSolveCache(partition=:btf)
        M = _lat_line(200)
        @test solve!(factorize!(c1, M), ones(200)) ≈ Matrix(M) \ ones(200) rtol = 1e-12
        @test partition_statistics(c1).active === :none
    end

    @testset "MNA with a voltage source, gmin and charge slots" begin
        # Node 1..n line, branch unknown n+1 for a V source at node 1 (zero
        # diagonal), stored-zero charge slots on every node (DC: α = 0).
        n = 400
        G = _lat_line(n; gmin=1e-12)
        I, J, V = findnz(G)
        append!(I, [1, n + 1, n + 1]); append!(J, [n + 1, 1, n + 1]); append!(V, [1.0, 1.0, 0.0])
        A = sparse(I, J, V, n + 1, n + 1)
        b = zeros(n + 1); b[end] = 1.0
        for method in (:btf, :domains, :auto)
            cache = LinearSolveCache(partition=method, domain_size=64)
            x = solve!(factorize!(cache, A), b)
            @test x ≈ Matrix(A) \ b rtol = 1e-9
            @test x[1] ≈ 1.0 rtol = 1e-12
        end
        cache = LinearSolveCache(partition=:domains, domain_size=64)
        factorize!(cache, A)
        @test partition_statistics(cache).active === :domains
        @test partition_statistics(cache).fallbacks == 0
    end

    @testset "singularity semantics are preserved" begin
        for method in (:btf, :domains, :auto)
            # floating node: an empty row/column and a zero 2×2 block
            F = _lat_line(100)
            F[50, :] .= 0; F[:, 50] .= 0
            @test_throws CircuitSolveError factorize!(LinearSolveCache(partition=method, domain_size=16), F)
            dropzeros!(F)
            F[50, 50] = 0.0                      # stored zero only
            @test_throws CircuitSolveError factorize!(LinearSolveCache(partition=method, domain_size=16), F)
            # Exactly singular block-triangular input (a zero 1×1 diagonal block).
            T = sparse(tril(ones(40, 40)))
            T[17, 17] = 0.0
            @test_throws CircuitSolveError factorize!(LinearSolveCache(partition=method, domain_size=16), T)
            # Nonfinite input.
            N = _lat_line(60); N[3, 3] = NaN
            @test_throws CircuitSolveError factorize!(LinearSolveCache(partition=method, domain_size=16), N)
            # gmin-level physical paths still factor (cond ~ 1e12).
            g = _lat_line(200; gmin=0.0)
            g[1, 1] += 1e-12
            x = solve!(factorize!(LinearSolveCache(partition=method, domain_size=16), g), ones(200))
            @test norm(g * x - ones(200)) <= 1e-6 * norm(x)
            # Two disconnected halves, one of them floating (a pure Laplacian).
            floating = _lat_line(50; gmin=0.0)
            floating[1, 1] = floating[50, 50] = 1.0
            H = blockdiag(_lat_line(50), floating)
            @test_throws CircuitSolveError factorize!(LinearSolveCache(partition=method, domain_size=16), H)
        end
        # A cache that failed is not left with a valid factorization.
        c = LinearSolveCache(partition=:btf)
        T = sparse(tril(ones(40, 40))); T[3, 3] = 0
        @test_throws CircuitSolveError factorize!(c, T)
        @test_throws ArgumentError solve!(c, ones(40))
    end

    @testset "partial refactorization of changed blocks (domains)" begin
        n = 4000
        A = _lat_line(n)
        b = randn(MersenneTwister(1), n)
        cache = LinearSolveCache(partition=:domains, domain_size=200)
        mono = LinearSolveCache()
        factorize!(cache, A); factorize!(mono, A)
        s0 = partition_statistics(cache)
        @test s0.active === :domains
        @test s0.blocks >= 10
        @test s0.border >= 1
        @test s0.block_factorizations == s0.blocks + 1        # every domain + Schur border
        @test solve!(cache, b) ≈ solve!(mono, b) rtol = 1e-12
        # Identical values: nothing is refactored.
        factorize!(cache, A)
        s1 = partition_statistics(cache)
        @test s1.block_factorizations == s0.block_factorizations
        @test s1.blocks_skipped == s0.blocks_skipped + s0.blocks
        # Localized change (one corner): one domain + the border.
        A2 = _lat_scale_diagonal!(copy(A), 1:3, 1.5)
        factorize!(cache, A2); factorize!(mono, A2)
        s2 = partition_statistics(cache)
        @test s2.block_factorizations == s1.block_factorizations + 2
        @test s2.blocks_skipped == s1.blocks_skipped + s0.blocks - 1
        x, y = solve!(cache, b), solve!(mono, b)
        @test x ≈ y rtol = 1e-12
        @test norm(A2 * x - b) <= 1e-12 * norm(b)
        # Exactly zero right-hand-side blocks are not solved.
        e = zeros(n); e[end] = 1.0
        before = partition_statistics(cache).solves_skipped
        @test solve!(cache, e) ≈ solve!(mono, e) rtol = 1e-12
        @test partition_statistics(cache).solves_skipped > before
        # 2-D mesh with an active corner.
        M = _lat_mesh(40)
        cm = LinearSolveCache(partition=:domains, domain_size=128)
        factorize!(cm, M)
        sm = partition_statistics(cm)
        M2 = _lat_scale_diagonal!(copy(M), [1, 2, 41], 3.0)
        factorize!(cm, M2)
        sm2 = partition_statistics(cm)
        @test sm2.block_factorizations - sm.block_factorizations <= 3
        bm = randn(MersenneTwister(2), size(M, 1))
        @test norm(M2 * solve!(cm, bm) - bm) <= 1e-12 * norm(bm)
    end

    @testset "latent blocks: tolerance, refinement and exact fallback" begin
        n = 3000
        A = _lat_line(n)
        b = randn(MersenneTwister(3), n)
        cache = LinearSolveCache(partition=:domains, domain_size=150, latency_tol=1e-4)
        factorize!(cache, A)
        f0 = partition_statistics(cache).block_factorizations
        # Backward error of the equilibrated solve (the monolithic KLU level).
        backward(M, x) = norm(M * x - b, Inf) / (norm(b, Inf) + opnorm(M, Inf) * norm(x, Inf))
        # Small drift everywhere: no block is refactored; solves are refined.
        A2 = copy(A); nonzeros(A2) .*= (1 .+ 1e-6 .* (1:nnz(A2)) ./ nnz(A2))
        factorize!(cache, A2)
        @test partition_statistics(cache).block_factorizations == f0
        x = solve!(cache, b)
        @test backward(A2, x) <= 1e-13
        @test x ≈ Matrix(A2) \ b rtol = 1e-9
        @test partition_statistics(cache).refinements >= 1
        # Large localized change: that block is refactored exactly.
        A3 = _lat_scale_diagonal!(copy(A2), 1:2, 2.0)
        factorize!(cache, A3)
        @test partition_statistics(cache).block_factorizations > f0
        @test backward(A3, solve!(cache, b)) <= 1e-13
        # Exact mode (latency_tol = 0) never keeps drifted factors.
        exact = LinearSolveCache(partition=:domains, domain_size=150)
        factorize!(exact, A); e0 = partition_statistics(exact).block_factorizations
        factorize!(exact, A2)
        @test partition_statistics(exact).block_factorizations > e0
        @test backward(A2, solve!(exact, b)) <= 1e-13
    end

    @testset "complex systems and complex right-hand sides" begin
        rng = MersenneTwister(11)
        n = 1200
        Y = _lat_line(n) + im * 1e-2 * _lat_line(n; gmin=0.0) + 1e-3im * I
        b = randn(rng, ComplexF64, n)
        for method in (:domains, :auto)
            c = LinearSolveCache(partition=method, domain_size=100)
            x = solve!(factorize!(c, Y), b)
            @test norm(Y * x - b) <= 1e-12 * norm(b)
            @test partition_statistics(c).active === :domains
        end
        Lc = sparse(tril(sprand(rng, 200, 200, 0.03) + im * sprand(rng, 200, 200, 0.03), -1)) + (2 + im) * I
        bc = randn(rng, ComplexF64, 200)
        c = LinearSolveCache(partition=:btf)
        @test norm(Lc * solve!(factorize!(c, Lc), bc) - bc) <= 1e-12 * norm(bc)
        @test partition_statistics(c).active === :btf
        # Complex right-hand side with a real partitioned factorization.
        A = _lat_line(800)
        cr = factorize!(LinearSolveCache(partition=:domains, domain_size=100), A)
        bz = randn(rng, ComplexF64, 800)
        xz = similar(bz)
        solve!(xz, cr, bz)
        @test norm(A * xz - bz) <= 1e-12 * norm(bz)
    end

    @testset "zero allocations on warm partitioned factorize!/solve!" begin
        A = _lat_line(2000)
        A2 = _lat_scale_diagonal!(copy(A), 1:5, 1.1)
        b = randn(MersenneTwister(4), 2000)
        x = zeros(2000)
        for (method, B) in ((:domains, A), (:btf, sparse(tril(A))))
            B2 = _lat_scale_diagonal!(copy(B), 1:5, 1.1)
            c = LinearSolveCache(partition=method, domain_size=200)
            factorize!(c, B); factorize!(c, B2); factorize!(c, B); solve!(x, c, b); solve!(x, c, b)
            @test partition_statistics(c).active === method
            @test _lat_alloc_factor(c, B2) == 0
            @test _lat_alloc_solve(x, c, b) == 0
            @test _lat_alloc_factor(c, B) == 0
            @test _lat_alloc_solve(x, c, b) == 0
        end
        Z = A + 1e-3im * I
        cz = LinearSolveCache(partition=:domains, domain_size=200)
        bz = randn(MersenneTwister(5), ComplexF64, 2000); xz = similar(bz)
        factorize!(cz, Z); factorize!(cz, Z); solve!(xz, cz, bz); solve!(xz, cz, bz)
        @test _lat_alloc_factor(cz, Z) == 0
        @test _lat_alloc_solve(xz, cz, bz) == 0
    end

    @testset "nonlinear analyses inside with_linear_solve_options" begin
        S = ScalingCircuits
        sc = S.diode_ladder(200)
        c = S.compile_scaling(sc)
        times = collect(range(0, 1e-7; length=41))
        drive = S.stimulus(sc)
        reference = solve_transient(c, times; waveforms=drive)
        partitioned = with_linear_solve_options(partition=:domains, domain_size=64) do
            solve_transient(c, times; waveforms=drive)
        end
        @test partitioned.time == reference.time
        @test maximum(abs.(partitioned.state .- reference.state)) <= 1e-6
        dc0 = solve_dc(c)
        dc1 = with_linear_solve_options(() -> solve_dc(c); partition=:auto, domain_size=64)
        @test maximum(abs.(dc1.state .- dc0.state)) <= 1e-9
    end
end

@testset "ReducedTD local error control, bypass and partitioned corrector" begin
    function _lat_rc_chain(n; source_dc=0.0)
        elements = NetlistElement[
            NetlistElement("v1", :V, "s", "0"; dc=source_dc, ac=1),
            NetlistElement("rs", :R, "s", "a0"; value=100)]
        for j in 1:n
            push!(elements, NetlistElement("r$j", :R, "a$(j-1)", "a$j"; value=100),
                NetlistElement("c$j", :C, "a$j", "0"; value=1e-6))
        end
        push!(elements, NetlistElement("rl", :R, "a$n", "0"; value=1000))
        return Netlist(elements)
    end
    function _lat_diode_line(n; every=4)
        registry = load_nonlinear_catalog()
        net = _lat_rc_chain(n)
        instances = [instantiate_model(registry, "nonlinear.diode", "xd$j";
            parameters=Dict("saturation_current" => 1e-9, "thermal_voltage" => 0.025,
                "capacitance" => 1e-9, "transit_time" => 0.0),
            ports=Dict("branch" => ("a$j", "0"))) for j in every:every:n]
        return ModelAssembly(registry, net; instances)
    end

    @testset "adaptive steps meet the requested accuracy (linear reduced model)" begin
        net = _lat_rc_chain(20)
        probes = [("voltage", "a20", "0"), ("current", "rl")]
        reduced = compile_reduced_td(net; probes,
            options=ReductionOptions(rtol=1e-4, atol=1e-8, max_order=12, bandwidth=1000))
        times = range(0, 0.04; length=41)
        laws = Dict("v1" => PulseSource(0, 1, 0.001, 0.001, 0.001, 0.02, 0.05))
        reference = solve_transient(reduced, times; waveforms=laws, maxstep=2e-6)
        fixed = solve_transient(reduced, times; waveforms=laws)
        @test solve_transient(reduced, times; waveforms=laws, adaptive=false).outputs == fixed.outputs
        @test fixed.metadata.adaptive == false && fixed.metadata.rejected_steps == 0
        err(r) = maximum(abs.(node_voltage(r, "a20") - node_voltage(reference, "a20")))
        loose = solve_transient(reduced, times; waveforms=laws, adaptive=true, reltol=1e-3)
        tight = solve_transient(reduced, times; waveforms=laws, adaptive=true, reltol=1e-5)
        @test loose.metadata.adaptive
        # Local (per-step) control: the global error follows the tolerance.
        @test err(tight) < err(loose) / 5
        @test err(tight) <= 5e-5
        @test err(loose) <= 1e-3
        @test tight.steps > loose.steps
        @test loose.time == fixed.time
        @test branch_current(tight, "rl") ≈ node_voltage(tight, "a20") ./ 1000
        # A step-size floor that cannot meet the tolerance accepts at the floor.
        floor = solve_transient(reduced, times; waveforms=laws, adaptive=true, reltol=1e-9,
            minstep=1e-4, maxstep=1e-3)
        @test all(isfinite, floor.outputs)
        @test_throws ArgumentError solve_transient(reduced, times; waveforms=laws, adaptive=true, reltol=0)
    end

    @testset "adaptive steps with retained nonlinear devices" begin
        registry = load_nonlinear_catalog()
        raw = _lat_rc_chain(20; source_dc=0.2)
        base = Netlist(filter(e -> e.name != "c20", raw.elements))
        instance = instantiate_model(registry, "nonlinear.diode", "xn";
            parameters=Dict("saturation_current" => 1e-6, "thermal_voltage" => 0.1,
                "capacitance" => 1e-6, "transit_time" => 1e-4),
            ports=Dict("branch" => ("a20", "0")))
        assembly = ModelAssembly(registry, base; instances=[instance])
        probes = [("voltage", "a20", "0"), ("current", "xn")]
        reduced = compile_reduced_td(assembly; probes,
            options=ReductionOptions(bandwidth=1000, max_order=12, rtol=1e-3, atol=1e-8))
        times = range(0, 0.01; length=101)
        laws = Dict("v1" => SinusoidalSource(0.02, 100; offset=0.2))
        # Fine fixed grid (previously failed on a round-off remainder step).
        reference = solve_transient(reduced, times; waveforms=laws, maxstep=5e-6)
        fixed = solve_transient(reduced, times; waveforms=laws)
        adaptive = solve_transient(reduced, times; waveforms=laws, adaptive=true, reltol=1e-4)
        e(r) = maximum(abs.(node_voltage(r, "a20") - node_voltage(reference, "a20")))
        @test e(adaptive) <= 2e-6
        @test adaptive.steps < fixed.steps
        @test maximum(abs.(branch_current(adaptive, "xn") - branch_current(reference, "xn"))) <= 1e-8
    end

    @testset "device bypass and partitioned corrector parity" begin
        assembly = _lat_diode_line(400)
        probes = [("voltage", "a1", "0"), ("voltage", "a200", "0")]
        full = compile_td(assembly; probes, mode=TD())
        times = range(0, 4e-6; length=81)
        laws = Dict("v1" => PulseSource(0, 1.0, 2e-7, 5e-8, 5e-8, 1e-6, 4e-6))
        reference = solve_transient(full, times; waveforms=laws)
        @test reference.metadata.device_bypassed == 0
        @test reference.metadata.partition.active === :none
        bypassed = solve_transient(full, times; waveforms=laws, bypass=true)
        @test bypassed.metadata.device_bypassed > 0
        @test bypassed.metadata.device_kernel_evaluations < reference.metadata.device_kernel_evaluations
        @test maximum(abs.(bypassed.outputs - reference.outputs)) <= 1e-5
        partitioned = solve_transient(full, times; waveforms=laws, partition=:domains, domain_size=128)
        p = partitioned.metadata.partition
        @test p.active === :domains
        @test p.blocks_skipped > 0
        @test maximum(abs.(partitioned.outputs - reference.outputs)) <= 1e-9
        both = solve_transient(full, times; waveforms=laws, bypass=true, partition=:domains,
            domain_size=128)
        @test maximum(abs.(both.outputs - bypassed.outputs)) <= 1e-9
        @test both.metadata.partition.blocks_skipped >= p.blocks_skipped
        adaptive = solve_transient(full, times; waveforms=laws, adaptive=true, bypass=true,
            partition=:domains, domain_size=128)
        @test maximum(abs.(adaptive.outputs - reference.outputs)) <= 2e-3
    end
end
