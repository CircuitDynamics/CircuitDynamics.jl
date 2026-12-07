using SparseArrays

@testset "LinearSolveCache (KLU / LAPACK)" begin
    _ls_alloc_factor(cache, A) = @allocated factorize!(cache, A)
    _ls_alloc_solve(x, cache, b) = @allocated solve!(x, cache, b)

    @testset "dense and sparse correctness" begin
        rng = MersenneTwister(20261206)
        for n in (1, 5, 32, 60)
            A = randn(rng, n, n) + n * I
            b = randn(rng, n)
            cache = LinearSolveCache(context="dense test")
            factorize!(cache, A)
            @test !cache.sparse && cache.n == n && cache.eltype === Float64
            @test norm(A * solve!(cache, b) - b) <= 1e-12 * norm(b) * n
            S = sparse(A)
            factorize!(cache, S)
            @test cache.sparse
            @test norm(S * solve!(cache, b) - b) <= 1e-12 * norm(b) * n
        end
        n = 300
        A = sprand(rng, n, n, 0.01) + 5I
        b = randn(rng, n)
        cache = LinearSolveCache()
        factorize!(cache, A)
        x = solve!(cache, b)
        @test norm(A * x - b) <= 1e-12 * norm(b)
        # in-place, aliasing x === b
        y = copy(b)
        solve!(y, cache, y)
        @test y ≈ x rtol = 1e-14
        # badly scaled rows/columns are equilibrated internally
        D1, D2 = Diagonal(10.0 .^ rand(rng, -6:6, n)), Diagonal(10.0 .^ rand(rng, -6:6, n))
        B = D1 * A * D2
        factorize!(cache, B)
        @test norm(D1 \ (B * solve!(cache, b) - b)) <= 1e-10 * norm(D1 \ b)
        # other element/index types are normalized
        A32 = SparseMatrixCSC{Float64,Int32}(A)
        @test norm(A * solve!(factorize!(LinearSolveCache(), A32), b) - b) <= 1e-12 * norm(b)
        @test solve!(factorize!(LinearSolveCache(), [2 0; 0 4]), [2.0, 4.0]) ≈ [1, 1]
    end

    @testset "complex systems" begin
        rng = MersenneTwister(7)
        n = 200
        Z = sprand(rng, n, n, 0.02) + im * sprand(rng, n, n, 0.02) + (3 + im) * I
        b = randn(rng, ComplexF64, n)
        cache = factorize!(LinearSolveCache(), Z)
        @test cache.eltype === ComplexF64
        @test norm(Z * solve!(cache, b) - b) <= 1e-12 * norm(b)
        Zd = Matrix(Z[1:20, 1:20])
        @test norm(Zd * solve!(factorize!(cache, Zd), b[1:20]) - b[1:20]) <= 1e-12 * norm(b[1:20])
        # complex right-hand side with a real factorization
        A = sprand(rng, n, n, 0.02) + 4I
        real_cache = factorize!(LinearSolveCache(), A)
        @test norm(A * solve!(real_cache, b) - b) <= 1e-12 * norm(b)
        xc = similar(b)
        solve!(xc, real_cache, b)
        @test norm(A * xc - b) <= 1e-12 * norm(b)
    end

    @testset "symbolic reuse and dense-to-KLU conversion" begin
        rng = MersenneTwister(3)
        n = 120
        A = sprand(rng, n, n, 0.03) + 4I
        cache = LinearSolveCache()
        factorize!(cache, A)
        @test cache.symbolic_factorizations == 1
        for k in 1:5
            nonzeros(A) .*= 1 + 0.1k
            factorize!(cache, A)
        end
        @test cache.factorizations == 6
        @test cache.symbolic_factorizations == 1
        b = randn(rng, n)
        @test norm(A * solve!(cache, b) - b) <= 1e-12 * norm(b)
        B = A + sparse([1], [n], [1.0], n, n)   # new pattern
        factorize!(cache, B)
        @test cache.symbolic_factorizations == 2
        @test norm(B * solve!(cache, b) - b) <= 1e-12 * norm(b)
        # large, sparse-valued dense matrices use KLU on their nonzero pattern
        D = Matrix(A)
        dcache = LinearSolveCache()
        factorize!(dcache, D)
        D .*= 1.5
        factorize!(dcache, D)
        @test !dcache.sparse
        @test dcache.symbolic_factorizations == 1
        @test norm(D * solve!(dcache, b) - b) <= 1e-12 * norm(b)
        D[2, n - 1] = 0.5   # nonzero outside the cached pattern
        factorize!(dcache, D)
        @test dcache.symbolic_factorizations == 2
        @test norm(D * solve!(dcache, b) - b) <= 1e-12 * norm(b)
        # dense-ish large matrices use LAPACK
        F = randn(rng, 50, 50) + 50I
        fcache = factorize!(LinearSolveCache(), F)
        @test fcache.symbolic_factorizations == 0
        @test norm(F * solve!(fcache, b[1:50]) - b[1:50]) <= 1e-12 * norm(b[1:50])
    end

    @testset "refactor fallback when the old pivot order degrades" begin
        A = sparse([4.0 1.0 0.0; 1.0 4.0 1.0; 0.0 1.0 4.0])
        cache = factorize!(LinearSolveCache(), A)
        A2 = copy(A)
        A2[1, 1] = 1e-14
        A2[2, 2] = 1e-14
        factorize!(cache, A2)
        @test cache.refactor_fallbacks >= 1
        @test cache.symbolic_factorizations == 1
        b = [1.0, 2.0, 3.0]
        @test norm(A2 * solve!(cache, b) - b) <= 1e-12
    end

    @testset "singularity and nonfinite input" begin
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), [1.0 2.0; 2.0 4.0])
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), sparse([1.0 2.0; 2.0 4.0]))
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), sparse([1.0 0.0; 0.0 0.0]))
        # structurally singular: no empty row/column, structural rank 2
        structural = sparse([1, 2, 3, 3], [1, 1, 2, 3], [1.0, 2.0, 3.0, 4.0], 3, 3)
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), structural)
        # numerically rank deficient (pivot ratio test, no SVD)
        nearly = sparse([1.0 1.0 0.0; 1.0 1.0+1e-15 0.0; 0.0 0.0 1.0])
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), nearly)
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), Matrix(nearly))
        big = sprand(MersenneTwister(1), 100, 100, 0.05) + I
        big[:, 7] .= 0.0
        big[7, 7] = 0.0
        dropzeros!(big)
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), big)
        # Stored zeros in a fixed superset pattern must not create singular BTF
        # blocks, and gmin-level paths (cond ~ 1e12) are physical, not singular.
        # (DC Jacobian of a diode bridge at 0 V with a behavioral V source.)
        g = 1.3866239587389665e-12
        I_ = [1, 2, 3, 5, 6, 8, 1, 2, 3, 4, 6, 7, 10, 1, 2, 3, 4, 8, 9, 10, 2, 3, 4, 10, 1, 5, 1, 2, 6, 2, 7, 1, 3, 8, 3, 9, 2, 3, 4, 10]
        J_ = [1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 6, 6, 6, 7, 7, 8, 8, 8, 9, 9, 10, 10, 10, 10]
        V_ = [2+g, 0, 0, 1, -2, -g, 0, 1e-3+2g, -1e-3, 0, -g, -g, -0.5, 0, -1e-3, 4.001, 0, -2, -2, 0.5,
              0, 0, 1e-3, 1, 1, 0, -2, -g, 2+g, -g, 2+g, -g, -2, 2+g, -2, 2+g, 0, 0, 1, 0]
        bridge = sparse(I_, J_, Float64.(V_), 10, 10)
        @test count(iszero, nonzeros(bridge)) > 0
        b = bridge * collect(1.0:10.0)
        cache = factorize!(LinearSolveCache(), bridge)
        @test norm(bridge * solve!(cache, b) - b, Inf) <= 1e-12 * norm(b, Inf)
        cache = factorize!(LinearSolveCache(), Matrix(bridge))
        @test norm(bridge * solve!(cache, b) - b, Inf) <= 1e-12 * norm(b, Inf)
        refactored = LinearSolveCache()
        factorize!(refactored, bridge); factorize!(refactored, bridge)
        @test refactored.symbolic_factorizations == 1
        # Exactly singular (removing the gmin path) is still rejected.
        floating = sparse(I_, J_, Float64.([v isa Number ? v : v for v in replace(V_, 2+g => 2.0, -g => 0.0,
            1e-3+2g => 1e-3)]), 10, 10)
        @test count(iszero, nonzeros(floating)) > count(iszero, nonzeros(bridge))
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), floating)
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), Matrix(floating))
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), [1.0 NaN; 0.0 1.0])
        @test_throws CircuitSolveError factorize!(LinearSolveCache(), sparse([1.0 Inf; 0.0 1.0]))
        @test_throws DimensionMismatch factorize!(LinearSolveCache(), zeros(2, 3))
        failed = LinearSolveCache()
        factorize!(failed, [2.0 0.0; 0.0 1.0])
        @test_throws CircuitSolveError factorize!(failed, [1.0 1.0; 1.0 1.0])
        @test_throws ArgumentError solve!(failed, [1.0, 1.0])
        @test_throws ArgumentError solve!(LinearSolveCache(), [1.0])
        @test_throws DimensionMismatch solve!(factorize!(LinearSolveCache(), [1.0;;]), [1.0, 2.0])
        @test_throws CircuitSolveError solve!(factorize!(LinearSolveCache(), [1.0;;]), [Inf])
    end

    @testset "diagnostic condition estimate" begin
        A = sparse([2.0 1.0; 1.0 3.0]) * 1.0
        cache = factorize!(LinearSolveCache(diagnostic=true), A)
        @test isfinite(cache.condest) && cache.condest >= 1
        dense = factorize!(LinearSolveCache(diagnostic=true), Matrix(A))
        @test isfinite(dense.condest) && dense.condest >= 1
        @test isnan(factorize!(LinearSolveCache(), A).condest)
    end

    @testset "zero allocations on warm factorize!/solve!" begin
        rng = MersenneTwister(11)
        n = 400
        A = sprand(rng, n, n, 0.01) + 10I
        b, x = randn(rng, n), zeros(n)
        cache = LinearSolveCache()
        factorize!(cache, A); solve!(x, cache, b)
        nonzeros(A) .*= 1.01
        factorize!(cache, A); solve!(x, cache, b)
        @test _ls_alloc_factor(cache, A) == 0
        @test _ls_alloc_solve(x, cache, b) == 0
        t = @elapsed for _ in 1:20
            factorize!(cache, A)
        end
        println("LINSOLVE_KLU_REFACTOR n=$n ms=", round(1e3t / 20, digits=3))
        Z = A + im * I
        bz, xz = randn(rng, ComplexF64, n), zeros(ComplexF64, n)
        zcache = LinearSolveCache()
        factorize!(zcache, Z); solve!(xz, zcache, bz)
        factorize!(zcache, Z); solve!(xz, zcache, bz)
        @test _ls_alloc_factor(zcache, Z) == 0
        @test _ls_alloc_solve(xz, zcache, bz) == 0
        S = randn(rng, 8, 8) + 8I
        s, bs = LinearSolveCache(), randn(rng, 8)
        xs = similar(bs)
        factorize!(s, S); solve!(xs, s, bs)
        @test _ls_alloc_factor(s, S) == 0
        @test _ls_alloc_solve(xs, s, bs) == 0
        D = Matrix(A)
        dcache = LinearSolveCache()
        factorize!(dcache, D); factorize!(dcache, D); solve!(x, dcache, b)
        @test _ls_alloc_factor(dcache, D) == 0
        @test _ls_alloc_solve(x, dcache, b) == 0
    end
end
