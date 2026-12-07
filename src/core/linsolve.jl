export LinearSolveCache, factorize!, solve!

# Dense inputs up to this size always use LAPACK; larger dense inputs whose
# nonzero density is at most `_LS_SPARSE_DENSITY` are converted to KLU form.
const _LS_DENSE_MAX = 32
const _LS_SPARSE_DENSITY = 0.1
# Reciprocal pivot growth below which a KLU refactor (old pivot order) is
# considered unstable and redone with fresh partial pivoting.
const _LS_MIN_RGROWTH = 1e-8

# Per-element-type factorization state. `mode`: 0 none, 1 dense LAPACK, 2 KLU.
mutable struct _LSState{T<:Union{Float64,ComplexF64}}
    mode::Int
    from_dense::Bool
    n::Int
    colptr::Vector{Int}
    rowval::Vector{Int}
    scaled::SparseMatrixCSC{T,Int}
    klu::Union{Nothing,KLU.KLUFactorization{T,Int}}
    dense::Matrix{T}
    ipiv::Vector{LinearAlgebra.BlasInt}
    work::Vector{Float64}
end
_LSState{T}() where {T} = _LSState{T}(0, false, -1, Int[], Int[], spzeros(T, 0, 0), nothing,
    Matrix{T}(undef, 0, 0), LinearAlgebra.BlasInt[], Float64[])

include("partition.jl")

"""
    LinearSolveCache(; context="circuit Jacobian", diagnostic=false)

Reusable factorization cache shared by DC, AC, TD and HB solvers.

`factorize!(cache, A)` equilibrates rows and columns of `A` (row max, then
column max of the row-scaled matrix; KLU's own row scaling is applied on top and
is harmless) and factors the scaled matrix:

- `SparseMatrixCSC` (real or complex) uses KLU. While the sparsity pattern
  (`colptr`, `rowval`) is unchanged the symbolic analysis *and* the previous
  pivot sequence are reused (`KLU.klu!` numeric refactor, allocation-free). An
  unstable refactor (tiny pivot ratio or reciprocal pivot growth) is redone once
  with fresh partial pivoting before singularity is declared.
- Dense matrices with `n <= 32` (or dense-ish larger ones) use LAPACK `getrf!`
  into a preallocated buffer. Larger dense matrices with at most 10 % nonzeros
  are factored with KLU on their nonzero pattern, reusing the symbolic analysis
  while every nonzero stays inside the cached pattern.

Singular, numerically rank-deficient or nonfinite input raises
`CircuitSolveError`. The pivot ratio `min|U_kk|/max|U_kk|` (KLU `rcond`) of the
equilibrated factor is a cheap screen; below `1e-10` the 1-norm condition
estimate (KLU `condest` / LAPACK `gecon`) decides, rejecting estimates above
`1/(16*eps)` (exact singularity: floating nodes, source loops). Physical
gmin-level conductances (SPICE GMIN = 1e-12 S beside siemens-scale branches)
therefore still factor. KLU's BTF pre-ordering is disabled (stored zeros).
There is no SVD and no regularization. With `diagnostic=true` an estimated 1-norm
condition number of the scaled matrix is stored in `cache.condest` (KLU
`condest` / LAPACK `gecon`).

`solve!(x, cache, b)` solves `A*x=b` without allocating for real systems.
Public counters: `factorizations`, `symbolic_factorizations`, `refactor_fallbacks`.

# Partitioned (latency-aware) factorization (opt-in)

`LinearSolveCache(; partition=:auto, domain_size=256, latency_tol=0.0)` factors
sparse input by blocks (TODO/15 §1); `partition=false` (default) is the
monolithic path above, unchanged bit for bit. The partition is computed on the
*value pattern* (stored entries that were nonzero in some factorization since
the pattern was set), after a maximum transversal, so stored zeros of fixed
superset patterns no longer create spurious singular blocks; a stored zero that
later becomes nonzero across blocks triggers a new partition
(`partition_updates`).

- `:btf`: block-triangular form (Tarjan SCCs of the matched value graph);
  forward block substitution, 1×1 blocks are scalar.
- `:domains`: bordered block-diagonal form from nested BFS-level bisection of
  the matched, symmetrized value graph into domains of at most `domain_size`
  unknowns plus a separator border, solved through the Schur complement on the
  border (KLU), with one residual check (and iterative refinement) per solve.
- `:auto` (`partition=true`): BTF when it splits the matrix into several
  blocks none larger than `n/2`, otherwise domains when `n >= 2*domain_size`,
  otherwise monolithic.

Only blocks whose equilibrated values changed are refactored (partial
refactorization); with `latency_tol > 0` blocks whose equilibrated entries
moved by at most `latency_tol` keep their factors (latent blocks) and solves
are corrected by iterative refinement against the current matrix (stale blocks
are refactored exactly if refinement stalls). Blocks with an exactly zero
right-hand side are not solved. Singularity: each diagonal block / Schur
complement is checked with the same thresholds; if any is singular or
deficient, that factorization falls back to the monolithic path, which then
decides (so singular input still raises `CircuitSolveError`). Warm
partitioned `factorize!`/`solve!` allocate nothing. `partition_statistics(cache)`
reports blocks and counters. `with_linear_solve_options(f; partition=...)`
sets these defaults for caches created inside `f` (task-local dynamic scope).
"""
mutable struct LinearSolveCache
    context::String
    n::Int
    sparse::Bool
    eltype::DataType
    valid::Bool
    real::_LSState{Float64}
    complex::_LSState{ComplexF64}
    rows::Vector{Float64}
    columns::Vector{Float64}
    pivot_ratio::Float64
    condest::Float64
    diagnostic::Bool
    factorizations::Int
    symbolic_factorizations::Int
    refactor_fallbacks::Int
    partition::Symbol
    domain_size::Int
    latency_tol::Float64
    part_real::Union{Nothing,_LSPartition{Float64,LinearSolveCache}}
    part_complex::Union{Nothing,_LSPartition{ComplexF64,LinearSolveCache}}
end
function LinearSolveCache(; context="circuit Jacobian", diagnostic::Bool=false,
                          partition=_ls_default(:partition, false),
                          domain_size::Integer=_ls_default(:domain_size, 256),
                          latency_tol::Real=_ls_default(:latency_tol, 0.0))
    method = _part_method(partition)
    domain_size >= 2 || throw(ArgumentError("domain_size must be at least 2"))
    tol = Float64(latency_tol)
    isfinite(tol) && 0 <= tol < 1 || throw(ArgumentError("latency_tol must be finite in [0, 1)"))
    return LinearSolveCache(String(context), -1, false, Float64, false, _LSState{Float64}(),
        _LSState{ComplexF64}(), Float64[], Float64[], NaN, NaN, diagnostic, 0, 0, 0,
        method, Int(domain_size), tol, nothing, nothing)
end

function _ls_partition(cache::LinearSolveCache, ::_LSState{Float64})
    p = cache.part_real
    p === nothing || return p
    p = _LSPartition{Float64,LinearSolveCache}(cache.partition, cache.domain_size, cache.latency_tol,
        LinearSolveCache(; partition=false))
    cache.part_real = p
    return p
end
function _ls_partition(cache::LinearSolveCache, ::_LSState{ComplexF64})
    p = cache.part_complex
    p === nothing || return p
    p = _LSPartition{ComplexF64,LinearSolveCache}(cache.partition, cache.domain_size, cache.latency_tol,
        LinearSolveCache(; partition=false))
    cache.part_complex = p
    return p
end
_ls_part(cache, ::_LSState{Float64}) = cache.part_real::_LSPartition{Float64,LinearSolveCache}
_ls_part(cache, ::_LSState{ComplexF64}) = cache.part_complex::_LSPartition{ComplexF64,LinearSolveCache}

function Base.show(io::IO, cache::LinearSolveCache)
    print(io, "LinearSolveCache(\"", cache.context, "\", n=", cache.n, ", ",
        cache.valid ? (cache.sparse ? "sparse " : "dense ") * string(cache.eltype) : "unfactored",
        ", factorizations=", cache.factorizations, ", symbolic=", cache.symbolic_factorizations)
    cache.partition === :none || print(io, ", partition=", cache.partition)
    print(io, ")")
end

# Singularity policy. The pivot ratio min|U_kk|/max|U_kk| is a cheap screen but a
# pessimistic one under KLU threshold pivoting; below `_LS_SCREEN` the 1-norm
# condition estimate of the equilibrated matrix decides. Exactly singular
# matrices estimate ~1/eps or Inf; physical gmin-level paths (1e-12 S beside
# siemens-scale branches) stay well below `_LS_MAX_COND`.
const _LS_SCREEN = 1e-10
const _LS_MAX_COND = 1 / (16eps(Float64))
_ls_cond_ok(c) = isfinite(c) && c < _LS_MAX_COND
_ls_klu_acceptable(K, ratio) = ratio > _LS_SCREEN || (ratio > 0 && _ls_cond_ok(KLU.condest(K)))

_ls_normalize(A::SparseMatrixCSC{T,Int}) where {T<:Union{Float64,ComplexF64}} = A
_ls_normalize(A::Matrix{T}) where {T<:Union{Float64,ComplexF64}} = A
function _ls_normalize(A::AbstractMatrix)
    T = eltype(A) <: Real ? Float64 : eltype(A) <: Complex ? ComplexF64 :
        throw(ArgumentError("linear solve matrix must have real or complex elements"))
    return issparse(A) ? SparseMatrixCSC{T,Int}(A) : Matrix{T}(A)
end

_ls_finite(A::SparseMatrixCSC) = all(isfinite, nonzeros(A))
_ls_finite(A::AbstractMatrix) = all(isfinite, A)

# Finite, nonnegative inputs (checked before): a plain compare-select replaces
# `max` (no NaN/signed-zero branches) and column maxima accumulate in a register.
@inline _ls_max(a::Float64, b::Float64) = ifelse(b > a, b, a)
function _ls_equilibrate!(rows, columns, A::SparseMatrixCSC)
    fill!(rows, 0.0)
    rv, nz = rowvals(A), nonzeros(A)
    colptr = SparseArrays.getcolptr(A)
    @inbounds for p in 1:colptr[end]-1
        i = rv[p]
        rows[i] = _ls_max(rows[i], abs(nz[p]))
    end
    @inbounds for j in 1:size(A, 2)
        m = 0.0
        for p in colptr[j]:colptr[j+1]-1
            r = rows[rv[p]]
            m = _ls_max(m, ifelse(r > 0, abs(nz[p]) / r, 0.0))
        end
        columns[j] = m
    end
    return nothing
end
function _ls_equilibrate!(rows, columns, A::AbstractMatrix)
    fill!(rows, 0.0); fill!(columns, 0.0)
    @inbounds for j in axes(A, 2), i in axes(A, 1)
        rows[i] = max(rows[i], abs(A[i, j]))
    end
    @inbounds for j in axes(A, 2), i in axes(A, 1)
        rows[i] > 0 && (columns[j] = max(columns[j], abs(A[i, j]) / rows[i]))
    end
    return nothing
end
_ls_positive(v) = all(x -> x > 0, v)

function _ls_scale!(S::SparseMatrixCSC, A::SparseMatrixCSC, rows, columns)
    rv, src, dst = rowvals(A), nonzeros(A), nonzeros(S)
    @inbounds for j in 1:size(A, 2), p in nzrange(A, j)
        dst[p] = src[p] / (rows[rv[p]] * columns[j])
    end
    return S
end
function _ls_scale!(S::Matrix, A::AbstractMatrix, rows, columns)
    @inbounds for j in axes(A, 2), i in axes(A, 1)
        S[i, j] = A[i, j] / (rows[i] * columns[j])
    end
    return S
end
# Dense values gathered into a cached sparse pattern (entries outside it are zero).
function _ls_scale!(S::SparseMatrixCSC, A::Matrix, rows, columns)
    rv, dst = rowvals(S), nonzeros(S)
    @inbounds for j in 1:size(A, 2), p in nzrange(S, j)
        dst[p] = A[rv[p], j] / (rows[rv[p]] * columns[j])
    end
    return S
end

# True when every nonzero of the dense `A` lies inside the cached pattern.
function _ls_pattern_contains(st::_LSState, A::Matrix)
    colptr, rowval = st.colptr, st.rowval
    n = size(A, 1)
    @inbounds for j in 1:n
        p, stop = colptr[j], colptr[j+1] - 1
        for i in 1:n
            iszero(A[i, j]) && continue
            while p <= stop && rowval[p] < i
                p += 1
            end
            (p <= stop && rowval[p] == i) || return false
        end
    end
    return true
end

function _ls_dense_count(A::Matrix)
    count = 0
    @inbounds for v in A
        count += !iszero(v)
    end
    return count
end

_ls_singular(context) = CircuitSolveError("$context is singular")
_ls_deficient(context) = CircuitSolveError("$context is singular or numerically rank deficient")

function _ls_dense_pivot_ratio(F::Matrix)
    lo, hi = Inf, 0.0
    @inbounds for k in axes(F, 1)
        a = abs(F[k, k])
        lo = min(lo, a); hi = max(hi, a)
    end
    return lo / max(hi, floatmin())
end

# Allocation-free KLU calls (KLU.jl wraps `Ref(common)` per call). The common
# struct is mutable, so its address is stable while preserved.
for (T, refactor, solve, rcond, rgrowth) in (
        (Float64, :klu_l_refactor, :klu_l_solve, :klu_l_rcond, :klu_l_rgrowth),
        (ComplexF64, :klu_zl_refactor, :klu_zl_solve, :klu_zl_rcond, :klu_zl_rgrowth))
    @eval begin
        function _ls_klu_refactor_call!(K::KLU.KLUFactorization{$T,Int}, nz::Vector{$T})
            K.nzval = nz
            common = K.common
            colptr, rowval = K.colptr, K.rowval
            ok = GC.@preserve K common colptr rowval nz ccall(($(QuoteNode(refactor)), $(QuoteNode(KLU.libklu))), Cint,
                (Ptr{Int}, Ptr{Int}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}),
                colptr, rowval, pointer(nz), K._symbolic, K._numeric, pointer_from_objref(common))
            return ok == 1 && common.status == KLU.KLU_OK
        end
        function _ls_klu_solve_call!(K::KLU.KLUFactorization{$T,Int}, x::StridedVector{$T})
            common = K.common
            ok = GC.@preserve K common x ccall(($(QuoteNode(solve)), $(QuoteNode(KLU.libklu))), Cint,
                (Ptr{Cvoid}, Ptr{Cvoid}, Int, Int, Ptr{Cvoid}, Ptr{Cvoid}),
                K._symbolic, K._numeric, length(x), 1, pointer(x), pointer_from_objref(common))
            ok == 1 || throw(CircuitSolveError("KLU solve failed (status $(common.status))"))
            return x
        end
        function _ls_klu_ratio(K::KLU.KLUFactorization{$T,Int})
            common = K.common
            ok = GC.@preserve K common ccall(($(QuoteNode(rcond)), $(QuoteNode(KLU.libklu))), Cint,
                (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}), K._symbolic, K._numeric, pointer_from_objref(common))
            ratio = common.rcond
            return ok == 1 && !isnan(ratio) ? ratio : 0.0
        end
        function _ls_klu_rgrowth(K::KLU.KLUFactorization{$T,Int})
            common = K.common
            colptr, rowval, nz = K.colptr, K.rowval, K.nzval
            ok = GC.@preserve K common colptr rowval nz ccall(($(QuoteNode(rgrowth)), $(QuoteNode(KLU.libklu))), Cint,
                (Ptr{Int}, Ptr{Int}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}),
                colptr, rowval, pointer(nz), K._symbolic, K._numeric, pointer_from_objref(common))
            growth = common.rgrowth
            return ok == 1 && !isnan(growth) ? growth : 0.0
        end
    end
end

# Dense LU into the preallocated `ipiv` without allocating, on every supported
# Julia version: `LAPACK.getrf!(A, ipiv; check=false)` exists only from 1.11, so
# LAPACK `?getrf` is called directly through libblastrampoline (the routine the
# 1.11 method calls; results are identical). Returns LAPACK `info`.
for (T, getrf) in ((Float64, :dgetrf_), (ComplexF64, :zgetrf_))
    @eval function _ls_getrf!(A::Matrix{$T}, ipiv::Vector{LinearAlgebra.BlasInt})
        m, n = size(A)
        length(ipiv) >= min(m, n) || throw(DimensionMismatch("pivot vector too short"))
        info = Ref{LinearAlgebra.BlasInt}(0)
        ccall((LinearAlgebra.BLAS.@blasfunc($getrf), LinearAlgebra.libblastrampoline), Cvoid,
            (Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Ptr{$T}, Ref{LinearAlgebra.BlasInt},
             Ptr{LinearAlgebra.BlasInt}, Ptr{LinearAlgebra.BlasInt}),
            m, n, A, max(1, stride(A, 2)), ipiv, info)
        return info[]
    end
end

# Fresh symbolic + numeric KLU factorization of the (already scaled) `st.scaled`.
function _ls_klu_fresh!(cache, st::_LSState{T}, n, context) where {T}
    st.klu = nothing
    st.mode = 0
    K = try
        # BTF pre-ordering is disabled: our fixed superset patterns store explicit
        # zeros (gmin/charge slots), and BTF's structural matching can isolate a
        # stored zero as a 1×1 diagonal block, declaring a nonsingular matrix singular.
        K0 = KLU.KLUFactorization(n, st.colptr .- 1, st.rowval .- 1, nonzeros(st.scaled))
        K0.common.btf = 0
        KLU.klu_factor!(K0; check=true)
    catch e
        e isa LinearAlgebra.SingularException || rethrow()
        throw(_ls_singular(context))
    end
    cache.symbolic_factorizations += 1
    ratio = _ls_klu_ratio(K)
    _ls_klu_acceptable(K, ratio) || throw(_ls_deficient(context))
    st.klu, st.mode, st.n = K, 2, n
    cache.pivot_ratio = ratio
    return nothing
end

# Numeric refactor reusing symbolic analysis and pivot order; one fallback to a
# fresh pivoting numeric factorization if the old pivot order became unstable.
function _ls_klu_refactor!(cache, st::_LSState{T}, n, context) where {T}
    K = st.klu::KLU.KLUFactorization{T,Int}
    ratio = 0.0
    stable = _ls_klu_refactor_call!(K, nonzeros(st.scaled)) && _ls_klu_rgrowth(K) > _LS_MIN_RGROWTH
    if stable
        ratio = _ls_klu_ratio(K)
        stable = _ls_klu_acceptable(K, ratio)
    end
    if !stable
        cache.refactor_fallbacks += 1
        try
            K.nzval = nonzeros(st.scaled)
            KLU._free_numeric(K)
            KLU.klu_factor!(K; check=true)
        catch e
            e isa LinearAlgebra.SingularException || rethrow()
            st.mode = 0; st.klu = nothing
            throw(_ls_singular(context))
        end
        ratio = _ls_klu_ratio(K)
        if !_ls_klu_acceptable(K, ratio)
            st.mode = 0; st.klu = nothing
            throw(_ls_deficient(context))
        end
    end
    cache.pivot_ratio = ratio
    return nothing
end

function _ls_set_pattern!(st::_LSState{T}, A::SparseMatrixCSC, n) where {T}
    st.colptr = copy(SparseArrays.getcolptr(A)); st.rowval = copy(rowvals(A))
    st.scaled = SparseMatrixCSC{T,Int}(n, n, st.colptr, st.rowval, zeros(T, length(st.rowval)))
    return st
end

function _ls_factor!(cache, st::_LSState{T}, A::SparseMatrixCSC{T,Int}, n, context) where {T}
    if cache.partition !== :none && n >= _PART_MIN_N
        _part_factor!(cache, _ls_partition(cache, st), st, A, n) && return nothing
        # Monolithic fallback on the already scaled values (pattern set above).
        if st.klu !== nothing && st.mode in (2, 3) && st.n == n
            _ls_klu_refactor!(cache, st, n, context)
            st.mode = 2
        else
            _ls_klu_fresh!(cache, st, n, context)
        end
        return nothing
    end
    if st.mode == 2 && !st.from_dense && st.n == n &&
            st.colptr == SparseArrays.getcolptr(A) && st.rowval == rowvals(A)
        _ls_scale!(st.scaled, A, cache.rows, cache.columns)
        _ls_klu_refactor!(cache, st, n, context)
    else
        _ls_set_pattern!(st, A, n)
        st.from_dense = false
        _ls_scale!(st.scaled, A, cache.rows, cache.columns)
        _ls_klu_fresh!(cache, st, n, context)
    end
    return nothing
end

function _ls_factor!(cache, st::_LSState{T}, A::Matrix{T}, n, context) where {T}
    if n > _LS_DENSE_MAX
        if st.mode == 2 && st.from_dense && st.n == n && _ls_pattern_contains(st, A)
            _ls_scale!(st.scaled, A, cache.rows, cache.columns)
            _ls_klu_refactor!(cache, st, n, context)
            return nothing
        end
        if !(st.mode == 1 && st.n == n) && _ls_dense_count(A) <= _LS_SPARSE_DENSITY * n^2
            _ls_set_pattern!(st, sparse(A), n)
            st.from_dense = true
            _ls_scale!(st.scaled, A, cache.rows, cache.columns)
            _ls_klu_fresh!(cache, st, n, context)
            return nothing
        end
    end
    if size(st.dense) != (n, n)
        st.dense = Matrix{T}(undef, n, n)
        st.ipiv = Vector{LinearAlgebra.BlasInt}(undef, n)
    end
    st.mode = 0
    _ls_scale!(st.dense, A, cache.rows, cache.columns)
    anorm = opnorm(st.dense, 1)
    info = _ls_getrf!(st.dense, st.ipiv)
    info >= 0 || throw(ArgumentError("LAPACK getrf: invalid argument $(-info)"))
    info == 0 || throw(_ls_singular(context))
    ratio = _ls_dense_pivot_ratio(st.dense)
    ratio > _LS_SCREEN || (ratio > 0 && _ls_cond_ok(1 / LinearAlgebra.LAPACK.gecon!('1', st.dense, anorm))) ||
        throw(_ls_deficient(context))
    st.mode, st.n, st.from_dense = 1, n, false
    cache.pivot_ratio = ratio
    if cache.diagnostic
        rc = LinearAlgebra.LAPACK.gecon!('1', st.dense, anorm)
        cache.condest = 1 / rc
    end
    return nothing
end

"""
    factorize!(cache::LinearSolveCache, A; context=cache.context) -> cache

Equilibrate and factor `A` (dense or `SparseMatrixCSC`, real or complex). Sparse
matrices with an unchanged pattern reuse the previous symbolic analysis. Throws
`CircuitSolveError` for nonfinite, singular or numerically rank-deficient
matrices (pivot ratio at most `64*eps*n`). Allocation-free for a warm cache with
a fixed sparse pattern.
"""
function factorize!(cache::LinearSolveCache, A::AbstractMatrix; context::AbstractString=cache.context)
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch("$context must be square"))
    M = _ls_normalize(A)
    cache.valid = false
    _ls_finite(M) || throw(CircuitSolveError("$context contains nonfinite coefficients"))
    if length(cache.rows) != n
        cache.rows, cache.columns = zeros(n), zeros(n)
    end
    _ls_equilibrate!(cache.rows, cache.columns, M)
    _ls_positive(cache.rows) && _ls_positive(cache.columns) ||
        throw(CircuitSolveError("$context is singular (empty row or column)"))
    T = eltype(M)
    if n == 0
        cache.pivot_ratio = 1.0
    elseif T === Float64
        _ls_factor!(cache, cache.real, M, n, context)
    else
        _ls_factor!(cache, cache.complex, M, n, context)
    end
    if cache.diagnostic && n > 0
        st = T === Float64 ? cache.real : cache.complex
        st.mode == 2 && (cache.condest = KLU.condest(st.klu))
    end
    cache.n, cache.sparse, cache.eltype, cache.valid = n, M isa SparseMatrixCSC, T, true
    cache.factorizations += 1
    return cache
end

function _ls_backsolve!(cache, st::_LSState{T}, x::StridedVector{T}) where {T}
    if st.mode == 3
        _part_backsolve!(cache, st, _ls_part(cache, st), x)
    elseif st.mode == 1
        LinearAlgebra.LAPACK.getrs!('N', st.dense, st.ipiv, x)
    else
        _ls_klu_solve_call!(st.klu::KLU.KLUFactorization{T,Int}, x)
    end
    return x
end

function _ls_solve!(x::StridedVector{T}, cache, st::_LSState{T}, b) where {T}
    rows, columns = cache.rows, cache.columns
    @inbounds for i in eachindex(x, b)
        x[i] = b[i] / rows[i]
    end
    _ls_backsolve!(cache, st, x)
    @inbounds for i in eachindex(x)
        x[i] /= columns[i]
    end
    return x
end
# Complex right-hand side with a real factorization: solve real and imaginary parts.
function _ls_solve!(x::StridedVector{ComplexF64}, cache, st::_LSState{Float64}, b)
    rows, columns = cache.rows, cache.columns
    n = length(x)
    length(st.work) == n || (st.work = zeros(n))
    w = st.work
    @inbounds for i in 1:n
        w[i] = real(b[i]) / rows[i]
    end
    _ls_backsolve!(cache, st, w)
    @inbounds for i in 1:n
        x[i] = complex(w[i] / columns[i], imag(b[i]))
        w[i] = imag(x[i]) / rows[i]
    end
    _ls_backsolve!(cache, st, w)
    @inbounds for i in 1:n
        x[i] = complex(real(x[i]), w[i] / columns[i])
    end
    return x
end
function _ls_solve!(x::AbstractVector, cache, st::_LSState{T}, b) where {T}
    y = Vector{promote_type(eltype(b), T)}(undef, length(b))
    _ls_solve!(y, cache, st, b)
    copyto!(x, y)
    return x
end

"""
    solve!(x, cache::LinearSolveCache, b) -> x
    solve!(cache::LinearSolveCache, b) -> new x

Solve `A*x=b` with the last factorization (`x` may alias `b`). Nonfinite
solutions raise `CircuitSolveError`. Allocation-free when `x` is a `Vector` of
the factorization's element type (or complex `x` with a real factorization).
"""
function solve!(x::AbstractVector, cache::LinearSolveCache, b::AbstractVector)
    cache.valid || throw(ArgumentError("LinearSolveCache has no valid factorization"))
    length(b) == cache.n == length(x) || throw(DimensionMismatch("linear solve size mismatch"))
    if cache.n > 0
        if cache.eltype === Float64
            _ls_solve!(x, cache, cache.real, b)
        else
            _ls_solve!(x, cache, cache.complex, b)
        end
    end
    all(isfinite, x) || throw(CircuitSolveError("$(cache.context) solve produced nonfinite values"))
    return x
end
solve!(cache::LinearSolveCache, b::AbstractVector) =
    solve!(similar(b, promote_type(eltype(b), cache.eltype)), cache, b)

include("linsolve_generic.jl")
