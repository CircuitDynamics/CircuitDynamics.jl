"""
    LinearSolveCache(T; kwargs...)

Select a reusable linear-solve backend for scalar type `T`. Float64 and
ComplexF64 use the existing equilibrated LAPACK/KLU cache. Other floating-point
types use equilibrated dense Julia LU. ForwardDiff duals (including complex
duals and nested duals) use the same primal backend and implicit forward
sensitivities: `A*dx = db - dA*x`, reusing the primal factorization.
"""
LinearSolveCache(::Type{Float64}; kwargs...) = LinearSolveCache(; kwargs...)
LinearSolveCache(::Type{ComplexF64}; kwargs...) = LinearSolveCache(; kwargs...)

mutable struct _GenericLinearSolveCache{T,R,F}
    context::String
    matrix::Matrix{T}
    factor::F
    rows::Vector{R}
    columns::Vector{R}
    valid::Bool
    diagnostic::Bool
    condest::R
    pivot_ratio::R
    factorizations::Int
    symbolic_factorizations::Int
    refactor_fallbacks::Int
end

function LinearSolveCache(::Type{T}; context="circuit Jacobian",
                          partition=_ls_default(:partition, false),
                          domain_size=_ls_default(:domain_size, 256),
                          latency_tol=_ls_default(:latency_tol, 0.0), diagnostic::Bool=false) where T
    T <: Union{AbstractFloat,Complex{<:AbstractFloat}} ||
        throw(ArgumentError("no linear-solve backend for scalar type $T"))
    _part_method(partition) === :none || throw(ArgumentError(
        "partitioned factorization is supported by the Float64/ComplexF64 backend only"))
    domain_size >= 2 || throw(ArgumentError("domain_size must be at least 2"))
    isfinite(latency_tol) && 0 <= latency_tol < 1 ||
        throw(ArgumentError("latency_tol must be finite in [0, 1)"))
    R = typeof(abs(zero(T)))
    A = Matrix{T}(undef, 0, 0)
    F = lu(A; check=false)
    return _GenericLinearSolveCache{T,R,typeof(F)}(
        String(context), A, F, R[], R[], false, diagnostic, R(NaN), R(NaN), 0, 0, 0)
end

function factorize!(cache::_GenericLinearSolveCache{T}, A::AbstractMatrix;
                    context::AbstractString=cache.context) where T
    cache.valid = false
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch("$context must be square"))
    _ls_finite(A) || throw(CircuitSolveError("$context contains nonfinite coefficients"))
    if size(cache.matrix) != (n, n)
        cache.matrix = Matrix{T}(undef, n, n)
        cache.rows = zeros(eltype(cache.rows), n)
        cache.columns = zeros(eltype(cache.columns), n)
    end
    copyto!(cache.matrix, A)
    _ls_equilibrate!(cache.rows, cache.columns, cache.matrix)
    _ls_positive(cache.rows) && _ls_positive(cache.columns) || throw(_ls_singular(context))
    _ls_scale!(cache.matrix, cache.matrix, cache.rows, cache.columns)
    anorm = opnorm(cache.matrix, 1)
    cache.factor = lu!(cache.matrix; check=false)
    issuccess(cache.factor) || throw(_ls_singular(context))
    if n > 0
        pivots = abs.(diag(cache.factor.U))
        ratio = minimum(pivots) / maximum(pivots)
        cache.pivot_ratio = ratio
        if cache.diagnostic || ratio <= max(_LS_SCREEN, eps(one(eltype(cache.rows))))
            condition = anorm * opnorm(cache.factor \ Matrix{T}(I, n, n), 1)
            isfinite(condition) && condition < inv(16eps(one(eltype(cache.rows)))) ||
                throw(_ls_deficient(context))
            cache.diagnostic && (cache.condest = condition)
        end
    end
    cache.valid = true
    cache.factorizations += 1
    return cache
end

function solve!(x::AbstractVector, cache::_GenericLinearSolveCache, b::AbstractVector)
    cache.valid || throw(ArgumentError("LinearSolveCache has no valid factorization"))
    length(x) == length(b) == size(cache.matrix, 1) ||
        throw(DimensionMismatch("linear solve size mismatch"))
    for i in eachindex(x, b)
        x[i] = b[i] / cache.rows[i]
    end
    ldiv!(cache.factor, x)
    for i in eachindex(x)
        x[i] /= cache.columns[i]
    end
    all(isfinite, x) || throw(CircuitSolveError("$(cache.context) solve produced nonfinite values"))
    return x
end
solve!(cache::_GenericLinearSolveCache{T}, b::AbstractVector) where T =
    solve!(similar(b, promote_type(T, eltype(b))), cache, b)

_forward_value(x) = x
_forward_value(x::ForwardDiff.Dual) = ForwardDiff.value(x)
_forward_value(x::Complex) = complex(_forward_value(real(x)), _forward_value(imag(x)))
_forward_partial(x::ForwardDiff.Dual, k) = ForwardDiff.partials(x)[k]
_forward_partial(x::Complex, k) = complex(_forward_partial(real(x), k), _forward_partial(imag(x), k))
_forward_finite(x) = _circuit_finite(x)

function _forward_pack(::Type{D}, value, partials::NTuple) where {D<:ForwardDiff.Dual}
    return D(value, typeof(ForwardDiff.partials(zero(D)))(partials))
end
function _forward_pack(::Type{Complex{D}}, value, partials::NTuple) where {D<:ForwardDiff.Dual}
    return complex(_forward_pack(D, real(value), map(real, partials)),
        _forward_pack(D, imag(value), map(imag, partials)))
end

mutable struct _ForwardLinearSolveCache{D,P,C}
    context::String
    primal::C
    matrix::Union{Nothing,Matrix{D},SparseMatrixCSC{D,Int}}
    valid::Bool
end

function _forward_cache(::Type{D}; context="circuit Jacobian", kwargs...) where D
    P = typeof(_forward_value(zero(D)))
    primal = LinearSolveCache(P; context, kwargs...)
    return _ForwardLinearSolveCache{D,P,typeof(primal)}(String(context), primal, nothing, false)
end
LinearSolveCache(::Type{D}; kwargs...) where {D<:ForwardDiff.Dual} = _forward_cache(D; kwargs...)
LinearSolveCache(::Type{Complex{D}}; kwargs...) where {D<:ForwardDiff.Dual} =
    _forward_cache(Complex{D}; kwargs...)

_ls_normalize(::AbstractMatrix{<:ForwardDiff.Dual}) =
    throw(ArgumentError("dual matrices require LinearSolveCache(eltype(A))"))
_ls_normalize(::AbstractMatrix{Complex{D}}) where {D<:ForwardDiff.Dual} =
    throw(ArgumentError("complex dual matrices require LinearSolveCache(eltype(A))"))

function factorize!(cache::_ForwardLinearSolveCache{D,P}, A::AbstractMatrix;
                    context::AbstractString=cache.context) where {D,P}
    cache.valid = false
    size(A, 1) == size(A, 2) || throw(DimensionMismatch("$context must be square"))
    values = issparse(A) ? nonzeros(A) : A
    all(_forward_finite, values) || throw(CircuitSolveError("$context contains nonfinite coefficients or tangents"))
    cache.matrix = issparse(A) ? SparseMatrixCSC{D,Int}(A) : Matrix{D}(A)
    primal = if cache.matrix isa SparseMatrixCSC
        M = cache.matrix
        SparseMatrixCSC(size(M)..., copy(M.colptr), copy(rowvals(M)), P.(_forward_value.(nonzeros(M))))
    else
        P.(_forward_value.(cache.matrix))
    end
    factorize!(cache.primal, primal; context)
    cache.valid = true
    return cache
end

function _forward_rhs!(rhs, A::SparseMatrixCSC, x, k)
    rv, av = rowvals(A), nonzeros(A)
    for j in axes(A, 2), p in nzrange(A, j)
        rhs[rv[p]] -= _forward_partial(av[p], k) * x[j]
    end
end
function _forward_rhs!(rhs, A::AbstractMatrix, x, k)
    for j in axes(A, 2), i in axes(A, 1)
        rhs[i] -= _forward_partial(A[i, j], k) * x[j]
    end
end

function solve!(x::AbstractVector, cache::_ForwardLinearSolveCache{D,P}, b::AbstractVector) where {D,P}
    cache.valid || throw(ArgumentError("LinearSolveCache has no valid factorization"))
    A = cache.matrix
    n = size(A, 1)
    length(x) == length(b) == n || throw(DimensionMismatch("linear solve size mismatch"))
    all(_forward_finite, b) || throw(CircuitSolveError("$(cache.context) contains nonfinite source values or tangents"))
    S = promote_type(D, eltype(b))
    Q = promote_type(P, typeof(_forward_value(zero(S))))
    source = S.(b)
    primal = solve!(cache.primal, Q.(_forward_value.(source)))
    N = ForwardDiff.npartials(real(zero(D)))
    tangents = Matrix{Q}(undef, n, N)
    rhs = Vector{Q}(undef, n)
    for k in 1:N
        for i in 1:n
            rhs[i] = _forward_partial(source[i], k)
        end
        _forward_rhs!(rhs, A, primal, k)
        solve!(view(tangents, :, k), cache.primal, rhs)
    end
    for i in 1:n
        x[i] = _forward_pack(S, primal[i], ntuple(k -> tangents[i, k], Val(N)))
    end
    all(_forward_finite, x) || throw(CircuitSolveError("$(cache.context) solve produced nonfinite values or tangents"))
    return x
end
solve!(cache::_ForwardLinearSolveCache{D}, b::AbstractVector) where D =
    solve!(similar(b, promote_type(D, eltype(b))), cache, b)
