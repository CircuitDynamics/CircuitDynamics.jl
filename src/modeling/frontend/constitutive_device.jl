# BranchConstitutive models evaluated as TerminalDevices (TODO/17 step 1).
#
# A branch model with local coordinates `[v, i, z...]` (v = v(p) - v(n), branch
# current i, further internal coordinates z) and `R = N-1` equation rows is
# evaluated by the shared terminal-device groups of the evaluator: the device
# coordinates are `y = [v(p), v(n), i, z...]` and its rows `[KCL p, KCL n,
# rows...]`. The KCL coupling `±i` stays a constant K stamp (as before), so the
# terminal rows are bound to 0 (dropped) at compile time; only the branch rows
# are evaluated. Values, Jacobians (chain rule `∂v/∂y = [1, -1, 0...]`), the
# storage check and limiting reproduce the former dedicated `_DeviceGroup`
# path bit for bit.

struct _BranchKernel{K,N,R,LK} <: Function
    kernel::K
    storage::NTuple{N,Bool}
    limit::LK
end

@inline function _branch_local(y::SVector{L,T}, ::Val{N}) where {L,N,T}
    return SVector{N,T}(ntuple(j -> j == 1 ? y[1]-y[2] : y[j+1], Val(N)))
end

@inline function _branch_outputs(k::_BranchKernel{K,N,R}, y::SVector{L,T}) where {K,N,R,L,T}
    yb = _branch_local(y, Val(N))
    q, f, dq, df = _nl_kernel_outputs(k.kernel(yb), Val(N), Val(R), yb)
    for j in 1:N
        k.storage[j] && continue
        for i in 1:R
            iszero(dq[i, j]) || throw(ArgumentError("q depends on an undeclared storage coordinate"))
        end
    end
    return q, f, dq, df
end

# Values (the kernel always computes its analytic Jacobian).
@inline function (k::_BranchKernel{K,N,R})(y::SVector{L,T}, p) where {K,N,R,L,T}
    q, f, _, _ = _branch_outputs(k, y)
    U = promote_type(T, eltype(q), eltype(f))
    return SVector{L,U}(ntuple(i -> i <= 2 ? zero(U) : q[i-2], Val(L))),
        SVector{L,U}(ntuple(i -> i <= 2 ? zero(U) : f[i-2], Val(L)))
end

@inline function _branch_jacobian_entry(d, i::Int, j::Int)
    i <= 2 && return 0.0
    j == 1 && return d[i-2, 1]
    j == 2 && return -d[i-2, 1]
    return d[i-2, j-1]
end

struct _BranchJacobian{N,R} <: Function end
@inline function (::_BranchJacobian{N,R})(y::SVector{L,T}, p) where {N,R,L,T}
    q, f, dq, df = _branch_outputs(p.kernel, y)
    U = promote_type(T, eltype(q), eltype(f), eltype(dq), eltype(df))
    return SVector{L,U}(ntuple(i -> i <= 2 ? zero(U) : q[i-2], Val(L))),
        SVector{L,U}(ntuple(i -> i <= 2 ? zero(U) : f[i-2], Val(L))),
        SMatrix{L,L,U}(ntuple(k -> _branch_jacobian_entry(dq, (k-1)%L+1, (k-1)÷L+1), Val(L*L))),
        SMatrix{L,L,U}(ntuple(k -> _branch_jacobian_entry(df, (k-1)%L+1, (k-1)÷L+1), Val(L*L)))
end

# Branch limiter: `limit_kernel(y_new, y_old)` on branch coordinates; targets
# for the voltage pair (1, 2) and each further coordinate (j+1, 0).
struct _BranchLimiter{N} <: Function end
function (::_BranchLimiter{N})(ynew, yold, p) where {N}
    yl = p.kernel.limit(_branch_local(SVector{length(ynew),Float64}(ynew), Val(N)),
        _branch_local(SVector{length(yold),Float64}(yold), Val(N)))
    length(yl) == N || throw(DimensionMismatch("limit kernel returned $(length(yl)) coordinates, expected $N"))
    return SVector{N,Float64}(ntuple(j -> Float64(yl[j]), Val(N)))
end

"""
    _constitutive_device(m::BranchConstitutive) -> TerminalDevice

Terminal-device realization of a two-terminal branch model (evaluation only;
names, storage and constant stamps of the branch are lowered by
`compile_nonlinear` exactly as declared by the model).
"""
function _constitutive_device(m::BranchConstitutive)
    N, R = length(m.coordinates), length(m.rows)
    L = N+1
    storage = ntuple(j -> j in m.storage_indices, N)
    kernel = _BranchKernel{typeof(m.kernel),N,R,typeof(m.limit_kernel)}(m.kernel, storage, m.limit_kernel)
    states = Tuple(m.coordinates[2:end])
    params = (; kernel)
    lim = m.limit_kernel === nothing ? nothing :
        _TerminalLimiter{N,_BranchLimiter{N}}(ntuple(j -> j == 1 ? (1, 2) : (j+1, 0), N), _BranchLimiter{N}())
    rows = zeros(length(m.storage_indices), L)
    for (k, j) in enumerate(m.storage_indices)
        j == 1 ? (rows[k, 1] = 1.0; rows[k, 2] = -1.0) : (rows[k, j+1] = 1.0)
    end
    labels = [m.coordinates[j].name for j in m.storage_indices]
    units = [m.coordinates[j].unit for j in m.storage_indices]
    T = TerminalDevice{2,N-1,L,typeof(params),typeof(kernel),_BranchJacobian{N,R},typeof(lim)}
    return T("constitutive", ("p", "n"), states, params, kernel, _BranchJacobian{N,R}(), lim,
        rows, labels, units, zeros(L, 0), m.energy == :lossless ? :lossless : m.energy, nothing)
end

const _ConstitutiveDevice = TerminalDevice{2,S,L,P,<:_BranchKernel} where {S,L,P}
# Branch devices are never bypassed (as before) and keep the branch IR's
# metadata (names, storage, energy) in `CompiledNonlinearCircuit.blocks`.
_nl_bypass_cache(::_TerminalGroup{<:_ConstitutiveDevice}, tolerances) = nothing
