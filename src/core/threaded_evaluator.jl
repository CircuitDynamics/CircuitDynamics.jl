export ThreadedEvaluator

# Threaded device evaluation for large device counts.
#
# Two phases per `evaluate!`: (1) the device kernels of every device group run
# in parallel over contiguous device chunks and store their validated local
# outputs in per-device buffers; (2) one serial pass stamps the buffers into
# `q`, `f` and the Jacobian nonzeros in device order, exactly as the serial
# `evaluate!` does. Summation order is therefore unchanged and results are
# bitwise identical to `evaluate!(ev, x)` for any thread count. Device kernels
# must be thread-safe (pure functions of their local coordinates), which the
# device contract (allocation-free, ForwardDiff-compatible) implies.
#
# Hook: phase 1/2 mirror `_nl_evaluate_group!` for `_DeviceGroup` (fields
# `models[d].kernel`, `rows`, `mapptr`, `mapcol`, `mapval`, `stampptr`,
# `stamp`, `storage`, helpers `_nl_local`, `_nl_kernel_outputs`). The first
# Jacobian evaluation runs both paths and compares them bitwise; any mismatch,
# unknown group type or error in the threaded path permanently selects the
# serial `evaluate!` (public contract only), so evaluator changes can cost
# speed but never correctness.

# Devices per evaluator above which `:auto` threading is enabled.
const _THREADED_MIN_DEVICES = 1024

struct _ThreadedGroupBuffer{N,R,L}
    q::Vector{SVector{R,Float64}}
    f::Vector{SVector{R,Float64}}
    dq::Vector{SMatrix{R,N,Float64,L}}
    df::Vector{SMatrix{R,N,Float64,L}}
    failed::Vector{Int}          # first failing device per chunk (0 = none)
    errors::Vector{Any}          # its exception
    chunks::Vector{UnitRange{Int}}
end

function _ThreadedGroupBuffer(g::_DeviceGroup{M,N,R}, tasks::Int) where {M,N,R}
    nd = length(g.models)
    k = max(1, min(tasks, nd))
    bounds = round.(Int, range(0, nd; length=k+1))
    chunks = [bounds[i]+1:bounds[i+1] for i in 1:k]
    return _ThreadedGroupBuffer{N,R,N*R}(Vector{SVector{R,Float64}}(undef, nd),
        Vector{SVector{R,Float64}}(undef, nd), Vector{SMatrix{R,N,Float64,N*R}}(undef, nd),
        Vector{SMatrix{R,N,Float64,N*R}}(undef, nd), zeros(Int, k), Vector{Any}(nothing, k), chunks)
end

"""
    ThreadedEvaluator(ev::NonlinearEvaluator; tasks=Threads.nthreads())

Drop-in wrapper of a `NonlinearEvaluator` (same `q`, `f`, `dq`, `df` arrays,
`evaluate!`, `jacobian_prototype`, `combine_jacobian!`, `limit_step!`) that
evaluates device kernels on `tasks` parallel tasks and stamps them serially in
device order, so results are bitwise identical to the serial evaluator for any
thread count. Nonfinite device output still raises `DomainError` (the one the
serial evaluator would raise first). Falls back to the serial `evaluate!` when
the device groups are not supported or the one-time bitwise self-check fails
(`threaded_active(tev)` reports the state). Worth it from about
$(_THREADED_MIN_DEVICES) devices; `solve_transient` enables it automatically
above that size when Julia runs with several threads.
"""
mutable struct ThreadedEvaluator{E<:NonlinearEvaluator,B<:Tuple}
    inner::E
    q::Vector{Float64}
    f::Vector{Float64}
    dq::SparseMatrixCSC{Float64,Int}
    df::SparseMatrixCSC{Float64,Int}
    buffers::B
    tasks::Int
    status::Int                  # 0 unverified, 1 threaded, -1 serial
end

# Only `_DeviceGroup`s of kernel-based models are threaded; any other group
# type (e.g. N-terminal device groups) or an evaluator with active device
# bypass (`ev.bypass`, whose per-call decisions the threaded path does not
# replicate) selects the serial `evaluate!` for the whole evaluator.
_threaded_group_supported(g) = false
_threaded_group_supported(g::_DeviceGroup{M}) where {M} = hasfield(M, :kernel)
_threaded_group_devices(g) = hasproperty(g, :models) ? length(g.models) : 0
_threaded_inactive(b) = b === nothing || b === false ||
    ((b isa Tuple || b isa AbstractArray) && all(_threaded_inactive, b))
_threaded_bypass_free(ev) = !hasfield(typeof(ev), :bypass) || _threaded_inactive(getfield(ev, :bypass))

function ThreadedEvaluator(ev::NonlinearEvaluator; tasks::Integer=Threads.nthreads())
    tasks >= 1 || throw(ArgumentError("tasks must be positive"))
    supported = ev.dq isa SparseMatrixCSC && ev.df isa SparseMatrixCSC &&
        all(_threaded_group_supported, ev.groups) && _threaded_bypass_free(ev)
    buffers = supported ? map(g -> _ThreadedGroupBuffer(g, Int(tasks)), ev.groups) : ()
    return ThreadedEvaluator(ev, ev.q, ev.f, ev.dq, ev.df, buffers, Int(tasks), supported ? 0 : -1)
end
ThreadedEvaluator(c::CompiledNonlinearCircuit; kwargs...) = ThreadedEvaluator(NonlinearEvaluator(c); kwargs...)

"""Whether `tev` currently evaluates devices on several tasks (`nothing` before the self-check)."""
threaded_active(tev::ThreadedEvaluator) = tev.status == 0 ? nothing : tev.status == 1

_threaded_devices(ev::NonlinearEvaluator) = sum(_threaded_group_devices, ev.groups; init=0)

jacobian_prototype(tev::ThreadedEvaluator) = jacobian_prototype(tev.inner)
_td_inner(tev::ThreadedEvaluator) = tev.inner
combine_jacobian!(J::AbstractMatrix, tev::ThreadedEvaluator, alpha::Real, beta::Real) =
    combine_jacobian!(J, tev.inner, alpha, beta)
limit_step!(tev::ThreadedEvaluator, x_trial::AbstractVector, x_old::AbstractVector) =
    limit_step!(tev.inner, x_trial, x_old)

# Phase 1: kernels of devices `range` of group `g` into the buffers.
function _threaded_kernels!(b::_ThreadedGroupBuffer{N,R}, g::_DeviceGroup{M,N,R},
                            x::AbstractVector, chunk::Int) where {M,N,R}
    b.failed[chunk] = 0
    b.errors[chunk] = nothing
    @inbounds for d in b.chunks[chunk]
        y = _nl_local(g, d, x)
        try
            lq, lf, ldq, ldf = _nl_kernel_outputs(g.models[d].kernel(y), Val(N), Val(R), y)
            b.q[d] = SVector{R,Float64}(lq)
            b.f[d] = SVector{R,Float64}(lf)
            b.dq[d] = SMatrix{R,N,Float64}(ldq)
            b.df[d] = SMatrix{R,N,Float64}(ldf)
        catch e
            b.failed[chunk] = d
            b.errors[chunk] = e
            return nothing
        end
    end
    return nothing
end

@inline _threaded_phase1!(::Tuple{}, ::Tuple{}, x, chunk) = nothing
@inline function _threaded_phase1!(bufs::Tuple, groups::Tuple, x, chunk)
    b = first(bufs)
    chunk <= length(b.chunks) && _threaded_kernels!(b, first(groups), x, chunk)
    _threaded_phase1!(Base.tail(bufs), Base.tail(groups), x, chunk)
end

# Phase 2: serial stamping in device order (same arithmetic as
# `_nl_evaluate_group!`), split by target array: `q`/`f` (with the storage
# check and the first recorded kernel error, i.e. the serial evaluator's first
# error) and the Jacobian nonzeros. The two touch disjoint arrays in the
# serial order, so they may run concurrently without changing any sum.
function _threaded_stamp_qf!(ev::NonlinearEvaluator, b::_ThreadedGroupBuffer{N,R},
                             g::_DeviceGroup{M,N,R}) where {M,N,R}
    q, f = ev.q, ev.f
    for c in eachindex(b.chunks)
        last_ok = b.failed[c] == 0 ? last(b.chunks[c]) : b.failed[c] - 1
        @inbounds for d in first(b.chunks[c]):last_ok
            lq, lf, ldq = b.q[d], b.f[d], b.dq[d]
            rb = (d-1)*R
            for i in 1:R
                row = g.rows[rb+i]
                q[row] += lq[i]
                f[row] += lf[i]
            end
            base = (d-1)*N
            for j in 1:N
                if !g.storage[base+j]
                    for i in 1:R
                        iszero(ldq[i, j]) ||
                            throw(ArgumentError("q depends on an undeclared storage coordinate"))
                    end
                end
            end
        end
        b.failed[c] == 0 || throw(b.errors[c])
    end
    return nothing
end

function _threaded_stamp_jacobian!(ev::NonlinearEvaluator, b::_ThreadedGroupBuffer{N,R},
                                   g::_DeviceGroup{M,N,R}) where {M,N,R}
    dqv, dfv = nonzeros(ev.dq), nonzeros(ev.df)
    for c in eachindex(b.chunks)
        last_ok = b.failed[c] == 0 ? last(b.chunks[c]) : b.failed[c] - 1
        @inbounds for d in first(b.chunks[c]):last_ok
            ldq, ldf = b.dq[d], b.df[d]
            base = (d-1)*N
            e0 = g.mapptr[base+1]
            ne = g.mapptr[base+N+1]-e0
            sb = g.stampptr[d]
            for j in 1:N
                stored = g.storage[base+j]
                for e in g.mapptr[base+j]:g.mapptr[base+j+1]-1
                    val = g.mapval[e]
                    off = sb+(e-e0)
                    for i in 1:R
                        k = g.stamp[off+(i-1)*ne]
                        dfv[k] += ldf[i, j]*val
                        stored && (dqv[k] += ldq[i, j]*val)
                    end
                end
            end
        end
        b.failed[c] == 0 || return nothing
    end
    return nothing
end

@inline _threaded_phase2_qf!(ev, ::Tuple{}, ::Tuple{}) = nothing
@inline function _threaded_phase2_qf!(ev, bufs::Tuple, groups::Tuple)
    _threaded_stamp_qf!(ev, first(bufs), first(groups))
    _threaded_phase2_qf!(ev, Base.tail(bufs), Base.tail(groups))
end
@inline _threaded_phase2_jacobian!(ev, ::Tuple{}, ::Tuple{}) = nothing
@inline function _threaded_phase2_jacobian!(ev, bufs::Tuple, groups::Tuple)
    _threaded_stamp_jacobian!(ev, first(bufs), first(groups))
    any(!iszero, first(bufs).failed) && return nothing
    _threaded_phase2_jacobian!(ev, Base.tail(bufs), Base.tail(groups))
end

function _threaded_values!(ev, bufs, groups, x)
    mul!(ev.q, ev.E, x)
    mul!(ev.f, ev.K, x)
    _threaded_phase2_qf!(ev, bufs, groups)
end
function _threaded_jacobian!(ev, bufs, groups)
    copyto!(nonzeros(ev.dq), ev.dq0)
    copyto!(nonzeros(ev.df), ev.df0)
    _threaded_phase2_jacobian!(ev, bufs, groups)
end

function _threaded_evaluate!(tev::ThreadedEvaluator, x::AbstractVector, jacobian::Bool)
    ev = tev.inner
    bufs, groups = tev.buffers, ev.groups
    nchunks = maximum(b -> length(b.chunks), bufs; init=0)
    if nchunks <= 1
        _threaded_phase1!(bufs, groups, x, 1)
    else
        @sync for chunk in 1:nchunks
            Threads.@spawn _threaded_phase1!(bufs, groups, x, chunk)
        end
    end
    if jacobian && tev.tasks > 1
        stamping = Threads.@spawn _threaded_jacobian!(ev, bufs, groups)
        failure = try
            _threaded_values!(ev, bufs, groups, x)
            nothing
        catch e
            e
        end
        wait(stamping)
        failure === nothing || throw(failure)
    else
        _threaded_values!(ev, bufs, groups, x)
        jacobian && _threaded_jacobian!(ev, bufs, groups)
    end
    _nl_allfinite(ev.q) && _nl_allfinite(ev.f) &&
        (!jacobian || (_nl_allfinite(nonzeros(ev.dq)) && _nl_allfinite(nonzeros(ev.df)))) ||
        throw(DomainError(x, "assembled constitutive overflow"))
    ev.evaluations += 1
    return tev
end

# One-time bitwise comparison against the serial evaluator.
function _threaded_verify!(tev::ThreadedEvaluator, x::AbstractVector)
    ev = tev.inner
    threaded = try
        _threaded_evaluate!(tev, x, true)
        (copy(ev.q), copy(ev.f), copy(nonzeros(ev.dq)), copy(nonzeros(ev.df)))
    catch
        nothing
    end
    count = ev.evaluations
    evaluate!(ev, x; jacobian=true)      # serial result stands (or its error propagates)
    ev.evaluations = count
    tev.status = threaded !== nothing && threaded[1] == ev.q && threaded[2] == ev.f &&
        threaded[3] == nonzeros(ev.dq) && threaded[4] == nonzeros(ev.df) ? 1 : -1
    return tev
end

"""
    evaluate!(tev::ThreadedEvaluator, x; jacobian=true) -> tev

Threaded `evaluate!` (bitwise identical to the serial evaluator).
"""
function evaluate!(tev::ThreadedEvaluator, x::AbstractVector; jacobian::Bool=true)
    if tev.status == 1
        _threaded_evaluate!(tev, x, jacobian)
    elseif tev.status == 0 && jacobian
        _threaded_verify!(tev, x)
    else
        evaluate!(tev.inner, x; jacobian)
    end
    return tev
end

function Base.getproperty(tev::ThreadedEvaluator, name::Symbol)
    name === :evaluations && return getfield(tev, :inner).evaluations
    name === :circuit && return getfield(tev, :inner).circuit
    return getfield(tev, name)
end
