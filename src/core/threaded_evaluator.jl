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
# Hook: phase 1/2 mirror `_nl_evaluate_group!` for `_TerminalGroup` (fields
# `models`, `rows`, `cols`, `stamp`, `charged`, helpers `_nl_terminal_local`,
# `_terminal_jacobian`, `_terminal_values`). The first
# Jacobian evaluation runs both paths and compares them bitwise; any mismatch,
# unknown group type or error in the threaded path permanently selects the
# serial `evaluate!` (public contract only), so evaluator changes can cost
# speed but never correctness.

# Devices per evaluator above which `:auto` threading is enabled.
const _THREADED_MIN_DEVICES = 1024

struct _ThreadedGroupBuffer{L,LL}
    q::Vector{SVector{L,Float64}}
    f::Vector{SVector{L,Float64}}
    dq::Vector{SMatrix{L,L,Float64,LL}}
    df::Vector{SMatrix{L,L,Float64,LL}}
    failed::Vector{Int}          # first failing device per chunk (0 = none)
    errors::Vector{Any}          # its exception
    chunks::Vector{UnitRange{Int}}
end

function _ThreadedGroupBuffer(g::_TerminalGroup{M,L}, tasks::Int) where {M,L}
    nd = length(g.models)
    k = max(1, min(tasks, nd))
    bounds = round.(Int, range(0, nd; length=k+1))
    chunks = [bounds[i]+1:bounds[i+1] for i in 1:k]
    return _ThreadedGroupBuffer{L,L*L}(Vector{SVector{L,Float64}}(undef, nd),
        Vector{SVector{L,Float64}}(undef, nd), Vector{SMatrix{L,L,Float64,L*L}}(undef, nd),
        Vector{SMatrix{L,L,Float64,L*L}}(undef, nd), zeros(Int, k), Vector{Any}(nothing, k), chunks)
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
above that size when Julia runs with several threads. Dual-scalar evaluators
are unsupported and raise `ArgumentError`; use `NonlinearEvaluator(circuit, state)`
for scalar-generic serial evaluation.
"""
mutable struct ThreadedEvaluator{T,E<:NonlinearEvaluator}
    inner::E
    q::Vector{T}
    f::Vector{T}
    dq::SparseMatrixCSC{T,Int}
    df::SparseMatrixCSC{T,Int}
    buffers::Vector{Any}
    tasks::Int
    status::Int                  # 0 unverified, 1 threaded, -1 serial
end

# Terminal-device groups (all devices, incl. branch models) are threaded; an
# evaluator with active device bypass (`ev.bypass`, whose per-call decisions
# the threaded path does not replicate) or event devices (mutable mode state)
# selects the serial `evaluate!` for the whole evaluator.
_threaded_group_supported(g) = false
_threaded_group_supported(g::_TerminalGroup) = !any(event_device, g.models)
_threaded_group_devices(g) = hasproperty(g, :models) ? length(g.models) : 0
_threaded_inactive(b) = b === nothing || b === false ||
    ((b isa Tuple || b isa AbstractArray) && all(_threaded_inactive, b))
_threaded_bypass_free(ev) = !hasfield(typeof(ev), :bypass) || _threaded_inactive(getfield(ev, :bypass))

function ThreadedEvaluator(ev::NonlinearEvaluator; tasks::Integer=Threads.nthreads())
    tasks >= 1 || throw(ArgumentError("tasks must be positive"))
    _forward_scalar(eltype(ev.q)) &&
        throw(ArgumentError("ThreadedEvaluator does not support Dual scalars; use NonlinearEvaluator(circuit, state)"))
    supported = eltype(ev.q) == Float64 && ev.dq isa SparseMatrixCSC && ev.df isa SparseMatrixCSC &&
        all(_threaded_group_supported, ev.groups) && _threaded_bypass_free(ev)
    buffers = supported ? Any[_ThreadedGroupBuffer(g, Int(tasks)) for g in ev.groups] : Any[]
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

# Phase 1: kernels of the devices of one chunk of group `g` into the buffers.
function _threaded_kernels!(b::_ThreadedGroupBuffer{L}, g::_TerminalGroup{M,L},
                            x::AbstractVector, chunk::Int, jacobian::Bool) where {M,L}
    b.failed[chunk] = 0
    b.errors[chunk] = nothing
    @inbounds for d in b.chunks[chunk]
        y = _nl_terminal_local(g, d, x)
        try
            if jacobian
                b.q[d], b.f[d], b.dq[d], b.df[d] = _terminal_jacobian(g.models[d], y)
            else
                b.q[d], b.f[d] = _terminal_values(g.models[d], y)
            end
        catch e
            b.failed[chunk] = d
            b.errors[chunk] = e
            return nothing
        end
    end
    return nothing
end

# Per-group function barriers (groups are type-erased, see NonlinearEvaluator).
function _threaded_phase1!(bufs::Vector{Any}, groups::Vector{Any}, x, chunk, jacobian)
    for k in eachindex(bufs)
        _threaded_phase1_group!(bufs[k], groups[k], x, chunk, jacobian)
    end
end
_threaded_phase1_group!(b, g, x, chunk, jacobian) =
    chunk <= length(b.chunks) && _threaded_kernels!(b, g, x, chunk, jacobian)

# Phase 2: serial stamping in device order (same arithmetic as
# `_nl_evaluate_group!`), split by target array: `q`/`f` (raising the first
# recorded kernel error, i.e. the serial evaluator's first error) and the
# Jacobian nonzeros. The two touch disjoint arrays in the serial order, so they
# may run concurrently without changing any sum.
function _threaded_stamp_qf!(ev::NonlinearEvaluator, b::_ThreadedGroupBuffer{L},
                             g::_TerminalGroup{M,L}) where {M,L}
    q, f = ev.q, ev.f
    for c in eachindex(b.chunks)
        last_ok = b.failed[c] == 0 ? last(b.chunks[c]) : b.failed[c] - 1
        @inbounds for d in first(b.chunks[c]):last_ok
            lq, lf = b.q[d], b.f[d]
            charged = g.charged[d]
            for p in g.rptr[d]:g.rptr[d+1]-1
                i, row = g.rk[p], g.rr[p]
                charged && (q[row] += lq[i])
                f[row] += lf[i]
            end
        end
        ev.device_evaluations += last_ok-first(b.chunks[c])+1
        b.failed[c] == 0 || throw(b.errors[c])
    end
    return nothing
end

function _threaded_stamp_jacobian!(ev::NonlinearEvaluator, b::_ThreadedGroupBuffer{L},
                                   g::_TerminalGroup{M,L}) where {M,L}
    dqv, dfv = nonzeros(ev.dq), nonzeros(ev.df)
    for c in eachindex(b.chunks)
        last_ok = b.failed[c] == 0 ? last(b.chunks[c]) : b.failed[c] - 1
        @inbounds for d in first(b.chunks[c]):last_ok
            ldq, ldf = b.dq[d], b.df[d]
            charged = g.charged[d]
            for p in g.sptr[d]:g.sptr[d+1]-1
                k, s = g.sk[p], g.ss[p]
                dfv[s] += ldf[k]
                charged && (dqv[s] += ldq[k])
            end
        end
        b.failed[c] == 0 || return nothing
    end
    return nothing
end

function _threaded_phase2_qf!(ev, bufs::Vector{Any}, groups::Vector{Any})
    for k in eachindex(bufs)
        _threaded_stamp_qf!(ev, bufs[k], groups[k])
    end
end
function _threaded_phase2_jacobian!(ev, bufs::Vector{Any}, groups::Vector{Any})
    for k in eachindex(bufs)
        _threaded_stamp_jacobian!(ev, bufs[k], groups[k])
        any(!iszero, bufs[k].failed) && return nothing
    end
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
        _threaded_phase1!(bufs, groups, x, 1, jacobian)
    else
        @sync for chunk in 1:nchunks
            Threads.@spawn _threaded_phase1!(bufs, groups, x, chunk, jacobian)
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
    devices = ev.device_evaluations
    evaluate!(ev, x; jacobian=true)      # serial result stands (or its error propagates)
    ev.evaluations = count
    ev.device_evaluations = devices
    tev.status = threaded !== nothing && threaded[1] == ev.q && threaded[2] == ev.f &&
        threaded[3] == nonzeros(ev.dq) && threaded[4] == nonzeros(ev.df) ? 1 : -1
    return tev
end

"""
    evaluate!(tev::ThreadedEvaluator, x; jacobian=true) -> tev

Threaded `evaluate!` (bitwise identical to the serial evaluator).
"""
function evaluate!(tev::ThreadedEvaluator, x::AbstractVector; jacobian::Bool=true)
    promote_type(eltype(tev.q), eltype(x)) == eltype(tev.q) ||
        throw(ArgumentError("state scalar type requires NonlinearEvaluator(circuit, state)"))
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
