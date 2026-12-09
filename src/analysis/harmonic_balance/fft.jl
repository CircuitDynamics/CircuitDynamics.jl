# FFT-based harmonic-balance engine shared by single- and multi-tone HB.
#
# Real Fourier coordinates use the `hb_coordinates` layout: for `n` unknowns and
# `m` retained non-DC mixing products, `x = vec(X)` with `X` of size `n×(2m+1)`
# and columns `[DC, Re₁, Im₁, …, Reₘ, Imₘ]` (half-peak convention,
# `v(t) = V₀ + 2Re Σ Vⱼ exp(iωⱼt)`). Time samples live on a (possibly
# multidimensional, quasi-periodic) uniform grid; FFTW real plans map between
# the two for all unknowns at once.

"""Smallest 2·3·5-smooth integer `≥ n` (FFT-friendly sample count)."""
_hb_fft_size(n::Integer) = nextprod((2, 3, 5), max(Int(n), 1))

# Linear index of mixing vector `m` in an array over `dims`; when `half` is true
# the first dimension is the rfft half-spectrum (`m[1]` must lie in 0:dims[1]÷2).
function _hb_grid_index(m, dims, half::Bool)
    index, stride = 1, 1
    for i in eachindex(dims)
        index += mod(m[i], dims[i]) * stride
        stride *= (half && i == 1) ? dims[1] ÷ 2 + 1 : dims[i]
    end
    return index
end

function _hb_fft_plans(time::Array{Float64,N}, spectrum::Array{ComplexF64,N}, conv_f::Array{ComplexF64},
                       samples::Int) where {N}
    flags = FFTW.ESTIMATE | FFTW.UNALIGNED
    return (FFTW.plan_rfft(time, 2:N; flags), FFTW.plan_brfft(spectrum, samples, 2:N; flags),
        FFTW.plan_fft!(conv_f; flags))
end

# Structural Jacobian pattern (union of dq and df) and the block-coupled
# ("varying") subset. Sparse evaluators supply `jacobian_prototype`; for the
# dense baseline evaluator the pattern is derived from the compiled circuit.
function _hb_jacobian_pattern(ev::NonlinearEvaluator, c::CompiledNonlinearCircuit)
    n = length(c.unknown_names)
    if ev.df isa SparseMatrixCSC
        P = jacobian_prototype(ev)
        return SparseMatrixCSC{Float64,Int}(n, n, copy(P.colptr), copy(P.rowval),
            zeros(length(P.rowval))), true
    end
    rows, columns = Int[], Int[]
    for M in (c.E, c.K)
        i, j, _ = findnz(sparse(M))
        append!(rows, i); append!(columns, j)
    end
    for (i, j) in _hb_block_entries(c)
        push!(rows, i); push!(columns, j)
    end
    P = sparse(rows, columns, ones(length(rows)), n, n)
    fill!(nonzeros(P), 0.0)
    return P, false
end

function _hb_block_entries(c::CompiledNonlinearCircuit)
    entries = Tuple{Int,Int}[]
    for b in c.blocks
        map = b.map
        for j in axes(map, 2)
            any(!iszero, view(map, :, j)) || continue
            for i in b.rows
                push!(entries, (i, j))
            end
        end
    end
    return entries
end

function _hb_pattern_position(colptr, rowval, i, j)
    range = colptr[j]:(colptr[j + 1] - 1)
    k = searchsortedfirst(view(rowval, range), i)
    k <= length(range) && rowval[range[k]] == i || return 0
    return range[k]
end

"""
Device side of an HB engine: an evaluator implementing `evaluate!`,
`jacobian_prototype` and `combine_jacobian!` with fields `q`, `f` (the
`NonlinearEvaluator` contract), a factory for per-thread copies, the fixed
structural pattern and the device footprint entries (harmonic-coupled).
"""
struct _HBDeviceSide{EV,F}
    circuit::Any
    n::Int
    ev::EV
    factory::F
    pattern::SparseMatrixCSC{Float64,Int}
    sparse_mode::Bool
    entries::Vector{Tuple{Int,Int}}
    row_scales::Vector{Float64}
    state_scales::Vector{Float64}
end

function _hb_device_side(c::CompiledNonlinearCircuit, ev)
    pattern, sparse_mode = _hb_jacobian_pattern(ev, c)
    return _HBDeviceSide(c, length(c.unknown_names), ev, () -> NonlinearEvaluator(c), pattern,
        sparse_mode, _hb_block_entries(c), copy(c.row_scales), copy(c.state_scales))
end

"""Minimum `unknowns × samples` for automatic threaded per-sample device evaluation."""
const _HB_THREAD_MIN_WORK = 4096

function _hb_thread_count(threads, n, ns)
    available = Threads.nthreads()
    count = if threads === :auto
        available > 1 && n * ns >= _HB_THREAD_MIN_WORK ? available : 1
    elseif threads === true
        available
    elseif threads === false
        1
    elseif threads isa Integer && !(threads isa Bool)
        threads >= 1 || throw(ArgumentError("HB threads must be positive"))
        Int(threads)
    else
        throw(ArgumentError("HB threads must be :auto, true, false or a positive integer"))
    end
    return clamp(count, 1, max(ns, 1))
end

"""
Preallocated FFT harmonic-balance engine for one problem layout (FFTW plans are
created once). The device side is any evaluator following the
`NonlinearEvaluator` contract; linear frequency-domain terms (N-port blocks,
nodal admittances) are applied exactly per retained frequency. With
`nthreads > 1`, samples are split into fixed contiguous chunks evaluated by
per-chunk evaluator copies (results are identical to the serial path) and the
per-harmonic preconditioner blocks are factored concurrently. Not reentrant.
"""
mutable struct _HBEngine{EV,TA<:Array{Float64},CA<:Array{ComplexF64},CV<:Array{ComplexF64},PF,PB,PZ}
    circuit::Any
    ev::EV
    n::Int
    m::Int
    d::Int
    ns::Int
    dims::Vector{Int}
    mixing::Vector{Vector{Int}}
    omega::Vector{Float64}
    index::Vector{Int}
    mirror::Vector{Int}
    flip::BitVector
    rhs::Vector{Float64}
    row_scales::Vector{Float64}
    state_scales::Vector{Float64}
    time::TA
    charge::TA
    current::TA
    tm::Matrix{Float64}
    qm::Matrix{Float64}
    fm::Matrix{Float64}
    spectrum::CA
    sm::Matrix{ComplexF64}
    forward::PF
    backward::PB
    pattern::SparseMatrixCSC{Float64,Int}
    column::Vector{Int}
    sparse_mode::Bool
    proto_q::Any
    proto_f::Any
    DQ::Matrix{Float64}
    DF::Matrix{Float64}
    varying::BitVector
    jacobian_ready::Bool
    structure_version::Int
    conv_f::CV
    conv_q::CV
    conv_plan::PZ
    gbar::Vector{Float64}
    cbar::Vector{Float64}
    pre_real::SparseMatrixCSC{Float64,Int}
    pre_complex::SparseMatrixCSC{ComplexF64,Int}
    pre_caches::Vector{LinearSolveCache}
    pre_ready::Bool
    rbuf::Vector{Float64}
    zbuf::Vector{Float64}
    cbuf::Vector{ComplexF64}
    zcbuf::Vector{ComplexF64}
    residual_evaluations::Int
    jacobian_evaluations::Int
    products::Int
    terms::Vector{_HBLinearTerm}
    term_positions::Vector{Vector{Int}}
    pre_map::Vector{Int}
    tv::Vector{ComplexF64}
    ti::Vector{ComplexF64}
    nthreads::Int
    chunks::Vector{UnitRange{Int}}
    evs::Vector{EV}
    protos::Vector{Any}
    pre_slots::Vector{SparseMatrixCSC{ComplexF64,Int}}
    position::Vector{Int}
    difference::Matrix{Int}
    summation::Matrix{Int}
    jac::SparseMatrixCSC{Float64,Int}
    jac_slot::Vector{Int}
    jac_first::BitVector
    jac_version::Int
    jac_evaluation::Int
end

"""
    _HBEngine(circuit, dims, mixing, omega, rhs; evaluator, terms=[], threads=:auto)
    _HBEngine(side::_HBDeviceSide, dims, mixing, omega, rhs; terms=[], threads=:auto)

`dims` is the sample grid (one entry per tone), `mixing` the retained non-DC
mixing vectors (positive-frequency representatives, one per real coordinate
pair), `omega` their angular frequencies and `rhs` the real-coordinate source.
`terms` are frequency-domain linear terms (`_HBLinearTerm`) whose admittances
are given per engine column.
"""
_HBEngine(c::CompiledNonlinearCircuit, dims::Vector{Int}, mixing::Vector{Vector{Int}},
          omega::Vector{Float64}, rhs::Vector{Float64}; evaluator=NonlinearEvaluator(c), kwargs...) =
    _HBEngine(_hb_device_side(c, evaluator), dims, mixing, omega, rhs; kwargs...)

function _HBEngine(side::_HBDeviceSide, dims::Vector{Int}, mixing::Vector{Vector{Int}},
                   omega::Vector{Float64}, rhs::Vector{Float64};
                   terms::AbstractVector=_HBLinearTerm[], threads=:auto, preconditioner::Bool=true)
    n, m = side.n, length(mixing)
    d, ns = 2m + 1, prod(dims)
    length(rhs) == n * d || throw(DimensionMismatch("HB source coordinate count mismatch"))
    k = length(dims)
    index, mirror, flip = zeros(Int, m), zeros(Int, m), falses(m)
    for (j, mv) in enumerate(mixing)
        length(mv) == k || throw(DimensionMismatch("mixing vector length must equal tone count"))
        first_nonzero = findfirst(!iszero, mv)
        first_nonzero === nothing && throw(ArgumentError("DC mixing vector must not be retained twice"))
        rep = mv[first_nonzero] > 0 ? mv : -mv
        flip[j] = mv[first_nonzero] < 0
        all(abs(rep[i]) < dims[i] / 2 for i in 1:k) ||
            throw(ArgumentError("HB sample grid $(dims) aliases mixing vector $(mv)"))
        index[j] = _hb_grid_index(rep, dims, true)
        rep[1] == 0 && (mirror[j] = _hb_grid_index(-rep, dims, true))
    end
    allunique(index) || throw(ArgumentError("HB sample grid maps two retained mixing products to one bin"))
    ev = side.ev
    time = zeros(n, dims...)
    charge, current = zeros(n, dims...), zeros(n, dims...)
    spectrum = zeros(ComplexF64, n, dims[1] ÷ 2 + 1, dims[2:end]...)
    conv_f, conv_q = zeros(ComplexF64, dims...), zeros(ComplexF64, dims...)
    # The array ranks depend on the tone count, so the plans are built behind an
    # inference barrier: run-time dispatch plans the concrete array types, and
    # the package image holds no rank-generic FFTW planner code (whose
    # abstract-signature edges are expensive to validate at load time).
    forward, backward, conv_plan = Base.inferencebarrier(_hb_fft_plans)(time, spectrum, conv_f, dims[1])
    pattern, sparse_mode = side.pattern, side.sparse_mode
    nz = nnz(pattern)
    column = zeros(Int, nz)
    for j in 1:n, p in nzrange(pattern, j)
        column[p] = j
    end
    varying = falses(nz)
    for (i, j) in side.entries
        p = _hb_pattern_position(pattern.colptr, pattern.rowval, i, j)
        p > 0 && (varying[p] = true)
    end
    term_list = _HBLinearTerm[t for t in terms]
    for t in term_list
        size(t.A, 1) == n || throw(DimensionMismatch("linear term incidence must have one row per unknown"))
        length(t.Y) == m + 1 || throw(DimensionMismatch("linear term needs one admittance per HB column"))
    end
    # Engines wrapped by a reduced engine never use their own preconditioner.
    pre_pattern, pre_map, term_positions = preconditioner ? _hb_union_pattern(pattern, term_list, n) :
        (spzeros(n, n), Int[], [Int[] for _ in term_list])
    pre_real = copy(pre_pattern)
    pre_complex = SparseMatrixCSC{ComplexF64,Int}(n, n, pre_pattern.colptr, pre_pattern.rowval,
        zeros(ComplexF64, nnz(pre_pattern)))
    caches = preconditioner ? [LinearSolveCache(; context="HB preconditioner block $j") for j in 0:m] :
        LinearSolveCache[]
    tm, qm, fm = reshape(time, n, ns), reshape(charge, n, ns), reshape(current, n, ns)
    sm = reshape(spectrum, n, length(spectrum) ÷ max(n, 1))
    pmax = maximum(t -> size(t.A, 2), term_list; init=0)
    nt = _hb_thread_count(threads, n, ns)
    chunk = cld(ns, nt)
    chunks = [((t - 1) * chunk + 1):min(t * chunk, ns) for t in 1:nt]
    filter!(!isempty, chunks)
    nt = length(chunks)
    evs = [ev]
    for _ in 2:nt
        push!(evs, side.factory())
    end
    protos = Any[sparse_mode ? (jacobian_prototype(x), jacobian_prototype(x)) : (nothing, nothing) for x in evs]
    pre_slots = [pre_complex]
    for _ in 2:(preconditioner ? min(nt, max(m, 1)) : 1)
        push!(pre_slots, SparseMatrixCSC{ComplexF64,Int}(n, n, pre_pattern.colptr, pre_pattern.rowval,
            zeros(ComplexF64, nnz(pre_pattern))))
    end
    return _HBEngine(side.circuit, ev, n, m, d, ns, copy(dims), [copy(v) for v in mixing], copy(omega),
        index, mirror, flip, copy(rhs), repeat(side.row_scales, d), repeat(side.state_scales, d),
        time, charge, current, tm, qm, fm, spectrum, sm, forward, backward,
        pattern, column, sparse_mode, protos[1][1], protos[1][2], zeros(nz, ns), zeros(nz, ns),
        varying, false, 0, conv_f, conv_q, conv_plan, zeros(nz), zeros(nz),
        pre_real, pre_complex, caches, false, zeros(n), zeros(n),
        zeros(ComplexF64, n), zeros(ComplexF64, n), 0, 0, 0,
        term_list, term_positions, pre_map, zeros(ComplexF64, pmax), zeros(ComplexF64, pmax),
        nt, chunks, evs, protos, pre_slots,
        [_hb_grid_index(mv, dims, false) for mv in mixing],
        [_hb_grid_index(mixing[a] - mixing[b], dims, false) for a in 1:m, b in 1:m],
        [_hb_grid_index(mixing[a] + mixing[b], dims, false) for a in 1:m, b in 1:m],
        spzeros(0, 0), Int[], falses(0), -1, -1)
end

# Union of the device pattern and every linear-term footprint (`A*Y*Aᵀ`), with
# the device-position map and, per term, the union position of each incidence
# product in `_hb_term_products` order.
function _hb_union_pattern(pattern::SparseMatrixCSC{Float64,Int}, terms, n)
    rows, columns = Int[], Int[]
    for j in 1:n, p in nzrange(pattern, j)
        push!(rows, pattern.rowval[p]); push!(columns, j)
    end
    for t in terms
        _hb_term_products(t) do i, j, _, _, _
            push!(rows, i); push!(columns, j)
        end
    end
    U = sparse(rows, columns, zeros(length(rows)), n, n)
    fill!(nonzeros(U), 0.0)
    pre_map = [_hb_pattern_position(U.colptr, U.rowval, pattern.rowval[p], j)
               for j in 1:n for p in nzrange(pattern, j)]
    positions = Vector{Int}[]
    for t in terms
        list = Int[]
        _hb_term_products(t) do i, j, _, _, _
            push!(list, _hb_pattern_position(U.colptr, U.rowval, i, j))
        end
        push!(positions, list)
    end
    return U, pre_map, positions
end

# Visit every incidence product `(row i, column j, port a, port b, weight w)`
# of `A*Y*Aᵀ` over the structurally nonzero admittance entries.
function _hb_term_products(visit, t::_HBLinearTerm)
    A = t.A
    rv, nzv = rowvals(A), nonzeros(A)
    for (a, b) in t.entries, ka in nzrange(A, a), kb in nzrange(A, b)
        visit(rv[ka], rv[kb], a, b, nzv[ka] * nzv[kb])
    end
    return nothing
end

# y += L*x for every linear term (exact per-column admittance products).
function _hb_terms_apply!(y::AbstractVector, e::_HBEngine, x::AbstractVector)
    n, tv, ti = e.n, e.tv, e.ti
    @inbounds for t in e.terms
        A = t.A
        rv, nzv = rowvals(A), nonzeros(A)
        p = size(A, 2)
        for col in 0:e.m
            ro, io = (2col - 1) * n, 2col * n
            for a in 1:p
                v = zero(ComplexF64)
                for k in nzrange(A, a)
                    i, w = rv[k], nzv[k]
                    v += w * (col == 0 ? complex(x[i]) : complex(x[ro + i], x[io + i]))
                end
                tv[a] = v
            end
            Y = t.Y[col + 1]
            for a in 1:p
                s = zero(ComplexF64)
                for b in 1:p
                    s += Y[a, b] * tv[b]
                end
                ti[a] = s
            end
            for a in 1:p, k in nzrange(A, a)
                i, w = rv[k], nzv[k]
                if col == 0
                    y[i] += w * real(ti[a])
                else
                    y[ro + i] += w * real(ti[a])
                    y[io + i] += w * imag(ti[a])
                end
            end
        end
    end
    return y
end

# Assembly sinks. A triplet sink collects `(i, j, v)` for `sparse(I, J, V)`;
# a slot sink writes the same sequence into a fixed CSC pattern in place,
# summing duplicates left to right as `sparse` does (bitwise identical values).
mutable struct _HBTripletSink
    I::Vector{Int}
    J::Vector{Int}
    V::Vector{Float64}
    k::Int
end
_HBTripletSink(capacity::Integer=0) =
    _HBTripletSink(Vector{Int}(undef, capacity), Vector{Int}(undef, capacity), Vector{Float64}(undef, capacity), 0)
@inline function _hb_emit!(s::_HBTripletSink, i::Int, j::Int, v::Float64)
    k = s.k + 1
    if k > length(s.I)
        capacity = max(2k, 16)
        resize!(s.I, capacity); resize!(s.J, capacity); resize!(s.V, capacity)
    end
    @inbounds begin
        s.I[k] = i; s.J[k] = j; s.V[k] = v
    end
    s.k = k
    return nothing
end
_hb_trim!(s::_HBTripletSink) = (resize!(s.I, s.k); resize!(s.J, s.k); resize!(s.V, s.k); s)

mutable struct _HBSlotSink
    values::Vector{Float64}
    slot::Vector{Int}
    first::BitVector
    k::Int
end
@inline function _hb_emit!(s::_HBSlotSink, ::Int, ::Int, v::Float64)
    k = s.k + 1
    s.k = k
    p = s.slot[k]
    @inbounds s.values[p] = s.first[k] ? v : s.values[p] + v
    return nothing
end

# Real-coordinate entries of every linear term (assembly and reference paths).
function _hb_terms_emit!(sink, terms, n, m)
    for t in terms
        _hb_term_products(t) do i, j, a, b, w
            y0 = t.Y[1][a, b]
            _hb_emit!(sink, i, j, w * real(y0))
            for c in 1:m
                y = w * t.Y[c + 1][a, b]
                ro, io = (2c - 1) * n, 2c * n
                _hb_emit!(sink, ro + i, ro + j, real(y))
                _hb_emit!(sink, ro + i, io + j, -imag(y))
                _hb_emit!(sink, io + i, ro + j, imag(y))
                _hb_emit!(sink, io + i, io + j, real(y))
            end
        end
    end
    return nothing
end
# Append the linear-term entries to `I`, `J`, `V`.
function _hb_terms_triplets!(I, J, V, terms, n, m)
    sink = _HBTripletSink(I, J, V, length(I))
    _hb_terms_emit!(sink, terms, n, m)
    _hb_trim!(sink)
    return nothing
end

"""Sparse real-coordinate matrix of linear terms (`n·(2m+1)` square)."""
function _hb_terms_matrix(terms, n, m)
    I, J, V = Int[], Int[], Float64[]
    _hb_terms_triplets!(I, J, V, terms, n, m)
    return sparse(I, J, V, n * (2m + 1), n * (2m + 1))
end

# Coordinates -> time samples (`e.time`), one batched inverse real FFT.
function _hb_synthesize!(e::_HBEngine, x::AbstractVector)
    n, S = e.n, e.sm
    fill!(e.spectrum, 0)
    @inbounds for i in 1:n
        S[i, 1] = x[i]
    end
    @inbounds for j in 1:e.m
        index, mirror, flip = e.index[j], e.mirror[j], e.flip[j]
        ro, io = (2j - 1) * n, 2j * n
        for i in 1:n
            z = complex(x[ro + i], flip ? -x[io + i] : x[io + i])
            S[i, index] = z
            mirror != 0 && (S[i, mirror] = conj(z))
        end
    end
    mul!(e.time, e.backward, e.spectrum)
    return e.time
end

# r = A*F + D*A*Q (projection of current samples plus jω times charge projection).
function _hb_analyze!(r::AbstractVector, e::_HBEngine, F::Array{Float64}, Q::Array{Float64})
    n, S, scale = e.n, e.sm, 1 / e.ns
    mul!(e.spectrum, e.forward, F)
    @inbounds for i in 1:n
        r[i] = real(S[i, 1]) * scale
    end
    @inbounds for j in 1:e.m
        index, flip = e.index[j], e.flip[j]
        ro, io = (2j - 1) * n, 2j * n
        for i in 1:n
            z = S[i, index] * scale
            r[ro + i] = real(z)
            r[io + i] = flip ? -imag(z) : imag(z)
        end
    end
    mul!(e.spectrum, e.forward, Q)
    @inbounds for j in 1:e.m
        index, flip, ω = e.index[j], e.flip[j], e.omega[j]
        ro, io = (2j - 1) * n, 2j * n
        for i in 1:n
            z = S[i, index] * scale
            zi = flip ? -imag(z) : imag(z)
            r[ro + i] -= ω * zi
            r[io + i] += ω * real(z)
        end
    end
    return r
end

function _hb_gather!(e::_HBEngine, ev, proto, s::Int)
    if e.sparse_mode
        pq, pf = proto
        combine_jacobian!(pq, ev, 1.0, 0.0)
        combine_jacobian!(pf, ev, 0.0, 1.0)
        _hb_gather_sparse!(view(e.DQ, :, s), pq, e.pattern, e.column, "dq")
        _hb_gather_sparse!(view(e.DF, :, s), pf, e.pattern, e.column, "df")
    else
        _hb_gather_dense!(view(e.DQ, :, s), ev.dq, e.pattern, e.column, "dq")
        _hb_gather_dense!(view(e.DF, :, s), ev.df, e.pattern, e.column, "df")
    end
    return nothing
end
_hb_gather!(e::_HBEngine, s::Int) = _hb_gather!(e, e.ev, e.protos[1], s)

# Evaluate the device side at samples `range` with evaluator slot `t`.
function _hb_eval_chunk!(e::_HBEngine, t::Int, range::UnitRange{Int}, jacobian::Bool)
    ev, proto = e.evs[t], e.protos[t]
    @inbounds for s in range
        evaluate!(ev, view(e.tm, :, s); jacobian)
        copyto!(view(e.qm, :, s), ev.q)
        copyto!(view(e.fm, :, s), ev.f)
        jacobian && _hb_gather!(e, ev, proto, s)
    end
    return nothing
end

_hb_task_error(err) = err isa TaskFailedException ? _hb_task_error(err.task.exception) : err

# Run `work(slot)` for slots 1:count, concurrently when count > 1. Every slot
# runs to completion; the error of the lowest failing slot is rethrown
# unwrapped (the error a serial loop would raise first).
function _hb_foreach_slot(work, count::Int)
    if count == 1
        work(1)
        return nothing
    end
    errors = Vector{Any}(nothing, count)
    tasks = [Threads.@spawn begin
        try
            work(t)
        catch err
            errors[t] = err
        end
    end for t in 2:count]
    try
        work(1)
    catch err
        errors[1] = err
    end
    foreach(wait, tasks)
    for err in errors
        err === nothing || throw(_hb_task_error(err))
    end
    return nothing
end

function _hb_eval_samples!(e::_HBEngine, jacobian::Bool)
    if e.nthreads == 1
        _hb_eval_chunk!(e, 1, 1:e.ns, jacobian)
    else
        _hb_foreach_slot(t -> _hb_eval_chunk!(e, t, e.chunks[t], jacobian), e.nthreads)
    end
    return nothing
end

function _hb_gather_dense!(values, M::AbstractMatrix, P::SparseMatrixCSC, column, name)
    rv = rowvals(P)
    found = 0
    @inbounds for p in eachindex(values)
        v = M[rv[p], column[p]]
        values[p] = v
        found += !iszero(v)
    end
    found == count(!iszero, M) ||
        throw(ArgumentError("device $name has entries outside the structural HB Jacobian pattern"))
    return values
end

# Fast path when `combine_jacobian!` kept the prototype structure (contract);
# otherwise gather by index and verify nothing lies outside the pattern.
function _hb_gather_sparse!(values, J::SparseMatrixCSC, P::SparseMatrixCSC, column, name)
    if J.colptr == P.colptr && J.rowval == P.rowval
        copyto!(values, nonzeros(J))
        return values
    end
    rv = rowvals(P)
    found = 0
    @inbounds for p in eachindex(values)
        v = J[rv[p], column[p]]
        values[p] = v
        found += !iszero(v)
    end
    found == count(!iszero, nonzeros(J)) ||
        throw(ArgumentError("device $name has entries outside the structural HB Jacobian pattern"))
    return values
end

# Mark pattern entries whose device Jacobian values vary over the samples as
# harmonic-coupled (sticky, so the assembled sparsity stays fixed).
function _hb_update_varying!(e::_HBEngine)
    changed = false
    @inbounds for p in eachindex(e.varying)
        e.varying[p] && continue
        q1, f1 = e.DQ[p, 1], e.DF[p, 1]
        for s in 2:e.ns
            if e.DQ[p, s] != q1 || e.DF[p, s] != f1
                e.varying[p] = true
                changed = true
                break
            end
        end
    end
    changed && (e.structure_version += 1)
    return changed
end

"""
    _hb_residual!(r, engine, x; jacobian=false) -> r

FFT residual `A f(x(t)) + D A q(x(t)) + L x - source` in real coordinates
(`L`: exact frequency-domain linear terms). With
`jacobian=true` also stores the per-sample device Jacobians for `_hb_jvp!`,
the preconditioner and sparse assembly.
"""
function _hb_residual!(r::AbstractVector, e::_HBEngine, x::AbstractVector; jacobian::Bool=false)
    _hb_synthesize!(e, x)
    e.jacobian_ready &= !jacobian
    _hb_eval_samples!(e, jacobian)
    _hb_analyze!(r, e, e.current, e.charge)
    isempty(e.terms) || _hb_terms_apply!(r, e, x)
    r .-= e.rhs
    e.residual_evaluations += 1
    all(isfinite, r) || throw(DomainError(x, "harmonic-balance assembly overflow"))
    if jacobian
        all(isfinite, e.DQ) && all(isfinite, e.DF) ||
            throw(DomainError(x, "harmonic-balance Jacobian overflow"))
        _hb_update_varying!(e)
        e.jacobian_ready = true
        e.pre_ready = false
        e.jacobian_evaluations += 1
    end
    return r
end

"""
    _hb_jvp!(y, engine, v) -> y

Matrix-free HB Jacobian product at the last Jacobian evaluation: synthesize
`v`, apply the per-sample sparse `dq(tₛ)`, `df(tₛ)`, project back and apply
`jωₖ` to the charge part. Cost O(nnz·N + n·N log N).
"""
function _hb_jvp!(y::AbstractVector, e::_HBEngine, v::AbstractVector)
    e.jacobian_ready || throw(ArgumentError("HB Jacobian product requires a Jacobian evaluation"))
    _hb_synthesize!(e, v)
    tm, qm, fm, DQ, DF = e.tm, e.qm, e.fm, e.DQ, e.DF
    colptr, rv = e.pattern.colptr, e.pattern.rowval
    fill!(e.charge, 0.0); fill!(e.current, 0.0)
    @inbounds for s in 1:e.ns
        for j in 1:e.n
            xj = tm[j, s]
            iszero(xj) && continue
            for p in colptr[j]:(colptr[j + 1] - 1)
                i = rv[p]
                qm[i, s] += DQ[p, s] * xj
                fm[i, s] += DF[p, s] * xj
            end
        end
    end
    _hb_analyze!(y, e, e.current, e.charge)
    isempty(e.terms) || _hb_terms_apply!(y, e, v)
    e.products += 1
    return y
end

"""
Inputs of the sparse HB Jacobian assembly at one Jacobian evaluation: the
structural device pattern, its harmonic-coupled (`varying`) subset, the
per-sample device derivatives and the fixed spectral index tables.
"""
struct _HBJacobianInputs
    n::Int
    m::Int
    ns::Int
    dims::Vector{Int}
    rowval::Vector{Int}
    column::Vector{Int}
    varying::BitVector
    DQ::Matrix{Float64}
    DF::Matrix{Float64}
    omega::Vector{Float64}
    position::Vector{Int}
    difference::Matrix{Int}
    summation::Matrix{Int}
    terms::Vector{_HBLinearTerm}
end

_hb_jacobian_inputs(e::_HBEngine) = _HBJacobianInputs(e.n, e.m, e.ns, e.dims, e.pattern.rowval,
    e.column, e.varying, e.DQ, e.DF, e.omega, e.position, e.difference, e.summation, e.terms)

# Emit every Jacobian entry in a fixed order (the triplet order of the sparse
# assembly). Entries whose device derivatives are time invariant contribute only
# their exact block-diagonal (`G`, `jωC`) terms; time-varying entries carry the
# full harmonic conversion blocks from the FFT of their sample series.
function _hb_assemble_into!(sink, a::_HBJacobianInputs, Gf::Array{ComplexF64}, Gq::Array{ComplexF64}, plan)
    n, m, ns = a.n, a.m, a.ns
    d = 2m + 1
    rv, column, varying, DF, DQ, omega = a.rowval, a.column, a.varying, a.DF, a.DQ, a.omega
    position, difference, summation = a.position, a.difference, a.summation
    scale = 1 / ns
    @inbounds for p in eachindex(varying)
        i, j = rv[p], column[p]
        if !varying[p]
            g, c = DF[p, 1], DQ[p, 1]
            for k in 1:d
                _hb_emit!(sink, (k - 1) * n + i, (k - 1) * n + j, g)
            end
            for k in 1:m
                re, im = 2k - 1, 2k
                _hb_emit!(sink, re * n + i, im * n + j, -omega[k] * c)
                _hb_emit!(sink, im * n + i, re * n + j, omega[k] * c)
            end
            continue
        end
        for s in 1:ns
            Gf[s] = DF[p, s]; Gq[s] = DQ[p, s]
        end
        plan * Gf
        plan * Gq
        _hb_emit!(sink, i, j, real(Gf[1]) * scale)
        for b in 1:m
            g = Gf[position[b]] * scale
            _hb_emit!(sink, i, (2b - 1) * n + j, 2real(g))
            _hb_emit!(sink, i, 2b * n + j, 2imag(g))
        end
        for k in 1:m
            ω = omega[k]
            ra, ia = (2k - 1) * n + i, 2k * n + i
            g, q = Gf[position[k]] * scale, Gq[position[k]] * scale
            _hb_emit!(sink, ra, j, real(g) - ω * imag(q))
            _hb_emit!(sink, ia, j, imag(g) + ω * real(q))
            for b in 1:m
                fd, fs = Gf[difference[k, b]] * scale, Gf[summation[k, b]] * scale
                qd, qs = Gq[difference[k, b]] * scale, Gq[summation[k, b]] * scale
                P, M, PQ, MQ = fd + fs, fd - fs, qd + qs, qd - qs
                rb, ib = (2b - 1) * n + j, 2b * n + j
                _hb_emit!(sink, ra, rb, real(P) - ω * imag(PQ))
                _hb_emit!(sink, ia, rb, imag(P) + ω * real(PQ))
                _hb_emit!(sink, ra, ib, -imag(M) - ω * real(MQ))
                _hb_emit!(sink, ia, ib, real(M) - ω * imag(MQ))
            end
        end
    end
    _hb_terms_emit!(sink, a.terms, n, m)
    return sink
end

# Emit every entry into triplet lists.
function _hb_assemble_triplets(a::_HBJacobianInputs, Gf, Gq, plan)
    m = a.m
    d = 2m + 1
    nz = length(a.varying)
    nv = count(a.varying)
    sink = _HBTripletSink((nz - nv) * (d + 2m) + nv * d * d)
    return _hb_trim!(_hb_assemble_into!(sink, a, Gf, Gq, plan))
end

"""
    _hb_csc_slots(I, J, N) -> (colptr, rowval, slot, first)

`N × N` CSC pattern of the triplet positions `(I[k], J[k])` (the pattern of
`sparse(I, J, V, N, N)`, stored zeros included) and the pattern position
`slot[k]` of every triplet; `first[k]` marks the first triplet of each
position. Accumulating `V` in triplet order into the slots reproduces the
duplicate sums of `sparse` bit for bit. Counting sorts, O(length(I) + N).
"""
function _hb_csc_slots(I::Vector{Int}, J::Vector{Int}, N::Int)
    T = length(I)
    rowptr = zeros(Int, N + 1)
    @inbounds for k in 1:T
        rowptr[I[k] + 1] += 1
    end
    rowptr[1] = 1
    for r in 1:N
        rowptr[r + 1] += rowptr[r]
    end
    byrow, next = Vector{Int}(undef, T), rowptr[1:N]
    @inbounds for k in 1:T
        r = I[k]
        byrow[next[r]] = k
        next[r] += 1
    end
    # Unique positions per column: rows are visited in increasing order, so
    # duplicates of a position are met while their row is current.
    mark, colptr = zeros(Int, N), zeros(Int, N + 1)
    @inbounds for r in 1:N, q in rowptr[r]:(rowptr[r + 1] - 1)
        c = J[byrow[q]]
        mark[c] == r && continue
        mark[c] = r
        colptr[c + 1] += 1
    end
    colptr[1] = 1
    for c in 1:N
        colptr[c + 1] += colptr[c]
    end
    rowval = Vector{Int}(undef, colptr[N + 1] - 1)
    slot, first = Vector{Int}(undef, T), falses(T)
    fill!(mark, 0)
    last, fill_at = zeros(Int, N), colptr[1:N]
    @inbounds for r in 1:N, q in rowptr[r]:(rowptr[r + 1] - 1)
        k = byrow[q]
        c = J[k]
        if mark[c] != r
            mark[c] = r
            position = fill_at[c]
            fill_at[c] += 1
            rowval[position] = r
            last[c] = position
            first[k] = true
        end
        slot[k] = last[c]
    end
    return colptr, rowval, slot, first
end

# Sparse matrix of triplets on their `_hb_csc_slots` pattern.
function _hb_sparse_slots(t::_HBTripletSink, N::Int)
    colptr, rowval, slot, first = _hb_csc_slots(t.I, t.J, N)
    values = zeros(length(rowval))
    @inbounds for k in eachindex(slot)
        p = slot[k]
        values[p] = first[k] ? t.V[k] : values[p] + t.V[k]
    end
    return SparseMatrixCSC{Float64,Int}(N, N, colptr, rowval, values), slot, first
end

"""
    _hb_assemble!(engine) -> SparseMatrixCSC

Sparse real-coordinate HB Jacobian at the last Jacobian evaluation, in an
engine-owned matrix that the next assembly overwrites. The CSC pattern and the
entry-to-slot map are built once per structure version (they depend only on
the sticky harmonic-coupled entry set); later assemblies fill the nonzeros in
place, bitwise identical to `sparse(I, J, V)` of the same entries. Repeated
calls at one Jacobian evaluation return the matrix without reassembly.
"""
function _hb_assemble!(e::_HBEngine)
    e.jacobian_ready || throw(ArgumentError("HB assembly requires a Jacobian evaluation"))
    current = e.jac_version == e.structure_version
    current && e.jac_evaluation == e.jacobian_evaluations && return e.jac
    inputs = _hb_jacobian_inputs(e)
    if current
        sink = _hb_assemble_into!(_HBSlotSink(nonzeros(e.jac), e.jac_slot, e.jac_first, 0),
            inputs, e.conv_f, e.conv_q, e.conv_plan)
        sink.k == length(e.jac_slot) || error("HB Jacobian entry count changed within a structure version")
    else
        triplets = _hb_assemble_triplets(inputs, e.conv_f, e.conv_q, e.conv_plan)
        e.jac, e.jac_slot, e.jac_first = _hb_sparse_slots(triplets, e.n * e.d)
        e.jac_version = e.structure_version
    end
    e.jac_evaluation = e.jacobian_evaluations
    return e.jac
end

"""
    _hb_assemble(engine) -> SparseMatrixCSC

Owned copy of the sparse real-coordinate HB Jacobian at the last Jacobian
evaluation (see `_hb_assemble!`).
"""
_hb_assemble(e::_HBEngine) = copy(_hb_assemble!(e))

# Snapshot only assembly inputs: no evaluator, mutable workspace or circuit
# state is retained by an unmaterialized result Jacobian.
function _hb_jacobian_snapshot(e::_HBEngine)
    e.jacobian_ready || throw(ArgumentError("HB snapshot requires a Jacobian evaluation"))
    return (; n=e.n, m=e.m, d=e.d, ns=e.ns, dims=copy(e.dims),
        mixing=map(copy, e.mixing), omega=copy(e.omega), varying=copy(e.varying),
        pattern=copy(e.pattern), column=copy(e.column), DQ=copy(e.DQ), DF=copy(e.DF),
        conv_f=similar(e.conv_f), conv_q=similar(e.conv_q), conv_plan=e.conv_plan,
        terms=deepcopy(e.terms))
end

function _hb_assemble_snapshot(s)
    dims, mixing, m = s.dims, s.mixing, s.m
    inputs = _HBJacobianInputs(s.n, m, s.ns, dims, s.pattern.rowval, s.column, s.varying,
        s.DQ, s.DF, s.omega, [_hb_grid_index(mv, dims, false) for mv in mixing],
        [_hb_grid_index(mixing[a] - mixing[b], dims, false) for a in 1:m, b in 1:m],
        [_hb_grid_index(mixing[a] + mixing[b], dims, false) for a in 1:m, b in 1:m], s.terms)
    triplets = _hb_assemble_triplets(inputs, s.conv_f, s.conv_q, s.conv_plan)
    return first(_hb_sparse_slots(triplets, s.n * s.d))
end
