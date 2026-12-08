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
                   terms::AbstractVector=_HBLinearTerm[], threads=:auto)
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
    pre_pattern, pre_map, term_positions = _hb_union_pattern(pattern, term_list, n)
    pre_real = copy(pre_pattern)
    pre_complex = SparseMatrixCSC{ComplexF64,Int}(n, n, pre_pattern.colptr, pre_pattern.rowval,
        zeros(ComplexF64, nnz(pre_pattern)))
    caches = [LinearSolveCache(; context="HB preconditioner block $j") for j in 0:m]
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
    for _ in 2:min(nt, max(m, 1))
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
        nt, chunks, evs, protos, pre_slots)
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

# Real-coordinate triplets of every linear term (assembly and reference paths).
function _hb_terms_triplets!(I, J, V, terms, n, m)
    for t in terms
        _hb_term_products(t) do i, j, a, b, w
            y0 = t.Y[1][a, b]
            push!(I, i); push!(J, j); push!(V, w * real(y0))
            for c in 1:m
                y = w * t.Y[c + 1][a, b]
                ro, io = (2c - 1) * n, 2c * n
                push!(I, ro + i); push!(J, ro + j); push!(V, real(y))
                push!(I, ro + i); push!(J, io + j); push!(V, -imag(y))
                push!(I, io + i); push!(J, ro + j); push!(V, imag(y))
                push!(I, io + i); push!(J, io + j); push!(V, real(y))
            end
        end
    end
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
    _hb_assemble(engine) -> SparseMatrixCSC

Sparse real-coordinate HB Jacobian at the last Jacobian evaluation. Entries
whose device derivatives are time invariant contribute only their exact
block-diagonal (`G`, `jωC`) terms; time-varying entries carry the full
harmonic conversion blocks computed from the FFT of their sample series
(including the same aliasing as the collocation residual).
"""
function _hb_assemble(e::_HBEngine)
    e.jacobian_ready || throw(ArgumentError("HB assembly requires a Jacobian evaluation"))
    return _hb_assemble_snapshot(e)
end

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

function _hb_assemble_snapshot(e)
    n, m, d, ns, dims = e.n, e.m, e.d, e.ns, e.dims
    nz = length(e.varying)
    nv = count(e.varying)
    capacity = (nz - nv) * (d + 2m) + nv * d * d
    I, J, V = Vector{Int}(undef, 0), Vector{Int}(undef, 0), Vector{Float64}(undef, 0)
    sizehint!(I, capacity); sizehint!(J, capacity); sizehint!(V, capacity)
    rv = e.pattern.rowval
    position = [_hb_grid_index(mv, dims, false) for mv in e.mixing]
    difference = [_hb_grid_index(e.mixing[a] - e.mixing[b], dims, false) for a in 1:m, b in 1:m]
    summation = [_hb_grid_index(e.mixing[a] + e.mixing[b], dims, false) for a in 1:m, b in 1:m]
    scale = 1 / ns
    push3!(i, j, v) = (push!(I, i); push!(J, j); push!(V, v))
    @inbounds for p in 1:nz
        i, j = rv[p], e.column[p]
        if !e.varying[p]
            g, c = e.DF[p, 1], e.DQ[p, 1]
            for a in 1:d
                push3!((a - 1) * n + i, (a - 1) * n + j, g)
            end
            for a in 1:m
                re, im = 2a - 1, 2a
                push3!(re * n + i, im * n + j, -e.omega[a] * c)
                push3!(im * n + i, re * n + j, e.omega[a] * c)
            end
            continue
        end
        Gf, Gq = e.conv_f, e.conv_q
        for s in 1:ns
            Gf[s] = e.DF[p, s]; Gq[s] = e.DQ[p, s]
        end
        e.conv_plan * Gf
        e.conv_plan * Gq
        push3!(i, j, real(Gf[1]) * scale)
        for b in 1:m
            g = Gf[position[b]] * scale
            push3!(i, (2b - 1) * n + j, 2real(g))
            push3!(i, 2b * n + j, 2imag(g))
        end
        for a in 1:m
            ω = e.omega[a]
            ra, ia = (2a - 1) * n + i, 2a * n + i
            g, q = Gf[position[a]] * scale, Gq[position[a]] * scale
            push3!(ra, j, real(g) - ω * imag(q))
            push3!(ia, j, imag(g) + ω * real(q))
            for b in 1:m
                fd, fs = Gf[difference[a, b]] * scale, Gf[summation[a, b]] * scale
                qd, qs = Gq[difference[a, b]] * scale, Gq[summation[a, b]] * scale
                P, M, PQ, MQ = fd + fs, fd - fs, qd + qs, qd - qs
                rb, ib = (2b - 1) * n + j, 2b * n + j
                push3!(ra, rb, real(P) - ω * imag(PQ))
                push3!(ia, rb, imag(P) + ω * real(PQ))
                push3!(ra, ib, -imag(M) - ω * real(MQ))
                push3!(ia, ib, real(M) - ω * imag(MQ))
            end
        end
    end
    _hb_terms_triplets!(I, J, V, e.terms, n, m)
    return sparse(I, J, V, n * d, n * d)
end
