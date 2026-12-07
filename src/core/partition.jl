# Opt-in partitioned (latency-aware) factorization for `LinearSolveCache`
# (TODO/15 §1). Included from `linsolve.jl` before `LinearSolveCache` is defined;
# the partition object is parametric in the inner cache type `C`.
#
# The partition is computed on the *value pattern*: stored entries that have
# been nonzero in at least one factorization since the sparse pattern was set.
# Fixed superset patterns store explicit zeros (gmin slots, charge slots at
# α = 0, unused device footprints); structural BTF on the stored pattern can
# isolate such a zero as a 1×1 diagonal block and declare a nonsingular matrix
# singular, which is why KLU's own BTF is disabled. Here a maximum transversal is
# computed on entries that actually carry values, and the partition is rebuilt
# (`partition_updates`) as soon as a stored zero that was outside the allowed
# block structure becomes nonzero.

export with_linear_solve_options, partition_statistics

const _PART_METHODS = (:none, :btf, :domains, :auto)
const _PART_MIN_N = 16
# Relative residual (equilibrated system) above which a partitioned solve is
# refined; a second failure re-factors stale blocks / falls back to monolithic.
const _PART_RESIDUAL = 1e-12
const _PART_MAX_REFINE = 2

mutable struct _LSPartition{T,C}
    method::Symbol
    active::Symbol
    domain_size::Int
    latency_tol::Float64
    n::Int
    nnz::Int
    seen::Vector{Bool}
    setup::Bool
    cooldown::Int
    backoff::Int
    prev::Vector{T}
    stale::Bool
    verified::Bool
    rowsum::Float64
    owner::Vector{Int}
    # transversal: row i ↔ column match[i]
    match::Vector{Int}
    colmatch::Vector{Int}
    # blocks (BTF diagonal blocks or BBD domains), row/column index lists
    brows::Vector{Vector{Int}}
    bcols::Vector{Vector{Int}}
    block_of_row::Vector{Int}
    block_of_col::Vector{Int}
    inner::Vector{C}
    mats::Vector{SparseMatrixCSC{T,Int}}
    src::Vector{Vector{Int}}
    own::Vector{Vector{Int}}
    dirty::Vector{Bool}
    pivots::Vector{T}
    diagpos::Vector{Int}
    rhs::Vector{Vector{T}}
    zero::Vector{Bool}
    # BTF off-diagonal entries (row in block k, column in an earlier block)
    offptr::Vector{Int}
    offpos::Vector{Int}
    offrow::Vector{Int}
    offcol::Vector{Int}
    # BBD border (Schur complement)
    border_rows::Vector{Int}
    border_cols::Vector{Int}
    bk::Vector{Vector{Int}}
    dbpos::Vector{Vector{Int}}
    dbrow::Vector{Vector{Int}}
    dbcol::Vector{Vector{Int}}
    bdpos::Vector{Vector{Int}}
    bdrow::Vector{Vector{Int}}
    bdcol::Vector{Vector{Int}}
    Z::Vector{Matrix{T}}
    Sk::Vector{Matrix{T}}
    smap::Vector{Matrix{Int}}
    S::SparseMatrixCSC{T,Int}
    scache::C
    sspos::Vector{Int}
    ssdst::Vector{Int}
    sown::Vector{Int}
    sdirty::Bool
    g::Vector{T}
    # workspace
    wb::Vector{T}
    wr::Vector{T}
    wd::Vector{T}
    # statistics
    block_factorizations::Int
    blocks_skipped::Int
    updates::Int
    fallbacks::Int
    refinements::Int
    solves_skipped::Int
end

function _LSPartition{T,C}(method::Symbol, domain_size::Int, latency_tol::Float64, scache::C) where {T,C}
    E = Vector{Int}[]
    return _LSPartition{T,C}(method, :none, domain_size, latency_tol, -1, -1, Bool[], true, 0, 0,
        T[], false, false, 0.0, Int[], Int[], Int[], Vector{Int}[], Vector{Int}[], Int[], Int[], C[],
        SparseMatrixCSC{T,Int}[], Vector{Int}[], Vector{Int}[], Bool[], T[], Int[], Vector{T}[],
        Bool[], Int[], Int[], Int[], Int[], Int[], Int[], Vector{Int}[], copy(E), copy(E),
        copy(E), copy(E), copy(E), copy(E), Matrix{T}[], Matrix{T}[], Matrix{Int}[],
        spzeros(T, 0, 0), scache, Int[], Int[], Int[], false, T[], T[], T[], T[], 0, 0, 0, 0, 0, 0)
end

function _part_method(partition)
    partition === false && return :none
    partition === true && return :auto
    partition isa Symbol && partition in _PART_METHODS && return partition
    throw(ArgumentError("partition must be false, true, or one of $(join(_PART_METHODS, ", "))"))
end

const _LS_OPTION_KEY = :__CircuitDynamics_linear_solve_options__

"""
    with_linear_solve_options(f; partition=..., domain_size=..., latency_tol=...)

Run `f()` with new defaults for the keyword options of every `LinearSolveCache`
constructed in the current task (dynamic scope, task-local; nested calls
override). This lets callers opt into partitioned solves for analyses that
build their caches internally (nonlinear DC/TD, HB) without new keywords on
those entry points. Explicit keywords of `LinearSolveCache` take precedence.
"""
function with_linear_solve_options(f; kwargs...)
    allowed = (:partition, :domain_size, :latency_tol)
    for k in keys(kwargs)
        k in allowed || throw(ArgumentError("unknown linear solve option $k; allowed: $(join(allowed, ", "))"))
    end
    haskey(kwargs, :partition) && _part_method(kwargs[:partition])
    previous = _ls_default_options()
    merged = merge(previous, values(kwargs))
    return task_local_storage(f, _LS_OPTION_KEY, merged)
end

function _ls_default_options()
    task = current_task()
    task.storage === nothing && return NamedTuple()
    return get(task_local_storage(), _LS_OPTION_KEY, NamedTuple())::NamedTuple
end
_ls_default(key::Symbol, default) = get(_ls_default_options(), key, default)

# ---------------------------------------------------------------------------
# Graph algorithms on the value pattern

# Row-wise adjacency (CSR) of the entries with seen[p] (excluding nothing else).
function _part_csr(n, colptr, rowval, seen)
    cnt = zeros(Int, n + 1)
    @inbounds for j in 1:n, p in colptr[j]:colptr[j+1]-1
        seen[p] && (cnt[rowval[p]+1] += 1)
    end
    cnt[1] = 1
    for i in 1:n
        cnt[i+1] += cnt[i]
    end
    cols = zeros(Int, cnt[end] - 1)
    next = copy(cnt)
    @inbounds for j in 1:n, p in colptr[j]:colptr[j+1]-1
        seen[p] || continue
        i = rowval[p]
        cols[next[i]] = j
        next[i] += 1
    end
    return cnt, cols
end

# Maximum transversal (MC21-style DFS augmenting paths, iterative). Returns
# `rowmatch` (row → column) or `nothing` when the pattern is structurally singular.
function _part_matching(n, rptr, rcol)
    rowmatch = zeros(Int, n)
    colmatch = zeros(Int, n)
    for i in 1:n, k in rptr[i]:rptr[i+1]-1
        if rcol[k] == i && colmatch[i] == 0
            rowmatch[i] = i; colmatch[i] = i
            break
        end
    end
    for i in 1:n
        rowmatch[i] == 0 || continue
        for k in rptr[i]:rptr[i+1]-1
            c = rcol[k]
            if colmatch[c] == 0
                rowmatch[i] = c; colmatch[c] = i
                break
            end
        end
    end
    visited = zeros(Int, n)
    stackrow = zeros(Int, n); stackptr = zeros(Int, n); stackcol = zeros(Int, n)
    for start in 1:n
        rowmatch[start] == 0 || continue
        depth = 1
        stackrow[1] = start; stackptr[1] = rptr[start]
        found = false
        while depth > 0
            r = stackrow[depth]
            k = stackptr[depth]
            if k >= rptr[r+1]
                depth -= 1
                continue
            end
            stackptr[depth] = k + 1
            c = rcol[k]
            visited[c] == start && continue
            visited[c] = start
            stackcol[depth] = c
            if colmatch[c] == 0
                found = true
                break
            end
            depth += 1
            r2 = colmatch[c]
            stackrow[depth] = r2; stackptr[depth] = rptr[r2]
        end
        found || return nothing
        for d in depth:-1:1
            r, c = stackrow[d], stackcol[d]
            rowmatch[r] = c; colmatch[c] = r
        end
    end
    return rowmatch
end

# Tarjan SCC (iterative) on rows: edge i → colmatch[c] for every value entry
# (i, c) with c ≠ match[i]. Components are emitted sinks first, which is the
# forward solve order of the block lower-triangular permuted system.
function _part_scc(n, rptr, rcol, colmatch)
    index = zeros(Int, n); low = zeros(Int, n); onstack = falses(n)
    stack = Int[]; comp = zeros(Int, n)
    callv = zeros(Int, n); callk = zeros(Int, n)
    counter, ncomp = 0, 0
    for root in 1:n
        index[root] == 0 || continue
        depth = 1
        callv[1] = root; callk[1] = rptr[root]
        counter += 1; index[root] = counter; low[root] = counter
        push!(stack, root); onstack[root] = true
        while depth > 0
            v = callv[depth]
            k = callk[depth]
            if k < rptr[v+1]
                callk[depth] = k + 1
                w = colmatch[rcol[k]]
                w == v && continue
                if index[w] == 0
                    counter += 1; index[w] = counter; low[w] = counter
                    push!(stack, w); onstack[w] = true
                    depth += 1
                    callv[depth] = w; callk[depth] = rptr[w]
                elseif onstack[w]
                    low[v] = min(low[v], index[w])
                end
            else
                if low[v] == index[v]
                    ncomp += 1
                    while true
                        w = pop!(stack)
                        onstack[w] = false
                        comp[w] = ncomp
                        w == v && break
                    end
                end
                depth -= 1
                depth > 0 && (low[callv[depth]] = min(low[callv[depth]], low[v]))
            end
        end
    end
    return comp, ncomp
end

# Symmetrized undirected adjacency over rows (vertex i ↔ column match[i]).
function _part_undirected(n, rptr, rcol, colmatch)
    I, J = Int[], Int[]
    for i in 1:n, k in rptr[i]:rptr[i+1]-1
        j = colmatch[rcol[k]]
        j == i && continue
        push!(I, i); push!(J, j); push!(I, j); push!(J, i)
    end
    G = sparse(I, J, trues(length(I)), n, n)
    return SparseArrays.getcolptr(G), rowvals(G)
end

# BFS from `start` inside the vertex set `id` (setid[v] == id). `order` holds the
# vertices in BFS order; level l is `order[levels[l]:levels[l+1]-1]`.
function _part_bfs!(order, levels, start, aptr, aadj, setid, id, mark, stamp)
    empty!(order); empty!(levels)
    push!(order, start); mark[start] = stamp
    head = 1
    while head <= length(order)
        push!(levels, head)
        stop = length(order)
        for q in head:stop
            v = order[q]
            for k in aptr[v]:aptr[v+1]-1
                w = aadj[k]
                (setid[w] == id && mark[w] != stamp) || continue
                mark[w] = stamp
                push!(order, w)
            end
        end
        head = stop + 1
    end
    push!(levels, length(order) + 1)
    return order, levels
end

# Nested BFS-level bisection: leaves of at most `domain_size` vertices
# (connected components are split first), separator levels collected as border.
function _part_domains(n, aptr, aadj, domain_size)
    setid = fill(1, n)
    mark = zeros(Int, n)
    stamp = Ref(0)
    nextid = Ref(1)
    pending = Tuple{Int,Vector{Int}}[]
    domains = Vector{Int}[]
    order, levels = Int[], Int[]
    function push_components!(vertices, id)
        for v in vertices
            setid[v] == id || continue
            stamp[] += 1
            _part_bfs!(order, levels, v, aptr, aadj, setid, id, mark, stamp[])
            nextid[] += 1
            comp = copy(order)
            for w in comp
                setid[w] = nextid[]
            end
            push!(pending, (nextid[], comp))
        end
    end
    push_components!(1:n, 1)
    while !isempty(pending)
        id, S = pop!(pending)
        if length(S) <= domain_size
            push!(domains, S)
            continue
        end
        stamp[] += 1
        _part_bfs!(order, levels, S[1], aptr, aadj, setid, id, mark, stamp[])
        start = order[end]
        stamp[] += 1
        _part_bfs!(order, levels, start, aptr, aadj, setid, id, mark, stamp[])
        h = length(levels) - 1
        if h < 3
            push!(domains, S)           # cannot separate (dense / short graph)
            continue
        end
        total = length(order)
        best, bestsize = 0, typemax(Int)
        for l in 2:h-1
            before = levels[l] - 1
            size_l = levels[l+1] - levels[l]
            0.3total <= before + size_l / 2 <= 0.7total || continue
            size_l < bestsize && ((best, bestsize) = (l, size_l))
        end
        if best == 0
            for l in 2:h-1
                best = l
                levels[l+1] - 1 >= total / 2 && break
            end
        end
        sep = order[levels[best]:levels[best+1]-1]
        left = order[1:levels[best]-1]
        right = order[levels[best+1]:end]
        for v in sep
            setid[v] = -1
        end
        for side in (left, right)
            nextid[] += 1
            tmp = nextid[]
            for v in side
                setid[v] = tmp
            end
            push_components!(side, tmp)
        end
    end
    border = findall(==(-1), setid)
    return domains, border
end

# ---------------------------------------------------------------------------
# Setup (symbolic) of the chosen partition

function _part_reset!(p::_LSPartition{T}, n, nz) where {T}
    p.n, p.nnz = n, nz
    p.seen = fill(false, nz)
    p.prev = zeros(T, nz)
    p.setup = true
    p.active = :none
    p.cooldown = 0
    p.backoff = 0
    p.stale = false
    return p
end

function _part_inner(p::_LSPartition{T,C}, k) where {T,C}
    return C(; context="partition block $k", partition=false)
end

function _part_block_matrix(T, rows, cols, colptr, rowval, rowloc, colloc, n)
    I, J, P = Int[], Int[], Int[]
    for (lj, j) in enumerate(cols), p in colptr[j]:colptr[j+1]-1
        li = rowloc[rowval[p]]
        li == 0 && continue
        push!(I, li); push!(J, lj); push!(P, p)
    end
    m = length(rows)
    M = sparse(I, J, collect(1:length(I)), m, m)
    # map each stored block entry to its source position
    src = zeros(Int, nnz(M))
    order = nonzeros(M)
    for k in eachindex(order)
        src[k] = P[order[k]]
    end
    return SparseMatrixCSC{T,Int}(m, m, copy(SparseArrays.getcolptr(M)), copy(rowvals(M)), zeros(T, nnz(M))), src
end

function _part_setup!(p::_LSPartition{T,C}, st, n) where {T,C}
    p.setup = false
    p.active = :none
    colptr, rowval = st.colptr, st.rowval
    rptr, rcol = _part_csr(n, colptr, rowval, p.seen)
    match = _part_matching(n, rptr, rcol)
    match === nothing && return p
    colmatch = zeros(Int, n)
    for i in 1:n
        colmatch[match[i]] = i
    end
    p.match, p.colmatch = match, colmatch
    method = p.method
    comp, ncomp = _part_scc(n, rptr, rcol, colmatch)
    if method == :btf || method == :auto
        sizes = zeros(Int, ncomp)
        for k in comp
            sizes[k] += 1
        end
        largest = maximum(sizes)
        if ncomp >= 2 && (method == :btf || largest <= n ÷ 2)
            _part_setup_btf!(p, st, n, comp, ncomp)
            return p
        end
        method == :btf && return p
    end
    n >= 2p.domain_size || return p
    aptr, aadj = _part_undirected(n, rptr, rcol, colmatch)
    domains, border = _part_domains(n, aptr, aadj, p.domain_size)
    length(domains) >= 2 || return p
    _part_setup_bbd!(p, st, n, domains, border)
    return p
end

function _part_common!(p::_LSPartition{T,C}, st, n, blocks) where {T,C}
    nb = length(blocks)
    p.brows = blocks
    p.bcols = [p.match[r] for r in blocks]
    p.block_of_row = zeros(Int, n); p.block_of_col = zeros(Int, n)
    for k in 1:nb
        p.block_of_row[p.brows[k]] .= k
        p.block_of_col[p.bcols[k]] .= k
    end
    p.inner = C[]
    p.mats = SparseMatrixCSC{T,Int}[]
    p.src = Vector{Int}[]
    p.pivots = zeros(T, nb)
    p.diagpos = zeros(Int, nb)
    rowloc, colloc = zeros(Int, n), zeros(Int, n)
    for k in 1:nb
        rows, cols = p.brows[k], p.bcols[k]
        rowloc[rows] .= 1:length(rows)
        colloc[cols] .= 1:length(cols)
        M, src = _part_block_matrix(T, rows, cols, st.colptr, st.rowval, rowloc, colloc, n)
        # local row index must be relative to rows (rowloc), column to cols
        push!(p.mats, M); push!(p.src, src)
        push!(p.inner, _part_inner(p, k))
        if length(rows) == 1
            j = cols[1]
            for q in st.colptr[j]:st.colptr[j+1]-1
                st.rowval[q] == rows[1] && (p.diagpos[k] = q)
            end
        end
        rowloc[rows] .= 0
        colloc[cols] .= 0
    end
    p.dirty = fill(true, nb)
    p.zero = fill(false, nb)
    p.rhs = [zeros(T, length(r)) for r in blocks]
    p.wb, p.wr, p.wd = zeros(T, n), zeros(T, n), zeros(T, n)
    p.stale = false
    p.verified = false
    # Rows are equilibrated to unit maximum, so their absolute sums are bounded
    # by the stored entries per row (residual-test scale, no per-factorization pass).
    counts = zeros(Int, n)
    for q in eachindex(st.rowval)
        counts[st.rowval[q]] += 1
    end
    p.rowsum = Float64(maximum(counts; init=1))
    return p
end

function _part_setup_btf!(p::_LSPartition{T}, st, n, comp, ncomp) where {T}
    blocks = [Int[] for _ in 1:ncomp]
    for i in 1:n
        push!(blocks[comp[i]], i)
    end
    _part_common!(p, st, n, blocks)
    colptr, rowval = st.colptr, st.rowval
    own = [Int[] for _ in 1:ncomp]
    offs = [Tuple{Int,Int,Int}[] for _ in 1:ncomp]
    p.owner = zeros(Int, length(rowval))
    for j in 1:n, q in colptr[j]:colptr[j+1]-1
        i = rowval[q]
        kr, kc = p.block_of_row[i], p.block_of_col[j]
        if kr == kc
            push!(own[kr], q)
            p.owner[q] = kr
        elseif kc < kr
            lr = findfirst(==(i), p.brows[kr])
            push!(offs[kr], (q, lr, j))
        end
        # kc > kr: must stay zero (checked through `seen`)
    end
    p.own = own
    p.offptr = ones(Int, ncomp + 1)
    p.offpos, p.offrow, p.offcol = Int[], Int[], Int[]
    for k in 1:ncomp
        for (q, lr, j) in offs[k]
            push!(p.offpos, q); push!(p.offrow, lr); push!(p.offcol, j)
        end
        p.offptr[k+1] = length(p.offpos) + 1
    end
    p.active = :btf
    return p
end

function _part_setup_bbd!(p::_LSPartition{T,C}, st, n, domains, border) where {T,C}
    blocks = domains
    _part_common!(p, st, n, blocks)
    nb = length(blocks)
    colptr, rowval = st.colptr, st.rowval
    p.border_rows = border
    p.border_cols = p.match[border]
    nbord = length(border)
    bglob = zeros(Int, n)                       # border row/vertex -> border index
    bglob[border] .= 1:nbord
    bcolglob = zeros(Int, n)
    bcolglob[p.border_cols] .= 1:nbord
    loc = zeros(Int, n)
    for k in 1:nb
        loc[p.brows[k]] .= 1:length(p.brows[k])
    end
    own = [Int[] for _ in 1:nb]
    db = [Tuple{Int,Int,Int}[] for _ in 1:nb]   # (pos, local row, border index)
    bd = [Tuple{Int,Int,Int}[] for _ in 1:nb]   # (pos, border index, local col)
    ss = Tuple{Int,Int,Int}[]                   # (pos, border row, border col)
    p.owner = zeros(Int, length(rowval))
    for j in 1:n, q in colptr[j]:colptr[j+1]-1
        i = rowval[q]
        kr, kc = p.block_of_row[i], p.block_of_col[j]
        if kr != 0 && kc == kr
            push!(own[kr], q); p.owner[q] = kr
        elseif kr != 0 && kc == 0
            push!(db[kr], (q, loc[i], bcolglob[j])); push!(own[kr], q); p.owner[q] = kr
        elseif kr == 0 && kc != 0
            push!(bd[kc], (q, bglob[i], loc[p.colmatch[j]])); push!(own[kc], q); p.owner[q] = kc
        elseif kr == 0 && kc == 0
            push!(ss, (q, bglob[i], bcolglob[j])); p.owner[q] = -1
        end
        # kr != kc, both domains: must stay zero (checked through `seen`)
    end
    p.own = own
    p.bk = Vector{Int}[]
    p.dbpos, p.dbrow, p.dbcol = Vector{Int}[], Vector{Int}[], Vector{Int}[]
    p.bdpos, p.bdrow, p.bdcol = Vector{Int}[], Vector{Int}[], Vector{Int}[]
    SI, SJ = Int[], Int[]
    for (q, a, b) in ss
        push!(SI, a); push!(SJ, b)
    end
    append!(SI, 1:nbord); append!(SJ, 1:nbord)
    for k in 1:nb
        B = sort!(unique!(vcat([t[3] for t in db[k]], [t[2] for t in bd[k]])))
        bl = Dict(b => a for (a, b) in enumerate(B))
        push!(p.bk, B)
        push!(p.dbpos, [t[1] for t in db[k]]); push!(p.dbrow, [t[2] for t in db[k]])
        push!(p.dbcol, [bl[t[3]] for t in db[k]])
        push!(p.bdpos, [t[1] for t in bd[k]]); push!(p.bdrow, [bl[t[2]] for t in bd[k]])
        push!(p.bdcol, [t[3] for t in bd[k]])
        for a in B, b in B
            push!(SI, a); push!(SJ, b)
        end
    end
    S = sparse(SI, SJ, zeros(T, length(SI)), nbord, nbord)
    p.S = S
    nzidx(i, j) = begin
        r = nzrange(S, j)
        r[searchsortedfirst(view(rowvals(S), r), i)]
    end
    p.sspos = [t[1] for t in ss]
    p.ssdst = [nzidx(t[2], t[3]) for t in ss]
    p.sown = copy(p.sspos)
    p.smap = [[nzidx(a, b) for a in B, b in B] for B in p.bk]
    p.Z = [zeros(T, length(p.brows[k]), length(p.bk[k])) for k in 1:nb]
    p.Sk = [zeros(T, length(B), length(B)) for B in p.bk]
    p.scache = C(; context="partition border (Schur complement)", partition=false)
    p.sdirty = true
    p.g = zeros(T, nbord)
    p.active = :domains
    return p
end

# An entry (i, j) that became nonzero breaks the partition when it couples two
# blocks the wrong way (BTF: later column block) or two distinct domains (BBD).
@inline function _part_violates(p::_LSPartition, i::Int, j::Int)
    kr, kc = p.block_of_row[i], p.block_of_col[j]
    p.active == :btf && return kc > kr
    return kr != 0 && kc != 0 && kr != kc
end

# ---------------------------------------------------------------------------
# Numeric factorization (partial refactorization of changed blocks)

@inline _part_changed(a, b, tol) = tol == 0 ? a != b : abs(a - b) > tol

function _part_block_refactor!(p::_LSPartition{T}, k, vals) where {T}
    rows = p.brows[k]
    if p.active == :btf && length(rows) == 1
        p.diagpos[k] == 0 && return false
        v = vals[p.diagpos[k]]
        (iszero(v) || !isfinite(v)) && return false
        p.pivots[k] = v
    else
        M, src = p.mats[k], p.src[k]
        nz = nonzeros(M)
        @inbounds for e in eachindex(src)
            nz[e] = vals[src[e]]
        end
        try
            factorize!(p.inner[k], M)
        catch e
            e isa CircuitSolveError || rethrow()
            return false
        end
    end
    if p.active == :domains
        # Z_k = A_kk⁻¹ A_{D,B_k} and its Schur contribution S_k = A_{B_k,D} Z_k
        Z, r = p.Z[k], p.rhs[k]
        fill!(Z, zero(T))
        dbpos, dbrow, dbcol = p.dbpos[k], p.dbrow[k], p.dbcol[k]
        @inbounds for e in eachindex(dbpos)
            Z[dbrow[e], dbcol[e]] = vals[dbpos[e]]
        end
        @inbounds for b in axes(Z, 2)
            for l in axes(Z, 1)
                r[l] = Z[l, b]
            end
            solve!(r, p.inner[k], r)
            for l in axes(Z, 1)
                Z[l, b] = r[l]
            end
        end
        Sk = p.Sk[k]
        fill!(Sk, zero(T))
        bdpos, bdrow, bdcol = p.bdpos[k], p.bdrow[k], p.bdcol[k]
        @inbounds for e in eachindex(bdpos)
            a, lc, v = bdrow[e], bdcol[e], vals[bdpos[e]]
            for b in axes(Sk, 2)
                Sk[a, b] += v * Z[lc, b]
            end
        end
        p.sdirty = true
    end
    own, prev = p.own[k], p.prev
    @inbounds for q in own
        prev[q] = vals[q]
    end
    p.block_factorizations += 1
    return true
end

# One pass over the stored entries: record newly nonzero positions (value
# pattern), detect entries that break the partition, and mark blocks whose
# owned equilibrated values changed (beyond `latency_tol`) as dirty.
function _part_scan!(p::_LSPartition, vals, colptr, rowval, n)
    seen, prev, owner, tol = p.seen, p.prev, p.owner, p.latency_tol
    active = p.active != :none
    grew, invalid, stale = false, false, false
    @inbounds for j in 1:n, q in colptr[j]:colptr[j+1]-1
        v = vals[q]
        if !seen[q] && !iszero(v)
            seen[q] = true
            grew = true
            active && _part_violates(p, rowval[q], j) && (invalid = true)
        end
        active || continue
        o = owner[q]
        o == 0 && continue
        a = prev[q]
        v == a && continue
        if _part_changed(v, a, tol)
            o > 0 ? (p.dirty[o] = true) : (p.sdirty = true)
        else
            stale = true
        end
    end
    p.stale = stale
    return grew, invalid
end

function _part_numeric!(cache, p::_LSPartition{T}, st) where {T}
    vals = nonzeros(st.scaled)
    prev = p.prev
    nb = length(p.brows)
    skipped = 0
    for k in 1:nb
        if p.dirty[k]
            _part_block_refactor!(p, k, vals) || return false
            p.dirty[k] = false
        else
            skipped += 1
        end
    end
    p.blocks_skipped += skipped
    if p.active == :domains && !isempty(p.border_rows)
        if p.sdirty
            Sv = nonzeros(p.S)
            fill!(Sv, zero(T))
            @inbounds for e in eachindex(p.sspos)
                Sv[p.ssdst[e]] += vals[p.sspos[e]]
            end
            @inbounds for k in 1:nb
                Sk, map = p.Sk[k], p.smap[k]
                for e in eachindex(Sk)
                    Sv[map[e]] -= Sk[e]
                end
            end
            try
                factorize!(p.scache, p.S)
            catch e
                e isa CircuitSolveError || rethrow()
                return false
            end
            @inbounds for q in p.sown
                prev[q] = vals[q]
            end
            p.sdirty = false
            p.block_factorizations += 1
        end
    end
    p.verified = false
    # Pivot ratio: the smallest block ratio (1×1 BTF blocks count as 1).
    ratio = 1.0
    for k in 1:nb
        (p.active == :btf && length(p.brows[k]) == 1) && continue
        ratio = min(ratio, p.inner[k].pivot_ratio)
    end
    p.active == :domains && !isempty(p.border_rows) && (ratio = min(ratio, p.scache.pivot_ratio))
    cache.pivot_ratio = ratio
    return true
end

"""
Try a partitioned factorization of `A` (pattern and scaling handled here).
Returns `false` when the monolithic path must factor instead (no partition,
cooldown after a failed attempt, or a singular/deficient block).
"""
function _part_factor!(cache, p::_LSPartition{T}, st, A::SparseMatrixCSC{T,Int}, n) where {T}
    colptr, rowval = SparseArrays.getcolptr(A), rowvals(A)
    if !(st.mode in (2, 3) && !st.from_dense && st.n == n && p.n == n &&
            st.colptr == colptr && st.rowval == rowval)
        _ls_set_pattern!(st, A, n)
        st.from_dense = false
        st.klu = nothing
        st.mode = 0
        _part_reset!(p, n, length(rowval))
    end
    _ls_scale!(st.scaled, A, cache.rows, cache.columns)
    grew, invalid = _part_scan!(p, nonzeros(st.scaled), colptr, rowval, n)
    if p.setup || invalid || (grew && p.active == :none)
        p.setup || (p.updates += 1)
        _part_setup!(p, st, n)
        p.cooldown = 0
    end
    p.active == :none && return false
    if p.cooldown > 0
        p.cooldown -= 1
        return false
    end
    if !_part_numeric!(cache, p, st)
        p.fallbacks += 1
        p.backoff = p.backoff == 0 ? 4 : min(2p.backoff, 1024)
        p.cooldown = p.backoff
        return false
    end
    p.backoff = 0
    st.mode, st.n = 3, n
    return true
end

# ---------------------------------------------------------------------------
# Solves (equilibrated system, x on entry: scaled right-hand side by rows)

@inline function _part_allzero(v)
    @inbounds for a in v
        iszero(a) || return false
    end
    return true
end

# x (by columns) ← Ã⁻¹ b (by rows); `b` and `x` must not alias.
function _part_apply!(p::_LSPartition{T}, vals, x, b) where {T}
    if p.active == :btf
        offptr, offpos, offrow, offcol = p.offptr, p.offpos, p.offrow, p.offcol
        @inbounds for k in eachindex(p.brows)
            rows, cols = p.brows[k], p.bcols[k]
            if length(rows) == 1
                s = b[rows[1]]
                for e in offptr[k]:offptr[k+1]-1
                    s -= vals[offpos[e]] * x[offcol[e]]
                end
                x[cols[1]] = s / p.pivots[k]
            else
                r = p.rhs[k]
                for l in eachindex(rows)
                    r[l] = b[rows[l]]
                end
                for e in offptr[k]:offptr[k+1]-1
                    r[offrow[e]] -= vals[offpos[e]] * x[offcol[e]]
                end
                if _part_allzero(r)
                    p.solves_skipped += 1
                else
                    solve!(r, p.inner[k], r)
                end
                for l in eachindex(cols)
                    x[cols[l]] = r[l]
                end
            end
        end
        return x
    end
    g = p.g
    @inbounds for l in eachindex(p.border_rows)
        g[l] = b[p.border_rows[l]]
    end
    @inbounds for k in eachindex(p.brows)
        rows, cols, r = p.brows[k], p.bcols[k], p.rhs[k]
        for l in eachindex(rows)
            r[l] = b[rows[l]]
        end
        if _part_allzero(r)
            p.zero[k] = true
            p.solves_skipped += 1
        else
            p.zero[k] = false
            solve!(r, p.inner[k], r)
            B = p.bk[k]
            bdpos, bdrow, bdcol = p.bdpos[k], p.bdrow[k], p.bdcol[k]
            for e in eachindex(bdpos)
                g[B[bdrow[e]]] -= vals[bdpos[e]] * r[bdcol[e]]
            end
        end
        for l in eachindex(cols)
            x[cols[l]] = r[l]
        end
    end
    if !isempty(g)
        solve!(g, p.scache, g)
        @inbounds for l in eachindex(p.border_cols)
            x[p.border_cols[l]] = g[l]
        end
    end
    @inbounds for k in eachindex(p.brows)
        B, Z, cols = p.bk[k], p.Z[k], p.bcols[k]
        isempty(B) && continue
        for b in eachindex(B)
            xb = g[B[b]]
            iszero(xb) && continue
            for l in eachindex(cols)
                x[cols[l]] -= Z[l, b] * xb
            end
        end
    end
    return x
end

# r = b - Ã x (rows); returns (‖r‖∞, threshold)
function _part_residual!(r, st, x, b, rowsum)
    copyto!(r, b)
    vals, rv, colptr = nonzeros(st.scaled), st.rowval, st.colptr
    @inbounds for j in 1:st.n
        xj = x[j]
        iszero(xj) && continue
        for q in colptr[j]:colptr[j+1]-1
            r[rv[q]] -= vals[q] * xj
        end
    end
    rn, bn, xn = 0.0, 0.0, 0.0
    @inbounds for i in eachindex(r)
        rn = max(rn, abs(r[i])); bn = max(bn, abs(b[i])); xn = max(xn, abs(x[i]))
    end
    return rn, _PART_RESIDUAL * (bn + rowsum * xn)
end

function _part_backsolve!(cache, st, p::_LSPartition{T}, x) where {T}
    b, r, d = p.wb, p.wr, p.wd
    copyto!(b, x)
    vals = nonzeros(st.scaled)
    _part_apply!(p, vals, x, b)
    # Exact block factors: the stability of the bordered (Schur) solve is a
    # property of the factorization, verified on its first solve. Stale
    # (latent) blocks are approximate and always refined.
    (p.stale || (p.active == :domains && !p.verified)) || return x
    for _ in 1:_PART_MAX_REFINE
        rn, tol = _part_residual!(r, st, x, b, p.rowsum)
        if rn <= tol
            p.stale || (p.verified = true)
            return x
        end
        _part_apply!(p, vals, d, r)
        @inbounds for i in eachindex(x)
            x[i] += d[i]
        end
        p.refinements += 1
    end
    rn, tol = _part_residual!(r, st, x, b, p.rowsum)
    rn <= tol && return x
    if p.stale
        # Stale (latent) blocks did not converge: refactor them exactly.
        p.latency_tol, saved = 0.0, p.latency_tol
        _part_scan!(p, vals, st.colptr, st.rowval, st.n)
        p.latency_tol = saved
        ok = _part_numeric!(cache, p, st)
        if ok
            _part_apply!(p, vals, x, b)
            rn, tol = _part_residual!(r, st, x, b, p.rowsum)
            rn <= tol && return x
        end
    end
    # Numerically unsuitable partition: monolithic KLU on the same values.
    p.fallbacks += 1
    p.backoff = p.backoff == 0 ? 4 : min(2p.backoff, 1024)
    p.cooldown = p.backoff
    _ls_klu_fresh!(cache, st, st.n, cache.context)
    copyto!(x, b)
    _ls_backsolve!(cache, st, x)
    return x
end

"""
    partition_statistics(cache::LinearSolveCache) -> NamedTuple

Counters of the opt-in partitioned factorization (`LinearSolveCache(;
partition=...)`): `method` (requested), `active` (`:none`, `:btf`, `:domains`
for the current pattern), `blocks`, `border` (Schur-complement size),
`block_factorizations`, `blocks_skipped` (unchanged blocks not refactored),
`partition_updates` (rebuilt after a stored zero became structurally
relevant), `fallbacks` (monolithic factorizations after a singular block or
an unstable solve), `refinements` and `solves_skipped` (zero right-hand-side
blocks).
"""
function partition_statistics(cache)
    p = cache.eltype === ComplexF64 ? cache.part_complex : cache.part_real
    p === nothing && return (; method=cache.partition, active=:none, blocks=0, border=0,
        block_factorizations=0, blocks_skipped=0, partition_updates=0, fallbacks=0,
        refinements=0, solves_skipped=0)
    return (; method=p.method, active=p.active, blocks=p.active == :none ? 0 : length(p.brows),
        border=p.active == :domains ? length(p.border_rows) : 0,
        block_factorizations=p.block_factorizations, blocks_skipped=p.blocks_skipped,
        partition_updates=p.updates, fallbacks=p.fallbacks, refinements=p.refinements,
        solves_skipped=p.solves_skipped)
end
