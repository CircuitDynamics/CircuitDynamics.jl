export NonlinearFrequencyResult

"""
Result of nonlinear small-signal `solve_ac`: the `circuit`, the DC
`operating_point` it was linearized about, the `frequency` grid, peak phasor
`state` (unknowns × frequencies) and the source phasors `sources`. Read with
`node_voltage` and `branch_current`.
"""
struct NonlinearFrequencyResult
    circuit::CompiledNonlinearCircuit
    operating_point::NonlinearOperatingPoint
    frequency::Frequency
    state::Matrix{ComplexF64}
    sources::Dict{String,Vector{ComplexF64}}
end

"""
    solve_ac(c::CompiledNonlinearCircuit, frequency; operating_point, sources=Dict(),
             linear_blocks=[])

Peak small-signal AC about a supplied, checked stationary DC operating point.
The circuit is linearized once at the operating point (`NonlinearEvaluator`);
every frequency then refactors `df + 2πif*dq` numerically over one fixed sparse
pattern with `LinearSolveCache` (no SVD). Frequencies are processed in fixed
chunks, threaded when Julia has several threads, with results identical to a
serial sweep.

`linear_blocks` embeds frequency-domain `LinearBlock`s: each adds
`A·Y(f)·Aᵀ` exactly at every analysis frequency, and its real `Y(0)` enters the
stationarity check of the operating point (compute it with
`solve_dc(c, linear_blocks)`, or pass `operating_point=:auto`, which also
works without blocks).
"""
function solve_ac(c::CompiledNonlinearCircuit,frequency::Frequency;
                  operating_point, sources=Dict(), linear_blocks=[])
    _nl_capability(c,:ac)
    blocks = _circuit_linear_blocks(c,linear_blocks)
    if operating_point === :auto
        operating_point = isempty(blocks) ? solve_dc(c) : solve_dc(c,blocks)
    end
    operating_point isa NonlinearOperatingPoint && operating_point.circuit === c ||
        throw(ArgumentError("supply this circuit's explicit nonlinear DC operating point"))
    op = operating_point
    _validate_nonlinear_vector(op.state, length(c.unknown_names), "MNA state")
    ev = NonlinearEvaluator(c)
    evaluate!(ev,op.state;jacobian=true)
    all(isfinite,ev.f) && all(isfinite,ev.q) && _all_finite(ev.dq) && _all_finite(ev.df) ||
        throw(DomainError(op.state,"assembled constitutive overflow"))
    df = ev.df isa SparseMatrixCSC ? ev.df : sparse(ev.df)
    dq = ev.dq isa SparseMatrixCSC ? ev.dq : sparse(ev.dq)
    _nl_ac_index_check(c,dq,length(op.state))
    static = ev.f
    if !isempty(blocks)
        dc_terms = _linear_block_terms(c,blocks,[0.0])
        static = static + _linear_block_dc_matrix(dc_terms,length(op.state))*op.state
    end
    norm((static-_nl_rhs(c,op.sources))./c.row_scales,Inf) <= op.tolerance ||
        throw(ArgumentError("operating point is no longer stationary"*
            (isempty(blocks) ? "" : " with these linear blocks (use solve_dc(c, linear_blocks))")))
    _nl_stationary_branch(c,op.state)
    elements = filter(e->e.kind in (:I,:V),c.netlist.elements)
    overrides = _transient_overrides(sources,[e.name for e in elements],"AC source")
    values = Dict(e.name=>fill(ComplexF64(get(overrides,e.name,e.ac)),length(frequency)) for e in elements)
    all(a->all(isfinite,a),Base.values(values)) || throw(ArgumentError("AC sources must be finite"))
    x = zeros(ComplexF64,length(op.state),length(frequency))
    terms = _source_terms(c.source_stamps,values)
    rhs!(b,k) = _source_rhs!(b,terms,k)
    singular(f) = "biased AC at $f Hz is singular or numerically rank deficient"
    nonfinite(f) = "biased AC at $f Hz produced nonfinite values"
    if isempty(blocks)
        _sparse_frequency_solve!(x,df,dq,frequency.hz,rhs!,"biased AC",singular,nonfinite)
    else
        block_terms = _linear_block_terms(c,blocks,frequency.hz)
        _nl_ac_blocks_solve!(x,df,dq,block_terms,frequency.hz,rhs!,singular,nonfinite)
    end
    return NonlinearFrequencyResult(c,op,frequency,x,values)
end

# `df + 2πif dq + Σ A Y(f) Aᵀ` per frequency on one union pattern (fixed chunks,
# one cache per chunk, results independent of the thread count).
function _nl_ac_blocks_solve!(state,df,dq,terms,hz,rhs!,singular,nonfinite)
    n = size(df,1)
    rows,columns = Int[],Int[]
    for M in (df,dq), j in 1:n, p in nzrange(M,j)
        push!(rows,rowvals(M)[p]); push!(columns,j)
    end
    base = sparse(rows,columns,zeros(length(rows)),n,n)
    U,fmap,positions = _hb_union_pattern(base,terms,n)
    position(M) = [_hb_pattern_position(U.colptr,U.rowval,rowvals(M)[p],j) for j in 1:n for p in nzrange(M,j)]
    dfmap,dqmap = position(df),position(dq)
    pattern = SparseMatrixCSC{ComplexF64,Int}(n,n,U.colptr,U.rowval,zeros(ComplexF64,nnz(U)))
    _foreach_chunk(_frequency_chunks(length(hz))) do range
        A = copy(pattern)
        b = Vector{ComplexF64}(undef,n)
        cache = LinearSolveCache(; context="biased AC with linear blocks")
        for k in range
            s = 2pi*im*hz[k]
            v = nonzeros(A)
            fill!(v,zero(ComplexF64))
            dfv,dqv = nonzeros(df),nonzeros(dq)
            @inbounds for p in eachindex(dfv)
                v[dfmap[p]] += dfv[p]
            end
            @inbounds for p in eachindex(dqv)
                v[dqmap[p]] += s*dqv[p]
            end
            for (t,pos) in zip(terms,positions)
                Y = t.Y[k]
                i = 0
                _hb_term_products(t) do _,_,a,c,w
                    i += 1
                    v[pos[i]] += w*Y[a,c]
                end
            end
            all(isfinite,v) || throw(ArgumentError("biased AC matrix exceeds Float64 range"))
            rhs!(b,k)
            try
                factorize!(cache,A)
            catch e
                e isa CircuitSolveError || rethrow()
                throw(CircuitSolveError(singular(hz[k])))
            end
            try
                solve!(view(state,:,k),cache,b)
            catch e
                e isa CircuitSolveError || rethrow()
                throw(CircuitSolveError(nonfinite(hz[k])))
            end
        end
    end
    return state
end

# Index-1 storage-range invariant also enforced by `nonlinear_values`.
function _nl_ac_index_check(c,dq,n)
    isempty(c.algebraic) && return nothing
    cancellation = abs.(c.algebraic)*abs.(dq)
    all(abs.(c.algebraic*dq) .<= 256eps()*max(n,1).*cancellation) ||
        throw(ArgumentError("state-dependent storage range is unsupported by this index-1 IR"))
    return nothing
end
solve_ac(c::CompiledNonlinearCircuit,f::Real;kwargs...) = solve_ac(c,Frequency([f]);kwargs...)
