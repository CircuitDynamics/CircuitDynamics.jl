export CircuitResult, solve_ac, node_voltage, branch_current

function _circuit_frequency(frequency::Real)
    f = Float64(frequency)
    isfinite(f) && f >= 0 || throw(ArgumentError("circuit frequency must be finite and nonnegative"))
    return f
end

function _circuit_matrix(circuit, frequency::Real)
    f = _circuit_frequency(frequency)
    matrix = circuit.K .+ (2pi * im * f) .* circuit.E
    lines = _tlines(circuit)
    isempty(lines) || _tl_ac_apply!(matrix, lines, f)
    _all_finite(matrix) || throw(ArgumentError("circuit matrix contains nonfinite coefficients or tangents"))
    return matrix
end

function _circuit_factor(matrix, frequency, context)
    try
        return lu(matrix)
    catch e
        e isa SingularException || e isa LinearAlgebra.ZeroPivotException || rethrow()
        throw(CircuitSolveError("$context is singular at $frequency Hz; check floating nodes, ideal source conflicts, DC paths or undamped poles"))
    end
end

function _circuit_solve(matrix, rhs, frequency, context)
    value = _circuit_factor(matrix, frequency, context) \ rhs
    all(isfinite, value) || throw(CircuitSolveError("$context produced nonfinite state at $frequency Hz"))
    return value
end

"""
Fixed complex sparsity pattern of `K + s*E` (union of both patterns, computed
once per sweep) with maps from the stored entries of `K` and `E` into it, so
every frequency only rewrites `nonzeros` and `LinearSolveCache` reuses its
symbolic analysis.
"""
struct _FrequencyPattern{T}
    matrix::SparseMatrixCSC{T,Int}
    kmap::Vector{Int}
    emap::Vector{Int}
end

function _pattern_map(P::SparseMatrixCSC, A::SparseMatrixCSC)
    map = Vector{Int}(undef, nnz(A))
    prow, arow = rowvals(P), rowvals(A)
    for j in 1:size(A, 2)
        range = nzrange(P, j)
        for p in nzrange(A, j)
            q = searchsortedfirst(view(prow, range), arow[p])
            map[p] = first(range) + q - 1
        end
    end
    return map
end

function _frequency_pattern(K::SparseMatrixCSC, E::SparseMatrixCSC, ::Type{T}=ComplexF64) where T
    size(K) == size(E) || throw(DimensionMismatch("descriptor matrices must have equal sizes"))
    ki, kj, _ = findnz(K)
    ei, ej, _ = findnz(E)
    P = sparse(vcat(ki, ei), vcat(kj, ej), zeros(T, length(ki) + length(ei)), size(K)...)
    return _FrequencyPattern(P, _pattern_map(P, K), _pattern_map(P, E))
end

# Same arithmetic as the dense reference `K .+ s .* E`, entry by entry.
function _frequency_matrix!(A::SparseMatrixCSC, pattern::_FrequencyPattern, K, E, s)
    values = nonzeros(A)
    fill!(values, zero(eltype(values)))
    kv, ev = nonzeros(K), nonzeros(E)
    @inbounds for p in eachindex(kv)
        values[pattern.kmap[p]] += kv[p]
    end
    @inbounds for p in eachindex(ev)
        values[pattern.emap[p]] += s * ev[p]
    end
    return A
end

"""
Fixed-size frequency chunks. Each chunk owns one `LinearSolveCache`, so results
do not depend on the number of threads; chunks run on `Threads.@threads` when
Julia has more than one thread. The error of the earliest failing chunk is
rethrown, which is the error a serial sweep would raise first.
"""
const _FREQUENCY_CHUNK = 16
"""Set to `false` to force serial frequency sweeps (tests compare both paths)."""
const _PARALLEL_FREQUENCIES = Ref(true)

_frequency_chunks(count, size=_FREQUENCY_CHUNK) = [k:min(k + size - 1, count) for k in 1:size:count]

function _foreach_chunk(work, chunks)
    if _PARALLEL_FREQUENCIES[] && Threads.nthreads() > 1 && length(chunks) > 1
        errors = Vector{Any}(nothing, length(chunks))
        Threads.@threads for c in eachindex(chunks)
            try
                work(chunks[c])
            catch e
                errors[c] = e
            end
        end
        for e in errors
            e === nothing || throw(e)
        end
    else
        foreach(work, chunks)
    end
    return nothing
end

"""
Solve `(K + 2πif*E) x_k = rhs(k)` for every frequency over a fixed sparse
pattern with one numeric refactorization per frequency. `rhs!(b, k)` fills the
right-hand side; `singular(f)` / `nonfinite(f)` build the `CircuitSolveError`
messages. Each solution is written into a column view of `state`.
`lines` (ideal `T` elements of the circuit) add their exact per-frequency
characteristic rows.
"""
function _sparse_frequency_solve!(state::AbstractMatrix{T}, K, E, hz, rhs!, context, singular, nonfinite;
                                  lines=_TLine{Float64}[]) where T
    pattern = _frequency_pattern(K, E, T)
    tl = isempty(lines) ? nothing : _tl_ac_correction(lines, pattern.matrix)
    _foreach_chunk(_frequency_chunks(length(hz))) do range
        A = copy(pattern.matrix)
        b = Vector{T}(undef, size(A, 1))
        cache = LinearSolveCache(T; context)
        for k in range
            f = hz[k]
            _frequency_matrix!(A, pattern, K, E, 2pi * im * f)
            tl === nothing || _tl_ac_apply!(A, tl, f)
            _all_finite(A) || throw(ArgumentError("$context matrix contains nonfinite coefficients or tangents"))
            rhs!(b, k)
            try
                factorize!(cache, A)
            catch e
                e isa CircuitSolveError || rethrow()
                throw(CircuitSolveError(singular(f)))
            end
            x = view(state, :, k)
            try
                solve!(x, cache, b)
            catch e
                e isa CircuitSolveError || rethrow()
                throw(CircuitSolveError(nonfinite(f)))
            end
        end
    end
    return state
end

"""
    CircuitResult

Linear frequency-domain result of `solve_ac` (and `solve_dc`, `netlist_network`
on `LinearCircuit`s): the compiled `circuit`, the `frequency` grid, complex
MNA `state[unknown, frequency]` (node voltages, then branch currents in
`circuit.branches` order) and the complex source values per frequency. Use
`node_voltage` and `branch_current` for observables.
"""
struct CircuitResult{T,C<:LinearCircuit,S}
    circuit::C
    frequency::Frequency
    state::Matrix{T}
    sources::S
end

"""Nonzero entries of each dense source stamp, in `source_stamps` iteration order."""
_source_terms(stamps, sources) = [(sources[name], findall(!iszero, stamp), stamp[findall(!iszero, stamp)])
    for (name, stamp) in stamps]

# Same sums as `_circuit_rhs` (identical order per entry), O(stamp nonzeros) per frequency.
function _source_rhs!(b, terms, k)
    fill!(b, zero(eltype(b)))
    for (series, indices, values) in terms
        v = series[k]
        @inbounds for j in eachindex(indices)
            b[indices[j]] += values[j] * v
        end
    end
    _circuit_allfinite(b) || throw(ArgumentError("circuit source vector contains nonfinite values or tangents"))
    return b
end

function _circuit_rhs(circuit, sources, k)
    rhs = zeros(ComplexF64, size(circuit.K, 1))
    for (name, stamp) in circuit.source_stamps
        rhs .+= stamp .* sources[name][k]
    end
    all(isfinite, rhs) || throw(ArgumentError("circuit source vector exceeds Float64 range"))
    return rhs
end

function _solve_circuit(circuit, frequency, sources)
    state = _linear_frequency_states(circuit, frequency, sources)
    return CircuitResult(circuit, frequency, state, sources)
end

function _linear_frequency_states(circuit, frequency, sources)
    _check_circuit_references(circuit, frequency)
    T = promote_type(Complex{eltype(circuit.K)}, eltype(valtype(typeof(sources))))
    state = Matrix{T}(undef, size(circuit.K, 1), length(frequency))
    if _CHAIN_AC[]
        plan = _chain_plan(circuit)
        plan !== nothing && _chain_frequency_solve!(state, plan, circuit, frequency.hz, sources) && return state
    end
    if circuit.K isa SparseMatrixCSC && circuit.E isa SparseMatrixCSC
        terms = _source_terms(circuit.source_stamps, sources)
        rhs!(b, k) = _source_rhs!(b, terms, k)
        return _sparse_frequency_solve!(state, circuit.K, circuit.E, frequency.hz, rhs!, "circuit",
            f -> "circuit is singular at $f Hz; check floating nodes, ideal source conflicts, DC paths or undamped poles",
            f -> "circuit produced nonfinite state at $f Hz"; lines=_tlines(circuit))
    end
    # Dense descriptors (assembled model circuits) keep the direct dense LU.
    for (k, f) in enumerate(frequency.hz)
        state[:, k] .= _circuit_solve(_circuit_matrix(circuit, f),
                                    _circuit_rhs(circuit, sources, k), f, "circuit")
    end
    return state
end

"""AC phasor sweep. Netlist AC magnitudes are peak phasors, not HB Fourier coefficients."""
function solve_ac(circuit::LinearCircuit, frequency::Frequency)
    sources = Dict(element.name => fill(element.ac, length(frequency))
                   for element in circuit.netlist.elements if element.kind in (:V, :I))
    return _solve_circuit(circuit, frequency, sources)
end
solve_ac(netlist::Netlist, frequency::Frequency) = solve_ac(compile_netlist(netlist), frequency)

"""Row difference `state[p,:] - state[q,:]` (ground rows are zero); O(columns), same values as `a'*state`."""
function _node_difference(nodes, positive, negative, state)
    indices = map((positive, negative)) do node
        node == "0" && return 0
        i = findfirst(==(node), nodes)
        i === nothing && throw(ArgumentError("unknown circuit node '$node'"))
        i
    end
    p, q = indices
    value = zeros(eltype(state), size(state, 2))
    p == 0 || (value .+= view(state, p, :))
    q == 0 || (value .-= view(state, q, :))
    return value
end

node_voltage(result::CircuitResult, positive, negative="0") =
    _node_difference(result.circuit.nodes, _node_name(positive), _node_name(negative), result.state)

"""Branch current from positive to negative terminal, in the result's phasor/Fourier units."""
function branch_current(result::CircuitResult, name)
    circuit, key = result.circuit, lowercase(string(name))
    index = findfirst(e -> e.name == key, circuit.netlist.elements)
    index === nothing && throw(ArgumentError("unknown circuit element '$name'"))
    element = circuit.netlist.elements[index]
    if element.kind in (:L, :V, :T)   # T: port-1 current into the line
        row = length(circuit.nodes) + findfirst(==(key), circuit.branches)
        return copy(result.state[row, :])
    elseif element.kind == :R
        return node_voltage(result, element.positive, element.negative) ./ element.value
    elseif element.kind == :C
        return (2pi * im .* result.frequency.hz .* element.value) .*
               node_voltage(result, element.positive, element.negative)
    elseif element.kind == :I
        return copy(result.sources[key])
    else # controlled sources (E/G/F/H); K has no current
        return _controlled_current(circuit, element, result.state)
    end
end
