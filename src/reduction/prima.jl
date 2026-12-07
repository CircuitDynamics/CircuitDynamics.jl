export ReducedLinearCircuit, ReducedFrequencyResult, PassivityError
export reduce_linear, passivity_check, reduced_transfer

"""A reduced model failed its passivity (positive-real / structure) check."""
struct PassivityError <: Exception
    message::String
    minimum_eigenvalue::Float64
end
Base.showerror(io::IO, e::PassivityError) =
    print(io, e.message, " (minimum Hermitian-part eigenvalue ", e.minimum_eigenvalue, ")")

"""
Reduced linear descriptor `Cr*dz/dt + Gr*z = Br*u`, `y = Lr*z + Dr*u`, obtained
by congruence projection `Gr = Vᵀ G V`, `Cr = Vᵀ C V` of the passive-form MNA
pencil (`G = D*K`, `C = D*E`, branch rows negated so `G + Gᵀ ⪰ 0`, `C ⪰ 0` for
R/L/C/V/I circuits). Inputs are the netlist's independent sources in netlist
order; outputs are the compiled probes. `model` is the `CompiledTDModel`
realization used by `solve_transient`; `basis` (full-state reconstruction
`x ≈ V*z`) is kept only on request. `metadata` reports orders, expansion
points, the sampled validation error and passivity status.
"""
struct ReducedLinearCircuit
    G::Matrix{Float64}
    C::Matrix{Float64}
    B::Matrix{Float64}
    L::Matrix{Float64}
    D::Matrix{Float64}
    sources::Vector{NetlistElement{Float64}}
    probes::Vector{Tuple{String,String,String}}
    model::CompiledTDModel
    basis::Union{Nothing,Matrix{Float64}}
    metadata::NamedTuple
end

function Base.show(io::IO, r::ReducedLinearCircuit)
    m = r.metadata
    print(io, "ReducedLinearCircuit(", m.method, ", order ", m.order, " of ", m.full_dimension,
        ", ", length(r.sources), " inputs, ", length(r.probes), " probes, validation ",
        m.validation_status, ")")
end

"""Probe-by-frequency phasors of a `ReducedLinearCircuit` DC/AC solve."""
struct ReducedFrequencyResult
    circuit::ReducedLinearCircuit
    frequency::Frequency
    outputs::Matrix{ComplexF64}
    sources::Dict{String,Vector{ComplexF64}}
end

# -------------------------------------------------------- full-order operators

"""Passive-form operators of a compiled linear circuit (unflipped K/E kept)."""
function _prima_system(circuit::LinearCircuit, probes)
    K, E = circuit.K, circuit.E
    n = size(K, 1)
    nn = length(circuit.nodes)
    flip = vcat(ones(nn), -ones(n - nn))
    sources = [e for e in circuit.netlist.elements if e.kind in (:V, :I)]
    isempty(sources) && throw(ArgumentError("PRIMA reduction needs at least one independent source (input port)"))
    B = zeros(n, length(sources))
    for (j, e) in enumerate(sources)
        B[:, j] .= circuit.source_stamps[e.name]
    end
    lookup = _node_lookup(circuit.nodes)
    rows = Dict(name => nn + k for (k, name) in enumerate(circuit.branches))
    source_index = Dict(e.name => j for (j, e) in enumerate(sources))
    elements = Dict(e.name => e for e in circuit.netlist.elements)
    LI, LJ, LV = Int[], Int[], Float64[]
    Du = zeros(length(probes), length(sources))
    function incidence!(row, p, q, scale)
        for (node, sign) in ((p, 1.0), (q, -1.0))
            node == "0" && continue
            i = get(lookup, node, 0)
            i == 0 && throw(ArgumentError("unknown probe node '$node'"))
            push!(LI, row); push!(LJ, i); push!(LV, sign * scale)
        end
    end
    for (j, probe) in enumerate(probes)
        if probe[1] == "voltage"
            incidence!(j, probe[2], probe[3], 1.0)
        else
            e = get(elements, probe[2], nothing)
            e === nothing && throw(ArgumentError("unknown current probe element '$(probe[2])'"))
            if e.kind in (:L, :V)
                push!(LI, j); push!(LJ, rows[e.name]); push!(LV, 1.0)
            elseif e.kind == :R
                incidence!(j, e.positive, e.negative, inv(e.value))
            elseif e.kind == :I
                Du[j, source_index[e.name]] = 1
            else
                throw(ArgumentError("reduced current probes support R/L/V/I elements, not $(e.kind) ($(e.name)); probe its terminal voltage instead"))
            end
        end
    end
    L = sparse(LI, LJ, LV, length(probes), n)
    passive = all(e -> e.kind in _PRIMITIVE_KINDS, circuit.netlist.elements)
    D = Diagonal(flip)
    return (; K, E, B, L, Du, flip, DK=sparse(D * K), DE=sparse(D * E), DB=D * B,
        sources, n, nn, passive)
end

"""Exact full-order transfer `[probe, source, frequency]` with one sparse LU per frequency."""
function _prima_exact(sys, frequencies)
    H = zeros(ComplexF64, size(sys.L, 1), size(sys.B, 2), length(frequencies))
    pattern = _frequency_pattern(sys.K, sys.E)
    A = copy(pattern.matrix)
    cache = LinearSolveCache(; context="PRIMA full-order validation")
    X = zeros(ComplexF64, sys.n, size(sys.B, 2))
    for (k, f) in enumerate(frequencies)
        _frequency_solve!(X, A, cache, pattern, sys, 2pi * im * f, f)
        H[:, :, k] .= sys.L * X .+ sys.Du
    end
    return H
end

function _frequency_solve!(X, A, cache, pattern, sys, s, f)
    _frequency_matrix!(A, pattern, sys.K, sys.E, s)
    try
        factorize!(cache, A)
    catch e
        e isa CircuitSolveError || rethrow()
        throw(CircuitSolveError("full-order circuit is singular at $f Hz (s = $s); check floating nodes or source loops"))
    end
    for j in axes(sys.B, 2)
        solve!(view(X, :, j), cache, sys.B[:, j])
    end
    return X
end

# ------------------------------------------------------------- block Arnoldi

"""Append the columns of `W` to the orthonormal `V` (two-pass block Gram-Schmidt with deflation)."""
function _orthonormal_append(V::Matrix{Float64}, W::AbstractMatrix{Float64}, limit::Int; tol=1e-10)
    added = Matrix{Float64}(undef, size(V, 1), 0)
    for column in eachcol(W)
        size(V, 2) >= limit && break
        v = Vector{Float64}(column)
        original = norm(v)
        original > 0 && isfinite(original) || continue
        v ./= original
        for _ in 1:2
            isempty(V) || (v .-= V * (transpose(V) * v))
            isempty(added) || (v .-= added * (transpose(added) * v))
        end
        magnitude = norm(v)
        magnitude > tol || continue
        v ./= magnitude
        V = hcat(V, v)
        added = hcat(added, v)
    end
    return V, added
end

function _prima_points(sys, options, expansion_points)
    if expansion_points === nothing
        omega = 2pi * options.bandwidth
        return [0.0, omega / 8, omega]
    end
    points = [_transient_real(s, "expansion point (rad/s)"; minimum=0) for s in expansion_points]
    isempty(points) && throw(ArgumentError("provide at least one expansion point"))
    allunique(points) || throw(ArgumentError("expansion points must be distinct"))
    return points
end

"""Factor `K + s0*E` (real) for every expansion point; a singular `s0 = 0` falls back to a small shift."""
function _prima_factors(sys, points, options)
    pattern = _frequency_pattern(sys.K, sys.E, Float64)
    used, caches = Float64[], LinearSolveCache[]
    for s0 in points
        A = copy(pattern.matrix)
        cache = LinearSolveCache(; context="PRIMA expansion point s0=$s0")
        _frequency_matrix!(A, pattern, sys.K, sys.E, s0)
        try
            factorize!(cache, A)
        catch e
            e isa CircuitSolveError || rethrow()
            s0 == 0 || throw(CircuitSolveError("PRIMA pencil K + s0*E is singular at s0 = $s0 rad/s"))
            shifted = 2pi * options.bandwidth * 1e-3
            shifted in points && continue
            _frequency_matrix!(A, pattern, sys.K, sys.E, shifted)
            factorize!(cache, A; context="PRIMA expansion point s0=$shifted")
            s0 = shifted
        end
        push!(used, s0)
        push!(caches, cache)
    end
    return used, caches
end

_solve_columns(cache, R) = reduce(hcat, (solve!(cache, Vector(c)) for c in eachcol(R)); init=zeros(size(R, 1), 0))

"""SPRIM: split the basis into node-voltage and branch-current blocks."""
function _sprim_basis(V, nn, limit)
    V1, _ = _orthonormal_append(zeros(nn, 0), V[1:nn, :], limit)
    V2, _ = _orthonormal_append(zeros(size(V, 1) - nn, 0), V[nn+1:end, :], limit)
    return [V1 zeros(nn, size(V2, 2)); zeros(size(V, 1) - nn, size(V1, 2)) V2], size(V1, 2)
end

function _project(sys, V)
    G = Matrix(transpose(V) * (sys.DK * V))
    C = Matrix(transpose(V) * (sys.DE * V))
    C = (C + transpose(C)) / 2
    B = Matrix(transpose(V) * sys.DB)
    L = Matrix(sys.L * V)
    return G, C, B, L
end

function _reduced_response(G, C, B, L, Du, s)
    A = G + s * C
    F = lu(A; check=false)
    issuccess(F) || throw(CircuitSolveError("reduced pencil is singular at s = $s"))
    X = F \ ComplexF64.(B)
    all(isfinite, X) || throw(CircuitSolveError("reduced transfer overflowed at s = $s"))
    return L * X + Du
end

function _prima_error(G, C, B, L, Du, frequencies, exact, denominator)
    ratio, absolute, worst = 0.0, 0.0, 1
    for (k, f) in enumerate(frequencies)
        delta = abs.(_reduced_response(G, C, B, L, Du, 2pi * im * f) .- view(exact, :, :, k))
        ratios = ifelse.(denominator .== 0, ifelse.(delta .== 0, 0.0, Inf), delta ./ denominator)
        local_ratio = maximum(ratios; init=0.0)
        absolute = max(absolute, maximum(delta; init=0.0))
        local_ratio > ratio && ((ratio, worst) = (local_ratio, k))
    end
    return ratio, absolute, worst
end

# ----------------------------------------------------------------- passivity

"""
    passivity_check(r::ReducedLinearCircuit; frequencies=r.metadata.frequencies, rtol=1e-9)

Structure test (`Gr + Grᵀ ⪰ 0`, `Cr = Crᵀ ⪰ 0`, eigenvalues of the small reduced
matrices) and sampled positive-real test of the power-conjugate port transfer
`Hp(jω) = Brᵀ (Gr + jωCr)⁻¹ Br` (`λmin(Hp + Hpᴴ) ≥ 0`) at `frequencies`.
Inputs are the netlist sources; `uᵀ*y` is the power delivered by them.
Returns `(; passive, structure, sampled, minimum_structure, minimum_sampled)`;
eigenvalues within `rtol` times the matrix scale count as nonnegative.
"""
function passivity_check(r::ReducedLinearCircuit; frequencies=r.metadata.frequencies, rtol=1e-9)
    return _passivity(r.G, r.C, r.B, frequencies, rtol)
end

function _passivity(G, C, B, frequencies, rtol)
    sym = Symmetric((G + transpose(G)) / 2)
    gscale = max(opnorm(G, 1), floatmin())
    cscale = max(opnorm(C, 1), floatmin())
    gmin = isempty(G) ? 0.0 : eigmin(sym) / gscale
    cmin = isempty(C) ? 0.0 : eigmin(Symmetric(C)) / cscale
    csym = norm(C - transpose(C), Inf) <= rtol * cscale
    structure = gmin >= -rtol && cmin >= -rtol && csym
    sampled_min = Inf
    for f in frequencies
        Hp = _reduced_response(G, C, B, transpose(B), zeros(size(B, 2), size(B, 2)), 2pi * im * f)
        hermitian = Hermitian((Hp + Hp') / 2)
        scale = max(opnorm(Hp, 1), floatmin())
        sampled_min = min(sampled_min, eigmin(hermitian) / scale)
    end
    sampled = sampled_min >= -rtol
    return (; passive=structure && sampled, structure, sampled,
        minimum_structure=min(gmin, cmin), minimum_sampled=sampled_min)
end

# ------------------------------------------------------------------ public API

"""
    reduce_linear(input; probes, options=ReductionOptions(), method=:prima,
                  expansion_points=nothing, keep_basis=false,
                  check_passivity=true) -> ReducedLinearCircuit

PRIMA (`method=:prima`) or SPRIM (`method=:sprim`, node/branch block split
preserving the 2×2 MNA structure) model-order reduction of a linear circuit
(`LinearCircuit`, `Netlist` or SPICE text) whose input ports are its independent
sources and whose outputs are `probes` (`("voltage", p, n)` or
`("current", name)` for R/L/V/I).

Block Arnoldi on `(K + s0*E)⁻¹E` with `(K + s0*E)⁻¹B` starting blocks at every
real expansion point `s0` (rad/s; default `2π*bandwidth*[0, 1/8, 1]`, a
singular `s0 = 0` is replaced by a small positive shift), factored once each with
`LinearSolveCache` (KLU). The order grows adaptively: after each round of one
block per point the reduced transfer is compared with the exact full-order
transfer at `options.validation_points` log-spaced frequencies up to
`options.bandwidth` (plus DC when solvable); each entry must satisfy
`abs(error) <= atol + rtol*max_band(abs(full entry))`. Failing rounds also add
the exact solution at the worst frequency (rational Krylov interpolation).
Exceeding `options.max_order` raises `ReductionToleranceError`; nothing
unvalidated is returned. The sampled criterion is not a continuous-frequency
or waveform certificate.

For circuits of R/L/C/V/I elements the congruence projection preserves
`G + Gᵀ ⪰ 0` and `C ⪰ 0` (passivity by construction); `check_passivity=true`
also verifies the structure and the sampled positive-real test and throws
`PassivityError` on failure. Circuits with other element kinds (controlled
sources) are reduced and validated but passivity is not claimed.
"""
function reduce_linear(input; probes, options::ReductionOptions=ReductionOptions(),
                       method::Symbol=:prima, expansion_points=nothing,
                       keep_basis::Bool=false, check_passivity::Bool=true)
    method in (:prima, :sprim) || throw(ArgumentError("method must be :prima or :sprim"))
    circuit = input isa LinearCircuit ? input :
        input isa Netlist ? compile_netlist(input) :
        input isa AbstractString ? compile_netlist(parse_netlist(input)) :
        throw(ArgumentError("reduce_linear needs a LinearCircuit, Netlist or netlist text"))
    normalized = _td_probes(probes)
    sys = _prima_system(circuit, normalized)
    points = _prima_points(sys, options, expansion_points)
    used, caches = _prima_factors(sys, points, options)
    frequencies = collect(options.bandwidth .* 10.0 .^ range(-4, 0; length=options.validation_points))
    0.0 in used && pushfirst!(frequencies, 0.0)
    exact = _prima_exact(sys, frequencies)
    all(isfinite, exact) || throw(CircuitSolveError("full-order transfer overflowed on the validation band"))
    denominator = options.atol .+ options.rtol .* dropdims(maximum(abs.(exact); dims=3); dims=3)
    limit = min(options.max_order, sys.n)
    V = zeros(sys.n, 0)
    blocks = Matrix{Float64}[]
    for cache in caches
        V, added = _orthonormal_append(V, _solve_columns(cache, sys.B), limit)
        push!(blocks, added)
    end
    pattern = _frequency_pattern(sys.K, sys.E)
    A, cache = copy(pattern.matrix), LinearSolveCache(; context="PRIMA snapshot")
    snapshot = zeros(ComplexF64, sys.n, size(sys.B, 2))
    ratio, absolute, rounds, snapshots = Inf, Inf, 1, Float64[]
    W, node_columns = V, 0
    while true
        W, node_columns = method == :sprim ? _sprim_basis(V, sys.nn, 2 * limit) : (V, 0)
        G, C, B, L = _project(sys, W)
        ratio, absolute, worst = _prima_error(G, C, B, L, sys.Du, frequencies, exact, denominator)
        if ratio <= 1
            size(W, 2) <= options.max_order && break
            throw(ReductionToleranceError(size(W, 2), options.max_order, ratio,
                "SPRIM block split exceeds max_order; raise max_order or use method=:prima"))
        end
        before = size(V, 2)
        if before < limit
            f = frequencies[worst]
            _frequency_solve!(snapshot, A, cache, pattern, sys, 2pi * im * f, f)
            V, _ = _orthonormal_append(V, hcat(real.(snapshot), imag.(snapshot)), limit)
            push!(snapshots, f)
            for (k, c) in enumerate(caches)
                isempty(blocks[k]) && continue
                V, blocks[k] = _orthonormal_append(V, _solve_columns(c, sys.E * blocks[k]), limit)
            end
        end
        rounds += 1
        size(V, 2) > before && size(V, 2) <= options.max_order && continue
        throw(ReductionToleranceError(size(W, 2), options.max_order, ratio,
            "PRIMA sampled-band transfer tolerance not met; raise max_order or narrow the validated band"))
    end
    G, C, B, L = _project(sys, W)
    passivity = _passivity(G, C, B, frequencies, 1e-9)
    if check_passivity && sys.passive && !passivity.passive
        throw(PassivityError("reduced model failed the passivity check (structure $(passivity.structure), sampled positive-real $(passivity.sampled))",
            min(passivity.minimum_structure, passivity.minimum_sampled)))
    end
    order = size(W, 2)
    metadata = (; method, order, full_dimension=sys.n, inputs=length(sys.sources),
        outputs=length(normalized), expansion_points=used, snapshot_frequencies=snapshots,
        node_block=method == :sprim ? node_columns : nothing,
        rounds, frequencies, validation_error=absolute, validation_ratio=ratio,
        validation_status=:passed, bandwidth=options.bandwidth, rtol=options.rtol,
        atol=options.atol, max_order=options.max_order,
        passivity_status=sys.passive ? (passivity.passive ? :passive : :unchecked_failure) : :not_claimed,
        passivity...,
        criterion="per-entry sampled-band transfer abs(error) <= atol + rtol*max_band(abs(full)); inputs: independent sources, outputs: probes",
        limitations="finite sampled-frequency validation only, not a continuous-frequency or waveform bound; validate time step separately")
    tdmeta = (; mode=:reduced_linear, full_state_count=sys.n, reduced_state_count=order,
        full_dimension=sys.n, dimension=order, chosen_order=order, method,
        validation_status=:passed, validation_ratio=ratio, validation_error=absolute,
        frequencies, bandwidth=options.bandwidth, rtol=options.rtol, atol=options.atol,
        limitations=metadata.limitations)
    model = CompiledTDModel(C, G, B, L, copy(sys.Du), normalized, copy(sys.sources),
        _TDRetainedDevice[], ones(order), tdmeta)
    return ReducedLinearCircuit(G, C, B, L, copy(sys.Du), copy(sys.sources), normalized,
        model, keep_basis ? W : nothing, metadata)
end

"""
    reduced_transfer(r::ReducedLinearCircuit, frequencies) -> Array{ComplexF64,3}

Reduced source-to-probe transfer `[probe, source, frequency]`.
"""
function reduced_transfer(r::ReducedLinearCircuit, frequencies)
    fs = frequencies isa Real ? [frequencies] : collect(frequencies)
    fs = [_transient_real(f, "frequency"; minimum=0) for f in fs]
    H = zeros(ComplexF64, length(r.probes), length(r.sources), length(fs))
    for (k, f) in enumerate(fs)
        H[:, :, k] .= _reduced_response(r.G, r.C, r.B, r.L, r.D, 2pi * im * f)
    end
    return H
end

function _reduced_frequency(r::ReducedLinearCircuit, frequency::Frequency, sources)
    outputs = zeros(ComplexF64, length(r.probes), length(frequency))
    u = zeros(ComplexF64, length(r.sources))
    for (k, f) in enumerate(frequency.hz)
        for (j, e) in enumerate(r.sources)
            u[j] = sources[e.name][k]
        end
        outputs[:, k] .= _reduced_response(r.G, r.C, r.B, r.L, r.D, 2pi * im * f) * u
    end
    return ReducedFrequencyResult(r, frequency, outputs, sources)
end

"""Reduced DC operating point of the probes (sources at their DC values)."""
solve_dc(r::ReducedLinearCircuit) = _reduced_frequency(r, Frequency([0]),
    Dict(e.name => ComplexF64[e.dc] for e in r.sources))

"""Reduced AC sweep of the probes with the netlist AC phasors."""
solve_ac(r::ReducedLinearCircuit, frequency::Frequency) = _reduced_frequency(r, frequency,
    Dict(e.name => fill(ComplexF64(e.ac), length(frequency)) for e in r.sources))

"""
    solve_transient(r::ReducedLinearCircuit, times; kwargs...) -> ReducedTransientResult

Integrates the reduced descriptor with the `CompiledTDModel` solver (same
keywords: `waveforms`, `initial=nothing|:zero`, `method`, `maxstep`,
`breakpoints`, `save_state`). Probe access via `node_voltage`/`branch_current`.
"""
solve_transient(r::ReducedLinearCircuit, times; kwargs...) = solve_transient(r.model, times; kwargs...)

td_transfer(r::ReducedLinearCircuit, frequencies) = reduced_transfer(r, frequencies)

function _probe_row(probes, key)
    index = findfirst(==(key), probes)
    index !== nothing && return index, 1.0
    if key[1] == "voltage"
        index = findfirst(==((key[1], key[3], key[2])), probes)
        index !== nothing && return index, -1.0
    end
    throw(ArgumentError("probe $key was not compiled into the reduced model"))
end

function node_voltage(r::ReducedFrequencyResult, positive, negative="0")
    index, sign = _probe_row(r.circuit.probes, ("voltage", _node_name(positive), _node_name(negative)))
    return sign .* r.outputs[index, :]
end

function branch_current(r::ReducedFrequencyResult, name)
    index, _ = _probe_row(r.circuit.probes, ("current", lowercase(string(name)), ""))
    return r.outputs[index, :]
end
