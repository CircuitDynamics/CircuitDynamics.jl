# Quasi-periodic (multi-tone) harmonic balance on the FFT engine.

export MultiToneHBProblem, MultiToneHBResult, BoxTruncation, DiamondTruncation,
       mixing_index, mixing_frequencies

"""Mixing-vector truncation for multi-tone HB."""
abstract type HBTruncation end

"""
    BoxTruncation(H₁, H₂, …)

Retain mixing vectors `m` with `|mᵢ| ≤ Hᵢ` for every tone `i`.
"""
struct BoxTruncation <: HBTruncation
    orders::Vector{Int}
    function BoxTruncation(orders::AbstractVector{<:Integer})
        isempty(orders) && throw(ArgumentError("box truncation needs one order per tone"))
        new([_hb_integer(h, "box truncation order") for h in orders])
    end
end
BoxTruncation(orders::Integer...) = BoxTruncation(collect(orders))

"""
    DiamondTruncation(H)

Retain mixing vectors with total intermodulation order `Σ|mᵢ| ≤ H`.
"""
struct DiamondTruncation <: HBTruncation
    order::Int
    DiamondTruncation(order::Integer) = new(_hb_integer(order, "diamond truncation order"; minimum=1))
end

function _hb_tone_orders(t::BoxTruncation, k)
    length(t.orders) == k || throw(DimensionMismatch("box truncation needs $k orders"))
    return t.orders
end
_hb_tone_orders(t::DiamondTruncation, k) = fill(t.order, k)
_hb_retained(::BoxTruncation, m) = true
_hb_retained(t::DiamondTruncation, m) = sum(abs, m) <= t.order

"""General-MNA quasi-periodic HB over incommensurate tones (half-peak coefficients)."""
struct MultiToneHBProblem
    circuit::CompiledNonlinearCircuit
    tones::Vector{Float64}
    truncation::HBTruncation
    mixing::Vector{Vector{Int}}
    frequency::Vector{Float64}
    source::Matrix{ComplexF64}
    sources::Dict{String,Vector{ComplexF64}}
    dims::Vector{Int}
    samples::Int
    linear_blocks::Vector{Any}
    terms::Vector{_HBLinearTerm}
end

"""
    MultiToneHBProblem(circuit, tones::Vector, truncation=BoxTruncation(3, 3, …);
                       source_spectra=Dict(), oversample=2, samples=nothing,
                       linear_blocks=[])

Quasi-periodic HB with state `x(t) = X₀ + 2Re Σₘ Xₘ exp(i2π(m⋅f)t)` over the
retained integer mixing vectors `m` (`BoxTruncation` or `DiamondTruncation`).
Each retained frequency appears once, represented by the mixing vector with
positive frequency `m⋅f > 0` (ties at zero use a positive first nonzero entry);
columns are ordered by frequency, DC first (`mixing_frequencies`,
`mixing_index`). Devices are evaluated on an `N₁×N₂×…` torus grid
(multidimensional FFT); per tone `Nᵢ` is the smallest FFT-friendly size
`≥ oversample*(2Hᵢ+1)`, or `samples[i]` (`≥ 2Hᵢ+1`) when given.

`source_spectra` maps a source name to a dictionary from mixing vector
(tuple or vector of integers) to its half-peak coefficient; a negative-
frequency key is conjugated onto its retained representative. Without an
override a source contributes its netlist DC value and `AC/2` on tone 1.
`linear_blocks` (`LinearBlock`s) contribute `A·Y(f)·Aᵀ` exactly at every
retained mixing frequency.
"""
function MultiToneHBProblem(c::CompiledNonlinearCircuit, tones::AbstractVector,
        truncation::HBTruncation=BoxTruncation(fill(3, length(tones)));
        source_spectra=Dict(), oversample=2, samples=nothing, linear_blocks=[])
    _nl_capability(c, :hb)
    k = length(tones)
    k >= 1 || throw(ArgumentError("multi-tone HB needs at least one tone"))
    f = [_check_real(v, "tone frequency"; minimum=0, strict=true) for v in tones]
    allunique(f) || throw(ArgumentError("multi-tone HB tones must be distinct"))
    for b in c.blocks
        _branch_multitone_check(b.instance.implementation)
    end
    orders = _hb_tone_orders(truncation, k)
    any(>(0), orders) || throw(ArgumentError("truncation retains no mixing products"))
    retained = Dict{Vector{Int},Float64}()
    for index in CartesianIndices(Tuple(-h:h for h in orders))
        m = collect(Tuple(index))
        all(iszero, m) && continue
        _hb_retained(truncation, m) || continue
        ω = 2π * dot(m, f)
        isfinite(ω) || throw(ArgumentError("mixing frequency overflow"))
        first_nonzero = m[findfirst(!iszero, m)]
        if ω < 0 || (ω == 0 && first_nonzero < 0)
            m, ω = -m, -ω
        end
        retained[m] = ω
    end
    mixing = sort!(collect(keys(retained)); by=m -> (retained[m], m))
    dims = if samples === nothing
        factor = _check_real(oversample, "HB oversample"; minimum=1)
        [_hb_fft_size(ceil(Int, factor * (2h + 1))) for h in orders]
    else
        length(samples) == k || throw(DimensionMismatch("samples needs one grid size per tone"))
        [_hb_integer(samples[i], "tone $i samples"; minimum=2orders[i] + 1) for i in 1:k]
    end
    columns = length(mixing) + 1
    values = _hb_multitone_spectra(c, mixing, k, columns, source_spectra)
    source = Matrix{ComplexF64}(hcat([_circuit_rhs(c, values, j) for j in 1:columns]...))
    _hb_validate_spectrum(source, "HB source")
    frequency = [0.0; [retained[m] / 2π for m in mixing]]
    blocks = _circuit_linear_blocks(c, linear_blocks)
    terms = _linear_block_terms(c, blocks, frequency)
    return MultiToneHBProblem(c, f, truncation, mixing, frequency, source, values, dims, prod(dims),
        Vector{Any}(blocks), terms)
end

function _hb_multitone_spectra(c, mixing, k, columns, overrides)
    overrides isa AbstractDict ||
        throw(ArgumentError("source_spectra must map source names to mixing-vector dictionaries"))
    lookup = Dict(m => j + 1 for (j, m) in enumerate(mixing))
    tone1 = [1; zeros(Int, k - 1)]
    sources = Dict{String,Vector{ComplexF64}}()
    for element in c.netlist.elements
        element.kind in (:V, :I) || continue
        values = zeros(ComplexF64, columns)
        values[1] = element.dc
        haskey(lookup, tone1) && (values[lookup[tone1]] = element.ac / 2)
        sources[element.name] = values
    end
    seen = Set{String}()
    for (name, spectrum) in overrides
        key = lowercase(string(name))
        key in seen && throw(ArgumentError("duplicate spectrum override '$key'"))
        push!(seen, key)
        haskey(sources, key) || throw(ArgumentError("unknown independent source '$name'"))
        spectrum isa AbstractDict ||
            throw(ArgumentError("multi-tone source spectrum must map mixing vectors to coefficients"))
        values = zeros(ComplexF64, columns)
        for (mv, coefficient) in spectrum
            m = collect(Int, mv)
            length(m) == k || throw(DimensionMismatch("mixing vector $(mv) needs $k entries"))
            coefficient isa Number || throw(ArgumentError("source $name coefficient must be numeric"))
            z = ComplexF64(coefficient)
            isfinite(z) || throw(ArgumentError("source $name coefficient must be finite"))
            if all(iszero, m)
                isreal(z) || throw(ArgumentError("source $name DC coefficient must be real"))
                values[1] += z
            elseif haskey(lookup, m)
                values[lookup[m]] += z
            elseif haskey(lookup, -m)
                values[lookup[-m]] += conj(z)
            else
                throw(ArgumentError("source $name mixing vector $(mv) is not retained by the truncation"))
            end
        end
        sources[key] = values
    end
    return sources
end

"""Frequencies (Hz) of the state columns of a multi-tone problem/result, DC first."""
mixing_frequencies(p::MultiToneHBProblem) = copy(p.frequency)

"""
    mixing_index(problem_or_result, m) -> column

State column holding mixing vector `m` (1 = DC). A negative-frequency `m`
returns the column of `-m`, whose coefficient is the conjugate.
"""
function mixing_index(p::MultiToneHBProblem, m)
    v = collect(Int, m)
    length(v) == length(p.tones) || throw(DimensionMismatch("mixing vector needs $(length(p.tones)) entries"))
    all(iszero, v) && return 1
    j = findfirst(==(v), p.mixing)
    j === nothing && (j = findfirst(==(-v), p.mixing))
    j === nothing && throw(ArgumentError("mixing vector $(m) is not retained"))
    return j + 1
end

_hb_engine(p::MultiToneHBProblem; kwargs...) = _HBEngine(p.circuit, p.dims, p.mixing,
    2π .* p.frequency[2:end], hb_coordinates(p.source); terms=p.terms, kwargs...)

"""Converged multi-tone HB solution; `state` columns follow `mixing_frequencies`."""
struct MultiToneHBResult{J<:AbstractMatrix{Float64}}
    circuit::CompiledNonlinearCircuit
    problem::MultiToneHBProblem
    state::Matrix{ComplexF64}
    residual::Matrix{ComplexF64}
    residual_norm::Float64
    iterations::Int
    converged::Bool
    tolerance::Float64
    samples::Int
    jacobian::J
    solver::Symbol
    linear_iterations::Int
    continuation_steps::Int
end
mixing_index(r::MultiToneHBResult, m) = mixing_index(r.problem, m)
mixing_frequencies(r::MultiToneHBResult) = mixing_frequencies(r.problem)
hb_jacobian(r::MultiToneHBResult) = copy(r.jacobian)

"""
    solve_hb(problem::MultiToneHBProblem; kwargs...)

Quasi-periodic HB solve; accepts the same keywords as the single-tone
`solve_hb(::NonlinearHBProblem)` (Newton tolerances, `solver`, `continuation`,
`operating_point`, `initial` as a Fourier matrix or `MultiToneHBResult`,
`store_jacobian=:lazy|:auto|:dense|:sparse`). Optional `backend` selection and
`harmonic_steps` are supported only by the single-tone frontend.
"""
function solve_hb(p::MultiToneHBProblem; initial=nothing, operating_point=nothing,
        atol=1e-10, rtol=1e-8, maxiter=80, max_backtracks=40, solver=:auto,
        continuation=:auto, direct_limit=2000, gmres_memory=50, gmres_itmax=500,
        continuation_steps=200, store_jacobian=:lazy, dense_jacobian_limit=2000, threads=:auto)
    limit = _hb_jacobian_options(store_jacobian, dense_jacobian_limit)
    c = p.circuit
    n, columns = length(c.unknown_names), length(p.mixing) + 1
    X = _hb_initial(c, columns, initial, operating_point, p.sources, MultiToneHBResult; terms=p.terms)
    scales = repeat(c.row_scales, 2columns - 1)
    options = _hb_newton_options(atol, rtol, maxiter, max_backtracks,
        norm(hb_coordinates(p.source) ./ scales, Inf))
    e = _hb_engine(p; threads)
    run = _hb_drive!(e, hb_coordinates(X); solver, continuation, options..., direct_limit,
        gmres_memory, gmres_itmax, continuation_steps)
    assembled = _hb_check_converged!(e, run)
    J = _hb_store_jacobian(e, store_jacobian, limit; assembled)
    h = columns - 1
    return MultiToneHBResult(c, p, hb_coefficients(run.x, n, h), hb_coefficients(run.residual, n, h),
        run.residual_norm, run.iterations, true, run.tolerance, p.samples, J, run.solver,
        run.linear.linear_iterations, run.continuation_steps)
end

"""Reconstruct all MNA unknowns at `times` (rows: unknowns, columns: times)."""
function hb_waveform(r::MultiToneHBResult, times)
    t = [_check_real(v, "HB reconstruction time") for v in times]
    x = repeat(real.(r.state[:, 1]), 1, length(t))
    for (j, f) in enumerate(r.problem.frequency)
        j == 1 && continue
        x .+= 2real.(r.state[:, j] * transpose(cis.(2π * f .* t)))
    end
    return x
end

"""Node-voltage spectrum (columns of `mixing_frequencies`) of a multi-tone result."""
function node_voltage(r::MultiToneHBResult, positive, negative="0")
    a = _incidence(r.circuit.nodes, _node_name(positive), _node_name(negative), size(r.state, 1))
    return vec(transpose(a) * r.state)
end
