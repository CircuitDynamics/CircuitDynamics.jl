# Frequency-domain linear N-port blocks for nonlinear HB, nonlinear AC and DC.

export LinearBlock, block_admittance

"""
    LinearBlock(source, terminals; dc=nothing, name="")

Linear N-port embedded in a compiled nonlinear circuit through its port
admittance `Y(f)`: the port currents entering the block are `I = Y(f)·V` with
port voltages `V = v(positive) - v(negative)`. In nonlinear HB and AC the block
contributes `A·Y(f)·Aᵀ` (`A`: port incidence) exactly at every retained
frequency; in DC it contributes the real `Y(0)`.

`source` is one of
- `Network`: S-parameters with their (per-port, possibly frequency-dependent)
  `z0` and `s_def`, converted with `s2y` after Cartesian linear interpolation
  of `S` and `z0` inside the sampled band. Requests outside the band are
  errors (no extrapolation). Interpolated tables are neither causal nor
  guaranteed passive; vector-fit them (`vector_fit`) for a causal model.
- `RealMultiport`: exact `S(s) = C(sE-A)⁻¹B + D` in power waves on its real
  references.
- `RationalModel` (from `vector_fit`): exact pole-residue evaluation.
- a callable `f -> Y` returning a `p × p` admittance matrix (exact).

`terminals` has one entry per port: a node name (port to ground) or a pair
`(positive, negative)` / `positive => negative`.

The DC value `Y(0)` is required by DC operating points and by HB/AC around them
and must be real. A `Network` without an `f = 0` sample raises an error unless
`dc` is given explicitly: a real `p × p` DC admittance matrix, or `:constant`
(explicitly hold the conductance `real(Y)` of the lowest-frequency sample at
DC; its susceptance is dropped since a causal real network has real `Y(0)`). No other extrapolation is
performed and no passivity or causality is assumed or enforced by the block.

The admittance form requires a finite `Y` at every requested frequency: an
ideal DC short between ports (a series inductor without resistance) has no
`Y(0)` and raises an `ArgumentError`. Keep such series elements in the
netlist, or include their loss resistance in the characterized block.
"""
struct LinearBlock{S}
    source::S
    terminals::Vector{Tuple{String,String}}
    ports::Int
    dc::Union{Nothing,Symbol,Matrix{Float64}}
    name::String
end

function LinearBlock(source, terminals::AbstractVector; dc=nothing, name="")
    ports = _linear_block_ports(source, length(terminals))
    length(terminals) == ports ||
        throw(DimensionMismatch("linear block needs one terminal (pair) per port: $ports ports, $(length(terminals)) terminals"))
    pairs = Tuple{String,String}[]
    for t in terminals
        p, n = if t isa Pair
            (t.first, t.second)
        elseif t isa Tuple
            length(t) == 2 || throw(ArgumentError("terminal tuples must be (positive, negative)"))
            t
        else
            (t, "0")
        end
        pn = (_node_name(p), _node_name(n))
        pn[1] != pn[2] || throw(ArgumentError("linear block port terminals must be distinct nodes"))
        push!(pairs, pn)
    end
    dcvalue = if dc === nothing
        nothing
    elseif dc === :constant
        source isa Network || throw(ArgumentError("dc=:constant applies to Network blocks only"))
        :constant
    elseif dc isa AbstractMatrix{<:Real}
        size(dc) == (ports, ports) || throw(DimensionMismatch("dc admittance must be ports × ports"))
        all(isfinite, dc) || throw(ArgumentError("dc admittance must be finite"))
        Matrix{Float64}(dc)
    else
        throw(ArgumentError("dc must be nothing, :constant or a real ports × ports admittance matrix"))
    end
    return LinearBlock(source, pairs, ports, dcvalue, String(name))
end

_linear_block_ports(n::Network, ::Int) = nports(n)
_linear_block_ports(m::RealMultiport, ::Int) = length(m.references)
function _linear_block_ports(source, count::Int)
    applicable(source, 0.0) ||
        throw(ArgumentError("linear block source must be a Network, RealMultiport, RationalModel or Y(f) callable"))
    count >= 1 || throw(ArgumentError("linear block needs at least one port"))
    return count
end

_block_label(b::LinearBlock) = isempty(b.name) ? "linear block" : "linear block '$(b.name)'"

"""
    block_admittance(block, f) -> Matrix{ComplexF64}

Port admittance of a `LinearBlock` at frequency `f` (Hz, `f ≥ 0`), with the
block's explicit DC policy. Out-of-band, singular or nonfinite requests are
`ArgumentError`s; the DC admittance must be real.
"""
function block_admittance(b::LinearBlock, f::Real)
    x = _check_real(f, "linear block frequency"; minimum=0, bool=true)
    Y = if iszero(x) && b.dc isa Matrix{Float64}
        ComplexF64.(b.dc)
    else
        _block_source_admittance(b, b.source, x)
    end
    Y isa AbstractMatrix{<:Number} && size(Y) == (b.ports, b.ports) ||
        throw(DimensionMismatch("$(_block_label(b)) must yield a $(b.ports) × $(b.ports) admittance at $x Hz"))
    M = Matrix{ComplexF64}(Y)
    all(isfinite, M) || throw(ArgumentError("$(_block_label(b)) admittance is not finite at $x Hz"))
    if iszero(x)
        scale = max(maximum(abs, M; init=0.0), floatmin())
        maximum(abs ∘ imag, M; init=0.0) <= 1e-9 * scale ||
            throw(ArgumentError("$(_block_label(b)) DC admittance must be real (causal real networks have real Y(0))"))
        M .= real.(M)
    end
    return M
end

function _block_source_admittance(b::LinearBlock, n::Network, f)
    grid = n.frequency.hz
    held = false
    if f < first(grid) || f > last(grid)
        if iszero(f) && b.dc === :constant
            f, held = first(grid), true
        elseif iszero(f)
            throw(ArgumentError("$(_block_label(b)): network has no f=0 sample; supply dc=Y0 (real DC admittance) or dc=:constant to hold the lowest sample explicitly"))
        else
            throw(ArgumentError("$(_block_label(b)): $f Hz is outside the network band [$(first(grid)), $(last(grid))] Hz; no extrapolation is performed"))
        end
    end
    sampled = interpolate(n, Frequency([f]))
    Y = _block_s2y(b, sampled.s, sampled.z0, sampled.s_def, f)
    return held ? complex.(real.(Y)) : Y
end

function _block_source_admittance(b::LinearBlock, m::RealMultiport, f)
    p = length(m.references)
    S = if size(m.A, 1) == 0
        complex.(m.D)
    else
        F = lu(2π * im * f .* m.E .- m.A; check=false)
        issuccess(F) || throw(ArgumentError("$(_block_label(b)): multiport has a pole at $f Hz"))
        m.C * (F \ complex.(m.B)) .+ m.D
    end
    return _block_s2y(b, reshape(S, p, p, 1), m.references, :power, f)
end

_block_source_admittance(b::LinearBlock, source, f) = source(f)

function _block_s2y(b, S, z0, s_def, f)
    Y = try
        s2y(S, z0; s_def)
    catch err
        err isa Union{SingularException,LinearAlgebra.LAPACKException} || rethrow()
        throw(ArgumentError("$(_block_label(b)): admittance is singular at $f Hz (e.g. an ideal short has no Y)"))
    end
    return Y[:, :, 1]
end

# Resolve blocks against a circuit: incidence and admittances at `frequencies`
# (engine columns; first entry 0 for DC).
function _linear_block_terms(c::CompiledNonlinearCircuit, blocks, frequencies::AbstractVector{<:Real})
    n = length(c.unknown_names)
    lookup = _node_lookup(c.nodes)
    terms = _HBLinearTerm[]
    for b in blocks
        A = _linear_block_incidence(b, lookup, n)
        Y = [block_admittance(b, f) for f in frequencies]
        push!(terms, _HBLinearTerm(A, Y))
    end
    return terms
end

function _linear_block_incidence(b::LinearBlock, lookup, n)
    columns = [sparse(_incidence(lookup, p, q, n)) for (p, q) in b.terminals]
    return SparseMatrixCSC{Float64,Int}(reduce(hcat, columns))
end

# Circuit-owned blocks (`ModelAssembly` instances) followed by the extra
# analysis-keyword blocks; a block already owned by the circuit is not repeated.
function _circuit_linear_blocks(c, extra)
    list = LinearBlock[b for b in c.linear_blocks]
    for b in _linear_blocks(extra)
        any(x -> x === b, list) || push!(list, b)
    end
    return list
end

function _linear_blocks(blocks)
    blocks isa LinearBlock && return LinearBlock[blocks]
    applicable(iterate, blocks) || throw(ArgumentError("linear_blocks must be a collection of LinearBlock"))
    list = LinearBlock[]
    for b in blocks
        b isa LinearBlock || throw(ArgumentError("linear_blocks must contain LinearBlock objects"))
        push!(list, b)
    end
    return list
end

# Sparse `Σ A·Re Y(0)·Aᵀ` of resolved DC terms.
function _linear_block_dc_matrix(terms, n)
    I, J, V = Int[], Int[], Float64[]
    for t in terms
        _hb_term_products(t) do i, j, a, b, w
            push!(I, i); push!(J, j); push!(V, w * real(t.Y[1][a, b]))
        end
    end
    return sparse(I, J, V, n, n)
end

"""
    solve_dc(circuit::CompiledNonlinearCircuit, linear_blocks; sources=Dict(),
             initial=nothing, atol=1e-10, rtol=1e-8, maxiter=80,
             max_backtracks=40, source_steps=10)

DC operating point of a nonlinear circuit with embedded `LinearBlock`s (their
real `Y(0)` admittances added to the static equations). Newton with device
limiting from `initial` (or zero); if it fails, the sources are ramped in
`source_steps` equal stages with warm starts. Only the full-source solution is
returned (`strategy` `:newton` or `:source_stepping`). The resulting operating
point is stationary only together with the same blocks (pass the same
`linear_blocks` to `solve_ac`/`NonlinearHBProblem`).
"""
function solve_dc(c::CompiledNonlinearCircuit, linear_blocks::AbstractVector{<:LinearBlock};
                  sources=Dict(), initial=nothing, atol=1e-10, rtol=1e-8, maxiter=80,
                  max_backtracks=40, source_steps=10)
    _nl_capability(c, :dc)
    blocks = _circuit_linear_blocks(c, linear_blocks)
    terms = _linear_block_terms(c, blocks, [0.0])
    values = _nl_static_sources(c, sources, :dc)
    return _nl_dc_with_terms(c, terms, values, _nl_guess(c, initial); atol, rtol,
        maxiter=_hb_integer(maxiter, "maxiter"), max_backtracks=_hb_integer(max_backtracks, "max_backtracks"),
        source_steps=_hb_integer(source_steps, "source_steps"; minimum=1))
end

function _nl_dc_with_terms(c, terms, values, guess; atol=1e-10, rtol=1e-8, maxiter=80,
                           max_backtracks=40, source_steps=10)
    n = length(c.unknown_names)
    rhs = _nl_rhs(c, values)
    G = _linear_block_dc_matrix(terms, n)
    ev = NonlinearEvaluator(c)
    proto = jacobian_prototype(ev)
    J, pmap, positions = _hb_union_pattern(proto, terms, n)
    gvalues = Float64[]
    for t in terms
        _hb_term_products(t) do _, _, a, b, w
            push!(gvalues, w * real(t.Y[1][a, b]))
        end
    end
    gmap = reduce(vcat, positions; init=Int[])
    target = copy(rhs)
    function residual(x)
        evaluate!(ev, x; jacobian=false)
        return ev.f .+ G * x .- target
    end
    function evaluate(x)
        evaluate!(ev, x; jacobian=true)
        combine_jacobian!(proto, ev, 0.0, 1.0)
        values_ = nonzeros(J)
        fill!(values_, 0.0)
        pv = nonzeros(proto)
        @inbounds for p in eachindex(pv)
            values_[pmap[p]] += pv[p]
        end
        @inbounds for p in eachindex(gvalues)
            values_[gmap[p]] += gvalues[p]
        end
        return ev.f .+ G * x .- target, J
    end
    scales = copy(c.row_scales)
    reference = norm(rhs ./ scales, Inf)
    cache = LinearSolveCache(; context="dc Newton Jacobian (linear blocks)")
    newton(x0) = _nl_newton(evaluate, x0, scales; analysis=:dc, atol, rtol, reference,
        maxiter, max_backtracks, residual_evaluate=residual,
        limit=(xt, xo) -> limit_step!(ev, xt, xo), linear_cache=cache)
    result, strategy, stages = try
        newton(guess), :newton, 0
    catch err
        err isa NonlinearConvergenceError || rethrow()
        x, stage = copy(guess), nothing
        for k in 1:source_steps
            target .= rhs .* (k / source_steps)
            stage = try
                newton(x)
            catch err2
                err2 isa NonlinearConvergenceError || rethrow()
                throw(NonlinearConvergenceError(:dc, :source_stepping, err2.iterations, err2.residual_norm,
                    "DC with linear blocks failed at source fraction $(k)/$(source_steps) (plain Newton: $(err.reason))"))
            end
            x = stage.x
        end
        stage, :source_stepping, source_steps
    end
    target .= rhs
    x = result.x
    _nl_stationary_branch(c, x)
    return NonlinearOperatingPoint(c, copy(x), values, residual(x), result.residual_norm,
        result.iterations, result.tolerance, strategy, stages)
end
