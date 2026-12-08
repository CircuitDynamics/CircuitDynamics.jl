# Ideal lossless transmission lines (`:T` netlist elements):
# exact linear AC admittance and method-of-characteristics transient analysis.
# Compile-time stamps (characteristic form) live in `compile_netlist`
# (`_stamp_tline!`); see the Transient analysis page of the manual ("Ideal transmission lines").

export transmission_line_block

"""Unknown indices (0 = ground) of one ideal line `T`."""
struct _TLine{T}
    name::String
    z0::T
    delay::T
    p1::Int
    n1::Int
    p2::Int
    n2::Int
    b1::Int
    b2::Int
end

function _tlines(elements, nodes, branches)
    any(e -> e.kind == :T, elements) || return _TLine{Float64}[]
    node = Dict{String,Int}(n => k for (k, n) in enumerate(nodes))
    nn = length(nodes)
    row = Dict{String,Int}(b => nn + k for (k, b) in enumerate(branches))
    index(x) = x == "0" ? 0 : node[x]
    return [_TLine(e.name, e.value, e.delay, index(e.positive), index(e.negative),
                   index(e.control_positive), index(e.control_negative),
                   row[e.name], row[_tline_port2(e.name)])
            for e in elements if e.kind == :T]
end
_tlines(c) = hasproperty(c, :netlist) && hasproperty(c, :nodes) && hasproperty(c, :branches) ?
    _tlines(c.netlist.elements, c.nodes, c.branches) : _TLine{Float64}[]
_has_tlines(c) = hasproperty(c, :netlist) && any(e -> e.kind == :T, c.netlist.elements)

@inline _tl_value(x, i) = i == 0 ? zero(eltype(x)) : x[i]
# Waves entering the line: w_k = v_k + Z0*i_k.
@inline _tl_wave1(l::_TLine, x) = _tl_value(x, l.p1) - _tl_value(x, l.n1) + l.z0 * x[l.b1]
@inline _tl_wave2(l::_TLine, x) = _tl_value(x, l.p2) - _tl_value(x, l.n2) + l.z0 * x[l.b2]

# Delayed-wave coefficients of each characteristic row: row b1 contains
# -(v2 + Z0 i2), row b2 -(v1 + Z0 i1) at DC (see `_stamp_tline!`).
function _tl_delayed_entries(l::_TLine{T}) where T
    entries = Tuple{Int,Int,T}[]
    for (row, p, n, b) in ((l.b1, l.p2, l.n2, l.b2), (l.b2, l.p1, l.n1, l.b1))
        p == 0 || push!(entries, (row, p, 1.0))
        n == 0 || push!(entries, (row, n, -1.0))
        push!(entries, (row, b, l.z0))
    end
    return entries
end

function _tl_nz_index(S::SparseMatrixCSC, i, j)
    rv = rowvals(S)
    for p in nzrange(S, j)
        rv[p] == i && return p
    end
    throw(ArgumentError("transmission-line stamp ($i, $j) missing from the sparse pattern (degenerate T line terminals?)"))
end

# ---------------------------------------------------------------------------
# Linear AC: rows b1/b2 become v1 - Z0 i1 - e^{-jωTD} w2 = 0 (and symmetric).

"""Per-frequency correction `A += (1 - e^{-jωTD})·(delayed entries)` of `K + jωE`."""
struct _TLineAC{T}
    delays::Vector{T}
    nz::Vector{Int}
    line::Vector{Int}
    value::Vector{T}
end

function _tl_ac_correction(lines::Vector{_TLine{T}}, P::SparseMatrixCSC) where T
    nz, owner, value = Int[], Int[], T[]
    for (k, l) in enumerate(lines), (i, j, v) in _tl_delayed_entries(l)
        push!(nz, _tl_nz_index(P, i, j)); push!(owner, k); push!(value, v)
    end
    return _TLineAC([l.delay for l in lines], nz, owner, value)
end

function _tl_ac_apply!(A::SparseMatrixCSC, corr::_TLineAC, f)
    values = nonzeros(A)
    @inbounds for k in eachindex(corr.nz)
        values[corr.nz[k]] += (1 - cis(-2pi * f * corr.delays[corr.line[k]])) * corr.value[k]
    end
    return A
end

function _tl_ac_apply!(A::AbstractMatrix, lines::Vector{<:_TLine}, f)
    for l in lines
        factor = 1 - cis(-2pi * f * l.delay)
        for (i, j, v) in _tl_delayed_entries(l)
            A[i, j] += factor * v
        end
    end
    return A
end

# ---------------------------------------------------------------------------
# Transient: method of characteristics.

"""
History of the waves entering every line at accepted TD points. Before the
first time the lines are in the DC state of the initial point (SPICE). Values
between accepted points are interpolated quadratically within restart
segments (never across a breakpoint or event, where waves may kink or jump),
linearly when a segment has only two points.
"""
mutable struct _TDDelays{T}
    lines::Vector{_TLine{T}}
    t::Vector{Float64}
    w::Vector{Float64}            # 2*length(lines) values per accepted point
    restarts::Vector{Int}          # indices of points that start a segment
    mindelay::Float64
    breakpoints::Int               # dynamically scheduled delay breakpoints
    max_breakpoints::Int
    wmax::Vector{Float64}          # largest |w| seen per wave (error scale)
    wave_atols::Vector{Float64}
end

function _td_wave_atols(lines, atols; defaults=nothing, vntol=1e-6)
    voltage(i) = i == 0 ? 0.0 : atols[i]
    unchanged(p,n,b) = defaults !== nothing &&
        all(i -> i == 0 || atols[i] == defaults[i],(p,n,b))
    return [unchanged(p,n,b) ? Float64(vntol) :
        _check_real(voltage(p)+voltage(n)+l.z0*atols[b],
        "wave tolerance for $(l.name)";minimum=0,strict=true)
        for l in lines for (p,n,b) in ((l.p1,l.n1,l.b1),(l.p2,l.n2,l.b2))]
end

function _TDDelays(lines::Vector{<:_TLine}, span, vntol=1e-6;
        unknown_atols=nothing, default_atols=nothing)
    mindelay = minimum(l.delay for l in lines)
    cap = 100_000 + 4 * length(lines) * ceil(Int, min(span / mindelay, 1e7))
    atols = unknown_atols === nothing ?
        fill(_check_real(vntol,"delay vntol";minimum=0,strict=true),2length(lines)) :
        _td_wave_atols(lines,unknown_atols;defaults=default_atols,vntol)
    return _TDDelays(lines, Float64[], Float64[], Int[], mindelay, 0, cap, zeros(2length(lines)), atols)
end

function _td_delay_record!(D::_TDDelays, t, x, restart::Bool)
    push!(D.t, t)
    for (m, l) in enumerate(D.lines)
        w1, w2 = _tl_wave1(l, x), _tl_wave2(l, x)
        push!(D.w, w1); push!(D.w, w2)
        D.wmax[2m-1] = max(D.wmax[2m-1], abs(w1)); D.wmax[2m] = max(D.wmax[2m], abs(w2))
    end
    (restart || length(D.t) == 1) && push!(D.restarts, length(D.t))
    return D
end

"""
Local error ratio (≤ 1 accepts) of the wave history: the waves entering the
lines are only known at accepted points and are interpolated (quadratically)
one delay later, so a trial step must resolve them like a storage state. The
interpolation error over the step is estimated from the third (second, right
after a restart) divided difference of each wave through the accepted points
of the current segment and the trial point, against
`trtol*(reltol*max|w| + wave_atol)`. The default wave floor is `vntol`;
configured unknown floors propagate through `w = v_p - v_n + Z0*i` as
`atol_p + atol_n + Z0*atol_i`.
"""
function _td_delay_ratio(D::_TDDelays, x, tnew, rel, tr)
    np = length(D.t)
    lo = D.restarts[end]
    k = np - lo + 1                      # accepted points in the segment
    k >= 2 || return 0.0
    h = tnew - D.t[np]
    ratio = 0.0
    for (m, l) in enumerate(D.lines), side in 1:2
        wn = side == 1 ? _tl_wave1(l, x) : _tl_wave2(l, x)
        j = 2m - 2 + side
        scale = tr * (rel * max(D.wmax[j], abs(wn)) + D.wave_atols[j])
        t1, t2 = D.t[np-1], D.t[np]
        w1, w2 = _tl_w(D, np-1, j), _tl_w(D, np, j)
        a = (w2 - w1) / (t2 - t1)
        b = (wn - w2) / (tnew - t2)
        dd2 = (b - a) / (tnew - t1)
        err = if k >= 3
            t0, w0 = D.t[np-2], _tl_w(D, np-2, j)
            dd2p = (a - (w1 - w0) / (t1 - t0)) / (t2 - t0)
            dd3 = (dd2 - dd2p) / (tnew - t0)
            abs(dd3) * h^3 * 6 / 16          # third derivative * h^3 / 16
        else
            abs(dd2) * h^2 * 2 / 8           # second derivative * h^2 / 8
        end
        ratio = max(ratio, err / scale)
    end
    return ratio
end
_td_delay_ratio(::Nothing, x, tnew, rel, tr) = 0.0

@inline _tl_w(D::_TDDelays, j, k) = @inbounds D.w[(j - 1) * 2 * length(D.lines) + k]

# Wave `k` (2l-1: w1 of line l, 2l: w2) at time τ.
function _td_delay_wave(D::_TDDelays, k, τ)
    t = D.t
    np = length(t)
    τ <= t[1] && return _tl_w(D, 1, k)
    τ >= t[np] && return _tl_w(D, np, k)
    j = searchsortedlast(t, τ)
    j == np && return _tl_w(D, np, k)
    # Segment [lo, hi] containing the interval [t_j, t_{j+1}].
    r = searchsortedlast(D.restarts, j)
    lo = D.restarts[r]
    hi = r < length(D.restarts) ? D.restarts[r + 1] : np
    third = j - 1 >= lo ? j - 1 : j + 2 <= hi ? j + 2 : 0
    if third == 0
        θ = (τ - t[j]) / (t[j + 1] - t[j])
        return (1 - θ) * _tl_w(D, j, k) + θ * _tl_w(D, j + 1, k)
    end
    a, b, c = third < j ? (third, j, j + 1) : (j, j + 1, third)
    w = _td_lagrange(τ, (t[a], t[b], t[c]))
    return w[1] * _tl_w(D, a, k) + w[2] * _tl_w(D, b, k) + w[3] * _tl_w(D, c, k)
end

"""Add the delayed incident waves at time `t` to the TD right-hand side."""
function _td_delay_rhs!(b, D::_TDDelays, t)
    for (m, l) in enumerate(D.lines)
        τ = t - l.delay
        b[l.b1] += _td_delay_wave(D, 2m, τ)
        b[l.b2] += _td_delay_wave(D, 2m - 1, τ)
    end
    return b
end
_td_delay_rhs!(b, ::Nothing, t) = b

# Forcing including the delayed waves (identical to `_nl_rhs!` without lines).
function _td_rhs!(b, values, laws, t, D)
    _nl_rhs!(b, values, laws, t)
    _td_delay_rhs!(b, D, t)
    all(isfinite, b) || throw(CircuitSolveError("transmission-line history overflowed at t=$t s"))
    return b
end
_td_rhs!(b, values, laws, t, ::Nothing) = _nl_rhs!(b, values, laws, t)

"""
Evaluator wrapper for circuits with ideal lines: adds the delayed-wave terms
of the characteristic rows back to `f`/`df` (`f_TD = f_DC + D x`, the delayed
waves move to the right-hand side), keeping the evaluator's sparse pattern.
"""
mutable struct _DelayEvaluator{E,M}
    inner::E
    q::Vector{Float64}
    f::Vector{Float64}
    dq::M
    df::M
    rows::Vector{Int}
    cols::Vector{Int}
    vals::Vector{Float64}
    nz::Vector{Int}
end

function _DelayEvaluator(ev, lines::Vector{<:_TLine})
    rows, cols, vals = Int[], Int[], Float64[]
    for l in lines, (i, j, v) in _tl_delayed_entries(l)
        push!(rows, i); push!(cols, j); push!(vals, v)
    end
    nz = [_tl_nz_index(ev.df, rows[k], cols[k]) for k in eachindex(rows)]
    return _DelayEvaluator(ev, ev.q, ev.f, ev.dq, ev.df, rows, cols, vals, nz)
end

function evaluate!(d::_DelayEvaluator, x::AbstractVector; jacobian::Bool=true)
    evaluate!(d.inner, x; jacobian)
    f = d.f
    @inbounds for k in eachindex(d.rows)
        f[d.rows[k]] += d.vals[k] * x[d.cols[k]]
    end
    if jacobian
        dfv = nonzeros(d.df)
        @inbounds for k in eachindex(d.nz)
            dfv[d.nz[k]] += d.vals[k]
        end
    end
    return d
end
jacobian_prototype(d::_DelayEvaluator) = jacobian_prototype(d.inner)
combine_jacobian!(J::AbstractMatrix, d::_DelayEvaluator, alpha::Real, beta::Real) =
    combine_jacobian!(J, d.inner, alpha, beta)
limit_step!(d::_DelayEvaluator, x_trial::AbstractVector, x_old::AbstractVector) =
    limit_step!(d.inner, x_trial, x_old)
_td_inner(d::_DelayEvaluator) = _td_inner(d.inner)

# ---------------------------------------------------------------------------
# Nonlinear AC / HB: the netlist `T` element is a frequency-dependent row; use
# the `LinearBlock` realization instead.

const _TLINE_HB_HINT = "ideal T lines in nonlinear AC/HB: build the line with " *
    "`transmission_line_block` (netlist resistors + a LinearBlock with closed-form Y(f)) " *
    "and pass `linear_blocks`; netlist T elements are exact in DC, linear AC and TD"

function _nl_capability(c::CompiledNonlinearCircuit, analysis::Symbol)
    analysis in (:ac, :hb) && _has_tlines(c) && throw(ArgumentError(_TLINE_HB_HINT))
    return invoke(_nl_capability, Tuple{Any,Any}, c, analysis)
end

"""
    transmission_line_block(name, port1, port2; z0, delay)

Exact frequency-domain realization of an ideal lossless line for nonlinear AC
and harmonic balance (where netlist `T` elements are rejected). Returns
`(; elements, block)`: two auxiliary resistors `R<name>#a1`, `R<name>#a2`
(value `z0`, from wave nodes `<name>#a1`/`<name>#a2` to ground) to add to the
netlist, and a 4-port `LinearBlock` (pass in `linear_blocks`) with the
closed-form admittance (θ = 2πf·delay, e = exp(-jθ))

    I(a1) = -e·(2 v2 - V(a2))/z0,   I(a2) = -e·(2 v1 - V(a1))/z0,
    i1 = (v1 - V(a1))/z0,           i2 = (v2 - V(a2))/z0,

i.e. Branin's characteristic model with wave nodes `V(a1) = e·w2`. `Y(f)` is
finite and real at DC (where it enforces `v1 = v2`, `i1 = -i2`), so DC, AC and
HB solve the same equations as the `T` element. `port1`/`port2` are node names
(port to ground) or `(positive, negative)` pairs.
"""
function transmission_line_block(name, port1, port2; z0::Real, delay::Real)
    label = lowercase(string(name))
    z = Float64(z0)
    td = Float64(delay)
    isfinite(z) && z > 0 || throw(ArgumentError("transmission line z0 must be finite and positive"))
    isfinite(td) && td > 0 || throw(ArgumentError("transmission line delay must be finite and positive"))
    pair(p) = p isa Tuple ? (string(p[1]), string(p[2])) : p isa Pair ? (string(p.first), string(p.second)) :
        (string(p), "0")
    p1, p2 = pair(port1), pair(port2)
    a1, a2 = "$(label)#a1", "$(label)#a2"
    elements = [NetlistElement("r$(label)#a1", :R, a1, "0"; value=z),
                NetlistElement("r$(label)#a2", :R, a2, "0"; value=z)]
    Y = function (f)
        e = cis(-2pi * f * td) / z
        g = 1 / z
        # Port order: a1, a2, port 1, port 2.
        return ComplexF64[0 e 0 -2e; e 0 -2e 0; -g 0 g 0; 0 -g 0 g]
    end
    block = LinearBlock(Y, [(a1, "0"), (a2, "0"), p1, p2]; name=label)
    return (; elements, block)
end

"""Structural reference paths of ideal lines (both conductors and both ports)."""
_tline_reference_edges(elements) = Tuple{String,String}[edge for e in elements if e.kind == :T
    for edge in ((e.positive, e.negative), (e.control_positive, e.control_negative),
                 (e.positive, e.control_positive), (e.negative, e.control_negative))]
