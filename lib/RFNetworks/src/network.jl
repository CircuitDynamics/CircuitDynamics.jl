export Frequency, Network, nports, s2z, z2s, s2y, y2s, s2t, t2s
export s2z!, z2s!, s2y!, y2s!, ConversionWorkspace, renormalize
export interpolate, ispassive, isreciprocal, s_db, group_delay

const _FREQUENCY_UNITS = Dict(:hz => 1.0, :khz => 1e3, :mhz => 1e6,
                              :ghz => 1e9, :thz => 1e12)

function _frequency_scale(unit)
    key = Symbol(lowercase(string(unit)))
    haskey(_FREQUENCY_UNITS, key) || throw(ArgumentError("unknown frequency unit: $unit"))
    return _FREQUENCY_UNITS[key]
end

"""Strictly increasing, nonnegative frequency samples, stored in Hz."""
struct Frequency
    hz::Vector{Float64}
    function Frequency(values::AbstractVector{<:Real}; unit=:Hz)
        hz = Float64.(values) .* _frequency_scale(unit)
        isempty(hz) && throw(ArgumentError("frequency grid must not be empty"))
        all(isfinite, hz) && all(>=(0), hz) ||
            throw(ArgumentError("frequencies must be finite and nonnegative"))
        all(>(0), diff(hz)) || throw(ArgumentError("frequencies must be strictly increasing"))
        new(hz)
    end
end

function Frequency(start::Real, stop::Real, count::Integer; unit=:Hz, spacing=:linear)
    count > 0 || throw(ArgumentError("frequency count must be positive"))
    if spacing == :linear
        return Frequency(collect(range(start, stop; length=count)); unit)
    elseif spacing == :log
        start > 0 && stop > 0 || throw(ArgumentError("logarithmic frequencies must be positive"))
        return Frequency(exp.(range(log(start), log(stop); length=count)); unit)
    end
    throw(ArgumentError("spacing must be :linear or :log"))
end

Base.length(f::Frequency) = length(f.hz)
Base.:(==)(a::Frequency, b::Frequency) = a.hz == b.hz
Base.getindex(f::Frequency, i::Integer) = f.hz[i]

function _check_sdef(s_def)
    s_def in (:power, :pseudo, :traveling) ||
        throw(ArgumentError("s_def must be :power, :pseudo or :traveling"))
    return s_def
end

function _impedances(z0, p, nf)
    z = if z0 isa Number
        fill(ComplexF64(z0), p, nf)
    elseif z0 isa AbstractVector
        length(z0) == p || throw(DimensionMismatch("z0 vector must have one entry per port"))
        repeat(reshape(ComplexF64.(z0), p, 1), 1, nf)
    elseif z0 isa AbstractMatrix
        size(z0) == (p, nf) || throw(DimensionMismatch("z0 matrix must be port x frequency"))
        Matrix{ComplexF64}(z0)
    else
        throw(ArgumentError("z0 must be a scalar, per-port vector or port x frequency matrix"))
    end
    all(isfinite, z) && all(x -> real(x) > 0, z) ||
        throw(ArgumentError("reference impedances must be finite with positive real parts"))
    return z
end

function _parameter_shape(s)
    ndims(s) == 3 || throw(DimensionMismatch("parameters must be port x port x frequency"))
    p, q, nf = size(s)
    p == q && p > 0 && nf > 0 || throw(DimensionMismatch("parameter slices must be nonempty and square"))
    return p, nf
end

"""RF network with `s[output_port,input_port,frequency]` and `z0[port,frequency]`."""
struct Network
    frequency::Frequency
    s::Array{ComplexF64,3}
    z0::Matrix{ComplexF64}
    name::String
    s_def::Symbol
    function Network(frequency::Frequency, s::AbstractArray{<:Number,3};
                     z0=50, name="", s_def=:power)
        p, nf = _parameter_shape(s)
        length(frequency) == nf || throw(DimensionMismatch("frequency count does not match S data"))
        all(isfinite, s) || throw(ArgumentError("S data must be finite"))
        new(frequency, Array{ComplexF64,3}(s), _impedances(z0, p, nf),
            String(name), _check_sdef(s_def))
    end
end

"""
    nports(network)

Number of ports (also defined for `NoiseNetwork`s, `RationalModel`s and the
port models of dependent packages, such as compiled port networks).
"""
nports(n::Network) = size(n.s, 1)
Base.length(n::Network) = length(n.frequency)
Base.copy(n::Network) = Network(Frequency(copy(n.frequency.hz)), n.s;
                               z0=n.z0, name=n.name, s_def=n.s_def)

function _check_frequencies(a::Network, b::Network)
    a.frequency == b.frequency || throw(ArgumentError("network frequency grids must match"))
end

"""Reusable per-frequency factorization buffers for S/Z/Y conversions."""
struct ConversionWorkspace
    a::Matrix{ComplexF64}
    b::Matrix{ComplexF64}
    function ConversionWorkspace(p::Integer)
        p > 0 || throw(ArgumentError("port count must be positive"))
        new(Matrix{ComplexF64}(undef, p, p), Matrix{ComplexF64}(undef, p, p))
    end
end

function _vi_coeffs(z, def)
    if def == :power
        r = sqrt(real(z))
        return conj(z) / r, z / r, 1 / r, -1 / r
    elseif def == :pseudo
        v = abs(z) / sqrt(real(z))
        return v, v, v / z, -v / z
    else
        v = sqrt(z)
        return v, v, 1 / v, -1 / v
    end
end

function _ab_coeffs(z, def)
    if def == :power
        f = 1 / (2sqrt(real(z)))
        return f, f * z, f, -f * conj(z)
    elseif def == :pseudo
        f = sqrt(real(z)) / (2abs(z))
        return f, f * z, f, -f * z
    else
        v = sqrt(z)
        return 1 / (2v), v / 2, 1 / (2v), -v / 2
    end
end

function _convert!(out, data, z0, s_def, workspace, kind)
    p, nf = _parameter_shape(data)
    size(out) == size(data) || throw(DimensionMismatch("output shape must match input"))
    Base.mightalias(out, data) && throw(ArgumentError("output must not alias input"))
    all(isfinite, data) || throw(ArgumentError("parameter data must be finite"))
    _check_sdef(s_def)
    z = _impedances(z0, p, nf)
    w = workspace === nothing ? ConversionWorkspace(p) : workspace
    size(w.a) == (p, p) || throw(DimensionMismatch("workspace port count does not match"))
    for k in 1:nf
        for i in 1:p
            va, vb, ia, ib = _vi_coeffs(z[i, k], s_def)
            av, ai, bv, bi = _ab_coeffs(z[i, k], s_def)
            for j in 1:p
                d = i == j
                x = data[i, j, k]
                if kind == :s2z
                    w.a[i, j] = d * ia + ib * x
                    w.b[i, j] = d * va + vb * x
                elseif kind == :s2y
                    w.a[i, j] = d * va + vb * x
                    w.b[i, j] = d * ia + ib * x
                elseif kind == :z2s
                    w.a[i, j] = av * x + d * ai
                    w.b[i, j] = bv * x + d * bi
                else
                    w.a[i, j] = d * av + ai * x
                    w.b[i, j] = d * bv + bi * x
                end
            end
        end
        rdiv!(w.b, lu!(w.a))
        copyto!(@view(out[:, :, k]), w.b)
    end
    all(isfinite, out) || throw(ArgumentError("conversion produced nonfinite data"))
    return out
end

for op in (:s2z, :z2s, :s2y, :y2s)
    inplace = Symbol(op, :!)
    @eval begin
        function $inplace(out::AbstractArray{<:Complex,3}, data::AbstractArray{<:Number,3},
                          z0=50; s_def=:power, workspace=nothing)
            _convert!(out, data, z0, s_def, workspace, $(QuoteNode(op)))
        end
        function $op(data::AbstractArray{<:Number,3}, z0=50; s_def=:power)
            out = Array{ComplexF64,3}(undef, size(data))
            $inplace(out, data, z0; s_def)
        end
    end
end

s2z(n::Network) = s2z(n.s, n.z0; s_def=n.s_def)
s2y(n::Network) = s2y(n.s, n.z0; s_def=n.s_def)

"""
    s2z(data, z0=50; s_def=:power) / s2z(network)

Convert S parameters (`[out, in, frequency]`) to impedance parameters (Ω) for
reference impedances `z0` (scalar, per port or `[port, frequency]`) and wave
definition `s_def` (`:power`, `:pseudo`, `:traveling`). Singular conversions
raise; see `s2z!` for the in-place form.
"""
s2z
"""
    s2y(data, z0=50; s_def=:power) / s2y(network)

Convert S parameters to admittance parameters (S); see `s2z` for conventions.
"""
s2y
"""
    z2s(data, z0=50; s_def=:power)

Convert impedance parameters (Ω) to S parameters; see `s2z` for conventions.
"""
z2s
"""
    y2s(data, z0=50; s_def=:power)

Convert admittance parameters (S) to S parameters; see `s2z` for conventions.
"""
y2s
"""
    s2z!(out, data, z0=50; s_def=:power, workspace=nothing)

In-place `s2z` into the complex array `out`; pass a `ConversionWorkspace` to
avoid allocation. `s2y!`, `z2s!` and `y2s!` are the corresponding in-place forms.
"""
s2z!
"""In-place `s2y`; see `s2z!`."""
s2y!
"""In-place `z2s`; see `s2z!`."""
z2s!
"""In-place `y2s`; see `s2z!`."""
y2s!

"""Change reference impedances or wave definition without converting through singular Z/Y."""
function renormalize(n::Network, z0; s_def=n.s_def)
    _check_sdef(s_def)
    p, nf = nports(n), length(n)
    z = _impedances(z0, p, nf)
    out = similar(n.s)
    w = ConversionWorkspace(p)
    for k in 1:nf
        for i in 1:p
            va, vb, ia, ib = _vi_coeffs(n.z0[i, k], n.s_def)
            av, ai, bv, bi = _ab_coeffs(z[i, k], s_def)
            aa, ab = av * va + ai * ia, av * vb + ai * ib
            ba, bb = bv * va + bi * ia, bv * vb + bi * ib
            for j in 1:p
                w.a[i, j] = (i == j) * aa + ab * n.s[i, j, k]
                w.b[i, j] = (i == j) * ba + bb * n.s[i, j, k]
            end
        end
        rdiv!(w.b, lu!(w.a))
        copyto!(@view(out[:, :, k]), w.b)
    end
    return Network(n.frequency, out; z0=z, name=n.name, s_def)
end

"""
    s2t(s) / s2t(network)

Two-port S parameters to chain (T) parameters, so cascades multiply as
`T = T₁T₂`. Requires `S21 ≠ 0`; see `t2s`.
"""
function s2t(s::AbstractArray{<:Number,3})
    _parameter_shape(s)
    size(s, 1) == 2 || throw(ArgumentError("s2t requires a two-port"))
    all(isfinite, s) || throw(ArgumentError("S data must be finite"))
    t = Array{ComplexF64,3}(undef, size(s))
    for k in axes(s, 3)
        s[2, 1, k] != 0 || throw(SingularException(k))
        t[1, 1, k] = s[1, 2, k] - s[1, 1, k] * s[2, 2, k] / s[2, 1, k]
        t[1, 2, k] = s[1, 1, k] / s[2, 1, k]
        t[2, 1, k] = -s[2, 2, k] / s[2, 1, k]
        t[2, 2, k] = 1 / s[2, 1, k]
    end
    all(isfinite, t) || throw(ArgumentError("chain conversion produced nonfinite data"))
    return t
end

"""
    t2s(t)

Two-port chain (T) parameters back to S parameters (inverse of `s2t`).
"""
function t2s(t::AbstractArray{<:Number,3})
    _parameter_shape(t)
    size(t, 1) == 2 || throw(ArgumentError("t2s requires a two-port"))
    all(isfinite, t) || throw(ArgumentError("chain data must be finite"))
    s = Array{ComplexF64,3}(undef, size(t))
    for k in axes(t, 3)
        t[2, 2, k] != 0 || throw(SingularException(k))
        s[1, 1, k] = t[1, 2, k] / t[2, 2, k]
        s[1, 2, k] = t[1, 1, k] - t[1, 2, k] * t[2, 1, k] / t[2, 2, k]
        s[2, 1, k] = 1 / t[2, 2, k]
        s[2, 2, k] = -t[2, 1, k] / t[2, 2, k]
    end
    all(isfinite, s) || throw(ArgumentError("chain conversion produced nonfinite data"))
    return s
end

s2t(n::Network) = s2t(n.s)
"""
    s_db(network)

S-parameter magnitudes in dB, `20 log10 |S|`, same `[out, in, frequency]` layout.
"""
s_db(n::Network) = 20 .* log10.(abs.(n.s))

"""
    ispassive(network; atol=1e-12)

`true` when the largest singular value of the power-wave S matrix (renormalized
to the real parts of `z0`) is at most `1 + atol` at every frequency.
"""
function ispassive(n::Network; atol=1e-12)
    atol >= 0 && isfinite(atol) || throw(ArgumentError("atol must be finite and nonnegative"))
    power = renormalize(n, real.(n.z0); s_def=:power)
    return all(k -> opnorm(@view(power.s[:, :, k])) <= 1 + atol, 1:length(n))
end

"""
    isreciprocal(network; atol=1e-12)

`true` when the power-wave S matrix is symmetric within `atol` at every frequency.
"""
function isreciprocal(n::Network; atol=1e-12)
    atol >= 0 && isfinite(atol) || throw(ArgumentError("atol must be finite and nonnegative"))
    power = renormalize(n, real.(n.z0); s_def=:power)
    return all(k -> isapprox(power.s[:, :, k], transpose(power.s[:, :, k]); atol, rtol=0),
               1:length(n))
end

"""Cartesian linear S interpolation. Out-of-band requests are errors."""
function interpolate(n::Network, frequency::Frequency)
    f, g = n.frequency.hz, frequency.hz
    first(g) >= first(f) && last(g) <= last(f) ||
        throw(ArgumentError("interpolation would extrapolate"))
    s = Array{ComplexF64,3}(undef, nports(n), nports(n), length(g))
    z = Matrix{ComplexF64}(undef, nports(n), length(g))
    for (k, x) in enumerate(g)
        i = searchsortedlast(f, x)
        if i == length(f) || x == f[i]
            s[:, :, k] .= @view n.s[:, :, i]
            z[:, k] .= @view n.z0[:, i]
        else
            a = (x - f[i]) / (f[i + 1] - f[i])
            s[:, :, k] .= (1 - a) .* @view(n.s[:, :, i]) .+ a .* @view(n.s[:, :, i + 1])
            z[:, k] .= (1 - a) .* @view(n.z0[:, i]) .+ a .* @view(n.z0[:, i + 1])
        end
    end
    return Network(frequency, s; z0=z, name=n.name, s_def=n.s_def)
end

"""Phase-derived group delay in seconds, using endpoint/central differences."""
function group_delay(n::Network, output::Integer=2, input::Integer=1)
    1 <= output <= nports(n) && 1 <= input <= nports(n) || throw(BoundsError(n.s))
    length(n) >= 2 || throw(ArgumentError("group delay requires at least two frequencies"))
    values = n.s[output, input, :]
    all(x -> !iszero(x), values) || throw(ArgumentError("phase is undefined at zero transmission"))
    phase = angle.(values)
    for k in 2:length(phase)
        phase[k] = phase[k - 1] + mod(phase[k] - phase[k - 1] + pi, 2pi) - pi
    end
    delay = similar(phase)
    for k in eachindex(phase)
        a, b = max(1, k - 1), min(length(phase), k + 1)
        delay[k] = -(phase[b] - phase[a]) / (2pi * (n.frequency[b] - n.frequency[a]))
    end
    return delay
end
