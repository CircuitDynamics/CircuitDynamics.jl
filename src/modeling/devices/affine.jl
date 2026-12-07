# Exact affine tracing of device kernels (component unification, TODO/17 §2.6-2.7).
#
# A kernel is run once on tracer numbers `t = c0 + c·y` (one per local
# coordinate). Affine operations (sums, differences, products and quotients by
# constants) propagate exact coefficients; every other operation on a
# non-constant tracer poisons the result, and comparisons or conversions of a
# non-constant tracer throw `_NotAffine` (control flow must not depend on the
# state). If the probe completes, the executed path is taken for every state,
# so each unpoisoned output row equals `c0 + c·y` identically: a proof, not a
# sampling heuristic. Affine outputs with zero offset are folded into the constant
# `E`/`K` of the compiled circuit (`_linear_device_stamps`).

struct _NotAffine <: Exception
    message::String
end
Base.showerror(io::IO, e::_NotAffine) = print(io, "not affine: ", e.message)

struct _Affine{L} <: Real
    c0::Float64
    c::SVector{L,Float64}
    poisoned::Bool
end

_Affine{L}(x::Real) where {L} = _Affine{L}(Float64(x), zero(SVector{L,Float64}), false)
_Affine{L}(x::_Affine{L}) where {L} = x
@inline _aff_const(a::_Affine) = !a.poisoned && iszero(a.c)
@inline _aff_poison(::Type{_Affine{L}}) where {L} = _Affine{L}(NaN, zero(SVector{L,Float64}), true)

Base.promote_rule(::Type{_Affine{L}}, ::Type{<:Real}) where {L} = _Affine{L}
Base.convert(::Type{_Affine{L}}, x::Real) where {L} = _Affine{L}(x)
Base.convert(::Type{_Affine{L}}, x::_Affine{L}) where {L} = x
Base.zero(::Type{_Affine{L}}) where {L} = _Affine{L}(0.0)
Base.one(::Type{_Affine{L}}) where {L} = _Affine{L}(1.0)
Base.zero(::_Affine{L}) where {L} = _Affine{L}(0.0)
Base.one(::_Affine{L}) where {L} = _Affine{L}(1.0)

function _aff_value(a::_Affine)
    _aff_const(a) || throw(_NotAffine("a state-dependent value was converted to a number"))
    return a.c0
end
(::Type{T})(a::_Affine) where {T<:AbstractFloat} = T(_aff_value(a))
Base.Float64(a::_Affine) = _aff_value(a)
Base.Int(a::_Affine) = Int(_aff_value(a))
_dvalue(a::_Affine) = _aff_value(a)

Base.:+(a::_Affine{L}) where {L} = a
Base.:-(a::_Affine{L}) where {L} = _Affine{L}(-a.c0, -a.c, a.poisoned)
Base.:+(a::_Affine{L}, b::_Affine{L}) where {L} = _Affine{L}(a.c0+b.c0, a.c+b.c, a.poisoned | b.poisoned)
Base.:-(a::_Affine{L}, b::_Affine{L}) where {L} = _Affine{L}(a.c0-b.c0, a.c-b.c, a.poisoned | b.poisoned)
function Base.:*(a::_Affine{L}, b::_Affine{L}) where {L}
    (a.poisoned | b.poisoned) && return _aff_poison(_Affine{L})
    iszero(b.c) && return _Affine{L}(a.c0*b.c0, a.c*b.c0, false)
    iszero(a.c) && return _Affine{L}(a.c0*b.c0, a.c0*b.c, false)
    return _aff_poison(_Affine{L})
end
function Base.:/(a::_Affine{L}, b::_Affine{L}) where {L}
    (a.poisoned | b.poisoned | !iszero(b.c)) && return _aff_poison(_Affine{L})
    return _Affine{L}(a.c0/b.c0, a.c/b.c0, false)
end
Base.muladd(a::_Affine{L}, b::_Affine{L}, c::_Affine{L}) where {L} = a*b+c
Base.fma(a::_Affine{L}, b::_Affine{L}, c::_Affine{L}) where {L} = a*b+c
Base.inv(a::_Affine{L}) where {L} = one(a)/a
function Base.:^(a::_Affine{L}, n::Integer) where {L}
    n == 1 && return a
    n == 0 && return one(a)
    _aff_const(a) ? _Affine{L}(a.c0^n) : _aff_poison(_Affine{L})
end
Base.:^(a::_Affine{L}, b::Real) where {L} = _aff_const(a) ? _Affine{L}(a.c0^b) :
    isone(b) ? a : _aff_poison(_Affine{L})
Base.:^(a::_Affine{L}, b::_Affine{L}) where {L} = _aff_const(b) ? a^b.c0 :
    _aff_poison(_Affine{L})
Base.literal_pow(::typeof(^), a::_Affine{L}, ::Val{n}) where {L,n} = a^n

for f in (:exp, :log, :sqrt, :sin, :cos, :tan, :tanh, :sinh, :cosh, :atan, :asin, :acos,
          :expm1, :log1p, :log10, :log2, :exp2, :exp10, :abs, :abs2, :sign, :cbrt,
          :floor, :ceil, :round, :trunc, :sec, :csc, :cot, :asinh, :acosh, :atanh)
    @eval Base.$f(a::_Affine{L}) where {L} = _aff_const(a) ? _Affine{L}(Base.$f(a.c0)) :
        _aff_poison(_Affine{L})
end
Base.atan(a::_Affine{L}, b::_Affine{L}) where {L} = _aff_const(a) && _aff_const(b) ?
    _Affine{L}(atan(a.c0, b.c0)) : _aff_poison(_Affine{L})
for f in (:min, :max)
    @eval Base.$f(a::_Affine{L}, b::_Affine{L}) where {L} = _aff_const(a) && _aff_const(b) ?
        _Affine{L}(Base.$f(a.c0, b.c0)) : _aff_poison(_Affine{L})
end
Base.sincos(a::_Affine) = (sin(a), cos(a))

for f in (:<, :<=, :isless, :(==), :isequal)
    @eval function Base.$f(a::_Affine{L}, b::_Affine{L}) where {L}
        _aff_const(a) && _aff_const(b) ||
            throw(_NotAffine("the kernel branches on or compares a state-dependent value"))
        return Base.$f(a.c0, b.c0)
    end
end
Base.isfinite(a::_Affine) = a.poisoned ? true : isfinite(a.c0) && all(isfinite, a.c)
Base.isnan(a::_Affine) = !a.poisoned && (isnan(a.c0) || any(isnan, a.c))
Base.isinf(a::_Affine) = !a.poisoned && (isinf(a.c0) || any(isinf, a.c))
Base.iszero(a::_Affine) = _aff_const(a) ? iszero(a.c0) :
    throw(_NotAffine("the kernel tests a state-dependent value for zero"))
Base.signbit(a::_Affine) = signbit(_aff_value(a))
Base.hash(a::_Affine, h::UInt) = hash((a.c0, a.c, a.poisoned), h)

@inline function _aff_inputs(::Val{L}) where {L}
    return SVector{L}(ntuple(j -> _Affine{L}(0.0, SVector{L,Float64}(ntuple(k -> k == j ? 1.0 : 0.0, Val(L))), false), Val(L)))
end

# Constant local Jacobians of a fully or charge-only affine device, or the
# reason it cannot be folded.
function _terminal_affine(m::TerminalDevice{N,S,L}) where {N,S,L}
    m.limiter === nothing || return "the device declares Newton limiting"
    _device_reads_time(m) && return "the device reads the simulation time"
    event_device(m) && return "the device has transient events/modes"
    q, f = try
        m.kernel(_aff_inputs(Val(L)), m.parameters)
    catch e
        e isa InterruptException && rethrow()
        return e isa _NotAffine ? e.message :
            "the kernel is not generic in its number type ($(nameof(typeof(e))))"
    end
    (length(q) == L && length(f) == L) || return "the kernel returned the wrong number of outputs"
    rowsaffine(v) = all(i -> v[i] isa _Affine{L} || v[i] isa Real, 1:L) &&
        all(i -> !(v[i] isa _Affine) || (!v[i].poisoned && iszero(v[i].c0)), 1:L) &&
        all(i -> v[i] isa _Affine || iszero(v[i]), 1:L)
    fold_q, fold_f = rowsaffine(q), rowsaffine(f)
    fold_q || return "a charge is not an affine function (without offset) of the local coordinates"
    coeffs(v) = SMatrix{L,L,Float64}(ntuple(k -> (x = v[(k-1)%L+1]; x isa _Affine ? x.c[(k-1)÷L+1] : 0.0), Val(L*L)))
    dq = coeffs(q)
    df = fold_f ? coeffs(f) : zero(SMatrix{L,L,Float64})
    # Cross-check against the evaluated Jacobians (ForwardDiff or hand-written)
    # at the deterministic samples: identical arithmetic gives identical bits.
    for y in _terminal_samples(m; count=4)
        out = try
            _terminal_jacobian(m, y)
        catch e
            e isa DomainError || rethrow()
            continue
        end
        out[3] == dq || return "the evaluated charge Jacobian differs from the traced coefficients"
        fold_f && out[4] != df && (fold_f = false)
    end
    fold_f || (df = zero(SMatrix{L,L,Float64}))
    return (; dq=sparse(Matrix(dq)), df=sparse(Matrix(df)), fold_q=true, fold_f)
end
