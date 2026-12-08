_circuit_primal(x) = x
_circuit_primal(x::ForwardDiff.Dual) = _circuit_primal(ForwardDiff.value(x))
_circuit_primal(x::Complex) = complex(_circuit_primal(real(x)), _circuit_primal(imag(x)))
_forward_scalar(::Type) = false
_forward_scalar(::Type{<:ForwardDiff.Dual}) = true
_forward_scalar(::Type{Complex{T}}) where T = _forward_scalar(T)
_circuit_finite(x) = isfinite(x)
_circuit_finite(x::ForwardDiff.Dual) =
    _circuit_finite(ForwardDiff.value(x)) && all(_circuit_finite, ForwardDiff.partials(x))
_circuit_finite(x::Complex{T}) where {T<:AbstractFloat} = isfinite(x)
_circuit_finite(x::Complex) = _circuit_finite(real(x)) && _circuit_finite(imag(x))
@inline _circuit_allfinite(a) = all(_circuit_finite, a)
@inline _circuit_allfinite(a::AbstractArray{<:AbstractFloat}) = all(isfinite, a)
@inline _circuit_allfinite(a::AbstractArray{Complex{T}}) where {T<:AbstractFloat} = all(isfinite, a)

function _hb_integer(value, name; minimum=0)
    value isa Integer && !(value isa Bool) ||
        throw(ArgumentError("$name must be an integer"))
    minimum <= value <= typemax(Int) ||
        throw(ArgumentError("$name must be between $minimum and typemax(Int)"))
    return Int(value)
end

"""
    _check_real(value, name; minimum=-Inf, strict=false, bool=false) -> Float64

The one scalar validator: a finite real at least (or, `strict`, greater than)
`minimum`, returned as `Float64`; anything else is an `ArgumentError` naming
`name`. `Bool` values are rejected unless `bool=true` (the frequency-domain
and nanowire parameters historically accepted them).
"""
function _check_real(value, name; minimum=-Inf, strict=false, bool::Bool=false)
    value isa Real && (bool || !(value isa Bool)) || throw(ArgumentError("$name must be real"))
    x = Float64(value)
    isfinite(x) || throw(ArgumentError("$name must be finite"))
    (strict ? x > minimum : x >= minimum) ||
        throw(ArgumentError("$name must be $(strict ? "greater than" : "at least") $minimum"))
    return x
end

function _hb_device_value(value, description)
    value isa Real || throw(ArgumentError("$description must return a real value"))
    x = Float64(value)
    isfinite(x) || throw(DomainError(value, "$description is not finite"))
    return x
end
