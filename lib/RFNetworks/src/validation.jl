# Scalar argument validation shared with CircuitDynamics, which imports these helpers.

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
