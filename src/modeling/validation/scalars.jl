function _hb_integer(value, name; minimum=0)
    value isa Integer && !(value isa Bool) ||
        throw(ArgumentError("$name must be an integer"))
    minimum <= value <= typemax(Int) ||
        throw(ArgumentError("$name must be between $minimum and typemax(Int)"))
    return Int(value)
end

function _hb_real(value, name; minimum=-Inf, strict=false)
    value isa Real || throw(ArgumentError("$name must be real"))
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
