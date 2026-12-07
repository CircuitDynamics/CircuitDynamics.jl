export rlc_impedance, rlc_admittance, resonance_frequency, quality_factor
export series_rlc

function _rlc_frequency(frequency::Real)
    f = Float64(frequency)
    isfinite(f) && f >= 0 || throw(ArgumentError("frequency must be finite and nonnegative"))
    return f
end

"""Undamped series resonance frequency in Hz: `1/(2pi*sqrt(L*C))`."""
function resonance_frequency(model::SeriesRLC)
    f = inv(2pi * sqrt(model.inductance) * sqrt(model.capacitance))
    isfinite(f) && f > 0 || throw(ArgumentError("resonance frequency is outside Float64 range"))
    return f
end

"""Series Q; add source/load resistances explicitly for loaded Q. Lossless Q is Inf."""
function quality_factor(model::SeriesRLC; series_resistance::Real=0)
    extra = Float64(series_resistance)
    isfinite(extra) && extra >= 0 || throw(ArgumentError("extra series resistance must be finite and nonnegative"))
    r = model.resistance + extra
    isfinite(r) || throw(ArgumentError("total resistance is outside Float64 range"))
    iszero(r) && return Inf
    q = sqrt(model.inductance) / sqrt(model.capacitance) / r
    isfinite(q) && q > 0 || throw(ArgumentError("quality factor is outside Float64 range"))
    return q
end

"""Series impedance in ohms at a positive frequency. DC is open; use admittance there."""
function rlc_impedance(model::SeriesRLC, frequency::Real)
    f = _rlc_frequency(frequency)
    f > 0 || throw(ArgumentError("series capacitor has infinite DC impedance; use rlc_admittance"))
    omega = 2pi * f
    z = complex(model.resistance, omega * model.inductance - inv(omega * model.capacitance))
    isfinite(z) || throw(ArgumentError("RLC impedance is outside Float64 range"))
    return z
end

"""Series admittance in S, including the exact DC open-circuit limit."""
function rlc_admittance(model::SeriesRLC, frequency::Real)
    f = _rlc_frequency(frequency)
    iszero(f) && return zero(ComplexF64)
    z = rlc_impedance(model, f)
    iszero(z) && throw(SingularException(1))
    y = inv(z)
    isfinite(y) || throw(ArgumentError("RLC admittance is outside Float64 range"))
    return y
end

"""
    series_rlc(frequency, model::SeriesRLC; z0=50, name="series RLC")

Two-port series R-L-C insertion. Uses a combined branch expression, retaining
finite S parameters at DC and at lossless resonance. References must be real.
"""
function series_rlc(frequency::Frequency, model::SeriesRLC; z0=50, name="series RLC")
    refs = _impedances(z0, 2, length(frequency))
    all(isreal, refs) || throw(ArgumentError("series RLC requires real reference impedances"))
    s = Array{ComplexF64,3}(undef, 2, 2, length(frequency))
    for k in 1:length(frequency)
        omega = 2pi * frequency[k]
        wc = omega * model.capacitance
        numerator = complex(0, wc)
        branch = complex(1 - (omega * model.inductance) * wc, model.resistance * wc)
        r1, r2 = real(refs[1, k]), real(refs[2, k])
        denominator = branch + (r1 + r2) * numerator
        iszero(denominator) && throw(SingularException(k))
        s[1, 1, k] = (branch + (r2 - r1) * numerator) / denominator
        s[2, 2, k] = (branch + (r1 - r2) * numerator) / denominator
        s[1, 2, k] = s[2, 1, k] = 2sqrt(r1 * r2) * numerator / denominator
    end
    return Network(frequency, s; z0=refs, name)
end
