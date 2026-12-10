export matched, thru, load, short, open_circuit, transmission_line
export series_impedance, shunt_admittance, attenuator

"""
    matched(frequency; nports=1, z0=50, name="match")

Ideal matched `nports`-port (all S parameters zero).
"""
function matched(frequency::Frequency; nports::Integer=1, z0=50, name="match")
    nports > 0 || throw(ArgumentError("port count must be positive"))
    return Network(frequency, zeros(ComplexF64, nports, nports, length(frequency)); z0, name)
end

"""
    load(frequency, reflection; z0=50, name="load")

One-port with reflection coefficient `reflection` (scalar or per frequency).
"""
function load(frequency::Frequency, reflection; z0=50, name="load")
    r = reflection isa Number ? fill(reflection, length(frequency)) : reflection
    length(r) == length(frequency) || throw(DimensionMismatch("reflection count must match frequencies"))
    return Network(frequency, reshape(r, 1, 1, :); z0, name)
end

"""Ideal short one-port (`S11 = -1`)."""
short(f::Frequency; z0=50) = load(f, -1; z0, name="short")
"""Ideal open one-port (`S11 = +1`)."""
open_circuit(f::Frequency; z0=50) = load(f, 1; z0, name="open")

"""
    thru(frequency; z0=50, name="thru")

Ideal lossless two-port connection between (real) port references `z0`.
"""
function thru(frequency::Frequency; z0=50, name="thru")
    z = _impedances(z0, 2, length(frequency))
    all(isreal, z) || throw(ArgumentError("ideal thru requires real references"))
    s = zeros(ComplexF64, 2, 2, length(frequency))
    for k in 1:length(frequency)
        a, b = real(z[1, k]), real(z[2, k])
        s[1, 1, k] = (b - a) / (a + b)
        s[2, 2, k] = -s[1, 1, k]
        s[1, 2, k] = s[2, 1, k] = 2sqrt(a * b) / (a + b)
    end
    return Network(frequency, s; z0=z, name)
end

function _frequency_values(value, f::Frequency)
    values = value isa Function ? value.(f.hz) :
             value isa Number ? fill(value, length(f)) : value
    length(values) == length(f) || throw(DimensionMismatch("value count must match frequencies"))
    all(isfinite, values) || throw(ArgumentError("component values must be finite"))
    return values
end

function _abcd_network(f::Frequency, a, b, c, d; z0=50, name="")
    z = _impedances(z0, 2, length(f))
    all(isreal, z) || throw(ArgumentError("ABCD media require real port reference impedances"))
    s = zeros(ComplexF64, 2, 2, length(f))
    for k in 1:length(f)
        r1, r2 = real(z[1, k]), real(z[2, k])
        denominator = a[k] * r2 + b[k] + c[k] * r1 * r2 + d[k] * r1
        iszero(denominator) && throw(SingularException(k))
        s[1, 1, k] = (a[k] * r2 + b[k] - c[k] * r1 * r2 - d[k] * r1) / denominator
        s[2, 2, k] = (-a[k] * r2 + b[k] - c[k] * r1 * r2 + d[k] * r1) / denominator
        s[2, 1, k] = 2sqrt(r1 * r2) / denominator
        s[1, 2, k] = 2sqrt(r1 * r2) * (a[k] * d[k] - b[k] * c[k]) / denominator
    end
    return Network(f, s; z0=z, name)
end

"""Uniform line: propagation constant in 1/m and characteristic impedance in ohms."""
function transmission_line(f::Frequency, gamma, zc, distance::Real; z0=50, name="line")
    isfinite(distance) && distance >= 0 || throw(ArgumentError("distance must be finite and nonnegative"))
    g, z = _frequency_values(gamma, f), _frequency_values(zc, f)
    all(x -> real(x) > 0, z) || throw(ArgumentError("line impedance must have positive real part"))
    # The matched case avoids cosh overflow and cancellation on very lossy lines.
    refs = _impedances(z0, 2, length(f))
    if all(k -> isreal(z[k]) && refs[1, k] == refs[2, k] == z[k], 1:length(f))
        s = zeros(ComplexF64, 2, 2, length(f))
        for k in 1:length(f)
            s[1, 2, k] = s[2, 1, k] = exp(-g[k] * distance)
        end
        return Network(f, s; z0=refs, name)
    end
    a, h = cosh.(g .* distance), sinh.(g .* distance)
    return _abcd_network(f, a, z .* h, h ./ z, a; z0=refs, name)
end

"""
    series_impedance(frequency, impedance; z0=50, name="series")

Two-port with a series impedance (Ω; number, vector or callable `hz -> Z`).
"""
function series_impedance(f::Frequency, impedance; z0=50, name="series")
    z = _frequency_values(impedance, f)
    one = ones(length(f))
    return _abcd_network(f, one, z, zeros(length(f)), one; z0, name)
end

"""
    shunt_admittance(frequency, admittance; z0=50, name="shunt")

Two-port with a shunt admittance to ground (S; number, vector or callable `hz -> Y`).
"""
function shunt_admittance(f::Frequency, admittance; z0=50, name="shunt")
    y = _frequency_values(admittance, f)
    one = ones(length(f))
    return _abcd_network(f, one, zeros(length(f)), y, one; z0, name)
end

"""Matched attenuator with nonnegative insertion loss in dB."""
function attenuator(f::Frequency, loss_db; z0=50, name="attenuator")
    losses = _frequency_values(loss_db, f)
    all(x -> isreal(x) && x >= 0, losses) || throw(ArgumentError("loss must be real and nonnegative"))
    z = _impedances(z0, 2, length(f))
    all(isreal, z) && z[1, :] == z[2, :] ||
        throw(ArgumentError("matched attenuator requires equal real reference impedances"))
    s = zeros(ComplexF64, 2, 2, length(f))
    for k in 1:length(f)
        s[1, 2, k] = s[2, 1, k] = 10.0^(-losses[k] / 20)
    end
    return Network(f, s; z0=z, name)
end
