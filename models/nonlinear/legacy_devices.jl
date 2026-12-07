export AbstractNonlinearDevice, device_current, device_conductance,
       device_charge, device_capacitance, PolynomialDevice

"""
    AbstractNonlinearDevice

Extend `device_current(device, v)` and its analytic derivative
`device_conductance(device, v)` for a memoryless two-terminal device. Optionally
extend both `device_charge(device, v)` and `device_capacitance(device, v)`.
Current and charge are directed from the positive node to the negative node;
`v` is their voltage difference. All four methods must return finite real values.
The default charge and capacitance are zero. See `HBBranch`.
"""
abstract type AbstractNonlinearDevice end
"""
    device_current(device::AbstractNonlinearDevice, v) -> i

Static current (A) of a two-terminal HB device at voltage `v`, positive → negative.
"""
function device_current end
"""
    device_conductance(device::AbstractNonlinearDevice, v) -> di/dv

Analytic derivative (S) of `device_current` at `v`.
"""
function device_conductance end
"""
    device_charge(device::AbstractNonlinearDevice, v) -> q

Charge (C) of a two-terminal HB device at `v`; zero unless extended.
"""
device_charge(::AbstractNonlinearDevice, ::Real) = 0.0
"""
    device_capacitance(device::AbstractNonlinearDevice, v) -> dq/dv

Analytic derivative (F) of `device_charge` at `v`; zero unless extended.
"""
device_capacitance(::AbstractNonlinearDevice, ::Real) = 0.0

function _hb_polynomial_coefficients(coefficients, name)
    coefficients isa AbstractVector{<:Real} ||
        throw(ArgumentError("$name must be a vector of real coefficients"))
    isempty(coefficients) && throw(ArgumentError("$name must not be empty"))
    return [_hb_real(c, name) for c in coefficients]
end

"""
    PolynomialDevice(coefficients; charge_coefficients=[0.0])

Two-terminal polynomial current and charge. Coefficients are in ascending
order: `[a0, a1, a2, ...]` means `i(v) = a0 + a1*v + a2*v^2 + ...`.
Charge coefficients have the same ordering and units of coulombs/volt^power.
"""
struct PolynomialDevice <: AbstractNonlinearDevice
    coefficients::Vector{Float64}
    charge_coefficients::Vector{Float64}
    function PolynomialDevice(coefficients; charge_coefficients=[0.0])
        new(_hb_polynomial_coefficients(coefficients, "coefficients"),
            _hb_polynomial_coefficients(charge_coefficients, "charge_coefficients"))
    end
end
function _hb_polynomial(a, v)
    p, derivative = a[end], 0.0
    for j in (length(a)-1):-1:1
        derivative = muladd(derivative, v, p)
        p = muladd(p, v, a[j])
    end
    return p, derivative
end
device_current(d::PolynomialDevice, v::Real) = first(_hb_polynomial(d.coefficients, v))
device_conductance(d::PolynomialDevice, v::Real) = last(_hb_polynomial(d.coefficients, v))
device_charge(d::PolynomialDevice, v::Real) = first(_hb_polynomial(d.charge_coefficients, v))
device_capacitance(d::PolynomialDevice, v::Real) = last(_hb_polynomial(d.charge_coefficients, v))
