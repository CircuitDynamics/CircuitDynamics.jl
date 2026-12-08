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
    return [_check_real(c, name; bool=true) for c in coefficients]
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

# ---------------------------------------------------------------------------
# Two-terminal devices on the device framework: `TerminalDevice(device)` wraps
# the analytic current/charge laws (hand-written Jacobian, no ForwardDiff), so
# legacy devices run on the shared evaluator and can be placed in any circuit.

# The legacy protocol is a Float64 law with a first derivative only, so dual
# (forward-AD) states are rejected explicitly; write a `TerminalDevice`/`@device`
# for differentiable evaluation.
@inline function _legacy_values(d::AbstractNonlinearDevice, y)
    eltype(y) <: ForwardDiff.Dual && throw(ArgumentError("legacy AbstractNonlinearDevice " *
        "$(nameof(typeof(d))) supports Float64 states only; use a TerminalDevice/@device for forward AD"))
    v = Float64(y[1])-Float64(y[2])
    i = _hb_device_value(device_current(d, v), "device_current")
    q = _hb_device_value(device_charge(d, v), "device_charge")
    return v, i, q
end

function _legacy_kernel(y, d::AbstractNonlinearDevice)
    _, i, q = _legacy_values(d, y)
    return SVector(q, -q), SVector(i, -i)
end

function _legacy_jacobian(y, d::AbstractNonlinearDevice)
    v, i, q = _legacy_values(d, y)
    g = _hb_device_value(device_conductance(d, v), "device_conductance")
    c = _hb_device_value(device_capacitance(d, v), "device_capacitance")
    return SVector(q, -q), SVector(i, -i), SMatrix{2,2,Float64}(c, -c, -c, c),
        SMatrix{2,2,Float64}(g, -g, -g, g)
end

_legacy_charged(d::AbstractNonlinearDevice) =
    which(device_capacitance, Tuple{typeof(d),Float64}).sig !=
        Tuple{typeof(device_capacitance),AbstractNonlinearDevice,Real}

"""
    TerminalDevice(device::AbstractNonlinearDevice; name) -> TerminalDevice

Two-terminal (`p`, `n`) device-framework realization of a memoryless
`AbstractNonlinearDevice`: terminal currents `±device_current(v)` and charges
`±device_charge(v)` at `v = v(p)-v(n)`, with the analytic
`device_conductance`/`device_capacitance` as Jacobian. Devices that extend
`device_capacitance` store charge on `v(p,n)`. Used by the nodal `HBProblem`
frontend; place it in a circuit with `device_instance`.
"""
function TerminalDevice(device::AbstractNonlinearDevice; name=string(nameof(typeof(device))))
    charged = _legacy_charged(device)
    T = TerminalDevice{2,0,2,typeof(device),typeof(_legacy_kernel),typeof(_legacy_jacobian),Nothing}
    storage = charged ? [1.0 -1.0] : zeros(0, 2)
    range = charged ? reshape([inv(sqrt(2.0)), -inv(sqrt(2.0))], 2, 1) : zeros(2, 0)
    return T(string(name), ("p", "n"), (), device, _legacy_kernel, _legacy_jacobian, nothing,
        storage, charged ? ["v(p,n)"] : String[], charged ? [:volt] : Symbol[], range, :unverified)
end
