export VoltagePolynomial, CurrentChargeLaw, compile_current_charge, current_charge_values

"""
An explicitly unit-tagged polynomial in x=v/voltage_scale. Coefficients are in
amperes for :current or coulombs for :charge, ordered [constant, linear, ...].
The supported passive subset is odd powers through degree 15, nonnegative
coefficients, and a strictly positive linear charge coefficient. No expression
evaluation, callbacks, hysteresis, or voltage-dependent topology is accepted.
"""
struct VoltagePolynomial{N}
    quantity::Symbol
    coefficients::NTuple{N,Float64}
    voltage_scale::Float64
    function VoltagePolynomial(quantity::Symbol, coefficients; voltage_scale=SIValue(1, :volt))
        quantity in (:current, :charge) || throw(ArgumentError("polynomial quantity must be current or charge"))
        unit = quantity == :current ? :ampere : :coulomb
        voltage_scale isa SIValue && voltage_scale.unit != :volt &&
            throw(ArgumentError("voltage_scale must have volt units"))
        scale = _transient_real(voltage_scale isa SIValue ? voltage_scale.value : voltage_scale,
            "voltage scale"; minimum=0, strict=true)
        coefficients isa Union{AbstractVector,Tuple} ||
            throw(ArgumentError("coefficients must be an explicit vector or tuple"))
        1 <= length(coefficients) <= 16 || throw(ArgumentError("supported polynomial degree is at most 15"))
        values = Float64[]
        for (j, coefficient) in enumerate(coefficients)
            coefficient isa SIValue && coefficient.unit != unit &&
                throw(ArgumentError("coefficient $j must have $unit units"))
            value = _transient_real(coefficient isa SIValue ? coefficient.value : coefficient,
                "polynomial coefficient"; minimum=0)
            iseven(j-1) && !iszero(value) &&
                throw(ArgumentError("only odd polynomial powers are supported"))
            push!(values, value)
        end
        while length(values) > 1 && iszero(last(values))
            pop!(values)
        end
        quantity == :charge && (length(values) < 2 || values[2] <= 0) &&
            throw(ArgumentError("charge requires a positive linear coefficient"))
        new{length(values)}(quantity, Tuple(values), scale)
    end
end

"""Author one oriented branch law i=I(v)+dQ(v)/dt; Q is charge, not capacitance."""
struct CurrentChargeLaw{I<:VoltagePolynomial,Q<:VoltagePolynomial}
    current::I
    charge::Q
    function CurrentChargeLaw(; current=VoltagePolynomial(:current, [0.0]), charge)
        current isa VoltagePolynomial && charge isa VoltagePolynomial ||
            throw(ArgumentError("current and charge must be explicit VoltagePolynomial laws"))
        current.quantity == :current && charge.quantity == :charge ||
            throw(ArgumentError("current/charge polynomial quantities are reversed"))
        new{typeof(current),typeof(charge)}(current, charge)
    end
end

function _law_horner(coefficients, x)
    value = 0.0
    for j in length(coefficients):-1:1
        value = muladd(value, x, coefficients[j])
    end
    return value
end
_law_derivative(p::VoltagePolynomial) =
    Tuple((k*p.coefficients[k+1])/p.voltage_scale for k in 1:length(p.coefficients)-1)
_law_energy(p::VoltagePolynomial) =
    Tuple(k == 0 ? 0.0 : p.voltage_scale*(k/(k+1))*p.coefficients[k+1]
        for k in 0:length(p.coefficients)-1)

struct _CurrentChargeKernel{L<:CurrentChargeLaw,NI,NQ,NE} <: Function
    law::L
    dcurrent::NTuple{NI,Float64}
    dcharge::NTuple{NQ,Float64}
    energy::NTuple{NE,Float64}
    affine::Bool
    function _CurrentChargeKernel(law::CurrentChargeLaw)
        di, dq, e = _law_derivative(law.current), _law_derivative(law.charge), _law_energy(law.charge)
        all(isfinite, (di..., dq..., e...)) && first(dq) > 0 ||
            throw(ArgumentError("compiled coefficients must be finite with a representable positive linear capacitance"))
        new{typeof(law),length(di),length(dq),length(e)}(law, di, dq, e,
            length(law.current.coefficients) <= 2 && length(law.charge.coefficients) == 2)
    end
end

function _current_charge_qi(k::_CurrentChargeKernel, v)
    xi, xq = v/k.law.current.voltage_scale, v/k.law.charge.voltage_scale
    current, charge = _law_horner(k.law.current.coefficients, xi), _law_horner(k.law.charge.coefficients, xq)
    conductance, capacitance = _law_horner(k.dcurrent, xi), _law_horner(k.dcharge, xq)
    all(isfinite, (current, charge, conductance, capacitance)) ||
        throw(DomainError(v, "current/charge law overflow"))
    capacitance > 0 || throw(DomainError(v, "differential capacitance is not positive"))
    return (; current, charge, conductance, capacitance)
end

function _current_charge_energy(k::_CurrentChargeKernel, v)
    x = v/k.law.charge.voltage_scale
    return _hb_device_value(x*_law_horner(k.energy, x), "current/charge energy")
end

function _current_charge_loss(k::_CurrentChargeKernel, v)
    x = v/k.law.current.voltage_scale
    return _hb_device_value(v*_law_horner(k.law.current.coefficients, x), "current/charge dissipation")
end

function _current_charge_values(k::_CurrentChargeKernel, v)
    qi = _current_charge_qi(k, v)
    return (; qi..., energy=_current_charge_energy(k, v), dissipation=_current_charge_loss(k, v))
end

function (k::_CurrentChargeKernel)(y)
    v = _current_charge_qi(k, y[1])
    return SVector(v.charge), SVector(v.current-y[2]),
        SMatrix{1,2,Float64}(v.capacitance, 0.0), SMatrix{1,2,Float64}(v.conductance, -1.0)
end

"""
Compile immutable polynomial coefficients/analytic derivatives once into numerical
Horner kernels and the shared storage/static BranchConstitutive IR. All analyses
use q=Q(v), f=I(v)-i. Energy is the analytic integral ∫v dQ, loss is v*I.
"""
function compile_current_charge(law::CurrentChargeLaw)
    kernel = _CurrentChargeKernel(law)
    return BranchConstitutive([_nl_v(), _nl_i()], [_nl_i()], [_nl_q()], [1], kernel;
        energy_kernel=y->_current_charge_energy(kernel, y[1]),
        loss_kernel=y->_current_charge_loss(kernel, y[1]),
        energy=all(iszero, law.current.coefficients) ? :lossless : :passive)
end

"""Evaluate an already compiled current/charge law, including physical energy/loss."""
function current_charge_values(model::BranchConstitutive, voltage)
    model.kernel isa _CurrentChargeKernel || throw(ArgumentError("model was not compiled from a CurrentChargeLaw"))
    v = _transient_real(voltage, "branch voltage")
    return _current_charge_values(model.kernel, v)
end

_is_affine_current_charge(model::BranchConstitutive) =
    model.kernel isa _CurrentChargeKernel && model.kernel.affine

function _current_charge_affine_matrices(model::BranchConstitutive)
    _is_affine_current_charge(model) || throw(ArgumentError("current/charge law is not affine"))
    k = model.kernel
    conductance = isempty(k.dcurrent) ? 0.0 : first(k.dcurrent)
    return reshape([first(k.dcharge), 0.0], 1, 2), reshape([conductance, -1.0], 1, 2)
end
