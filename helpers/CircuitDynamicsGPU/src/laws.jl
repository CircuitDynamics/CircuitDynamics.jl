"""Fixed-size scalar law IR shared by topology adapters and execution backends."""
struct BranchLaw{T}
    kind::Int32
    current::NTuple{16,T}
    charge::NTuple{16,T}
    current_scale::T
    voltage_scale::T
    geometric::T
    kinetic::T
    current_star::T
end

function coefficients16(::Type{T}, values, label) where T
    return ntuple(j -> j <= length(values) ? checked_cast(T, values[j], label) : zero(T), 16)
end

function adapt_law(model::CircuitDynamics.BranchConstitutive, ::Type{T}; name="model") where T
    length(model.coordinates) == 2 ||
        throw(GPUCompileError(:model, "$name: internal-state constitutive models are not supported by the first element adapters"))
    kernel = model.kernel
    z = ntuple(_ -> zero(T), 16)
    if kernel isa CircuitDynamics._CurrentChargeKernel
        law = kernel.law
        current = coefficients16(T, law.current.coefficients, "$name current coefficient")
        charge = coefficients16(T, law.charge.coefficients, "$name charge coefficient")
        charge[2] > zero(T) || throw(GPUCompileError(:precision, "$name linear charge coefficient underflowed"))
        return BranchLaw(Int32(1), current, charge,
            checked_cast(T, law.current.voltage_scale, "$name current voltage scale"; positive=true),
            checked_cast(T, law.charge.voltage_scale, "$name charge voltage scale"; positive=true),
            zero(T), zero(T), one(T))
    elseif (flux = CircuitDynamics.lc_section_descriptor(model)) !== nothing
        lg = checked_cast(T, flux.geometric_inductance, "$name geometric inductance")
        lk = checked_cast(T, flux.kinetic_inductance, "$name kinetic inductance")
        isfinite(lg + lk) && lg + lk > zero(T) ||
            throw(GPUCompileError(:precision, "$name total inductance is not representable"))
        return BranchLaw(Int32(2), z, z, one(T), one(T), lg, lk,
            checked_cast(T, flux.current_scale, "$name current scale"; positive=true))
    end
    throw(GPUCompileError(:model,
        "$name: $(typeof(kernel)) has no element-law adapter; opaque callbacks are not silently evaluated on the CPU"))
end

function linear_inductor(::Type{T}, inductance, name) where T
    z = ntuple(_ -> zero(T), 16)
    return BranchLaw(Int32(2), z, z, one(T), one(T),
        checked_cast(T, inductance, "$name inductance"; positive=true), zero(T), one(T))
end

@inline function polynomial(coefficients::NTuple{16,T}, x::T) where T
    value, derivative = zero(T), zero(T)
    for j in 16:-1:1
        derivative = muladd(derivative, x, value)
        value = muladd(value, x, coefficients[j])
    end
    return value, derivative
end

@inline function law_values(law::BranchLaw{T}, v::T, i::T) where T
    if law.kind == Int32(1)
        current, conductance = polynomial(law.current, v/law.current_scale)
        charge, capacitance = polynomial(law.charge, v/law.voltage_scale)
        return (; q=charge, f=current-i, dqv=capacitance/law.voltage_scale,
            dqi=zero(T), dfv=conductance/law.current_scale, dfi=-one(T))
    end
    ratio = i/law.current_star
    inductance = law.geometric+law.kinetic
    flux = inductance*i+law.kinetic*i*ratio*ratio/T(3)
    slope = inductance+law.kinetic*ratio*ratio
    return (; q=flux, f=-v, dqv=zero(T), dqi=slope, dfv=-one(T), dfi=zero(T))
end

@inline function law_energy(law::BranchLaw{T}, v::T, i::T) where T
    if law.kind == Int32(2)
        ratio = i/law.current_star
        return (law.geometric+law.kinetic)*i*i/T(2)+law.kinetic*i*i*ratio*ratio/T(4)
    end
    x, value = v/law.voltage_scale, zero(T)
    for j in 16:-1:1
        value = muladd(value, x, law.voltage_scale*T(j-1)/T(j)*law.charge[j])
    end
    return x*value
end

@inline function flux_current(law::BranchLaw{T}, flux::T) where T
    total = law.geometric+law.kinetic
    fraction = law.kinetic/total
    if iszero(fraction)
        return flux/total
    end
    root = sqrt(fraction)
    return T(2)*law.current_star/root*sinh(asinh(T(1.5)*root*flux/(total*law.current_star))/T(3))
end
