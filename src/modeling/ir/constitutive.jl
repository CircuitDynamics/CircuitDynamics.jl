export AbstractConstitutiveModel, ConstitutiveQuantity

"""
    AbstractConstitutiveModel

Supertype of constitutive device IR (e.g. `BranchConstitutive`): local
coordinates, charge/flux `q` and static `f` kernels lowered into the MNA DAE
`d q(x)/dt + f(x) = b(t)`.
"""
abstract type AbstractConstitutiveModel end

"""A named physical coordinate or equation quantity, with its SI unit."""
struct ConstitutiveQuantity
    name::String
    quantity::Symbol
    unit::Symbol
    function ConstitutiveQuantity(name, quantity::Symbol, unit::Symbol)
        allowed = Dict(:voltage=>:volt, :current=>:ampere, :phase=>:radian,
            :charge=>:coulomb, :flux=>:weber)
        get(allowed, quantity, nothing) == unit ||
            throw(ArgumentError("inconsistent constitutive quantity/unit $quantity/$unit"))
        label = _netlist_name(name, "constitutive quantity")
        new(label, quantity, unit)
    end
end
_nl_v() = ConstitutiveQuantity("voltage",:voltage,:volt)
_nl_i() = ConstitutiveQuantity("current",:current,:ampere)
_nl_q() = ConstitutiveQuantity("charge",:charge,:coulomb)
_nl_flux() = ConstitutiveQuantity("flux",:flux,:weber)
