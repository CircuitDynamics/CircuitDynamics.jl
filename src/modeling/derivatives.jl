export constitutive_values, constitutive_energy, constitutive_dissipation

"""
    constitutive_values(model::BranchConstitutive, y) -> (; q, f, dq, df)

Evaluate a branch model at local coordinates `y` with validation: charge/flux
`q`, static `f` and their analytic Jacobians. Errors on shape mismatch,
nonfinite output or charge depending on undeclared storage coordinates.
"""
function constitutive_values(m::BranchConstitutive, y)
    length(y) == length(m.coordinates) || throw(DimensionMismatch("local coordinates do not match model"))
    x = [_transient_real(v, "constitutive coordinate") for v in y]
    q,f,dq,df = m.kernel(x)
    n,r = length(x),length(m.rows)
    size(q) == size(f) == (r,) && size(dq) == size(df) == (r,n) ||
        throw(DimensionMismatch("constitutive kernel returned inconsistent q/f/Jacobian shapes"))
    all(a->a isa AbstractArray{<:Real} && all(isfinite,a), (q,f,dq,df)) ||
        throw(DomainError(x,"constitutive q/f or analytic derivatives are nonfinite"))
    inactive = setdiff(1:n,m.storage_indices)
    all(iszero,dq[:,inactive]) ||
        throw(ArgumentError("q depends on an undeclared storage coordinate"))
    return (; q=Vector{Float64}(q), f=Vector{Float64}(f),
        dq=Matrix{Float64}(dq), df=Matrix{Float64}(df))
end
"""
    constitutive_energy(model::BranchConstitutive, y)

Stored energy (J) of a branch model at local coordinates `y` (its energy kernel).
"""
constitutive_energy(m::BranchConstitutive,y) =
    _hb_device_value(m.energy_kernel(y),"constitutive energy")
"""
    constitutive_dissipation(model::BranchConstitutive, y)

Dissipated power (W) of a branch model at local coordinates `y` (its loss kernel).
"""
constitutive_dissipation(m::BranchConstitutive,y) =
    _hb_device_value(m.loss_kernel(y),"constitutive dissipation")
