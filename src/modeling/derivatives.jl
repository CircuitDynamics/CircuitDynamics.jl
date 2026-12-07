export constitutive_values, constitutive_energy, constitutive_dissipation

"""
    constitutive_values(model::BranchConstitutive, y) -> (; q, f, dq, df)

Evaluate a branch model at local coordinates `y` with validation: charge/flux
`q`, static `f` and their analytic Jacobians. Errors on shape mismatch,
nonfinite output or charge depending on undeclared storage coordinates.
"""
function constitutive_values(m::BranchConstitutive, y)
    length(y) == length(m.coordinates) || throw(DimensionMismatch("local coordinates do not match model"))
    all(v -> v isa Real && !(v isa Bool), y) ||
        throw(ArgumentError("constitutive coordinates must be non-Boolean real SI values"))
    all(_circuit_finite, y) || throw(DomainError(y, "nonfinite constitutive coordinates"))
    x = Vector{_nl_scalar_type(y)}(y)
    q,f,dq,df = m.kernel(x)
    n,r = length(x),length(m.rows)
    size(q) == size(f) == (r,) && size(dq) == size(df) == (r,n) ||
        throw(DimensionMismatch("constitutive kernel returned inconsistent q/f/Jacobian shapes"))
    all(a->a isa AbstractArray{<:Real} && all(_circuit_finite,a), (q,f,dq,df)) ||
        throw(DomainError(x,"constitutive q/f or analytic derivatives are nonfinite"))
    inactive = setdiff(1:n,m.storage_indices)
    all(iszero,dq[:,inactive]) ||
        throw(ArgumentError("q depends on an undeclared storage coordinate"))
    T = promote_type(eltype(x), eltype(q), eltype(f), eltype(dq), eltype(df))
    return (; q=Vector{T}(q), f=Vector{T}(f), dq=Matrix{T}(dq), df=Matrix{T}(df))
end
"""
    constitutive_energy(model::BranchConstitutive, y)

Stored energy (J) of a branch model at local coordinates `y` (its energy kernel).
"""
constitutive_energy(m::BranchConstitutive,y) =
    _constitutive_scalar(m.energy_kernel(y),"constitutive energy")
"""
    constitutive_dissipation(model::BranchConstitutive, y)

Dissipated power (W) of a branch model at local coordinates `y` (its loss kernel).
"""
constitutive_dissipation(m::BranchConstitutive,y) =
    _constitutive_scalar(m.loss_kernel(y),"constitutive dissipation")

function _constitutive_scalar(value, description)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("$description must be a non-Boolean real SI value"))
    _circuit_finite(value) || throw(DomainError(value, "nonfinite $description"))
    return convert(promote_type(Float64, typeof(value)), value)
end
