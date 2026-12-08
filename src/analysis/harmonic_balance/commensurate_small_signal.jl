export hb_small_signal, hb_covariance

function _hb_linearization(result)
    result.converged || throw(ArgumentError("small-signal response requires a converged result"))
    all(isfinite, result.jacobian) || throw(ArgumentError("result Jacobian must be finite"))
    factor = lu(result.jacobian; check=false)
    issuccess(factor) || throw(ArgumentError("operating-point Jacobian is singular"))
    return factor
end

"""
    hb_small_signal(result, forcing)

Linearized periodic voltage response `δx = result.jacobian \\ δsource`.
`forcing` is either a real harmonic-coordinate vector (returning a real vector)
or a node-by-harmonic Fourier matrix with real DC (returning a Fourier matrix).
Only commensurate perturbations within the retained harmonics are represented.
"""
function hb_small_signal(result::HBResult, forcing::AbstractVector{<:Real})
    length(forcing) == size(result.jacobian, 1) ||
        throw(DimensionMismatch("forcing coordinate length does not match the Jacobian"))
    rhs = [_check_real(v, "forcing"; bool=true) for v in forcing]
    response = _hb_linearization(result) \ rhs
    all(isfinite, response) || throw(DomainError(response, "small-signal response is not finite"))
    return response
end
function hb_small_signal(result::HBResult, forcing::AbstractMatrix{<:Number})
    size(forcing) == size(result.voltage) ||
        throw(DimensionMismatch("forcing Fourier matrix shape does not match the result"))
    response = hb_small_signal(result, hb_coordinates(forcing))
    return hb_coefficients(response, size(result.voltage, 1), size(result.voltage, 2)-1)
end

"""
    hb_covariance(result, forcing_covariance)

Propagate a finite real symmetric positive-semidefinite harmonic-coordinate
current covariance as `J⁻¹ C J⁻ᵀ`. This allows harmonic covariance mixing about
a periodic operating point; it does NOT model stochastic periodic device noise.
Input units/normalization are real-coordinate covariance (or consistently defined
real-coordinate spectral density), NOT RF one-sided power-wave W/Hz.
"""
function hb_covariance(result::HBResult, forcing_covariance::AbstractMatrix{<:Real})
    m = size(result.jacobian, 1)
    size(forcing_covariance) == (m, m) ||
        throw(DimensionMismatch("forcing covariance must match the real-coordinate Jacobian"))
    covariance = Matrix{Float64}(forcing_covariance)
    all(isfinite, covariance) || throw(ArgumentError("forcing covariance must be finite"))
    scale = maximum(abs, covariance)
    tolerance = 100eps(Float64)*max(scale, floatmin(Float64))
    maximum(abs, covariance-transpose(covariance)) <= tolerance ||
        throw(ArgumentError("forcing covariance must be symmetric"))
    covariance .= covariance/2 + transpose(covariance)/2
    minimum(eigvals(Symmetric(covariance))) >= -tolerance ||
        throw(ArgumentError("forcing covariance must be positive semidefinite"))
    factor = _hb_linearization(result)
    left = factor \ covariance
    mixed = transpose(factor \ transpose(left))
    all(isfinite, mixed) || throw(DomainError(mixed, "mixed covariance is not finite"))
    return Matrix(mixed/2 + transpose(mixed)/2)
end
