"""
    HBProblem(f0, harmonics, linear::Network, source; devices=HBBranch[])

Use an N-port's port admittance as the HB linear nodal embedding. The network
must cover DC through `harmonics*f0`; interpolation is Cartesian linear in S,
not a causal model fit. Port currents enter the linear network.
"""
function HBProblem(f0::Real, harmonics::Integer, linear::Network,
                   source::AbstractMatrix{<:Number}; devices=HBBranch[])
    isfinite(f0) && f0 > 0 || throw(ArgumentError("fundamental frequency must be finite and positive"))
    harmonics >= 0 || throw(ArgumentError("harmonic count must be nonnegative"))
    grid = Frequency(collect(0:harmonics) .* f0)
    embedding = s2y(interpolate(linear, grid))
    return HBProblem(f0, harmonics, embedding, source; devices)
end
