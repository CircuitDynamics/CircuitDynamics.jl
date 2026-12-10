# Circuit-level realizations of RFNetworks' vector-fitted `RationalModel`s:
# real multiports, linear-block sources and the `state_space(model; block=true)` form.

"""
    RealMultiport(model::RationalModel; energy=:unverified)

Causal state-space multiport (`E = I`) of a power-wave `:s` model with real
references, for TD/AC embedding (`state_space` realization).
"""
function RealMultiport(m::RationalModel; energy=:unverified)
    m.parameter === :s && m.s_def === :power ||
        throw(ArgumentError("RealMultiport requires a power-wave :s rational model"))
    ss = state_space(m)
    n = size(ss.A, 1)
    return RealMultiport(Matrix{Float64}(I, n, n), ss.A, ss.B, ss.C, ss.D, m.z0; energy)
end

_state_space_block(m::RationalModel) = LinearStateSpaceBlock(m)

_linear_block_ports(m::RationalModel, ::Int) = nports(m)
function _block_source_admittance(b::LinearBlock, m::RationalModel, f)
    H = rational_response(m, f)
    m.parameter === :y && return H
    return _block_s2y(b, reshape(H, size(H)..., 1), m.z0, m.s_def, f)
end
