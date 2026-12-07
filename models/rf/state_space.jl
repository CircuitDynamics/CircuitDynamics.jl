export RealMultiport

"""
Real causal multiport `E*zdot=A*z+B*a`, `b=C*z+D*a`.

References are fixed positive real ohms; incident/outgoing waves are sqrt(watts).
Zero states are legitimate. E must be invertible when states exist. A promised
passive/lossless energy contract needs a checked quadratic storage certificate.
External realizations also supply a quadratic reservoir exchange in incident
waves; no noise is inferred from any of these contracts.
"""
struct RealMultiport
    E::Matrix{Float64}
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    references::Vector{Float64}
    state_names::Vector{String}
    state_units::Vector{Symbol}
    energy::Symbol
    storage::Union{Nothing,Matrix{Float64}}
    supply::Matrix{Float64}
    dissipation::Union{Nothing,Matrix{Float64}}
    stable::Bool
    function RealMultiport(E, A, B, C, D, references; energy=:unverified,
                           storage=nothing, supply=nothing, stable=true,
                           state_names=nothing, state_units=nothing)
        all(x -> x isa AbstractMatrix{<:Real}, (E, A, B, C, D)) ||
            throw(ArgumentError("state-space matrices must be real matrices"))
        any(matrix -> any(x -> x isa Bool, matrix), (E, A, B, C, D)) &&
            throw(ArgumentError("state-space data must be numerical, not boolean"))
        stable isa Bool || throw(ArgumentError("stable must be a boolean contract"))
        e, a, b, c, d = Matrix{Float64}.((E, A, B, C, D))
        n, p = size(a, 1), size(d, 1)
        p > 0 && size(a) == size(e) == (n, n) && size(b) == (n, p) &&
            size(c) == (p, n) && size(d) == (p, p) ||
            throw(DimensionMismatch("inconsistent real multiport state/port shapes"))
        all(x -> all(isfinite, x), (e, a, b, c, d)) ||
            throw(ArgumentError("state-space data must be finite"))
        refs = [_transient_real(x, "wave reference"; minimum=0, strict=true) for x in references]
        length(refs) == p || throw(DimensionMismatch("one reference is required per port"))
        names = state_names === nothing ? ["z$j" for j in 1:n] : [_meta_name(x, "model state") for x in state_names]
        units = state_units === nothing ? fill(:unspecified, n) : Symbol.(state_units)
        length(names) == length(units) == n && allunique(names) ||
            throw(ArgumentError("state names/units must match the state count and names must be unique"))
        energy in (:unverified, :passive, :lossless, :external) ||
            throw(ArgumentError("unknown energy contract $energy"))
        f, g = copy(a), copy(b)
        if n > 0
            factor = _transient_factor(e, "multiport E"; check_rank=true)
            f, g = _transient_solve(factor, a), _transient_solve(factor, b)
            stable && maximum(real, eigvals(f)) >= 0 &&
                throw(ArgumentError("a stable multiport requires strictly left-half-plane poles"))
        end
        q = storage === nothing ? (n == 0 ? zeros(0, 0) : nothing) : Matrix{Float64}(storage)
        q === nothing || (size(q) == (n, n) && all(isfinite, q)) ||
            throw(DimensionMismatch("quadratic storage must match the states and be finite"))
        q === nothing || _model_psd(q, "quadratic storage")
        r = supply === nothing ? zeros(p, p) : Matrix{Float64}(supply)
        size(r) == (p, p) && all(isfinite, r) && r ≈ transpose(r) ||
            throw(ArgumentError("reservoir supply matrix must be finite, symmetric and port-sized"))
        energy in (:passive, :lossless) && any(!iszero, r) &&
            throw(ArgumentError("a passive contract cannot use an external energy supply"))
        dissipation = nothing
        if energy != :unverified
            q === nothing && throw(ArgumentError("verified energy contracts require a storage certificate"))
            zz = -transpose(c) * c - (q*f + transpose(f)*q) / 2
            za = -transpose(c) * d - q*g / 2
            aa = Matrix{Float64}(I, p, p) - transpose(d)*d + r
            dissipation = [zz za; transpose(za) aa]
            _model_psd(dissipation, "RF/storage/reservoir energy certificate")
            if energy == :lossless
                maximum(abs, dissipation; init=0.0) <= 128eps(Float64) *
                    max(1, maximum(abs, d)) || throw(ArgumentError("lossless certificate has nonzero dissipation"))
            end
        end
        new(e, a, b, c, d, refs, names, units, energy, q, r, dissipation, stable)
    end
end

_copy_multiport(m::RealMultiport) = RealMultiport(m.E, m.A, m.B, m.C, m.D, m.references;
    energy=m.energy, storage=m.storage, supply=m.supply, stable=m.stable,
    state_names=m.state_names, state_units=m.state_units)
