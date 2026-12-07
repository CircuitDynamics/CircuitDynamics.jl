export model_scattering, model_noise

"""Intrinsic `output × input × frequency` scattering of the same real realization."""
function model_scattering(instance::ModelInstance, frequency::Frequency)
    m = instance.implementation
    m isa RealMultiport || throw(ArgumentError("lumped meta models must be embedded before RF analysis"))
    p, n = length(m.references), size(m.A, 1)
    response = Array{ComplexF64}(undef, p, p, length(frequency))
    for (k, f) in enumerate(frequency.hz)
        response[:, :, k] .= n == 0 ? m.D : m.C * _circuit_solve(2pi*im*f .* m.E - m.A,
            m.B, f, "real multiport") + m.D
    end
    return response
end

"""
    model_noise(instance_or_model)

Noise contribution of a model. No noise is inferred from model physics: the
current models declare none, so this raises `ArgumentError` naming the
declared noise policy (use `NoiseNetwork` for network noise).
"""
model_noise(instance::ModelInstance) =
    throw(ArgumentError("model noise is $(instance.definition.noise); no thermal/active noise is inferred"))
