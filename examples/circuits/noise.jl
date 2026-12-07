module NoiseCircuits

using CircuitDynamics
using LinearAlgebra

function noise_attenuator(frequency, temperature)
    s = zeros(ComplexF64, 2, 2, length(frequency))
    s[1, 2, :] .= 0.5
    s[2, 1, :] .= 0.5
    attenuator = NoiseNetwork(Network(frequency, s; name="matched attenuator"),
                              ThermalNoise(temperature))
    return (; s, attenuator)
end

"""Active unilateral amplifier with supplied device covariance, not ThermalNoise."""
function noise_amplifier(frequency, kT, gain, factor)
    amplifier_s = zeros(ComplexF64, 2, 2, length(frequency))
    amplifier_s[2, 1, :] .= sqrt(gain)
    amplifier = NoiseNetwork(Network(frequency, amplifier_s; name="unilateral amplifier"),
                             Diagonal([0.0, kT * gain * (factor - 1)]))
    return (; amplifier_s, amplifier)
end

end
