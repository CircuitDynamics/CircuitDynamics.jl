using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "circuits", "noise.jl"))
using .NoiseCircuits: noise_attenuator, noise_amplifier

f = Frequency([1e9, 2e9, 3e9])
temperature = 290.0
kT = 1.380649e-23 * temperature
s, attenuator = noise_attenuator(f, temperature)
pair = cascade(attenuator, attenuator)

@printf("Single-stage noise figure: %.3f dB\n", noise_figure(attenuator)[1])
@printf("Two-stage noise figure: %.3f dB\n", noise_figure(pair)[1])
@printf("Internal output density: %.6e W/Hz\n", output_noise_psd(attenuator)[1])
@printf("Output with a 290 K source: %.6e W/Hz (kT = %.6e)\n",
        output_noise_psd(attenuator; source_temperature=temperature)[1], kT)
@printf("Internal noise in 1 GHz bandwidth: %.6e W\n",
        integrated_noise_power(attenuator; band=(1.5e9, 2.5e9)))

gain, factor = 10.0, 2.0
amplifier_s, amplifier = noise_amplifier(f, kT, gain, factor)
chain = cascade(amplifier, attenuator)
friis = factor + (noise_factor(attenuator)[1] - 1) / gain
@printf("Amplifier + attenuator factor: %.3f (Friis: %.3f)\n",
        noise_factor(chain)[1], friis)

correlated = kT .* ComplexF64[2 im; -im 1]
transfer = ComplexF64[1 im]
@printf("Correlated source after a linear combiner: %.6e W/Hz\n",
        real(propagate_covariance(transfer, correlated)[1, 1]))

current_source = ShotNoise(1e-3; wave_transfer=sqrt(50.0))
shot = NoiseNetwork(matched(f), current_source)
@printf("1 mA shot source, explicit sqrt(50 ohm) wave transfer: %.6e W/Hz\n",
        output_noise_psd(shot)[1])
