# Cryogenic thermal noise

```@meta
Description = "Calculate symmetrized cryogenic RF noise with the Callen-Welton model and verify a matched attenuator at equilibrium in CircuitDynamics.jl."
```

The opt-in Callen-Welton model uses symmetrized noise, including the
zero-point half photon. At thermal equilibrium a matched passive attenuator
returns the bath density when its input uses the same convention:

```@example cryogenic
using CircuitDynamics

f = Frequency([4e9, 6e9, 8e9])
bath = CallenWeltonNoise(0.020)
atten = NoiseNetwork(attenuator(f, 20), bath)
theta = thermal_noise_psd(bath, f)
output = output_noise_psd(atten; source_model=bath)
@assert isapprox(output, theta; rtol=1e-12)
(bath_density_W_per_Hz = theta,
 noise_figure_dB = noise_figure(atten; reference_model=bath))
```

The symmetrized density is not emitted heat, and the ratio is not a
photon-counting noise figure. The repository script
`cryogenic_noise.jl` example also includes an imperfect circulator and a
hotter dump load, and reports their separate contributions at the device.

See [Noise analysis](../noise.md) for conventions, or return to
[Tutorials](../examples.md).
