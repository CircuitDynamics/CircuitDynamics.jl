# Native Julia noise analysis

CircuitDynamics represents **additive outgoing b-wave noise** by a proper complex
covariance, `C = E[b*b']`, in one-sided **W/Hz**. Arrays are ordered
`PORT × PORT × FREQ`, exactly like `Network.s`. Off-diagonal entries represent
correlations and are not discarded. A matrix covariance is constant over the
network frequency grid; a three-dimensional covariance must match that grid.

```julia
using CircuitDynamics

f = Frequency([1e9, 2e9, 3e9])
s = zeros(ComplexF64, 2, 2, length(f))
s[1, 2, :] .= 0.5
s[2, 1, :] .= 0.5
attenuator = NoiseNetwork(Network(f, s), ThermalNoise(290))

output_noise_psd(attenuator)                  # internal density, W/Hz
output_noise_psd(attenuator; source_temperature=290) # include matched input source
noise_factor(attenuator)                     # 4 at every frequency
noise_figure(attenuator)                     # approximately 6.02 dB
integrated_noise_power(attenuator; band=(1.5e9, 2.5e9)) # watts
```

## Models and physical assumptions

`ThermalNoise(T)` uses the exact SI Boltzmann constant,
`kB = 1.380649e-23 J/K`, and the passive-network fluctuation-dissipation relation:

```text
C = kB * T * (I - S*S')
```

Temperature is in kelvin and must be finite and nonnegative. This implementation
is the classical thermal model, not a quantum/high-frequency correction.
Every frequency slice must be passive. Thermal evaluation requires
`s_def=:power` and finite, positive, real reference impedances. Active devices
must use a supplied covariance or a custom model; they cannot use `ThermalNoise`,
even at zero temperature. Port reference impedances may differ for thermal
evaluation itself.

`CovarianceNoise(C)` and `NoiseNetwork(net, C)` validate finite Hermitian
positive-semidefinite covariance data and copy them. Validation uses relative
tolerances at the covariance's own scale, rather than an absolute tolerance that
would wrongly accept negative densities of order `1e-21 W/Hz`. Roundoff-sized
negative eigenvalues are clipped to zero. Thermal passivity is checked on the
dimensionless `I-S*S'` before scaling by `kB*T`.

Source models describe independent additive sources, not complete circuit models:

* `WhiteNoise(density)`: scalar or per-port vector in W/Hz.
* `ShotNoise(current; wave_transfer)`: current in A, current-to-b-wave amplitude
  transfer in `sqrt(ohm)`; resulting density is
  `abs2(wave_transfer) * 2*q*abs(current)` W/Hz. Both arguments may be scalars or
  per-port vectors. `q = 1.602176634e-19 C` is the exact elementary charge.
  `shot_noise_psd(current; charge=q)` returns current density in A²/Hz directly.
* `FlickerNoise(coefficient; exponent=1)`: b-wave density
  `coefficient/f^exponent` at frequency **in Hz**. The coefficient has units
  `W*Hz^(exponent-1)`. A scalar applies to every port; a vector specifies each
  port. DC is rejected, since this idealized model is singular there.
  `flicker_noise_psd(f; coefficient, exponent=1)` also supports current-noise
  coefficients in `A²*Hz^(exponent-1)`, giving A²/Hz.

An explicit current-to-wave transfer is essential: A²/Hz cannot be used as
W/Hz without a physical conversion. None of these helpers infer an impedance,
noise temperature, device bias model, or correlations.

## Propagation and connections

`propagate_covariance(H, C)` computes `H*C*H'` for an arbitrary complex linear
map. Matrix and frequency-dependent maps are supported, including a constant
matrix broadcast across a frequency-dependent covariance, and vice versa.
`propagate_covariance(H, noisy_network)` uses its internal covariance.
No coordinate or impedance conversion is implicit.

```julia
C = 1e-21 .* ComplexF64[2 im; -im 1]
H = ComplexF64[1 im]
output_covariance = propagate_covariance(H, C) # 1 × 1 covariance

two_stages = cascade(attenuator, attenuator)
connected = connect(attenuator, 2, attenuator, 1)
# Arbitrary disjoint 1-based internal port pairs:
# reduced = innerconnect(noisy_multiport, [(2, 3), (4, 5)])
```

Connections solve internal wave feedback and apply its complete linear noise
response. Two separately connected `NoiseNetwork`s have **independent** source
covariances, combined block-diagonally. Correlations within either network are
preserved, including those involved in feedback. To describe correlations
between subsystems, build one joint deterministic network with the full joint
covariance and use `innerconnect`. Every connected port must be used only once,
and at least one external port must remain.

Noise connections currently require real power waves and **equal reference
impedances on each connected pair**, at every frequency. Unequal references
are rejected explicitly; deterministic automatic renormalization is not a
valid substitute for transforming the noise covariance. Singular/ill-posed
internal connection solves are not regularized.

`linearized_covariance(J, C)` optionally solves
`J*C_out*J' = C` with a supplied nonsingular square Jacobian. It represents
`J*delta_x = eta`; use consistent real-quadrature coordinates or proper complex
amplitudes. It does not compute an operating point, construct a Jacobian, solve
harmonic balance, or represent improper complex noise/pseudo-covariance.

## Output metrics and integration

`output_noise_psd(nn, port=nports(nn))` is delivered internal density into a
matched load. Supplying `source_temperature=T` adds a single independent
matched source at `input_port=1`, with incident density `kB*T`. All other
incident waves are noiseless; load noise is not automatically included.
Delivered-power metrics require positive real power-wave references.

For a two-port, `noise_factor(nn; temperature=290)` uses matched source/load
conditions and `G = abs2(S21)`:

```text
F = 1 + C22 / (kB*T0*G)
NF_dB = 10*log10(F)
```

`noise_figure` returns NF in dB. Reference temperature must be positive.
Zero gain returns `Inf` explicitly, even when internal noise is zero, because
input SNR cannot be transmitted. This matched-source calculation is not
optimum noise factor, available gain, or noise-parameter extraction. Unilateral
matched stages recover the Friis relation, `F_total = F1 + (F2-1)/G1`.

`integrate_noise_psd(f, density; band=nothing)` integrates a nonnegative
one-sided density with the trapezoidal rule on a strictly increasing Hz grid.
Optional `(low, high)` endpoints are interpolated linearly and must be inside
the grid; there is no extrapolation. `integrated_noise_power(nn, port; band,
source_temperature, input_port)` integrates the corresponding output PSD.
A single sample or zero-width band has zero integration bandwidth.

## Extending a model

Implement the public dispatch point; the wrapper validates your result:

```julia
struct AmplifierNoise <: AbstractNoiseModel
    output_density::Float64 # W/Hz
end

function CircuitDynamics.noise_covariance(model::AmplifierNoise, net::Network)
    nports(net) == 2 || throw(ArgumentError("requires two ports"))
    C = zeros(ComplexF64, 2, 2, length(net))
    C[2, 2, :] .= model.output_density
    return C
end
```

`NoiseNetwork` stores the evaluated covariance and retains its deterministic
network by reference. Rebuild the wrapper if you change S parameters, reference
impedances, or the frequency grid. Custom supplied covariance may use the core's
other wave definitions, but its units/interpretation are the author's
responsibility; the physical thermal and delivered-power APIs remain restricted
as above.

These native routines cover linear frequency-domain noise analysis, not full
scikit-rf noise-file compatibility or nonlinear RF-noise simulation. Stochastic
sampling is deliberately omitted: no implicit/global RNG and no new dependency
are introduced. See `examples/noise.jl` and `test/noise.jl` for analytical cases.
