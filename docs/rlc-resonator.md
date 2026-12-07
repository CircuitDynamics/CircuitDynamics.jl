# RLC resonator simulation and performance

The [runnable example](../examples/experiments/rlc_resonator.jl) simulates a **series R-L-C
branch inserted between two 50-ohm ports**, its classical thermal noise, and the
capacitor's harmonic steady-state voltage. It is a linear lumped resonator, not a
transient solver or a nonlinear oscillator.

An [equivalent netlist example](../examples/experiments/netlist_resonator.jl) now constructs
the same topology from R/L/C cards, extracts its two-port response and simulates
explicitly driven AC and HB voltages. See [netlist documentation](netlists.md).

## Component model and frequency response

```julia
using CircuitDynamics

model = SeriesRLC(5, 1e-6, 1e-12)  # ohms, H, F
f0 = resonance_frequency(model)
frequency = Frequency(0.5 * f0, 1.5 * f0, 10001)
network = series_rlc(frequency, model; z0=50)
transmission_db = s_db(network)[2, 1, :]
```

`SeriesRLC` stores finite real R/L/C parameters: R >= 0, L > 0 and C > 0.
Its public helpers are:

- `rlc_impedance(model, frequency_hz)`: `R + im*omega*L + 1/(im*omega*C)`.
  DC impedance is infinite and rejected; use the admittance API instead.
- `rlc_admittance(model, frequency_hz)`: inverse impedance, with exactly zero
  admittance at DC. A zero impedance is a singular admittance.
- `resonance_frequency(model)`: undamped resonance in Hz.
- `quality_factor(model; series_resistance=0)`: unloaded Q, or loaded Q when the
  extra source/load series resistance is supplied. Ideal lossless Q is `Inf`.
- `series_rlc(frequency, model; z0=50)`: a two-port combined branch model.
  `z0` can be a scalar, per-port vector or port-by-frequency matrix, but must be
  real. S parameters are finite at DC and lossless resonance.

At equal real references, the branch has

```text
Zbranch = R + j(omega*L - 1/(omega*C))
S21 = S12 = 2Z0 / (2Z0 + Zbranch)
S11 = S22 = Zbranch / (2Z0 + Zbranch)
```

The two-port constructor evaluates an algebraically equivalent expression
multiplied by `j*omega*C` to retain the DC open-circuit limit without creating
infinities. At DC, S is the identity: both ports reflect, with zero transmission.

### Analytic checks

For R = 5 ohms, L = 1 microhenry, C = 1 picofarad, with 50-ohm source and load:

| Quantity | Result |
|---|---:|
| Undamped resonance `1/(2pi*sqrt(L*C))` | 159.154943 MHz |
| Unloaded Q `sqrt(L/C)/R` | 200 |
| Loaded Q `sqrt(L/C)/(R+100)` | 9.523810 |
| Peak S21 | -0.423786 dB |
| Loaded half-power bandwidth `(R+100)/(2pi*L)` | 16.711269 MHz |
| Matched-source noise figure at 290 K | 0.413927 dB |

The half-power points are relative to the lossy circuit's **own** transmission
peak, not absolute -3 dB. With `Rt = R + 2Z0`,

```text
f_lower = (sqrt(Rt^2 + 4L/C) - Rt)/(4pi*L)
f_upper = (sqrt(Rt^2 + 4L/C) + Rt)/(4pi*L)
```

The tests check both half-power points, bandwidth, passivity, reciprocity, exact
DC behavior, unequal reference impedances, and agreement with a cascade of
independent R/L/C networks. Near resonance, cascading large opposite reactances
has more roundoff than the combined expression; the measured maximum difference
on the 1,001-point test sweep was approximately 3e-14 in S.

## Noise and harmonic balance

`NoiseNetwork(network, ThermalNoise(290))` generates the passive branch's outgoing
power-wave covariance. This resonator is **reflecting**, not a matched attenuator.
With a matched source at the same temperature and a noiseless matched output
termination, output density is `kT*(1-abs2(S22))`, not universally `kT`.

The example also solves capacitor voltage for a 1 V peak Thevenin source, using
the same R/L/C parameters and both 50-ohm terminations:

```text
Ynode(omega) = j*omega*C + 1/(R+100+j*omega*L)
Isource(omega) = Vsource(omega)/(R+100+j*omega*L)
Vcapacitor/Vsource = 1/(1-omega^2*L*C+j*omega*(R+100)*C)
```

The HB Fourier coefficient for a 1 V peak cosine source is 0.5, not 1.
At resonance the capacitor voltage is **9.523810 V peak**. The tests compare
the actual HB solution against the independent closed-form transfer function
for DC, the fundamental and a third-harmonic drive, and check current residuals.
This linear circuit does not generate new harmonics.

No attempt is made to convert an infinite DC series impedance to a finite nodal
matrix: the capacitor-node formulation above has a finite DC feed conductance.

## Circuit-level speed comparison

Measured on Apple M1 Max, Julia 1.11.1 versus pinned scikit-rf 2.3.0,
Python 3.12.7, NumPy 2.5.5, SciPy 1.18.1:

| End-to-end frequency sweep | Python median | Julia median | Speedup |
|---|---:|---:|---:|
| Construct R, L, C networks and cascade all three | 23.280 ms | 15.367 ms | **1.52x** |
| Combined RLC branch, returning the full two-port network | 3.685 ms | 2.930 ms | **1.26x** |

Both sweep **100,000 points from 0.5f0 to 1.5f0**, with the same R/L/C, real
50-ohm references, and complex128/ComplexF64 data. Times are medians of 15 samples
after three warmups. Julia and Python run sequentially; BLAS threads are set to
one. Timing includes component-response calculation, network construction,
allocation and cascades. Grid construction, imports/JIT, output checks and
Touchstone writing are excluded. These are single-run results, not guaranteed
speedups on every machine.

The composed Python baseline uses scikit-rf's actual
`DefinedGammaZ0.resistor`, `.inductor`, `.capacitor` and network cascade. The
Julia baseline uses existing `series_impedance` constructors and `cascade`.
For the combined baseline, scikit-rf's `resistor` API accepts a computed complex
series impedance array; Julia uses `series_rlc`. **The 1.26x ratio compares
combined with combined, not combined Julia with composed Python.**

All four S entries at all 100,000 frequencies are checked against the analytic
branch equations in Python and against scikit-rf's generated file in Julia.
The optional parity test also checks resonance location and exact half-power
points. There is no comparative HB timing claim: scikit-rf has no matching HB
solver baseline.

### Reproduce

With the existing upstream checkout and Python benchmark environment:

```sh
julia --project=. examples/experiments/rlc_resonator.jl

# Execute sequentially to avoid CPU contention:
.venv/bin/python benchmark/rlc_reference.py --count 100000 --repeats 15
julia --startup-file=no --project=. benchmark/rlc_run.jl 100000 15
julia --startup-file=no --project=. benchmark/rlc_parity.jl
.venv/bin/python benchmark/report.py --rlc --min-speedup 1.1
```

For Python setup and the Julia executable location on the development machine,
see the [general benchmark instructions](performance.md) and [README](../README.md).
Generated timings and the large upstream sweep file live in `benchmark/results/`
and are excluded from version control. Parameter/grid mismatches are rejected by
the comparison script.

## Next step: shared transient models

The [feasibility investigation](transient-feasibility.md) proposes adapting this
same R/L/C parameter object into MNA constitutive stamps: resistive current,
capacitor charge and inductor flux. One descriptor then supplies both
`K+j*omega*E` frequency response and time-domain state equations. Its independent
ringdown/Fourier probe supports that approach; it is not a production transient
implementation or a transient performance comparison.
