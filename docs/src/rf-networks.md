# RF networks and vector fitting

```@meta
Description = "N-port RF network analysis in Julia: S/Z/Y/T conversions, complex reference impedances, cascade and connect, media, Touchstone files and passive vector fitting."
```

The network layer described on this page is the
[RFNetworks](companions.md#Packages-in-this-repository) package, developed in
this repository under `lib/RFNetworks` and re-exported by CircuitDynamics.jl:
`using CircuitDynamics` provides every function below, and `using RFNetworks`
provides the same network functions without loading the circuit simulator.
Embedding networks in circuits ([`LinearBlock`](@ref), [`netlist_network`](@ref),
`state_space(model; block=true)`) requires CircuitDynamics.jl. RFNetworks has a
home page, [CircuitDynamics/RFNetworks.jl](https://github.com/CircuitDynamics/RFNetworks.jl),
and a short documentation site,
[circuitdynamics.github.io/RFNetworks.jl](https://circuitdynamics.github.io/RFNetworks.jl/);
its code stays in `lib/RFNetworks` and its full API is documented in this manual.

The RF layer follows the conventions of [scikit-rf](https://github.com/scikit-rf/scikit-rf)
for network parameters, media and Touchstone files, with one deliberate
difference: S-parameters are indexed **`s[output_port, input_port, frequency]`**
with 1-based ports. Data are `ComplexF64`, frequencies are in hertz and
reference impedances are stored as `z0[port, frequency]`.

```julia
using CircuitDynamics

f = Frequency(1, 10, 1001; unit=:GHz)
cable = transmission_line(f, hz -> 0.15 + 2pi*im*hz/2e8, 50, 0.02)
network = cascade(cable, attenuator(f, 6))
z = s2z(network)
model = vector_fit(network; poles=8)   # causal, passive rational model
```

## Frequencies and networks

[`Frequency`](@ref)`(values; unit=:Hz)` and
`Frequency(start, stop, count; unit=:GHz, spacing=:linear)` construct a strictly
increasing, finite, nonnegative grid (`:log` spacing needs positive endpoints).
Units are Hz, kHz, MHz, GHz or THz (case-insensitive); the field `.hz` is always
in hertz.

[`Network`](@ref)`(frequency, s; z0=50, name="", s_def=:power)` validates and
copies its data. Reference impedances are a scalar, a per-port vector or a
port × frequency matrix, with positive real part. Power, pseudo and traveling
waves coincide for real references and differ for complex ones; choose
`s_def` explicitly in that case. The public array fields are mutable, and
direct edits must preserve these invariants.

## Conversions

```julia
z = s2z(network); y = s2y(network)
s = z2s(z, z0; s_def=:power); s = y2s(y, z0; s_def=:power)
changed = renormalize(network, new_z0; s_def=:power)
```

The array methods take `z0` and `s_def` as well, and in-place variants
(`s2z!`, `z2s!`, `s2y!`, `y2s!`) accept a reusable
[`ConversionWorkspace`](@ref) (not shared between concurrent calls).
[`renormalize`](@ref) works directly in wave coordinates, so an ideal thru
needs no singular intermediate Z or Y. [`s2t`](@ref) and [`t2s`](@ref) convert
two-ports to chain scattering parameters. Singular conversions raise
`SingularException`; unlike scikit-rf, no regularization is applied.

## Connections

- [`cascade`](@ref)`(A, B)` connects port 2 of `A` to port 1 of `B`;
  `cascade([A, B, C])` cascades a sequence. [`cascade!`](@ref)`(out, A.s, B.s)`
  is an allocation-free two-port kernel without network metadata.
- [`connect`](@ref)`(A, k, B, l)` keeps the remaining ports of `A`, then those
  of `B`.
- [`innerconnect`](@ref)`(network, [(a, b), (c, d)])` connects disjoint port
  pairs simultaneously.
- [`terminate`](@ref)`(network, port, reflection=0)` attaches a one-port
  termination.

Frequency grids must match exactly and networks must share their wave
definition. Connected ports need real references; unequal references are
reconciled by renormalization. Singular feedback raises an error instead of a
least-squares fallback. Noisy networks have stricter requirements; see
[Noise analysis](noise.md#Propagation-and-connections).
[`reduce_ports`](@ref) hides terminated ports exactly
(see [Model reduction](reduction.md#Network-port-reduction)).

## Media and analysis

[`matched`](@ref), [`load`](@ref), [`short`](@ref), [`open_circuit`](@ref),
[`thru`](@ref), [`attenuator`](@ref), [`transmission_line`](@ref),
[`series_impedance`](@ref) and [`shunt_admittance`](@ref) construct networks
with real power-wave references. Component values are scalars,
frequency-length vectors or functions of frequency in hertz; propagation
constants are in 1/m, lengths in m. [`SeriesRLC`](@ref) with
[`series_rlc`](@ref) builds a series resonator with resonance and loaded-Q
helpers.

- [`interpolate`](@ref)`(network, new_frequency)` interpolates S and
  references linearly in Cartesian form; extrapolation is rejected.
- [`ispassive`](@ref) and [`isreciprocal`](@ref) check real-reference power
  waves.
- [`s_db`](@ref) returns ``20\log_{10}|S|``.
- [`group_delay`](@ref)`(network, output=2, input=1)` returns seconds from the
  unwrapped phase; phase increments between samples must stay below π.

Linear netlists are converted to networks with [`netlist_network`](@ref) (see
[Julia netlists](netlists.md#RF-network-extraction)).

## Touchstone files

[`read_touchstone`](@ref)`(path)` infers the port count from the `.sNp`
extension; `read_touchstone(io; nports, name="")` reads streams.
[`write_touchstone`](@ref)`(path_or_io, network; unit=:GHz, format=:RI)` writes
Touchstone 1.x.

- **Supported:** full-matrix S data in RI, MA and DB formats, inline comments,
  multi-line records and Fortran `D` exponents. Two-ports use the order
  S11, S21, S12, S22; larger files use row-major port order. A missing option
  line means the defaults GHz, S, MA, R 50; an explicit option line must give
  all five fields.
- **Not supported** (rejected): Touchstone 2.0 keyword sections, non-S
  parameter files, noise records and per-frequency impedance annotations.
- Writing requires one constant real reference impedance; DB output rejects
  zero magnitudes.

## Vector fitting

[`vector_fit`](@ref) turns tabulated N-port data into a causal, stable
pole–residue model ([`RationalModel`](@ref)) that is evaluated exactly at any
frequency, including DC:

```julia
net = read_touchstone("filter.s2p")
model = vector_fit(net; poles=8)              # S-parameters, passivity enforced
model.rms_error, model.passive, model.perturbation
model(1.2e9)                                  # p × p response at 1.2 GHz
ss = state_space(model)                       # real (; A, B, C, D)
blk = LinearBlock(model, ["a", "out"])        # exact Y(f) in DC, AC and HB
td_block = LinearStateSpaceBlock(model)       # also usable in transient analysis
ymodel = vector_fit(net; poles=8, parameter=:y)
passivity_violations(model)                   # (; crossings, worst, frequencies)
```

**Model.** ``H(s) = \sum_k \frac{R_k}{s - p_k} + \frac{\bar R_k}{s - \bar p_k} + \sum(\text{real-pole terms}) + D + sE``
with ``s = 2\pi i f``. `poles` lists the real poles and one representative per
conjugate pair (rad/s, negative real part); `residues[:, :, k]` are the
residue matrices. Scattering models keep the network's real, constant
references. [`state_space`](@ref) returns the Gilbert realization; a nonzero
`E` has no proper realization and is rejected.

**Algorithm.** All responses share common poles. Starting poles are complex
pairs spread linearly (or logarithmically for wide bands) over the data band.
`iterations` (default 10) relaxed pole relocations (Gustavsen, 2006) follow,
with unstable poles reflected into the left half-plane, and a final linear
least-squares solve gives the residues, `D` (`asymptote=:D`, default) and
optionally `E` (`:DE`).

**Passivity.** With `passivity=true` (default) scattering models must satisfy
``\sigma_\max(S(i\omega)) \le 1`` and admittance models
``\lambda_\min(Y + Y^H) \ge 0``. Crossing frequencies come from the
eigenvalues of the Hamiltonian matrix, and the passivity measure is sampled
between them and on dense grids up to 1000× the data band. Violations are
removed by the least change of the residues, weighted by the response change
on the fitted samples, until the check passes (`passivity_iterations=50`,
`passivity_margin=1e-6`); otherwise `ArgumentError` is raised. The relative
response change is reported as `model.perturbation`.

**Accuracy** (`test/analysis/vector_fitting.jl`):

- A known 2-port admittance (one real pole, two complex pairs, 201 samples up
  to 10 GHz) is recovered to 10⁻⁹ relative.
- A lossy 5th-order L–C low-pass Touchstone file: RMS error 3·10⁻⁹ without
  passivity enforcement; with enforcement 7·10⁻⁷, perturbation 10⁻⁶ and
  ``\sigma_\max \le 1`` up to 10 THz.
- The same data scaled by 1.03 (3 % non-passive): the enforced model is
  passive, with RMS error 0.022 and perturbation 0.031.

`examples/vector_fit_touchstone.jl` in the repository fits a Touchstone file
and checks a hold-out set; `examples/diode_mixer_hb.jl` uses the fitted model
in multi-tone harmonic balance.

A small fit error does not by itself bound how far a transient simulation of
the fitted model can be from the measured hardware. The companion package
[PortEmbedCertificates.jl](companions.md#PortEmbedCertificates.jl) computes
such bounds for supported linear embeddings.

## Limitations

- Touchstone 1.x only; no calibration or de-embedding.
- Noisy connections require equal real references on connected ports.
- Interpolated network data used directly as a frequency-domain block are
  acausal between samples; fit them before transient use.
