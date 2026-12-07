# Network API and conventions

## Data and units

`Frequency(values; unit=:Hz)` or
`Frequency(start, stop, count; unit=:GHz, spacing=:linear)` constructs a
strictly increasing, finite, nonnegative grid. `:log` spacing requires positive
endpoints. Units are case-insensitive Hz/kHz/MHz/GHz/THz; `.hz` is always Hz.

`Network(frequency, s; z0=50, name="", s_def=:power)` validates and copies the
numerical data. Layout is `s[output,input,frequency]`, port indices start at 1.
Supported data precision is `ComplexF64`. Reference impedances are scalar,
a per-port vector, or a port-by-frequency matrix, always with positive real part.
Arrays in the public fields are mutable; callers must preserve these invariants
if editing them directly. A network retains its supplied `Frequency` object.

Power, pseudo and traveling wave definitions agree at real reference impedance.
For complex references they differ; choose `s_def` explicitly. Unlike upstream's
regularization of singular Z/Y matrices, singular conversions here raise a
`SingularException` rather than fabricate a finite impedance.

## Conversions

```julia
z = s2z(network)
y = s2y(network)
s = z2s(z, z0; s_def=:power)
s = y2s(y, z0; s_def=:power)
changed = renormalize(network, new_z0; s_def=:power)
```

The array versions of `s2z` and `s2y` also take `z0` and `s_def`. In-place
`s2z!`, `z2s!`, `s2y!`, `y2s!` accept
`(output, input, z0; s_def, workspace=ConversionWorkspace(nports))`.
Input and output must not alias; one workspace must not be shared by concurrent
calls. Buffers avoid per-frequency matrix allocation, but factorization and
impedance normalization may still allocate. Only `cascade!` promises zero heap
allocation after compilation for dense `ComplexF64` arrays.

Renormalization uses direct wave-coordinate transformations, so an ideal thru
does not need a singular intermediate Z or Y representation. `s2t`/`t2s` are
two-port chain scattering conversions and reject zero transfer pivots.

## Connections

- `cascade(A,B)` connects A port 2 to B port 1.
- `cascade([A,B,C])` cascades a nonempty sequence.
- `cascade!(out, A.s, B.s)` is a low-level two-port kernel. The caller supplies
  already compatible references and wave definitions; it has no network metadata.
- `connect(A,k,B,l)` leaves the remaining A ports, then the remaining B ports.
- `innerconnect(network, [(a,b), (c,d)])` connects disjoint pairs simultaneously;
  remaining ports retain their original ordering.
- `terminate(network, port, reflection=0)` attaches a one-port termination.

Frequency grids must match exactly. Connected port references must be real;
unequal references are reconciled by renormalization. Complex external
references are retained. Networks must share their wave definition; convert it
with `renormalize` first if necessary. Connections leaving zero external ports
are not represented by `Network`.

Singular feedback is an explicit error, not an automatic least-squares fallback.
Noisy topology operations use the same internal feedback equations but have
stricter reference requirements; see [noise documentation](noise.md).

## Media and analysis

`matched`, `load`, `short`, `open_circuit`, `thru`, `attenuator`,
`transmission_line`, `series_impedance`, and `shunt_admittance` construct networks.
Component values may be scalars, frequency-length vectors or functions of Hz.
Line propagation constant is in 1/m, length in m, impedance in ohms and admittance
in siemens. Media constructors use real power-wave reference impedances.

`SeriesRLC(R,L,C)` and `series_rlc(frequency, model)` add a combined series
resonator, with explicit DC behavior and resonance/loaded-Q helpers. See the
[RLC simulation guide](rlc-resonator.md) for the topology and harmonic example.

`interpolate(network, new_frequency)` performs Cartesian linear interpolation
of both S data and reference impedances. Extrapolation is rejected.
`ispassive` and `isreciprocal` check real-reference power waves, converting the
representation when needed. `s_db` returns `20log10(abs(S))`; zeros are `-Inf`.

`group_delay(network, output=2, input=1)` returns seconds using unwrapped phase
and endpoint/central differences. Sampling must be fine enough that phase
increments do not exceed pi; a zero S value has undefined phase and is rejected.

## Touchstone

`read_touchstone(path)` infers port count from `.sNp`.
`read_touchstone(io; nports, name="")` reads streams.
`write_touchstone(path_or_io, network; unit=:GHz, format=:RI)` writes 1.x.

Supported: full-matrix S data, RI/MA/DB, inline comments, multiline records and
Fortran D exponents. Two-port order is S11/S21/S12/S22; larger files use row-major
port order. Missing option lines mean the Touchstone defaults GHz/S/MA/R50.
An explicit option line must supply all five fields.

Unsupported: version-2 bracketed sections, non-S parameter files, legacy
five-column noise records, and per-frequency impedance annotations. These are
rejected, not silently treated as compatible data. A single frequency record may
span lines, but a line may not cross into the next record.

Writing needs one constant real reference impedance; renormalize explicitly
otherwise. DB output rejects zero magnitudes because they cannot be represented
as finite dB; use RI or MA. Path-based writes validate before opening the target.
