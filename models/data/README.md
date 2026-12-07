# Model data and provenance

This directory is reserved for explicitly imported model data, not executable
definitions. No measured device data is currently shipped here. The authoritative
registry is [`../catalog.toml`](../catalog.toml); its factories are explicitly
whitelisted in [`../../src/io/catalog.jl`](../../src/io/catalog.jl). Loading a
catalog never discovers or evaluates files from this directory.

## Existing sources

- The independent RF implementation follows scikit-rf revision
  `6905f71971bddc4a28978b273cbdae44ebc6fbdb`, under BSD-3-Clause. Attribution,
  reference scope and retained redistribution conditions are in the root
  [`NOTICE`](../../NOTICE) and [`LICENSE`](../../LICENSE).
- The moving-boundary nanowire equations follow qnngroup/snspd-spice revision
  `3e8209fc50edc43d4244cbfaec15fd0e8d6c4b28`, under MIT. Its unchanged permission
  notice is [`licenses/snspd-spice-MIT.txt`](../../licenses/snspd-spice-MIT.txt).
  The compact thermal nanowire models are separate approximations; importing
  upstream parameters does not establish waveform or fabrication validation.
- Catalog defaults and illustrative example data are not measured-device fits
  or device-noise models.

## Import rules

For each future data import, retain the original source URL, author, retrieval
date, immutable revision or checksum, permission/license notice, and all required
attributions. Record SI units, reference impedances, port orientation/order,
frequency/time domain, temperature/bias conditions, validity range and processing
steps beside the data. Identify synthetic data and fitted/interpolated outputs.
Do not redistribute private, proprietary or otherwise unlicensed measurements.

Use an explicit filename through the existing IO APIs (for example
`read_touchstone`); data is never automatically a model definition. Adding an
executable factory or catalog entry requires a separate reviewed implementation,
schema/capability declarations and regression tests. Do not import arbitrary
Julia source through catalog strings, or infer passivity, stationarity, noise,
or nonlinear capabilities from a data file.
