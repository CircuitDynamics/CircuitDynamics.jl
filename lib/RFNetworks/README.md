# RFNetworks.jl

RFNetworks is the sampled RF network layer of
[CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl). It is
developed in the same repository (`lib/RFNetworks`) and depends only on Julia's
standard libraries, so it can be used on its own for S-parameter work without
loading the circuit simulator.

Source: `lib/RFNetworks` in [CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl); home page: [CircuitDynamics/RFNetworks.jl](https://github.com/CircuitDynamics/RFNetworks.jl); docs: [circuitdynamics.github.io/RFNetworks.jl](https://circuitdynamics.github.io/RFNetworks.jl/).

It provides:

- `Frequency` grids and the `Network` type (`s[output, input, frequency]`,
  per-port and per-frequency reference impedances, power, pseudo and traveling
  wave definitions);
- S/Z/Y/T conversions (allocating and in-place with a reusable
  `ConversionWorkspace`), `renormalize`, `interpolate`, `ispassive`,
  `isreciprocal`, `s_db` and `group_delay`;
- connections: `cascade`, `connect`, `innerconnect` and `terminate`;
- ideal media: `matched`, `thru`, `load`, `short`, `open_circuit`,
  `transmission_line`, `series_impedance`, `shunt_admittance` and `attenuator`;
- Touchstone 1.x files: `read_touchstone` and `write_touchstone`;
- network noise: `NoiseNetwork` with thermal (classical and Callen-Welton),
  white, shot, flicker and user-supplied covariance models, correlated noise
  propagation through connections, noise factor and figure, and spectral
  integration;
- vector fitting: `vector_fit`, `RationalModel`, `rational_response`,
  `state_space` and passivity enforcement with `passivity_violations`.

## Installation

Julia 1.11 or newer is required. The package is not yet registered; install it
from the repository subdirectory:

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
```

From a local checkout, use `Pkg.develop(path="/path/to/CircuitDynamics.jl/lib/RFNetworks")`.

## Example

```julia
using RFNetworks

f = Frequency(0.1, 10, 201; unit=:GHz)
line = transmission_line(f, x -> 2pi * im * x / 3e8, 50, 0.03)
chain = cascade(attenuator(f, 3), line)
s2z(chain)                     # impedance parameters, ohms
group_delay(chain)             # seconds
model = vector_fit(chain; poles=8)
```

## Relationship to CircuitDynamics

`using CircuitDynamics` re-exports the complete RFNetworks API, so code written
against CircuitDynamics needs no changes. CircuitDynamics adds the circuit-level
pieces: netlist and harmonic-balance embedding of networks (`LinearBlock`,
`netlist_network`), `RealMultiport` and `LinearStateSpaceBlock` realizations of
rational models (`state_space(model; block=true)`), and port reduction
(`reduce_ports`, `compile_network`), which shares its termination machinery with
compiled circuits.

Documentation is part of the
[CircuitDynamics.jl manual](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/rf-networks/);
the [RFNetworks.jl site](https://circuitdynamics.github.io/RFNetworks.jl/) is a
short overview that links to it.

## Tests

```sh
julia --project=lib/RFNetworks -e 'using Pkg; Pkg.test()'
```

## License

BSD 3-Clause; see [LICENSE](LICENSE). The RF network conventions follow
[scikit-rf](https://github.com/scikit-rf/scikit-rf), whose copyright notice is
retained in the license file.
