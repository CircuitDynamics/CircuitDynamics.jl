# Documentation index

Start with the [project README](../README.md) (install, quick starts, feature
matrix, limitations). Exported names are grouped in the [API overview](api.md);
every export has a docstring (`?name` in the REPL).

## User guide

| Topic | Page |
|---|---|
| SPICE decks (`run_netlist`, `.model`, `.step`, `.meas`, `.raw`) and strict linear netlists | [netlists.md](netlists.md) |
| N-terminal devices: `@device`, SPICE diode/BJT/MOS/JFET/switch, behavioral sources, bypass | [devices.md](devices.md) |
| Component forms and linear folding (user components compile like built-in ones) | [components.md](components.md) |
| Catalog nonlinear primitives (diode, nonlinear capacitor, Josephson junction, kinetic inductor) | [nonlinear-models.md](nonlinear-models.md) |
| Linear catalog models (R/L/C, attenuator, amplifier, circulators) | [models-v1.md](models-v1.md) |
| Authoring components, current/charge laws and `@poly` | [component-definitions-and-lowering.md](component-definitions-and-lowering.md) |
| Hierarchical meta-components and `.subckt`-style composition | [metacomponents.md](metacomponents.md) |
| Harmonic balance (nodal, general MNA, multi-tone, linear blocks, threading) | [harmonic_balance.md](harmonic_balance.md) |
| RF networks, conversions, Touchstone | [network.md](network.md) |
| Vector fitting and passivity enforcement | [vector-fitting.md](vector-fitting.md) |
| Noise models and covariance propagation | [noise.md](noise.md) |
| Model-order reduction: exact simplification, PRIMA/SPRIM, port reduction | [network-reduction.md](network-reduction.md) |
| Projected / reduced transient models | [reduced-td.md](reduced-td.md) |
| Nonlinear LC section reduction (POD + energy sampling) | [nonlinear-section-reduction.md](nonlinear-section-reduction.md) |
| Superconducting nanowires (SNSPD, n-tron) and hotspot netlists | [nanowires.md](nanowires.md), [transient-netlists.md](transient-netlists.md) |
| Optional Symbolics/SciML backends (linear) and SciML nonlinear DAEs | [optional-linear-backends.md](optional-linear-backends.md), [sciml-nonlinear.md](sciml-nonlinear.md) |
| Worked examples (resonators, telegraph line, RLC) | [resonator-examples.md](resonator-examples.md), [rlc-resonator.md](rlc-resonator.md), [telegraph-ladder.md](telegraph-ladder.md) |

Runnable worked examples are listed in the [README](../README.md#examples)
(`examples/*.jl`); each is exercised at reduced size by `test/examples/`.

## Reference

| Topic | Page |
|---|---|
| Exported API grouped by area | [api.md](api.md) |
| Solver contracts: equations, backends, sources/initialization, errors, Newton/DC homotopy | [solvers.md](solvers.md) |
| Cross-module extension and normalization contracts | [extensions.md](extensions.md) |
| Performance evidence: scaling, nonlinear TD, sweeps, cold start, gates | [performance.md](performance.md) |
| Circuit benchmark fixtures and correctness references | [circuit-benchmarks.md](circuit-benchmarks.md) |
| LTspice comparison (generated report) and the LTspice harness | [ltspice-comparison.md](ltspice-comparison.md), [ltspice-benchmarks.md](ltspice-benchmarks.md) |

## Internals and design history

| Topic | Page |
|---|---|
| Model language and `models/` architecture (design document) | [model-language-architecture.md](model-language-architecture.md) |
| Transient feasibility study (historical; predates the adaptive nonlinear engine) | [transient-feasibility.md](transient-feasibility.md) |
| Nanowire literature and pinned SPICE source review | [nanowire-literature.md](nanowire-literature.md) |

Design documents and older reports record the state at the time they were
written; where they conflict with the user guide or `solvers.md`, the latter
describe the current code.
