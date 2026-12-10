# Design records

These documents record design investigations behind CircuitDynamics.jl. They
are written for contributors and are kept as dated records: each describes the
code and the options considered when it was written, and parts of it may since
have been implemented differently or superseded. The
[user manual](https://circuitdynamics.github.io/CircuitDynamics.jl/) describes
the current behaviour.

| Record | Date | Subject |
|---|---|---|
| [`model-language-architecture.md`](model-language-architecture.md) | December 2026 | The joint model language: one constitutive contract for DC, AC, transient and harmonic balance; the `models/` layout; capability, noise and energy contracts; options for a ModelingToolkit frontend |
| [`transient-feasibility.md`](transient-feasibility.md) | December 2026 | Feasibility of transient simulation from shared component laws; descriptor DAEs, initialization and causal linear embeddings. Predates the adaptive nonlinear transient engine |
| [`nanowire-literature.md`](nanowire-literature.md) | 5 December 2026 | Review of the snspd-spice and nTron sources and the primary literature behind the superconducting-nanowire models, with the resulting implementation contract |

Benchmark records are kept separately in [`../benchmarks/`](../benchmarks/README.md).
