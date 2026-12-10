# Companion packages

```@meta
Description = "The RFNetworks.jl network layer and SuperconductingDevices.jl model library in the CircuitDynamics.jl repository, and companion packages: NetlistSchematics.jl for SPICE-to-SVG schematics, CircuitDynamicsGPU.jl for GPU circuit simulation and PortEmbedCertificates.jl for certified error bounds on S-parameter transients."
```

## Packages in this repository

The repository contains three packages:

| Package | Path | Contents |
|---|---|---|
| CircuitDynamics.jl | repository root | circuit compilation, analyses, devices, model reduction and circuit-level RF embeddings |
| RFNetworks.jl | `lib/RFNetworks` | [`Network`](@ref) data, S/Z/Y/T conversions, connections, ideal media, Touchstone files, noise networks and vector fitting; depends only on standard libraries |
| SuperconductingDevices.jl | `lib/SuperconductingDevices` | [Josephson junction, kinetic inductor, nanowire and hotspot models](superconducting.md); depends on CircuitDynamics.jl |

CircuitDynamics.jl depends on RFNetworks.jl and re-exports its complete public
API, so `using CircuitDynamics` provides every name documented under
[RF networks and vector fitting](rf-networks.md) and [Noise analysis](noise.md).
RFNetworks.jl can also be used on its own with `using RFNetworks`.
SuperconductingDevices.jl is loaded with `using SuperconductingDevices`. None of
the packages is registered yet. Pkg does not read a dependency's `[sources]` when
a package is added by URL, so install them in dependency order (SuperconductingDevices.jl
only if you need its models):

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/SuperconductingDevices")
```

In a clone of the repository, and when a checkout is developed with
`Pkg.develop(path=...)`, the `[sources]` section of `Project.toml` locates
`lib/RFNetworks` and `lib/SuperconductingDevices`; no separate step is needed.
RFNetworks.jl and SuperconductingDevices.jl have their own test suites:
`julia --project=lib/RFNetworks -e 'using Pkg; Pkg.test()'` and
`julia --project=lib/SuperconductingDevices -e 'using Pkg; Pkg.test()'`.

Both packages also have a home page and a short documentation site in the
[CircuitDynamics](https://github.com/CircuitDynamics) GitHub organization. Their
code stays in this repository, and their full API is documented in this manual:

| Package | Source | Home page | Documentation site |
|---|---|---|---|
| RFNetworks.jl | `lib/RFNetworks` in CircuitDynamics.jl | [CircuitDynamics/RFNetworks.jl](https://github.com/CircuitDynamics/RFNetworks.jl) | [circuitdynamics.github.io/RFNetworks.jl](https://circuitdynamics.github.io/RFNetworks.jl/) |
| SuperconductingDevices.jl | `lib/SuperconductingDevices` in CircuitDynamics.jl | [CircuitDynamics/SuperconductingDevices.jl](https://github.com/CircuitDynamics/SuperconductingDevices.jl) | [circuitdynamics.github.io/SuperconductingDevices.jl](https://circuitdynamics.github.io/SuperconductingDevices.jl/) |

### RFNetworks.jl

The **sampled RF network layer**: measured or computed multiport data on a
frequency grid, independent of any circuit. It holds the `Network` type
(`s[output, input, frequency]` with per-port reference impedances and power,
pseudo or traveling waves), S/Z/Y/T conversions and renormalization,
`cascade`/`connect`/`terminate`, ideal media, Touchstone 1.x files, correlated
network noise and vector fitting to rational models.

It is a separate package because this layer has no dependency on circuit
compilation or the solvers: it depends only on Julia's standard libraries, so
S-parameter post-processing, de-embedding or fitting scripts can use it without
loading the simulator. CircuitDynamics.jl builds on
it and re-exports it, so nothing changes for `using CircuitDynamics`. The circuit
side, which embeds networks in netlists and harmonic balance, realizes rational fits
as `LinearBlock`/`LinearStateSpaceBlock` elements and reduces ports of compiled
circuits, stays in CircuitDynamics.jl.

```@example rfnetworks
using RFNetworks

f = Frequency(0.1, 10, 201; unit=:GHz)
line = transmission_line(f, x -> 2pi * im * x / 3e8, 50, 0.03)
chain = cascade(attenuator(f, 3), line)
maximum(abs, s_db(chain)[2, 1, :])    # worst-case |S21| in dB
```

Full API: [RF networks and vector fitting](rf-networks.md) and
[Noise analysis](noise.md).

### SuperconductingDevices.jl

The **superconducting device library**: the RCSJ Josephson junction, the
kinetic inductor, lumped and distributed nanowire, SNSPD and nTron models, and
hotspot and moving-boundary models for transient analysis. Loading the package
registers its models in the CircuitDynamics.jl model catalog, so SPICE decks and
`run_netlist` can use them (for example `X1 a 0 nonlinear.josephson_rcsj`); a deck
that references them without the package fails with a message naming it.

It is a separate package so that circuit users who do not need superconducting
physics do not load, precompile or test it, and so that the models can evolve on
their own schedule. It is also the reference example of an external model
library. It is written against the public CircuitDynamics.jl model API
(`BranchConstitutive`, `TerminalDevice`, transient events) and the documented
extension points `register_catalog_model!` and
`CircuitDynamics.hb_backend_descriptor`. Generic support for phase variables,
harmonic balance and the JosephsonCircuits backend stays in CircuitDynamics.jl.

```@example superconducting
using CircuitDynamics, SuperconductingDevices

registry = load_model_catalog()
jj = instantiate_model(registry, "nonlinear.josephson_rcsj", "xjj";
    parameters=Dict("critical_current" => 2e-6), ports=Dict("branch" => ("a", "0")))
circuit = compile_models(ModelAssembly(registry, parse_netlist("I1 0 a DC 1u"); instances=[jj]))
op = solve_dc(circuit)
op.state[findfirst(==("xjj.phase"), circuit.unknown_names)]   # asin(1 µA / 2 µA) = π/6
```

Full API: [SuperconductingDevices.jl](superconducting.md) and
[Superconducting nanowires](nanowires.md).

## Separately loaded packages

Three separately loaded packages extend CircuitDynamics.jl. The code of
NetlistSchematics.jl and CircuitDynamicsGPU.jl is in this repository's `helpers/`
folder, and each has a home page and short documentation site in the
CircuitDynamics organization; PortEmbedCertificates.jl has its own repository.
CircuitDynamics.jl does not depend on any of them.

!!! warning "Under active development"
    All three packages are version 0.1, unregistered and under active development.

![How the packages relate](assets/ecosystem.svg)

### NetlistSchematics.jl

A dependency-free helper that converts a **SPICE netlist to an SVG schematic**. It
does not simulate, evaluate expressions or call LTspice, and it is independent of
CircuitDynamics.jl.

The pipeline is: parse component cards; build a bipartite component/net incidence
graph; recognize parallel branches, ground-connected groups and cyclic cores and
lay out their block-cut forest; route block interiors and connect blocks on an
integer grid with obstacle-aware search (bend and crossing penalties); validate
connectivity and render a self-contained SVG. Placement and routing are
deterministic heuristics, not an optimal layout or a reconstruction of the original
schematic.

```@example schematic
using NetlistSchematics

netlist = NetlistSchematics.parse_netlist("""
.title Driven RLC
Vdrive source 0 AC 1
Rsource source input 50
Lres input cap 1u
Cres cap output 1p
Rload output 0 50
.end
""")
schematic = layout_schematic(netlist)
validate_schematic(schematic)
HTML(render_svg(schematic))
```

Other entry points are `circuit_graph`, `write_svg`, `netlist_to_svg` and
`read_netlist`; see the package
[README](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/helpers/NetlistSchematics/README.md).
Source: `helpers/NetlistSchematics` in CircuitDynamics.jl; home page:
[CircuitDynamics/NetlistSchematics.jl](https://github.com/CircuitDynamics/NetlistSchematics.jl);
documentation site: [circuitdynamics.github.io/NetlistSchematics.jl](https://circuitdynamics.github.io/NetlistSchematics.jl/).

### CircuitDynamicsGPU.jl

A separately loaded simulation package for existing CircuitDynamics.jl netlists and
model assemblies, running on Metal (Apple Silicon), CUDA or the CPU through
KernelAbstractions. Element adapters lower the original charge/flux laws into
fixed-size scalar IR and topology adapters choose graph-local or general MNA
execution, so **circuit authors do not write GPU kernels or repeat model
equations**. Metal and CUDA are optional package extensions.

```julia
using CircuitDynamics, CircuitDynamicsGPU, Metal

circuit = parse_netlist("""
Vdrive source 0 DC 0
Rsource source input 50
Cinput input 0 1p
Lline input output 1n
Coutput output 0 1p
Rload output 0 50
""")
compiled = compile_gpu(circuit; backend=:metal, precision=Float32)
trace = simulate_gpu(compiled, range(0, 5e-9; length=101);
    waveforms=Dict("vdrive" => SinusoidalSource(0.01, 1e9; phase=-pi/2)),
    maxstep=1e-12, probes=(nodes=["input", "output"], branches=["lline"]))
node_voltage(trace, "output")
```

Metal requires an explicit `precision=Float32` (the default is Float64, and
precision is never reduced silently). GPU packages are not loaded implicitly,
and there is no CPU fallback when a requested device is unavailable. Supported
circuits are linear R/L/C circuits with sources, catalog kinetic inductors
(SuperconductingDevices.jl) and current–charge laws. The package simulates one circuit per call and makes no
performance claim relative to the CPU engine; compare small signals against a
Float64 CPU run. This block is not executed during the documentation build
because it requires GPU hardware. See the package
[README](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/main/helpers/CircuitDynamicsGPU/README.md)
for details. Source: `helpers/CircuitDynamicsGPU` in CircuitDynamics.jl; home page:
[CircuitDynamics/CircuitDynamicsGPU.jl](https://github.com/CircuitDynamics/CircuitDynamicsGPU.jl);
documentation site: [circuitdynamics.github.io/CircuitDynamicsGPU.jl](https://circuitdynamics.github.io/CircuitDynamicsGPU.jl/).

### PortEmbedCertificates.jl

[PortEmbedCertificates.jl](https://github.com/CircuitDynamics/PortEmbedCertificates.jl)
computes **certified time-domain error bounds for circuit simulations that embed
measured S-parameters**. A good S-parameter fit alone does not tell you how far
the simulated waveform can be from the real hardware: a finite, noisy VNA sweep
leaves the response between points, at DC and above the measured band
undetermined, and mismatched or reactive terminations can amplify small fit
errors. PortEmbedCertificates.jl combines deterministic VNA error bounds with
stated physical assumptions (passivity, DC coverage, minimum damping,
high-frequency roll-off) and, using directed-rounded interval arithmetic,
returns an error band ``|y_\mathrm{physical}(t) - f(t)| \le g_\mathrm{err}(t)``
around the CircuitDynamics.jl transient result ``f(t)`` that is guaranteed for
every device satisfying those assumptions, together with the
longest interval from ``t = 0`` over which the band meets a requested voltage
tolerance. When the evidence is insufficient to prove that accuracy, it
refuses explicitly.

In a typical workflow, CircuitDynamics.jl fits the measured data
([`vector_fit`](@ref)) and runs the nominal transient simulation;
PortEmbedCertificates.jl then certifies the result. Its CircuitDynamics.jl
adapter is a package extension that loads when both packages are present. The
bounds are conditional on the recorded assumptions and cover supported linear
embeddings and exact-delay cases only; nonlinear circuits and arbitrary or
uncertain delays are not supported. The package requires Julia 1.11 or newer.
The packages are unregistered:

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
Pkg.add(url="https://github.com/CircuitDynamics/PortEmbedCertificates.jl")
```

See the package [documentation](https://circuitdynamics.github.io/PortEmbedCertificates.jl/)
and [README](https://github.com/CircuitDynamics/PortEmbedCertificates.jl) for the
methodology, the physical-assumption checklist and worked examples.
