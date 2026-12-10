# Companion packages

```@meta
Description = "The RFNetworks.jl network layer in the CircuitDynamics.jl repository, and companion packages: NetlistSchematics.jl for SPICE-to-SVG schematics, CircuitDynamicsGPU.jl for GPU circuit simulation and PortEmbedCertificates.jl for certified error bounds on S-parameter transients."
```

## Packages in this repository

The repository contains two packages that are installed and loaded together:

| Package | Path | Contents |
|---|---|---|
| CircuitDynamics.jl | repository root | circuit compilation, analyses, devices, model reduction and circuit-level RF embeddings |
| RFNetworks.jl | `lib/RFNetworks` | [`Network`](@ref) data, S/Z/Y/T conversions, connections, ideal media, Touchstone files, noise networks and vector fitting; depends only on standard libraries |

CircuitDynamics.jl depends on RFNetworks.jl and re-exports its complete public
API, so `using CircuitDynamics` provides every name documented under
[RF networks and vector fitting](rf-networks.md) and [Noise analysis](noise.md).
RFNetworks.jl can also be used on its own with `using RFNetworks`. Neither
package is registered yet; install RFNetworks.jl from its subdirectory before
CircuitDynamics.jl:

```julia
using Pkg
Pkg.add(url="https://github.com/itstorque/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/itstorque/CircuitDynamics.jl")
```

In a clone of the repository, Julia 1.11 and newer find `lib/RFNetworks`
through the `[sources]` section of `Project.toml`. Julia 1.10 does not support
`[sources]`, so develop the sub-package explicitly before instantiating:
`julia --project=. -e 'using Pkg; Pkg.develop(path="lib/RFNetworks"); Pkg.instantiate()'`.
RFNetworks.jl has its own test suite:
`julia --project=lib/RFNetworks -e 'using Pkg; Pkg.test()'`.

## Separately loaded packages

Three separately loaded packages extend CircuitDynamics.jl. NetlistSchematics.jl
and CircuitDynamicsGPU.jl are in the repository's `helpers/` folder;
PortEmbedCertificates.jl has its own repository. CircuitDynamics.jl does not
depend on any of them.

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
[README](https://github.com/itstorque/CircuitDynamics.jl/blob/main/helpers/NetlistSchematics/README.md).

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
circuits are linear R/L/C circuits with sources, catalog kinetic inductors and
current–charge laws. The package simulates one circuit per call and makes no
performance claim relative to the CPU engine; compare small signals against a
Float64 CPU run. This block is not executed during the documentation build
because it requires GPU hardware. See the package
[README](https://github.com/itstorque/CircuitDynamics.jl/blob/main/helpers/CircuitDynamicsGPU/README.md)
for details.

### PortEmbedCertificates.jl

[PortEmbedCertificates.jl](https://github.com/itstorque/PortEmbedCertificates.jl)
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
Pkg.add(url="https://github.com/itstorque/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/itstorque/CircuitDynamics.jl")
Pkg.add(url="https://github.com/itstorque/PortEmbedCertificates.jl")
```

See the package [documentation](https://www.itstorque.com/PortEmbedCertificates.jl/stable/)
and [README](https://github.com/itstorque/PortEmbedCertificates.jl) for the
methodology, the physical-assumption checklist and worked examples.
