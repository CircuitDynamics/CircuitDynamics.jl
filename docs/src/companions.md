# Companion packages

```@meta
Description = "Extend CircuitDynamics.jl with NetlistSchematics.jl for SPICE-to-SVG schematics and CircuitDynamicsGPU.jl for GPU circuit simulation."
```

Two packages in the repository's `helpers/` folder extend CircuitDynamics.jl. They
are loaded separately; CircuitDynamics.jl does not depend on either.

!!! warning "Under active development"
    Both packages are version 0.1, unregistered and under active development.

![How the packages relate](assets/ecosystem.svg)

## NetlistSchematics.jl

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

## CircuitDynamicsGPU.jl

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
