# Companion packages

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

Other entry points: `circuit_graph`, `write_svg`, `netlist_to_svg`, `read_netlist`.

## CircuitDynamicsGPU.jl

A separately loaded simulation package for existing CircuitDynamics netlists and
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

Rules worth knowing: Metal requires explicit `precision=Float32` (the default stays
Float64; precision is never reduced silently); there is no implicit GPU loading and
no CPU fallback when a requested device is unavailable; selected linear and
kinetic-inductor circuits are supported. This block is not executed during the
documentation build because it needs GPU hardware.
