# CircuitDynamicsGPU.jl

A separately loaded simulation package for existing CircuitDynamics netlists and model
assemblies. Element adapters lower the original charge/flux laws into fixed-size
scalar IR; topology adapters select graph-local or general MNA execution.
Circuit authors do not write GPU kernels or repeat model equations.

The main CircuitDynamics package and its dependencies are unchanged. KernelAbstractions
belongs to this helper; Metal and CUDA are optional package extensions.

Source: `helpers/CircuitDynamicsGPU` in [CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl); home page: [CircuitDynamics/CircuitDynamicsGPU.jl](https://github.com/CircuitDynamics/CircuitDynamicsGPU.jl); docs: [circuitdynamics.github.io/CircuitDynamicsGPU.jl](https://circuitdynamics.github.io/CircuitDynamicsGPU.jl/).

For circuit authoring and the CPU solvers, see the
[CircuitDynamics.jl circuit simulation documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/)
and the [GPU companion guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/companions/#CircuitDynamicsGPU.jl).
The [development documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/)
tracks unreleased changes.

## Installation and use

In your own Julia environment:

```julia
using Pkg
Pkg.develop(path="/absolute/path/to/CircuitDynamics.jl")
Pkg.develop(path="/absolute/path/to/CircuitDynamics.jl/helpers/CircuitDynamicsGPU")
Pkg.add("Metal")  # Apple Silicon; use CUDA instead for an NVIDIA GPU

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
compilation_report(compiled)
trace = simulate_gpu(compiled, range(0, 5e-9; length=101);
    waveforms=Dict("vdrive" => SinusoidalSource(0.01, 1e9; phase=-pi/2)),
    maxstep=1e-12, probes=(nodes=["input", "output"], branches=["lline"]))
node_voltage(trace, "output")
branch_current(trace, "lline")
```

For the same generated execution on a CPU, select `backend=:cpu`. CUDA is selected
with `using CUDA` and `backend=:cuda`. There is no implicit GPU loading or CPU
fallback when a requested device is unavailable.

Metal/MPS requires **explicit `precision=Float32`**. The default remains Float64;
the compiler refuses to silently reduce precision. CUDA and CPU accept Float32
or Float64. Nonzero coefficients that underflow, and nonfinite converted values,
fail compilation.

The [kinetic-line example](examples/kinetic_line.jl) uses the existing catalog's
kinetic-inductor definition, not a GPU-specific model:

```sh
julia --project=helpers/CircuitDynamicsGPU/test/metal helpers/CircuitDynamicsGPU/examples/kinetic_line.jl 128 metal
```

## Supported inputs and element laws

- `Netlist`, `HierarchicalNetlist`, `LinearCircuit`, `ModelAssembly`, and
  `CompiledNonlinearCircuit`, or a netlist filename.
- Primitive R/L/C and independent current/voltage sources.
- Passive meta components flattened through the existing component library.
- Existing `CurrentChargeLaw` models, including `@poly`, `NonlinearCapacitor`
  and `LossyCapacitor`.
- Existing `KineticInductor` models (SuperconductingDevices.jl), or any model
  implementing `CircuitDynamics.lc_section_descriptor`.

The scalar IR preserves `dQ/dV`, differential inductance, polynomial voltage
scales, branch orientation and stored energy. Both topology adapters consume
these same laws. An additional element family needs one shared law adapter,
not kernels for every circuit containing that family.

Opaque callbacks, diode/junction/internal-state models, RF wave realizations,
delays, events and thermal/hotspot dynamics are **not yet supported**. An unsupported
model raises `GPUCompileError` identifying the instance; it is not approximated,
silently omitted, or evaluated on the CPU. This is a bounded numerical IR,
not a universal symbolic/Julia callback compiler.

## Automatic topology adapters

### ChainAdapter / GraphAdapter

These retain all physical states and use CSR incidence gathers, without atomic
node writes or global dense matrices. Branching, cycles, nonuniform element
parameters and multiple sources are supported.

Eligibility requires every free node to have positive local, ground-connected
capacitive storage. Nonlinear current/charge branches must also be grounded.
Ideal voltage sources must be ground-referenced, and no capacitor may touch a
prescribed source node. Inductors and resistors may connect arbitrary nodes.

`ChainAdapter` additionally verifies a connected path using electrical
connectivity and reorders nodes along that path. It is not chosen from circuit
names or an unchecked tag. It shares generated local operations with
`GraphAdapter`; it is not a bespoke KTWPA kernel.

Integration uses **fixed-step RK4**, in node-voltage/branch-flux coordinates.
`initial=:zero` is the currently supported physical initial state. With no
`maxstep`, a conservative small-signal rate estimate limits the step along with
the sample spacing. Nonlinear damping, pump harmonics and phase accuracy still
require independent step refinement; this is not adaptive error control or a
guaranteed stability/accuracy bound for every driven nonlinear trajectory.

### DenseMNAAdapter

Other supported smooth circuits use a bounded, general charge/flux MNA path,
including floating capacitors and ideal voltage constraints. Original algebraic
constraints are retained. Implicit trapezoidal/backward Euler integration uses
generated law/Jacobian evaluation and device linear algebra; on Metal the dense
LU/solve operations use Metal.jl's MPS integration.

`max_dense_unknowns=512` guards allocation **before** dense assembly. Large
graphs that are ineligible for the local-storage path fail rather than
unexpectedly allocate a huge dense Jacobian. This path is not a scalable
general sparse GPU DAE solver.

Dense initialization runs on the CPU to validate the original storage and
index-1 algebraic constraints. A genuine discontinuity can also require a
bounded CPU algebraic projection, preserving the physical storage coordinates.
These are explicit initialization/event operations, not a CPU fallback for
ordinary GPU integration or linear solves.

Newton convergence accounts for the finite-precision subtraction of original
charges. Its roundoff allowance applies per storage row, not to unrelated
algebraic rows. Result metadata reports the requested tolerances, accepted
roundoff allowance and actual scaled residual; convergence is not a promise of
more accuracy than the selected precision permits.

The report discloses the adapter, precision, integration method, state count,
dense allocation and the reason for selecting MNA. Select `adapter=:chain`,
`:graph` or `:dense` to require a strategy; incompatible requests fail.

## Sources, probes and validation

Source cards retain their original DC/PULSE meaning; AC cards do not become TD
drives. Existing deterministic callbacks and `SinusoidalSource` can be passed
through `waveforms`. Sources are evaluated on the host with Float64 time and
their small value vectors transferred to the device; internal integration
states stay device-resident. PULSE corners are scheduled automatically. Custom
discontinuities require the existing `breakpoints` argument.
Discontinuity checks use unrounded source values so Float32 quantization does not
create artificial physical events.

Results contain host-owned selected probes and stored energy. With no explicit
probes, circuits with at most 64 nodes/branches save all of them; larger circuits
save only the first/last node and no branches. Use `probes=(nodes=[...],
branches=[...])` to select the desired observations. `save_state=false` is the
default: saving every state of a long line can consume many GB. Graph full-state
rows are free-node voltages followed by branch fluxes; dense full-state rows
follow its MNA ordering. Without full-state saving, the state matrix has the
original state row count and zero saved columns.

For KTWPA work, compare Float32 with the CPU Float64 reference at converged
timesteps, including weak signal/idler amplitude and phase, not just the
pump-dominated waveform. No gain accuracy or GPU speedup is asserted by this
initial package.

## Tests

From the repository root, bootstrap each environment once:

```sh
julia --project=helpers/CircuitDynamicsGPU -e 'using Pkg; Pkg.test()'

julia --project=helpers/CircuitDynamicsGPU/test/metal -e 'using Pkg; Pkg.develop([PackageSpec(path=pwd()), PackageSpec(path=joinpath(pwd(),"helpers","CircuitDynamicsGPU")), PackageSpec(path=joinpath(pwd(),"lib","SuperconductingDevices"))]); Pkg.instantiate()'
julia --project=helpers/CircuitDynamicsGPU/test/metal helpers/CircuitDynamicsGPU/test/metal/runtests.jl
```

CPU tests verify law parity, orientations, RC/RLC and nonlinear trajectories,
general constraints, unsupported cases, ownership, bounded probes and 16k-cell
non-dense lowering. Metal tests require a real functional Apple GPU and fail if
one is unavailable; they exercise generated kernels and MPS-backed dense solves.
CUDA uses the same portable execution kernels but needs separate device
validation on NVIDIA hardware.

Validated on Julia 1.11.1, macOS 26.4 and an Apple M1 Max, with Metal 1.13.0 and
KernelAbstractions 0.10.9. This dependency combination emits circular
precompilation warnings on Julia 1.11; the CPU and real-Metal runtime suites
pass. The 16k-cell kinetic-line check is an active short-time smoke test, not
a converged amplifier-gain calculation or performance benchmark.
