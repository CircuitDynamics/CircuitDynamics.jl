# Getting started

```@meta
Description = "Install CircuitDynamics.jl, run a SPICE deck with run_netlist, build circuits in Julia, and learn the unit and sign conventions used by every analysis."
```

## Installation

CircuitDynamics.jl requires Julia 1.11 or newer (continuous integration tests
Julia 1.11 and 1.12). The package is not yet registered. Its RF network
layer, [RFNetworks](companions.md#Packages-in-this-repository), is a separate
package in the same repository. Pkg does not read a dependency's `[sources]`
when a package is added by URL, so add RFNetworks first:

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl", subdir="lib/RFNetworks")
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
```

From a local checkout, `Pkg.develop(path="/path/to/CircuitDynamics.jl")` is enough:
the `[sources]` entry of its `Project.toml` locates `lib/RFNetworks`.
Precompilation takes about two minutes; afterwards `using CircuitDynamics`
takes about 1.5 s, and the precompiled analyses return their first results in
well under a second.

## Running a SPICE deck

[`run_netlist`](@ref) takes a deck (a file path or the text itself), executes
every analysis directive and returns named results. Vectors are read as
`V(node)`, `I(element)` or any expression of them, and `.meas` values with
[`measurement`](@ref):

```@example start
using CircuitDynamics

run = run_netlist("""CMOS inverter driving 10 fF
.model nm NMOS(VTO=0.5 KP=200u LAMBDA=0.02 CGSO=1n CGDO=1n)
.model pm PMOS(VTO=-0.5 KP=80u LAMBDA=0.02 CGSO=1n CGDO=1n)
VDD vdd 0 1.8
VIN in 0 DC 0.9 PULSE(0 1.8 0.1n 50p 50p 1n 2n)
M1 out in 0 0 nm W=1u L=0.18u
M2 out in vdd vdd pm W=2u L=0.18u
CL out 0 10f
.op
.tran 5p 3n
.meas tran tphl TRIG V(in) VAL=0.9 RISE=1 TARG V(out) VAL=0.9 FALL=1
.end""")

tran = run["tran"]
(vout_op = only(run["op"]["V(out)"]), samples = length(tran.scale),
 vout_final = tran["V(out)"][end], tphl = measurement(run, "tphl"))
```

Decks with devices run on the adaptive transient engine; purely linear decks
use exact fixed-step engines. [SPICE decks](spice.md) lists the supported
elements, models and directives.

## Building circuits in Julia

The same circuits can be built from Julia. [`parse_netlist`](@ref) reads a
strict linear netlist and [`compile_netlist`](@ref) compiles it:

```@example start
rc = compile_netlist(parse_netlist("""
V1 in 0 DC 0 AC 1 PULSE(0 1 0 1n 1n 50n 100n)
R1 in out 1k
C1 out 0 10p
"""))
ac = solve_ac(rc, Frequency(1, 100, 5; unit=:MHz))
td = solve_transient(rc, range(0, 200e-9; length=401))
(gain_db = round.(20log10.(abs.(node_voltage(ac, "out"))); digits=2),
 v_out_at_50ns = node_voltage(td, "out")[101])
```

Nonlinear devices, catalog models and user-defined [`@device`](@ref) models
are added to a netlist through a [`ModelAssembly`](@ref); see
[Defining models](models.md).

## Conventions

| Quantity | Convention |
|---|---|
| Units | SI throughout: volts, amperes, ohms, farads, henries, seconds, hertz. Julia numbers are plain SI values (`1e-6`, not `1u`); netlist text accepts SPICE suffixes |
| Names | node and element names are case-insensitive and stored in lowercase; `0` and `gnd` are ground |
| Branch currents | positive from the element's first (positive) terminal through the element to the second |
| AC phasors | peak amplitudes; netlist AC phases in degrees |
| Transient sinusoids | [`SinusoidalSource`](@ref) is `offset + A cos(2πft + phase)`, phase in radians |
| HB coefficients | DC first, then half-peak positive-frequency coefficients: ``x(t) = X_0 + 2\,\mathrm{Re}\sum_k X_k e^{i 2\pi k f_0 t}`` |
| S-parameters | `s[output_port, input_port, frequency]`, 1-based ports, frequencies in hertz |
| Unknowns | node voltages `v:node`, branch currents `i:element`, device states `xname.state` |

An AC specification does not create a transient waveform, and a DC value does
not create a harmonic-balance pump: each analysis uses the source description
written for it.

## Errors

Failures raise typed exceptions rather than returning a regularized or
partial result: [`CircuitSolveError`](@ref) for singular or ill-posed circuits,
[`NonlinearConvergenceError`](@ref) for Newton, continuation and time-step
failures, [`HBConvergenceError`](@ref) for nodal harmonic balance,
[`PassivityError`](@ref) and [`ReductionToleranceError`](@ref) for model
reduction. See [Errors](api/errors.md).

## Next steps

- The [tutorials](examples.md) work through complete examples.
- [Analyses](analyses.md) describes each solver and its options.
- [Defining models](models.md) covers SPICE models, `@device`, the model
  catalog and hierarchy.
- [Speeding up simulations](optimization.md) explains engines, tolerances,
  output selection, reduction and threads.
