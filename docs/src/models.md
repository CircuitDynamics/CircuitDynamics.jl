# Defining models

```@meta
Description = "Define Julia circuit models with SPICE decks, netlists, the model catalog, and custom device equations for shared DC, AC, transient, and harmonic-balance analysis."
```

A circuit enters CircuitDynamics.jl in one of four ways, all of which end in
the same compiled representation (see [Architecture](architecture.md)):

| Input | Use for | Guide |
|---|---|---|
| SPICE decks | existing LTspice/ngspice netlists with `.model` devices and analysis directives | [SPICE decks](spice.md) |
| Julia netlists and meta-components | circuits built or generated in Julia, reusable hierarchy | [Julia netlists](netlists.md) |
| `@device` and current–charge laws | new device equations with internal states | [Devices](devices.md), [constitutive-model tutorial](examples/constitutive-model.md) |
| The model catalog | versioned RLC, RF, nonlinear and SPICE models with SI-unit parameters | [Model catalog](catalog.md) |

## SPICE decks

[`run_netlist`](@ref) takes a path or deck text, executes every analysis directive
and returns named results (vectors `V(node)`, `I(element)`, any expression of them,
and `.meas` values).

```@example models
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

(vout_op = only(run["op"]["V(out)"]), tphl = measurement(run, "tphl"))
```

Supported cards: R/L/C/V/I, E/G/F/H/K, `X` subcircuits with parameters, D/Q/M/J/S/W/B
devices, `.param`, `.func`, `.include`, `.lib`, `.model`, `.op/.dc/.ac/.tran`, `.ic`,
`.nodeset`, `.options`, `.step`, `.meas`, `.save`, PULSE/SIN/EXP/PWL/SFFM sources,
and LTspice `.raw` files ([`read_raw`](@ref), [`write_raw`](@ref)). The
[SPICE decks](spice.md#Limitations) page lists the coverage limits (nominal
temperature only, MOSFET level 1, no `.noise` or `.tf`).

## Julia netlists and hierarchy

[`parse_netlist`](@ref) reads a strict linear netlist and [`compile_netlist`](@ref)
stamps it into the sparse descriptor form ``E\dot x + Kx = b``.
[`MetaComponent`](@ref) is the `.subckt` analogue: named pins, parameters and an
expanded body.

```@example models
rc = compile_netlist(parse_netlist("""
V1 in 0 DC 0 AC 1 PULSE(0 1 0 1n 1n 50n 100n)
R1 in out 1k
C1 out 0 10p
"""))
ac = solve_ac(rc, Frequency(1, 100, 11; unit=:MHz))
round.(20log10.(abs.(node_voltage(ac, "out"))); digits=2)
```

A meta-component or subcircuit connects supported elements; it does not add
constitutive equations. New device laws are written with `@device` (below).

## `@device`: constitutive equations with internal states

`@device` defines an N-terminal device by its branch laws. `Q(...)` declares
stored charge or flux and `I(...)` declares current. Jacobians are computed by
automatic differentiation (ForwardDiff).

```@example models
@device LeakyIntegrator(in, out; tau=1e-6, g=1e-3) energy=:external begin
    x = state(:x, :voltage)
    Q(x) <= tau * x            # tau dx/dt = V(in) - x
    I(x) <= x - V(in)
    I(out) <= -g * x           # inject g*x amperes into `out`
end

registry = load_model_catalog()
integrator = device_instance(LeakyIntegrator(), "xint";
    terminals=["in", "out"], reservoir="xint")
c = compile_nonlinear(ModelAssembly(registry,
    parse_netlist("V1 in 0 DC 0.5\nR1 out 0 1k"); instances=[integrator]))
op = solve_dc(c)
node_voltage(op, "out")
```

The same definition drives DC, AC, transient and harmonic balance. Explicit
current/charge laws ([`CurrentChargeLaw`](@ref), [`compile_current_charge`](@ref))
and the polynomial syntax [`@poly`](@ref) expand to the same constructor.
[`TerminalDevice`](@ref) is the underlying type for built-ins such as
[`SpiceDiode`](@ref), [`SpiceBJT`](@ref), [`SpiceMOSFET`](@ref) and
[`SpiceJFET`](@ref). [Devices](devices.md) describes the device interface,
Newton limiting, linear folding and the SPICE models in detail.

## The versioned model catalog

[`load_model_catalog`](@ref) and [`load_nonlinear_catalog`](@ref) return a
[`ModelRegistry`](@ref) of trusted [`ModelDefinition`](@ref)s: RLC primitives, a
causal amplifier, circulators, the SPICE diode and a nonlinear capacitor, plus
the models of loaded model packages (the Josephson junction and kinetic
inductor of [SuperconductingDevices.jl](superconducting.md)).
[`instantiate_model`](@ref) binds parameters (with SI units and bounds) and
terminals to make an owned instance:

```@example models
diode = instantiate_model(registry, "spice.diode", "xd";
    terminals=["a", "0"], parameters=Dict("is" => 1e-14, "n" => 1.0, "cjo" => 1e-12))
model_ids(registry)[1:min(end, 8)]
```

Catalog instance names begin with `x`. Instances plus a topology form a
[`ModelAssembly`](@ref), which [`compile_models`](@ref) (linear/catalog) or
[`compile_nonlinear`](@ref) lowers to the IR. [Model catalog](catalog.md) lists
every shipped model.
