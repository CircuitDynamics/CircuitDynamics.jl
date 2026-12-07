# Defining models

There are four ways to put a circuit into CircuitDynamics.jl. All of them end in
the same compiled IR (see [Architecture](architecture.md)).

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

(vout_op = run["op"]["V(out)"], tphl = measurement(run, "tphl"))
```

Supported cards: R/L/C/V/I, E/G/F/H/K, `X` subcircuits with parameters, D/Q/M/J/S/W/B
devices, `.param`, `.func`, `.include`, `.lib`, `.model`, `.op/.dc/.ac/.tran`, `.ic`,
`.nodeset`, `.options`, `.step`, `.meas`, `.save`, PULSE/SIN/EXP/PWL/SFFM sources,
and LTspice `.raw` files ([`read_raw`](@ref), [`write_raw`](@ref)). SPICE
coverage limits (27 °C only, MOSFET level 1, no `.noise`/`.tf`) are listed in the
repository README.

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

A meta-component or subcircuit says *"connect these supported elements this way"*;
it does not add constitutive equations and does not by itself make a new device
law.

## `@device`: constitutive equations with internal states

`@device` authors an N-terminal device by its branch laws. `Q(...)` declares stored
charge/flux and `I(...)` declares current. Derivatives come from ForwardDiff, so
you do not write Jacobians.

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
[`SpiceJFET`](@ref).

## The versioned model catalog

[`load_model_catalog`](@ref) and [`load_nonlinear_catalog`](@ref) return a
[`ModelRegistry`](@ref) of trusted [`ModelDefinition`](@ref)s: RLC primitives, a
causal amplifier, circulators, the SPICE diode, a nonlinear capacitor, a Josephson
junction, a kinetic inductor and superconducting-nanowire models.
[`instantiate_model`](@ref) binds parameters (with SI units and bounds) and
terminals to make an owned instance:

```@example models
diode = instantiate_model(registry, "spice.diode", "xd";
    terminals=["a", "0"], parameters=Dict("is" => 1e-14, "n" => 1.0, "cjo" => 1e-12))
model_ids(registry)[1:min(end, 8)]
```

Catalog instance names begin with `x`. Instances plus a topology form a
[`ModelAssembly`](@ref), which [`compile_models`](@ref) (linear/catalog) or
[`compile_nonlinear`](@ref) lowers to the IR.
