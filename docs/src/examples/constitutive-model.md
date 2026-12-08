# Authoring a constitutive model

```@meta
Description = "Write a nonlinear capacitor model in Julia with CurrentChargeLaw and @poly, register it as a versioned ModelDefinition, and use the same law in DC, AC, transient and harmonic-balance analyses."
```

This tutorial defines a capacitor with nonlinear charge and parallel leakage,
registers it as a versioned model, places it in a circuit, and runs the same
law through DC, AC, transient (TD) and harmonic balance (HB). Every block is
executed when the documentation is built.

## The device law

With branch voltage ``v = V_p - V_n`` and current ``i`` flowing from ``p`` to
``n``, the branch obeys

```math
i = I(v) + \frac{dQ(v)}{dt}, \qquad I(v) = G v, \qquad Q(v) = C v + \frac{\alpha}{3} v^3 .
```

``G`` is a leakage conductance (S), ``C`` a capacitance (F) and ``\alpha`` a
cubic coefficient (F/V²). Two quantities called "capacitance" differ: the
differential capacitance ``dQ/dv = C + \alpha v^2`` is what Newton iterations
and biased AC use, whereas ``Q(v)/v = C + \alpha v^2/3`` is not. Writing
`Q = (C + alpha*v^2)*v` would describe a different device. The stored energy is
``U(v) = \tfrac12 C v^2 + \tfrac14 \alpha v^4``, and the leakage dissipates
``G v^2``.

## Current–charge laws

[`CurrentChargeLaw`](@ref) combines a static current law and a charge law,
each a [`VoltagePolynomial`](@ref) in ``x = v/V_s`` (default scale
``V_s = 1`` V; current coefficients in A, charge coefficients in C).
[`compile_current_charge`](@ref) lowers the law to a two-terminal branch model.
The supported passive subset has nonnegative odd-power coefficients up to
degree 15, zero even-power coefficients and a positive linear charge
coefficient.

```@example authoring
using CircuitDynamics

C = 1e-6       # F
alpha = 2e-5   # F/V^2
G = 1e-4       # S: a 10 kΩ parallel leakage

law = CurrentChargeLaw(
    current=VoltagePolynomial(:current, [0.0, G]),
    charge=VoltagePolynomial(:charge, [0.0, C, 0.0, alpha / 3]))
model = compile_current_charge(law)
values = current_charge_values(model, 0.2)
(charge = values.charge, capacitance = values.capacitance,
 energy = values.energy, current = values.current, dissipation = values.dissipation)
```

`values.current` is the static current ``I(v)``, not the total branch current
``I(v) + \dot Q``; the total current comes from an analysis result.

### Polynomial syntax

[`@poly`](@ref) writes the same polynomials as explicit monomials. The header
states the mapping `input => output` with literal symbols (`:voltage =>
:charge` or `:voltage => :current`) and names a placeholder for the normalized
input:

```@example authoring
poly_charge = @poly (:voltage => :charge, v) C*v + (alpha/3)*v^3
explicit_charge = VoltagePolynomial(:charge, (0, C, 0, alpha/3))
macro_law = CurrentChargeLaw(
    current=(@poly (:voltage => :current, v) G*v),
    charge=poly_charge)
macro_model = compile_current_charge(macro_law)
(poly_charge.coefficients === explicit_charge.coefficients,
 current_charge_values(macro_model, 0.2) == values)
```

- Put a space between `@poly` and the header when the body follows it, or
  pass the body as a third argument: `@poly(:voltage => :charge, v, body)`.
  Parenthesize the macro when it is a keyword value.
- Bodies may contain sums, differences, scalar multiplication and division,
  and literal integer powers from 0 to 15. Products of the placeholder
  (`v*v*v`), powers of sums, functions such as `sin(v)` and non-literal
  exponents are rejected when the macro expands.
- The placeholder stands for `input/input_scale`. With
  `input_scale=SIValue(Vs, :volt)`, physical ``C v`` needs the coefficient
  ``C V_s``.
- The macro produces the same coefficient tuple and kernel type as the
  constructor; it adds no runtime layer.

### The local equations

The compiled branch has local coordinates ``y = [v, i]`` with
``q(y) = [Q(v)]`` and ``f(y) = [I(v) - i]``, so that ``\dot q + f = 0``.
[`constitutive_values`](@ref) evaluates them with their analytic Jacobians:

```@example authoring
local_ir = constitutive_values(model, [0.2, 2e-5])
(dq = local_ir.dq, df = local_ir.df)
```

The zero in `dq` states that storage does not depend on the branch current;
the `-1` in `df` enforces the branch current orientation.

## A versioned model definition

A [`ModelDefinition`](@ref) adds a version, SI-unit parameters with bounds and
defaults, oriented ports and declared capabilities to a factory. The factory
receives validated parameter values:

```@example authoring
function capacitor_definition(id; cubic_default=0.0)
    factory = p -> compile_current_charge(CurrentChargeLaw(
        current=VoltagePolynomial(:current, [0.0, 1 / p["r_leak"]]),
        charge=VoltagePolynomial(:charge, [0.0, p["c"], 0.0, p["alpha"] / 3])))
    return ModelDefinition(id, 1, factory;
        description="Capacitor with odd polynomial charge and parallel leakage",
        parameters=[
            ModelParameter("c", :farad, 1e-6; lower=0, strict_lower=true),
            ModelParameter("alpha", :farad_per_volt_squared, cubic_default; lower=0),
            ModelParameter("r_leak", :ohm, 1e4; lower=0, strict_lower=true)],
        ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb],
        validity="Smooth capacitor with positive parallel leakage resistance",
        energy=:passive, noise=:unsupported)
end

registry = load_model_catalog()
register_model!(registry, capacitor_definition("guide.nonlinear_capacitor"; cubic_default=2e-5))

base = parse_netlist("""
Vdrive s 0 DC 0.202 AC 0.001 0
Rfeed s a 100
""")
xcap = instantiate_model(registry, "guide.nonlinear_capacitor", "xcap";
    ports=Dict("branch" => ("a", "0")))
circuit = compile_models(ModelAssembly(registry, base; instances=[xcap]))
circuit.unknown_names
```

The instance binds the abstract port `branch = (p, n)` to the circuit nodes
`("a", "0")`. Parameters can be overridden at instantiation, for example
`parameters=Dict("c" => SIValue(2e-6, :farad))`. The model adds no hidden
source, load or ground path. The catalog provides the same physics as
`nonlinear.capacitor` (lossless) and `electrical.lossy_capacitor` (linear
charge with leakage).

## One law, four analyses

**DC.** At a stationary point ``\dot Q = 0``, so ``i = G v``. With the 0.202 V
source and the 100 Ω feed, ``v_0 = 0.202/(1 + RG) = 0.2`` V:

```@example authoring
op = solve_dc(circuit)
(node_voltage(op, "a"), branch_current(op, "xcap"))
```

**AC.** Small-signal analysis linearizes about the explicit operating point:
``\delta i = [G + j\omega(C + \alpha v_0^2)]\,\delta v``. The AC amplitude is a
peak value.

```@example authoring
f0 = 1e3
ac = solve_ac(circuit, Frequency([f0]); operating_point=op)
Y = G + 2pi * im * f0 * (C + alpha * 0.2^2)
expected = 1e-3 / (1 + 100 * Y)
abs(node_voltage(ac, "a")[1] - expected) / abs(expected)
```

**Transient.** Each step solves the original charge balance
``(q(x_{n+1}) - q(x_n))/h + \dots`` rather than a frozen capacitance, so charge
is conserved for nonlinear laws. `initial` gives the storage coordinate (the
capacitor voltage); the law maps it to the charge:

```@example authoring
drive = SinusoidalSource(1e-3, f0; phase=pi/2, offset=0.202)
times = collect(range(0.0, 2 / f0; length=201))
td = solve_transient(circuit, times; waveforms=Dict("vdrive" => drive),
    initial=Dict("xcap.voltage" => 0.2), maxstep=1 / (200 * f0))
extrema(node_voltage(td, "a"))
```

[`SinusoidalSource`](@ref) is a cosine with phase in radians; `phase=pi/2`
starts the source at its offset.

**Harmonic balance.** HB evaluates ``Q`` and ``I`` on samples of the whole
waveform, transforms them, and applies ``jk\omega_0`` to the charge
coefficients, so harmonic mixing by the cubic charge is included:

```@example authoring
H = 3
spectrum = zeros(ComplexF64, H + 1)
spectrum[1] = 0.202
spectrum[2] = (1e-3 / 2) * exp(im * pi/2)        # half-peak coefficient
hb = solve_hb(NonlinearHBProblem(circuit, f0, H;
    source_spectra=Dict("vdrive" => spectrum), samples=8H + 1); operating_point=op)
round.(abs.(node_voltage(hb, "a")); sigdigits=4)
```

The three source descriptions are distinct: the netlist AC card is a peak
phasor with phase in degrees, [`SinusoidalSource`](@ref) is a transient
cosine with phase in radians, and HB coefficients are half-peak values. An AC
card does not create a transient waveform, and DC values do not create a
periodic pump.

## Initial conditions are not Newton guesses

A Newton `guess` selects a starting iterate; it does not constrain the
solution. A transient initial condition fixes stored quantities: a capacitor
voltage fixes its charge, an inductor current its flux. Kirchhoff's laws and
ideal-source constraints must still hold, so a capacitor directly across an
ideal voltage source must be given the source voltage.
[`initialize_nonlinear`](@ref) accepts a dictionary of storage coordinates
(`circuit.storage_names`) or a complete state, and solves the remaining
algebraic unknowns.

## What lowering means

Lowering builds data, not generated code: the compiled circuit holds the
sparse constant matrices, the device kernels and their stamp positions.
Changing a parameter or a connection means instantiating and compiling again
(milliseconds for small circuits). Julia compiles the kernels the first time
they run; the package's precompile workloads cover the shipped models.

See [Devices](../devices.md) for N-terminal devices with internal states and
[Model catalog](../catalog.md) for the shipped models, or return to
[Tutorials](../examples.md).
