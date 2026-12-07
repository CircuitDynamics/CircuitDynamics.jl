# Component definitions and numerical lowering

This guide is for a reader who understands LTspice, device equations and modified
nodal analysis (MNA), but has not used Julia. It explains **what is an electrical
definition, what is an instance, and what the solver actually evaluates** in
CircuitDynamics.jl. The interfaces below are Julia interfaces, not alternative spellings
of arbitrary SPICE cards.

The current/charge constructor and `@poly` syntax are integrated public APIs.
The examples below use the shared numerical backend, not a staging loader.
The [measurement section](#efficiency-and-measurement) distinguishes verified
equations and numerical agreement from machine-specific timing results.

## Reader navigation

- [Start here: the pipeline](#start-here-the-pipeline) and the
  [LTspice analogy table](#translating-the-ltspice-mental-model).
- [Julia essentials](#just-enough-julia) and [setup](#reproducible-setup).
- [Current/charge capacitor equations](#worked-device-a-capacitor-with-parallel-leakage)
  and their [explicit constructor API](#authoring-the-supported-currentcharge-subset)
  or [polynomial syntax](#polynomial-syntax-expands-to-the-same-constructor).
- [Circuit assembly and analyses](#from-a-definition-to-a-connected-circuit),
  [initial conditions](#initial-charge-is-not-a-newton-guess), and
  [numerical lowering](#what-lowering-does-and-does-not-mean).
- [Performance evidence](#efficiency-and-measurement) and
  [validated limits](#limits-and-how-to-check-a-result).

## Start here: the pipeline

```text
trusted component definition
        │
        ├── parameter names, SI units, bounds, defaults
        ├── named, oriented ports
        └── equations/realization + validity/energy/noise capabilities
        │
parameter overrides + terminal bindings
        ▼
owned ModelInstance
        │
        ├── other instances
        └── actual circuit topology, loads, independent sources
        ▼
ModelAssembly
        │  elaboration: resolve names/parameters, expand hierarchy,
        │  assign MNA unknowns, validate realizations and connections
        ▼
shared numerical equations: d q(x)/dt + f(x) = b(t)
        + physical-coordinate metadata + analytic Jacobians
        │
        │  numerical lowering: stamp matrices, map local coordinates,
        │  prepare coefficient/derivative kernels and storage constraints
        ▼
owned compiled circuit
        ├── DC: f(x₀) = b₀
        ├── biased AC: [Jf(x₀) + jω Jq(x₀)] δx = δb
        ├── TD: original-q implicit time stepping
        └── HB: Fourier derivative of evaluated q + evaluated f
        ▼
voltages, physical branch currents, charge/flux/phase, energy,
spectra and checked residuals
```

The middle representation is an **IR**, or *intermediate representation*: a
common form between author-facing definitions and analysis-specific numerical
work. Here the useful electrical meaning is “the same stored charge/flux and
static equations, with named coordinates and derivatives, usable by more than
one solver.” It is not necessarily a symbolic expression tree.

A **Jacobian** is a table of local slopes. For example, differentiating a current
equation with respect to voltage gives conductance; differentiating stored charge
with respect to voltage gives differential capacitance. Newton uses these slopes
to form a local linear correction. Biased AC uses them as the small-signal circuit.

A **descriptor system** writes linear MNA as

$$
E\dot x+Kx=b(t).
$$

Some rows are storage equations; others enforce KCL, an ideal source voltage or
another instantaneous constraint. Consequently, \(E\) can be singular without
the circuit being defective. A **DAE** (differential-algebraic equation) is the
nonlinear counterpart: differential storage and algebraic constraints coexist.
This implementation checks a bounded index-1 class; it does not invert a singular
\(E\) and pretend every node voltage is an independent dynamic state.

### Two different meanings of “compile”

1. **Circuit elaboration/lowering** resolves the electrical structure and builds
   numerical circuit data. `compile_models(assembly)` performs that work. Its
   output is a circuit object, not a generated executable.
2. **Julia compilation** specializes Julia functions for their argument types and
   JIT-compiles machine code when methods are first exercised. `using CircuitDynamics`
   loads the package; the first solve can still compile previously unused methods.

Changing a parameter or a wire normally means making a new instance/assembly and
lowering again. Changing a source amplitude through a supported solve-time
override need not change the topology. A warmed solve reuses the circuit equations,
but can still allocate results and factorization/work arrays.

## Translating the LTspice mental model

These are analogies, not claims of LTspice compatibility.

| Familiar idea | Actual Julia object/path | Important difference |
|---|---|---|
| `.model` plus checked device parameters | `ModelDefinition`, `ModelParameter`, `ModelRegistry` | A definition has a trusted Julia factory, version, ports and explicit capabilities. It is not a generic `.model` parser. |
| A placed device with instance overrides | `instantiate_model(...)` → `ModelInstance` | Parameters and terminal bindings become an owned validated snapshot. Catalog instance names begin with `x`. |
| `.subckt`, pins and `X...` reuse | `MetaComponent`, `ComponentLibrary`, `ComponentInstance`, `HierarchicalNetlist` | Named-pin composition expands supported primitives/nested instances. A symbol or box does not provide equations. |
| A behavioral current/charge law | `CurrentChargeLaw` → `compile_current_charge` → `BranchConstitutive` | The high-level frontend accepts an explicit passive polynomial subset, not arbitrary B-source expressions or callbacks. |
| Primitive MNA stamps | `compile_netlist`, \(E,K\), source stamps | R/L/C and independent V/I sources have concrete stamping rules. Catalog R/L/C still use the meta-component/netlist bridge. |
| Operating point | `solve_dc` → `NonlinearOperatingPoint` | Nonlinear AC requires this circuit's explicit stationary operating point. Bias/pump is not inferred. |
| Newton linearization | `constitutive_values`, `nonlinear_values`, analytic `dq`, `df` | Derivatives accompany the law; current/charge polynomial kernels derive them during lowering. |
| Transient with stored initial conditions | `initialize_nonlinear`, `solve_transient` | Physical storage values must also satisfy the circuit's algebraic constraints. A Newton guess is not an initial condition. |
| AC phasors or periodic spectra | `solve_ac`, `NonlinearHBProblem`, `solve_hb` | AC is peak small-signal; positive-frequency HB coefficients are half-peak. |

The two frontends answer different questions. A subcircuit says **“connect these
already-supported elements this way.”** An equation model says **“this branch
obeys these constitutive equations.”** Hierarchy is not automatic device-equation
generation. There is no universal equation DSL covering every catalog device.

For example, this Julia hierarchy definition reuses two primitive elements; the
node `"m"` is internal to each expanded instance. It is not a new capacitor law:

```julia
using CircuitDynamics

rc_section = MetaComponent("guide_rc_section", ["p", "n"],
    "R1 p m {r}\nC1 m n {c}"; parameters=Dict("r"=>100.0, "c"=>1e-6))
library = ComponentLibrary([rc_section])
section_instance = ComponentInstance("xsection", rc_section,
    Dict("p"=>"input", "n"=>"0"))
flat_section = flatten_netlist(HierarchicalNetlist([section_instance];
    components=library))
@assert length(flat_section.elements) == 2
```

This block can also be run independently after setup. The flattened body alone
has no drive: an experiment must connect sources and any required loads.

The default [catalog](../models/catalog.toml) contains thirteen version-1
definitions: eight original linear primitive/RF entries, the lossy current-law
capacitor, and four nonlinear entries.
`load_model_catalog()` loads the consolidated catalog.
`load_nonlinear_catalog()` remains a four-entry compatibility view, not a
separate nonlinear physics implementation.

## Just enough Julia

| Syntax | Meaning here |
|---|---|
| `using CircuitDynamics` | Load exported package names into the current Julia scope. |
| `f(a; option=value)` | `a` is positional; arguments after `;` are named keywords. |
| `Dict("c" => 1e-6)` | A dictionary mapping a string key to a value; `=>` constructs a pair. |
| `:charge`, `:farad`, `:trapezoidal` | Symbols: named tags, not voltage/current expressions or strings. |
| `function f(x) ... end` | Define a function. `p -> expression` is a short anonymous function. |
| `@poly (...) body` | A macro: transform this restricted syntax before runtime construction; it is not a function that evaluates `body` during a solve. |
| `[0.0, 1e-6]` | A vector. `[a b; c d]` is a two-by-two matrix. |
| `("a", "0")`, `(1,)` | Tuples: an oriented terminal pair or a one-element immutable sequence; the trailing comma matters. |
| `x[1]`, `A[2, 1]`, `A[:, 1]` | One-based indexing; the last expression selects the entire first column. |
| `1e-6`, `2pi`, `im` | Scientific notation, \(2\pi\), and the imaginary unit. Prefer explicit `*` when learning. |
| `x.^2`, `x .* y` | Elementwise operations on arrays; ordinary `A * x` is matrix multiplication. |
| `(; state=x, derivative=dx)` | A named tuple; access fields with `.state` and `.derivative`. |
| `@assert condition` | Fail immediately if a check is false. |
| `==`, `===`, `isapprox(a, b; rtol=...)` | Value equality, identity/exact representation, or tolerance-based numerical comparison. |

Bare Julia numbers use **native SI numerical values** in these APIs:
`1e-6` farad, `100.0` ohm, `1e3` hertz and time in seconds. Julia does not parse
`1u` as a capacitor value. By contrast, a string sent to `parse_netlist` uses that
parser's supported SPICE-like suffixes. Keeping `1e-6` in Julia and
`"C1 a 0 1u"` in netlist text avoids mixing two languages.

`SIValue(1e-6, :farad)` adds a unit tag checked against a parameter declaration.
It is not a general dimensional-arithmetic package. Circuit vectors/matrices
store ordinary floating-point SI numbers; unit metadata explains their rows and
columns.

## Reproducible setup

Run from the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

The second command starts a REPL in the package environment. Paste the Julia
blocks below **in document order into the same session**. They deliberately reuse
variables and functions defined in earlier blocks. Julia 1.10 or newer is required.
The validated executable on the development machine is:

```sh
/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia --project=.
```

The core path uses standard-library dependencies. Optional Symbolics/SciML
examples require their own optional environment; they are not needed here.

## Worked device: a capacitor with parallel leakage

Choose positive terminal \(p\), negative terminal \(n\), branch voltage
\(v=V_p-V_n\), and current \(i\) flowing **from \(p\) to \(n\)**. At the positive
node, \(+i\) contributes to current leaving the node; at the negative node,
\(-i\) contributes. The capacitor obeys

$$
i=I(v)+\frac{dQ(v)}{dt}.
$$

For the lossy linear-charge case,

$$
I(v)=Gv,\qquad Q(v)=Cv,\qquad i=Gv+C\dot v.
$$

- \(G\): siemens (A/V), \(G\ge0\).
- \(C\): farads (C/V), \(C>0\).
- \(Q\): coulombs, assigned to the positive terminal; negative-terminal charge is
  \(-Q\).
- \(Gv\): conductive leakage current, with loss \(P_{\rm leak}=Gv^2\) watts.
- Stored energy: \(U=\tfrac12 Cv^2\) joules.

This is **parallel leakage**, equivalent to an ideal capacitor in parallel with
\(R_{\rm leak}=1/G\) when \(G>0\). It is not series ESR, dielectric memory or a
constant-loss-angle model. Its admittance is \(G+j\omega C\); its ratio of real to
imaginary admittance is \(G/(\omega C)\), which changes with frequency.

### Nonlinear charge, not an ambiguous “C(v)”

Use the existing nonlinear capacitor's convention, optionally with leakage:

$$
I(v)=Gv,\qquad Q(v)=Cv+\frac{\alpha}{3}v^3,\qquad
i=Gv+(C+\alpha v^2)\dot v.
$$

Here \(\alpha\) has units F/V². The passive supported case has \(C>0,\alpha\ge0\).
Two quantities often called “capacitance” are different:

$$
C_{\rm differential}(v)=\frac{dQ}{dv}=C+\alpha v^2,
\qquad
\frac{Q(v)}{v}=C+\frac{\alpha}{3}v^2\quad(v\ne0).
$$

Newton and biased AC need **\(dQ/dv\)**. If a desired differential capacitance is
\(C+\alpha v^2\), integrating it gives the factor \(1/3\) in charge. Substituting
`Q = (C + alpha*v^2)*v` describes a different device.

The stored electrical energy is the charging work:

$$
U(v)=\int_0^v u\,\frac{dQ(u)}{du}\,du
     =\frac12 Cv^2+\frac14\alpha v^4.
$$

Neither \(\tfrac12vQ(v)\) nor \(\tfrac12 C_{\rm differential}(v)v^2\) is generally
correct. Also \(vi=\dot U+Gv^2\): energy storage and dissipation are separate.
With \(G=0\), this law is the shipped `NonlinearCapacitor`/
`nonlinear.capacitor`; leakage extends the current law, not the charge law.

## Authoring the supported current/charge subset

The [current/charge frontend](../src/modeling/frontend/current_charge.jl)
accepts `VoltagePolynomial` objects, not Julia source strings.
For a voltage scale \(V_s\), coefficients multiply powers of \(x=v/V_s\).
Current coefficients therefore have units **A**, charge coefficients **C**.
The scale is positive and in volts. The passive subset allows nonnegative
coefficients at odd powers through degree 15, zero even-power coefficients,
and a strictly positive linear charge coefficient. An identically zero
current law is allowed.

This runnable block compiles both worked laws:

```julia
using CircuitDynamics

C = 1e-6       # F
alpha = 2e-5   # F/V^2
G = 1e-4       # S: a 10 kohm parallel leakage resistor
Vs = 1.0       # V: polynomial normalization, not a circuit source

linear_law = CurrentChargeLaw(
    current=VoltagePolynomial(:current, [0.0, G * Vs];
        voltage_scale=SIValue(Vs, :volt)),
    charge=VoltagePolynomial(:charge, [0.0, C * Vs];
        voltage_scale=SIValue(Vs, :volt)))

nonlinear_law = CurrentChargeLaw(
    current=VoltagePolynomial(:current, [0.0, G * Vs];
        voltage_scale=SIValue(Vs, :volt)),
    charge=VoltagePolynomial(:charge, [0.0, C * Vs, 0.0, alpha * Vs^3 / 3];
        voltage_scale=SIValue(Vs, :volt)))

lossy_model = compile_current_charge(linear_law)
nonlinear_model = compile_current_charge(nonlinear_law)
values = current_charge_values(nonlinear_model, 0.2)
@assert isapprox(values.charge, 2.533333333333333e-7; rtol=1e-14)
@assert isapprox(values.capacitance, 1.8e-6; rtol=1e-14)
@assert isapprox(values.energy, 2.8e-8; rtol=1e-14)
@assert isapprox(values.current, 2e-5; rtol=1e-14)
@assert isapprox(values.dissipation, 4e-6; rtol=1e-14)
```

`current_charge_values(...).current` is the **static** \(I(v)\), not the total
branch current \(I(v)+\dot Q(v)\). A voltage alone does not determine displacement
current; use `branch_current` on an analysis result for the total physical current.

At \(v=0.2\) V the results are:

| Quantity | Linear charge, leakage | Cubic charge, same leakage |
|---|---:|---:|
| \(Q\), C | \(2.0\times10^{-7}\) | \(2.533333333333333\times10^{-7}\) |
| \(dQ/dv\), F | \(1.0\times10^{-6}\) | \(1.8\times10^{-6}\) |
| \(Q/v\), F | \(1.0\times10^{-6}\) | \(1.266666666666667\times10^{-6}\) |
| \(U\), J | \(2.0\times10^{-8}\) | \(2.8\times10^{-8}\) |
| \(I\), A | \(2.0\times10^{-5}\) | \(2.0\times10^{-5}\) |
| \(P_{\rm leak}\), W | \(4.0\times10^{-6}\) | \(4.0\times10^{-6}\) |

### Polynomial syntax expands to the same constructor

The [`@poly` frontend](../src/modeling/frontend/polynomials.jl) offers readable
explicit monomials while keeping the same `VoltagePolynomial` representation.
Its header states **input quantity → output quantity** using literal symbols:
`:voltage => :charge` or `:voltage => :current`. `VoltagePolynomial` means “a
polynomial *in* voltage,” not “a polynomial that outputs voltage.”

Both of these forms put the body in the correct place:

```julia
poly_charge = @poly (:voltage => :charge, v) C*v + (alpha/3)*v^3
paren_charge = @poly(:voltage => :charge, v, C*v + (alpha/3)*v^3)
explicit_charge = VoltagePolynomial(:charge, (0, C, 0, alpha/3))
@assert poly_charge.coefficients === explicit_charge.coefficients
@assert paren_charge.coefficients === explicit_charge.coefficients
@assert poly_charge.voltage_scale == explicit_charge.voltage_scale

macro_law = CurrentChargeLaw(
    current=(@poly (:voltage => :current, v) SIValue(G, :ampere)*v),
    charge=(@poly (:voltage => :charge, v) SIValue(C, :coulomb)*v +
        SIValue(alpha/3, :coulomb)*v^3))
macro_model = compile_current_charge(macro_law)
@assert typeof(macro_model.kernel) === typeof(nonlinear_model.kernel)
@assert current_charge_values(macro_model, 0.2) == values
```

The tuple form in `explicit_charge` uses parentheses to construct an immutable
tuple; the original vector constructor remains supported. Parenthesize macro
invocations used as keyword values, as in `current=(...)` and `charge=(...)`.

Julia requires a space before the tuple header if the body follows it:
`@poly (:voltage => :charge, v) body`. Alternatively place all arguments, including
the body, inside the macro parentheses:
`@poly(:voltage => :charge, v, body)`.
Do **not** write `@poly(:voltage => :charge, v) body`: Julia does not parse that
form. Old output-only headers such as `@poly (:charge, v) ...` are not supported.
Write `b*v`, not `bv`; `bv` is one identifier, not multiplication.

#### The placeholder is normalized, not a measured node voltage

In the header, `v` is a syntactic placeholder for
**`input/input_scale`**. It need not exist as a Julia variable and is neither read
nor bound by the macro. Coefficients and scale expressions, on the other hand,
are evaluated in the caller's scope at construction.

`input_scale` is the macro keyword; it translates to the existing constructor's
`voltage_scale` keyword. For the supported voltage-input mappings it is positive,
in volts, and defaults to 1 V. Changing the placeholder name does not change this
normalization. To preserve the physical \(Q=Cv_{\rm physical}+
\alpha v_{\rm physical}^3/3\) law with a 0.2 V scale:

```julia
Vs_normalized = 0.2
normalized_charge = @poly (:voltage => :charge, v,
    input_scale=SIValue(Vs_normalized, :volt)) (C*Vs_normalized)*v +
        (alpha*Vs_normalized^3/3)*v^3
normalized_explicit = VoltagePolynomial(:charge,
    (0, C*Vs_normalized, 0, alpha*Vs_normalized^3/3);
    voltage_scale=SIValue(Vs_normalized, :volt))
@assert normalized_charge.coefficients === normalized_explicit.coefficients
@assert normalized_charge.voltage_scale == normalized_explicit.voltage_scale
```

The coefficients still have **output units**: A for a current polynomial, C for
a charge polynomial. They are not F/S coefficients merely because the placeholder
is conventionally named `v`. With scale \(V_s\), physical \(Gv\) requires coefficient
\(GV_s\) A and physical \(Cv\) requires \(CV_s\) C. Compute scalar arithmetic
first, then tag a coefficient with `SIValue`; this macro does not introduce
general dimensional arithmetic.

`v` is the conventional voltage-input placeholder. Another **bare symbol**,
for example `x` in `@poly (:voltage => :charge, x) C*x`, is valid but emits a
warning **at macro expansion**. It is not rejected and does not log again during
construction, kernel evaluation or solver iterations. `i` is reserved as the
convention for a future current-input backend; naming a voltage-input placeholder
`i` does not switch its input quantity.

#### Explicit syntax does not broaden physical admissibility

The header mapping must contain literal symbols. A runtime variable such as
`mapping`, or a variable in place of `:charge`, is rejected at expansion.
Only the two voltage-input mappings above select implemented numerical backends.
`:current => :flux`, `:voltage => :flux` and phase-input mappings are future
possibilities, **currently rejected**, not aliases for the voltage backend.

| Body or header | Outcome |
|---|---|
| `C*v + (alpha/3)*v^3` | Supported explicit monomials; constructor checks the resulting coefficients. |
| `(C/2)*v + (C/2)*v` | Repeated powers added during construction. |
| `0` with `:voltage => :current` | Supported zero static-current law. |
| `v*v*v`, `(1+v)^3`, `2*(v+v^3)` | Rejected at expansion; write separate explicit powers/monomials. |
| `sin(v)`, `v/(1+v)`, `v^n` with nonliteral `n` | Rejected at expansion. |
| `v^2 + v + 1`, `-v` | Syntax can expand, but the passive constructor rejects nonzero even/constant or negative coefficients. |
| `v^3` with `:voltage => :charge` | Rejected by the constructor: charge needs a positive linear term. |

Bodies support sums/subtractions, scalar multiplication/division and literal
integer powers from 0 through 15. Scalar coefficients must not depend on the
placeholder. The underlying voltage-law contract still requires nonnegative
odd-power coefficients, zero even/constant terms, and positive linear charge;
zero-valued even-power terms are harmless. These voltage-law passivity rules
must not be assumed valid for hypothetical other-input backends.

At expansion, the conventional charge example becomes the existing constructor
call `VoltagePolynomial(:charge, (0, C, 0, alpha/3))`, not an expression evaluator
stored inside the model. Macro expansion has compilation cost and coefficient
arithmetic has construction cost. **There is no additional numerical
kernel/solver evaluation layer**: both authoring forms produce the same type,
immutable coefficient tuple, derivative/energy coefficients and compiled Horner
kernels. This is not a claim that construction or circuit solves allocate zero
bytes, nor that a macro speeds up the solver. The
[polynomial tests](../test/models/polynomials.jl) cover representation, expansion,
warnings and numerical equivalence through the normal package test runner.

### What the local IR contains

`compile_current_charge` returns a
[`BranchConstitutive`](../src/modeling/frontend/equations.jl).
Its local coordinates are \(y=[v,i]\), with one current equation and one
corresponding charge-storage row:

$$
q(y)=[Q(v)],\qquad f(y)=[I(v)-i],\qquad
\dot q+f=0.
$$

For the cubic-charge example,

$$
J_q=\begin{bmatrix}C+\alpha v^2&0\end{bmatrix},\qquad
J_f=\begin{bmatrix}G&-1\end{bmatrix}.
$$

The \(1\times2\) matrices differentiate one row with respect to two coordinates.
The zero in \(J_q\)'s current column says storage does not depend on \(i\).
The \(-1\) in \(J_f\) enforces the chosen positive-to-negative current.
`q` is in C, `f` in A; \(J_q[:,1]\) is in F,
\(J_q[:,2]\) in C/A, and \(J_f\)'s columns in S and A/A.

```julia
local_ir = constitutive_values(nonlinear_model, [0.2, 2e-5])
@assert size(local_ir.q) == (1,)
@assert size(local_ir.dq) == (1, 2)
@assert isapprox(local_ir.dq[1, 1], 1.8e-6; rtol=1e-14)
@assert local_ir.dq[1, 2] == 0.0
@assert local_ir.df == [G -1.0]
@assert isapprox(local_ir.f[1], 0.0; atol=1e-18)
```

Charge units do not mean a transient solver integrates a newly invented charge
state instead of satisfying KCL. The declared physical storage coordinate here
is voltage; charge is evaluated from that voltage. For more complex branches,
the IR can include explicitly declared internal phase/flux-related equations.

## From a definition to a connected circuit

A numerical branch model is not a placed component yet. A definition adds
parameter contracts and ports; an instance adds actual values and nodes; an
assembly adds the rest of the circuit.

The following original helper uses the public definition/registration API. The
factory's dictionary `p` contains validated SI parameter values. Positive leakage
is required in these two custom definitions so their declared `:passive` energy
contract agrees with their realization. For a lossless capacitor use the shipped
catalog entry shown later. The new builtin `electrical.lossy_capacitor` is also
available; the custom helper here illustrates generic definition authoring rather
than requiring a special capacitor registration interface.

```julia
function capacitor_definition(id; cubic_default=0.0)
    factory = p -> compile_current_charge(CurrentChargeLaw(
        current=VoltagePolynomial(:current, [0.0, 1 / p["r_leak"]]),
        charge=VoltagePolynomial(:charge,
            [0.0, p["c"], 0.0, p["alpha"] / 3])))
    return ModelDefinition(id, 1, factory;
        description="Capacitor with explicit odd polynomial charge and parallel leakage",
        parameters=[
            ModelParameter("c", :farad, 1e-6; lower=0, strict_lower=true),
            ModelParameter("alpha", :farad_per_volt_squared, cubic_default; lower=0),
            ModelParameter("r_leak", :ohm, 1e4; lower=0, strict_lower=true)],
        ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb],
        validity="Smooth fixed-storage capacitor with positive parallel leakage resistance",
        energy=:passive, noise=:unsupported)
end

registry = load_model_catalog()
register_model!(registry, capacitor_definition("guide.lossy_capacitor"))
register_model!(registry, capacitor_definition("guide.nonlinear_capacitor";
    cubic_default=2e-5))

base = parse_netlist("""
Vdrive s 0 DC 0.202 AC 0.001 0
Rfeed s a 100
""")
lossy_instance = instantiate_model(registry, "guide.lossy_capacitor", "xlossy";
    ports=Dict("branch" => ("a", "0")))
nonlinear_instance = instantiate_model(registry, "guide.nonlinear_capacitor", "xcap";
    ports=Dict("branch" => ("a", "0")))

lossy_circuit = compile_models(ModelAssembly(registry, base;
    instances=[lossy_instance]))
circuit = compile_models(ModelAssembly(registry, base;
    instances=[nonlinear_instance]))
```

The factory uses the default 1 V polynomial scale. Its linear current coefficient
is therefore the numerical value \(1/R_{\rm leak}\) in amperes at 1 V; its
charge coefficients are the numerical values \(C\) and \(\alpha/3\) in coulombs
at that scale. The definition declares leakage as a checked ohmic parameter,
`"r_leak"`, rather than relying on a conductance-unit tag.

The circuit is an ideal voltage source, 100 Ω feed resistor, and the oriented
capacitor/leakage branch to ground. There is no hidden grounding resistor,
matched load or drive source manufactured by the model.

Names and parameter keys are normalized to lowercase. The instance binds its
`"branch"` to `("a","0")`; `"p"` and `"n"` in the definition are abstract terminal
names. `"0"` is circuit ground. Parameters can be overridden with
`parameters=Dict("c"=>SIValue(2e-6, :farad))` at instantiation, followed by a new
assembly/compilation.

### The same lossless charge from the shipped catalog

```julia
catalog_instance = instantiate_model(registry, "nonlinear.capacitor", "xideal";
    parameters=Dict("capacitance" => C, "cubic" => alpha),
    ports=Dict("branch" => ("a", "0")))
catalog_ir = constitutive_values(catalog_instance.implementation, [0.2, 0.0])
@assert isapprox(catalog_ir.q[1], local_ir.q[1]; rtol=1e-14)
@assert isapprox(catalog_ir.dq[1, 1], local_ir.dq[1, 1]; rtol=1e-14)
@assert catalog_ir.df == [0.0 -1.0]
```

See [the shipped nonlinear charge model](../models/nonlinear/charge.jl).
The high-level current/charge frontend lowers to this same kind of storage/static
branch IR; it does not add a second analysis engine.

The shipped convenience constructors also use that frontend. The new
[`LossyCapacitor`](../models/primitives/lossy_capacitor.jl) and its
`electrical.lossy_capacitor` catalog entry use `capacitance` in F and
`conductance` in S; the catalog supports checked `:siemens` tags:

```julia
builtin_lossy = instantiate_model(registry, "electrical.lossy_capacitor", "xbuiltin";
    parameters=Dict("capacitance"=>SIValue(C, :farad),
        "conductance"=>SIValue(G, :siemens)),
    ports=Dict("branch"=>("a", "0")))
@assert current_charge_values(builtin_lossy.implementation, 0.2) ==
    current_charge_values(lossy_model, 0.2)
@assert current_charge_values(LossyCapacitor(capacitance=C, conductance=G), 0.2) ==
    current_charge_values(lossy_model, 0.2)
@assert current_charge_values(
    NonlinearCapacitor(capacitance=C, cubic=alpha, conductance=G), 0.2) == values
```

`NonlinearCapacitor`'s optional `conductance` keyword defaults to zero. Its existing
`nonlinear.capacitor` catalog entry deliberately retains only `capacitance` and
`cubic`, hence zero leakage; add a separate primitive leakage resistor when using
that catalog entry as the lossy nonlinear reference. The lossy builtin accepts
\(G=0\) as a lossless limit under its passive catalog contract.

## DC, AC, TD and HB use that same law

### DC: stationary charge carries no current

At a stationary operating point, \(\dot Q=0\), so \(i=Gv\). Charge and energy can
be nonzero even though charge current is zero. With a 0.202 V source,
\(R=100\) Ω and \(G=10^{-4}\) S:

$$
v_0=\frac{0.202}{1+RG}=0.2\ \text{V},\qquad i_0=20\ \mu\text{A}.
$$

```julia
op = solve_dc(circuit)
@assert isapprox(node_voltage(op, "a"), 0.2; atol=1e-12)
@assert isapprox(branch_current(op, "xcap"), 2e-5; atol=1e-12)
```

`op.state` is the physical MNA vector, not just a capacitor voltage. In this
four-unknown nonlinear assembly its entries are `v:s`, `v:a`, `i:vdrive`,
`i:xcap`. Its nominal DC values are `[0.202, 0.2, -2e-5, 2e-5]`: the ideal
voltage source supplies current, so its positive-to-negative current is negative.
Inspect `circuit.unknown_names` instead of assuming an ordering in other circuits.

With \(x=[v_s,v_a,i_{\rm drive},i_{\rm cap}]\), \(R=100\) Ω, the actual assembled
equations are especially easy to inspect:

$$
q(x)=
\begin{bmatrix}0\\0\\0\\Q(v_a)\end{bmatrix},\qquad
f(x)=
\begin{bmatrix}
(v_s-v_a)/R+i_{\rm drive}\\
(v_a-v_s)/R+i_{\rm cap}\\
v_s\\
Gv_a-i_{\rm cap}
\end{bmatrix},\qquad
b(t)=\begin{bmatrix}0\\0\\u_{\rm drive}(t)\\0\end{bmatrix}.
$$

At this bias, \(J_q\) has only one nonzero entry,
\((J_q)_{4,2}=1.8\times10^{-6}\) F, and

$$
J_f=
\begin{bmatrix}
0.01&-0.01&1&0\\
-0.01&0.01&0&1\\
1&0&0&0\\
0&0.0001&0&-1
\end{bmatrix}.
$$

Numerical entries are SI values with the row/column units described below.
The first two rows enforce KCL, the third the source voltage, and the fourth the
constitutive branch law. \(J_q\) is singular **by design**: only one independent
electrical storage coordinate exists in this four-unknown circuit.

```julia
global_ir = nonlinear_values(circuit, op.state)
@assert circuit.unknown_names == ["v:s", "v:a", "i:vdrive", "i:xcap"]
@assert size(global_ir.dq) == size(global_ir.df) == (4, 4)
@assert isapprox(global_ir.q[4], values.charge; rtol=1e-10)
@assert isapprox(global_ir.dq[4, 2], 1.8e-6; rtol=1e-10)
```

### AC: linearize at the explicitly supplied bias

For a small perturbation at \(v_0\),

$$
\delta i=\left[G+j\omega(C+\alpha v_0^2)\right]\delta v.
$$

This is not the unbiased capacitance and not \(Q(v_0)/v_0\). In the circuit above,

$$
\delta v_a=\frac{A}{1+R[G+j\omega(C+\alpha v_0^2)]},
$$

where \(A\) is the source's **peak** AC phasor.

```julia
f0 = 1e3
A = 1e-3
ac = solve_ac(circuit, Frequency([f0]); operating_point=op)
Y = G + 2pi * im * f0 * (C + alpha * 0.2^2)
expected_voltage = A / (1 + 100 * Y)
@assert isapprox(node_voltage(ac, "a")[1], expected_voltage; rtol=1e-10)
@assert isapprox(branch_current(ac, "xcap")[1],
    Y * expected_voltage; rtol=1e-10)
```

The nonlinear AC matrix is \(J_f(x_0)+j\omega J_q(x_0)\). Both are
\(4\times4\) here. MNA mixes units: node KCL rows are A, source-voltage rows are
V, and the branch constitutive row is A. Corresponding storage rows have C or Wb
units. A matrix entry is a row-unit/coordinate-unit slope, not uniformly “ohms”
or uniformly “siemens.”

For the **linear-charge lossy** case, an independent primitive reference is
literally a parallel resistor and capacitor:

```julia
primitive_reference = compile_netlist(parse_netlist("""
Vdrive s 0 DC 0.202 AC 0.001 0
Rfeed s a 100
Rleak a 0 1e4
Cideal a 0 1e-6
"""))
lossy_op = solve_dc(lossy_circuit)
lossy_ac = solve_ac(lossy_circuit, Frequency([f0]); operating_point=lossy_op)
primitive_ac = solve_ac(primitive_reference, Frequency([f0]))
@assert isapprox(node_voltage(lossy_ac, "a")[1],
    node_voltage(primitive_ac, "a")[1]; rtol=1e-10)
```

The primitive reference has three MNA unknowns; the constitutive implementation
retains its explicit capacitor branch current as a fourth. Equal voltages do not
require identical internal dimensions. For a constant source and zero initial
capacitor voltage, both describe
\(v_a(t)=v_\infty[1-\exp(-t/\tau)]\), with
\(v_\infty=u/(1+RG)\) and \(\tau=C/(G+1/R)\).

### TD: preserve the original charge law in a step

For backward Euler, the assembled residual at \(t_{n+1}=t_n+h\) is

$$
R(x_{n+1})=
\frac{q(x_{n+1})-q(x_n)}{h}+f(x_{n+1})-b_{n+1},
\qquad
J_R=\frac{J_q(x_{n+1})}{h}+J_f(x_{n+1}).
$$

For trapezoidal stepping, static/source terms are averaged:

$$
R=
\frac{q_{n+1}-q_n}{h}
+\frac12(f_{n+1}-b_{n+1})
+\frac12(f_n-b_n),\qquad
J_R=\frac{J_q(x_{n+1})}{h}+\frac12J_f(x_{n+1}).
$$

This is **original-q** stepping. It does not replace the charge difference with
a frozen \(C_{\rm differential}(v_n)(v_{n+1}-v_n)\). For nonlinear charge, those
are different discretizations.

```julia
drive = SinusoidalSource(A, f0; phase=pi/2, offset=0.202)
times = collect(range(0.0, 2 / f0; length=201))
td = solve_transient(circuit, times;
    waveforms=Dict("vdrive" => drive),
    initial=Dict("xcap.voltage" => 0.2),
    maxstep=1 / (200 * f0))
@assert length(node_voltage(td, "a")) == length(times)
@assert length(branch_current(td, "xcap")) == length(times)
@assert all(isfinite, td.stored_energy)
```

Here `SinusoidalSource` is a **cosine** with phase in radians:
\(u(t)=\mathrm{offset}+A\cos(2\pi f_0t+\phi)\). Choosing \(\phi=\pi/2\) starts
the source at its DC offset. `initial` gives the capacitor voltage, not a charge
in coulombs; the law maps it to \(Q(0.2)\). Outputs are sample times reported by
dense output; adaptive steps between them are controlled by a local-truncation-
error test (`reltol`, `trtol`, `vntol`, `abstol`, `chgtol`) and capped by
`maxstep`. `adaptive=false` restores fixed steps that land on every sample, with
failed Newton steps halved down to `minstep`.

### HB: differentiate Fourier charge after evaluating nonlinear charge

The Fourier convention is

$$
x(t)=X_0+2\operatorname{Re}\sum_{k=1}^{H}X_k e^{jk\omega_0t}.
$$

Thus \(X_0\) is real DC and \(X_k\), for \(k>0\), is half the cosine peak phasor.
HB synthesizes collocation samples of the **whole waveform**, evaluates \(Q(v(t))\)
and \(I(v(t))\) there, transforms those values, and applies \(jk\omega_0\) to the
charge coefficients:

$$
jk\omega_0\,\widehat Q_k+\widehat I_k-\widehat i_k=0.
$$

The order matters. Evaluating \(Q\) separately on each voltage harmonic would
miss cross-products and harmonic mixing. Cubic charge mixes DC and harmonics;
for example, even a single zero-bias sinusoid generates a third-harmonic charge.
The retained real-coordinate Jacobian couples harmonic coordinates.

For an imposed \(v(t)=A\cos\theta\) at zero bias, the original charge law gives

$$
Q(t)=\left(CA+\frac{\alpha A^3}{4}\right)\cos\theta
     +\frac{\alpha A^3}{12}\cos3\theta.
$$

The derivative multiplies those terms by their own angular frequencies:
the third-harmonic **charge-current peak** is
\(3\omega_0(\alpha A^3/12)=\omega_0\alpha A^3/4\).
The positive-frequency charge coefficients are half the displayed cosine
amplitudes. This illustration imposes the voltage waveform; in a connected
circuit, the solved voltage itself can have harmonics. A nonzero bias also
permits even-harmonic mixing from the cubic charge law.

```julia
H = 3
spectrum = zeros(ComplexF64, H + 1)
spectrum[1] = 0.202
spectrum[2] = (A / 2) * exp(im * pi/2)
hb_problem = NonlinearHBProblem(circuit, f0, H;
    source_spectra=Dict("vdrive" => spectrum), samples=8 * H + 1)
hb = solve_hb(hb_problem; operating_point=op)
@assert hb.converged
@assert size(hb.state) == (length(circuit.unknown_names), H + 1)
reconstructed = hb_waveform(hb, times)
@assert size(reconstructed) == (length(circuit.unknown_names), length(times))
```

This HB run and TD run use the same periodic source law, including DC and phase.
The TD initial condition is not necessarily the exact periodic solution at
\(t=0\), so an immediate pointwise TD/HB equality is not expected. Allow startup
decay or initialize from a consistent HB waveform before making that comparison.
For infinitesimal drive, the HB first harmonic tends to the corresponding AC
phasor divided by two. At finite drive, HB includes nonlinear mixing whereas AC
does not.

The earlier `ac` example uses zero source phase; this TD/HB example uses
\(\pi/2\). Its small-signal HB limit therefore corresponds to
`node_voltage(ac, "a")[1] * exp(im*pi/2) / 2`, not the unrotated AC value.

| Source representation | DC | Fundamental |
|---|---|---|
| Netlist `DC 0.202 AC 0.001 90` | 0.202 V operating-point value | AC peak \(0.001e^{j\pi/2}\) V; parser phase is degrees |
| `SinusoidalSource(0.001, f0; phase=pi/2, offset=0.202)` | 0.202 V offset | TD cosine peak 0.001 V; phase is radians |
| HB spectrum | `spectrum[1] = 0.202` | `spectrum[2] = 0.0005 * exp(im*pi/2)` |

AC specification does **not** automatically become a TD waveform.
DC source values do not automatically become a nonlinear periodic pump.
Source overrides are keyed by actual independent source names; a source-free
model definition does not secretly supply a drive.

## Initial charge is not a Newton guess

An operating point solves the stationary algebraic equations. A Newton `initial`
guess for `solve_dc` selects a starting iterate; it does not enforce a voltage,
charge, phase or inductor current in the final solution.

Transient initialization is a different task:

- A capacitor voltage fixes stored charge through its law.
- An inductor/kinetic-inductor current fixes stored flux through its law.
- A declared Josephson phase fixes an internal storage coordinate subject to its
  model/circuit constraints.
- Instantaneous KCL and ideal-source voltage constraints must still hold.

`initialize_nonlinear` accepts every named physical storage coordinate in a
dictionary, or a complete checked MNA state/operating point. It solves the remaining
algebraic coordinates and computes a consistent derivative. Inspect
`circuit.storage_names` and `circuit.storage_units`; they are not necessarily names
of the charge/flux residual rows.

For this circuit, `Dict("xcap.voltage"=>0.2)` is valid even when the source has a
nonzero slope: the resistor and branch current can satisfy KCL. If an ideal
voltage source is directly across a capacitor, its imposed initial voltage must
agree with that storage value. Extra initial charges cannot override the ideal
source equation. Shared capacitor loops and higher-index topologies can make
initialization inconsistent or unsupported.

With no physical `initial`, nonlinear TD obtains a DC solution using source
values at the starting time; `guess` is only a numerical starting guess.
When passing a complete state, do not reuse a stale branch current after changing
the waveform's initial source value.

## What lowering does and does not mean

The implementation has several concrete realizations behind a common catalog:

1. **Primitive/subcircuit bridge.** Catalog R/L/C return `MetaComponent` bodies.
   [The capacitor factory](../models/primitives/capacitor.jl), for example,
   returns an actual `C1 p n {c}` body. Hierarchy expansion resolves its parameters
   and names; [netlist compilation](../src/modeling/compilation/netlist.jl)
   stamps the resulting elements. This is working reuse, not proof that R/L/C
   have all been rewritten in a universal equation frontend.
2. **Linear RF realization.** `RealMultiport` contributes state/port equations
   with explicit reference impedances and energy contracts to a linear
   `CompiledModelCircuit`. RF incoming/outgoing waves are not the nonlinear
   branch coordinates used above.
3. **Constitutive branch realization.** `BranchConstitutive` contributes local
   \(q,f,J_q,J_f\). [Nonlinear compilation](../src/modeling/compilation/nonlinear.jl)
   creates local-to-global voltage/current/state maps, adds branch currents to
   KCL, preserves physical metadata, and checks declared storage rank.

For example, a branch between nodes \(p,n\) has an incidence vector \(a\) with
\(+1\) at \(p\), \(-1\) at \(n\). Its local voltage is \(a^\mathsf Tx\).
The map from global \(x\) to local \(y\) also selects its MNA branch-current
coordinate. The local Jacobians are multiplied by this map before being added
to the global rows. Linear primitive storage/static stamps contribute \(Ex\)
and \(Kx\), so the combined nonlinear equations are

$$
q(x)=Ex+\sum_{\rm unfused\ branches}q_{\rm local}(M_{\rm branch}x),\qquad
f(x)=Kx+\sum_{\rm unfused\ branches}f_{\rm local}(M_{\rm branch}x),
$$

where each sum is inserted into that branch's assigned rows.
Affine current/charge branches have already been folded into \(E,K\) and are
excluded from these sums, avoiding double stamping.
`nonlinear_values(circuit, op.state)` exposes these combined values and matrices.

For advanced authors, `BranchConstitutive` accepts deterministic trusted
numerical kernels plus analytic derivatives and storage declarations. That
low-level interface is not an unrestricted high-level language, nor does
registration prove correctness at every possible state. The current/charge
frontend adds stronger bounded polynomial checks and derives its own slopes.
Neither route offers arbitrary delays, event laws or topology changes.

## Efficiency and measurement

`compile_current_charge` freezes polynomial coefficients into owned immutable
tuples and constructs analytic derivative/energy coefficients. The resulting
numeric Horner kernels evaluate the law. There is **no parsing or symbolic
interpretation of a source expression at every Newton iteration or timestep**.
`@poly` is an authoring-time syntax transformation to that same constructor,
not an extra runtime dispatcher or polynomial representation.
The global nonlinear evaluator still maps coordinates and assembles numerical
values/Jacobians; that work and solver allocations are real costs.

Separate these costs when measuring:

- Package loading/precompilation and **first JIT** of newly exercised methods.
- Circuit construction/elaboration/lowering.
- Warm repeated DC/AC/TD/HB solves with the same topology.
- Local law evaluation, which is not a whole-circuit solve.

A legitimate lower-level comparison uses the same topology, \(I,Q\), analytic
derivatives, source conventions, time/frequency grids, harmonic/sample counts,
Newton tolerances and observables. The lossless cubic case can be compared to
the existing `nonlinear.capacitor`; the lossy affine case can be compared to an
explicit parallel resistor and capacitor. Agreement should be reported separately
from timing. A faster microkernel does not establish a faster circuit solver,
and “zero allocations” in a local evaluation does not imply a zero-allocation
solve.

Affine current/charge laws are now recognized from their coefficients, and their
exact constant \(J_q,J_f\) contributions are folded once into the existing
`CompiledNonlinearCircuit`'s \(E,K\). Their repeated local evaluation is skipped.
The explicit branch-current coordinate and storage/current/energy metadata remain;
this is not algebraic elimination into a smaller `CompiledModelCircuit`.
Non-affine frontend laws use in-place global numerical stamping from the compiled
Horner output, avoiding intermediate local vector/matrix construction. Global
residuals, Jacobians, factorization and solve results still allocate.

No sparse solver, automatic differentiation or universal ModelingToolkit
optimization is implied by the word “lowering.”

### Whole-circuit measurements after both frontend integrations

These are actual Julia **1.11.1** measurements on the macOS development machine,
not portable performance guarantees. They come from the public
[current-law experiment](../examples/experiments/current_law_capacitors.jl) after
both current/charge and `@poly` integration. Each operation was warmed and then
measured **five times** with GC requested outside the timed region. Tables use
the median total operation wall time and median **allocated bytes**, not retained
memory or peak resident size. Raw samples also record GC and compiler time.

The benchmark differs from the small 1 mV example earlier:

- \(R=100\) Ω, \(C=1\,\mu\text{F}\), \(G=0.002\) S; the nonlinear case also has
  \(\alpha=2\times10^{-5}\) F/V². Bias source is 0.1 V.
- AC: 81 logarithmically spaced frequencies, 10 Hz–100 kHz, **1 V peak**
  excitation in both implementations. This is a linearized response, not a
  claim that a 1 V physical perturbation remains small.
- TD/HB: 0.2 V cosine peak with 0.1 V offset, \(f_0=1\) kHz, same source phase
  and physical circuit. TD is independently integrated, not reconstructed HB.
- TD: eight cycles, 769 requested samples, `maxstep=1/(768*f0)`, actually **6465
  steps**, zero failed-step refinements. Requested samples and solver steps differ.
- HB: \(H=11\), 89 collocation samples, 92 real coordinates for the four-unknown
  RC circuit; refinement uses \(H=15\), 121 samples.
- Matched nonlinear Newton controls: `rtol=1e-10`, `atol=1e-12`, also used for
  the coarse/refined comparisons. Native linear routines accept the TD controls
  but do not perform nonlinear Newton iterations.
- RC DC took one iteration in each authored case; HB took one iteration for
  affine charge and four for cubic charge.

The affine reference is an independent primitive `Rleak || C`; the nonlinear
reference is the existing lossless catalog capacitor plus a primitive leakage
resistor. All physical values, excitation amplitudes, grids and applicable
tolerances match. The latter reference now uses the same charge frontend,
so it checks integration/compatibility rather than an independent charge formula.
To compare total branch current against a primitive `Rleak || C` reference, sum
its leakage-resistor and capacitor currents; the primitive capacitor current
alone omits conduction. The numerical equality table below compares node voltage.

**Warm RC results.** “Build + compile” includes definition/registration,
instantiation and assembly; the nonlinear catalog reference also includes
catalog/schema loading. “Descriptor only” compiles prebuilt inputs, a fairer
comparison of lowering itself. AC reuses the descriptor and DC point; TD includes
initialization; HB includes problem construction and solution.

| Case / operation | Authored median, ms | Reference median, ms | Authored allocated B | Reference allocated B |
|---|---:|---:|---:|---:|
| Affine: build + compile | 0.286 | 0.058 | 63,840 | 20,536 |
| Affine: descriptor only | 0.100 | 0.013 | 24,664 | 3,392 |
| Affine: 81-point AC | 0.437 | 0.064 | 730,968 | 68,672 |
| Affine: TD | 192.721 | 13.346 | 179,226,672 | 26,326,096 |
| Affine: HB | 58.121 | 0.047 | 158,522,480 | 15,816 |
| Cubic: build + compile | 0.206 | 1.240 | 66,944 | 717,408 |
| Cubic: descriptor only | 0.134 | 0.129 | 26,232 | 27,224 |
| Cubic: 81-point AC | 0.406 | 0.420 | 731,032 | 731,192 |
| Cubic: TD | 202.991 | 240.331 | 308,075,112 | 314,342,456 |
| Cubic: HB | 121.372 | 151.301 | 396,289,624 | 396,289,624 |

**First calls are not warm results.** The following records total wall time and
observed compiler time from Julia's `@timed` fields, in milliseconds. They are
first calls in that experiment process, **not clean cold-package benchmarks**:
earlier operations may already have compiled methods reused by later rows.
Compiler time is reported rather than subtracted to invent an adjusted solve
time. Recompile time was zero in these measurements.

| Case / operation | Authored wall / JIT, ms | Reference wall / JIT, ms |
|---|---:|---:|
| Affine: build + compile | 1634.196 / 1609.531 | 0.081 / 0 |
| Affine: descriptor only | 0.076 / 0 | 0.019 / 0 |
| Affine: AC | 32.509 / 31.940 | 0.106 / 0 |
| Affine: TD | 1053.576 / 871.201 | 676.407 / 660.300 |
| Affine: HB | 131.110 / 46.130 | 0.081 / 0 |
| Cubic: build + compile | 180.512 / 179.834 | 3075.713 / 3066.186 |
| Cubic: descriptor only | 0.036 / 0 | 0.159 / 0 |
| Cubic: AC | 0.401 / 0 | 0.426 / 0 |
| Cubic: TD | 200.941 / 12.972 | 229.451 / 10.379 |
| Cubic: HB | 108.831 / 0 | 133.349 / 0 |

The affine descriptor's constant-Jacobian cache was checked against the exact
coefficient-derived matrices, but its **generic residual/Newton TD and HB path
remains substantially slower and more allocating than optimized native linear
solves**. It retains four MNA unknowns versus the primitive reference's three.
Both nonlinear circuits retain four; their close descriptor/AC results are
consistent with shared numeric kernels. The modest timing differences do not
establish a general speedup, especially on a shared machine.

### Numerical equality, refinement and RLC check

In the final RC run, maximum authored/reference errors were:

| Case | AC, V per 1 V source | TD, V | HB coefficient, V |
|---|---:|---:|---:|
| Affine | \(2.221\times10^{-16}\) | \(1.713\times10^{-14}\) | \(8.727\times10^{-17}\) |
| Cubic | \(2.355\times10^{-16}\) | \(3.053\times10^{-16}\) | \(1.388\times10^{-17}\) |

Independent settled TD versus \(H=11\) HB differed by \(3.600\times10^{-7}\) V
(affine) and \(8.616\times10^{-7}\) V (cubic). For the cubic case, comparison
against refined \(H=15\) HB improved from \(8.615\times10^{-6}\) V at
`maxstep=1/(192*f0)` to \(6.005\times10^{-7}\) V at `1/(768*f0)`;
the \(H=11\) to \(H=15\) waveform change was \(3.180\times10^{-7}\) V.
Tiny same-equation reference errors do not replace these discretization checks.

The separately executed RLC variant adds 1 mH in series:
\(L\dot i_s+Ri_s+v=u_s\), \(i_s=Gv+\dot Q(v)\).
It retained six authored unknowns versus five in the affine primitive reference,
and six versus six in the nonlinear reference; storage rank was two and HB had
138 real coordinates. Nonlinear HB took five iterations. Settled TD/HB voltage
differences were \(3.854\times10^{-7}\) V (affine) and \(1.282\times10^{-6}\) V
(cubic), with matching source/grid/tolerance controls.
RLC nonlinear HB was actually **slower** in this run: warm median 325.065 ms
authored versus 272.826 ms reference, both allocating 950,763,712 B.
That reversal is another reason not to infer a universal performance advantage.

All sixteen physical CSV files across RC/RLC before and after the `@poly`
syntax migration were byte-identical. A separate fresh-process macro/tuple
check measured equal warmed construction allocations (592 B each) and equal
local evaluation allocations (80 B each) in that particular global call context.
Those are equivalence checks, **not zero-allocation circuit-solve claims**.

### Reproduce the workflow and measurements

```sh
julia --project=. examples/experiments/current_law_capacitors.jl
julia --project=. examples/experiments/current_law_capacitors.jl examples/plots/current_law_capacitors
julia --project=. -e 'include("examples/experiments/current_law_capacitors.jl"); current_law_capacitors(nothing; topology=:rlc, repetitions=5)'
```

The optional output-directory argument creates waveform, AC, harmonic and
law/energy CSVs for each case, plus `metrics.csv`, `metrics_samples.csv` and
`solver_statistics.csv`. The callable is
`current_law_capacitors(output=nothing; topology=:rc, repetitions=5)`.
Results include physical solutions, reference errors and refinement results;
metrics include first-call wall/compiler time, warm median/best wall time and
allocated bytes. Run the two topology variants in separate fresh processes when
comparing first-call compilation. Substitute the explicit Julia executable from
[setup](#reproducible-setup) when Julia is not on PATH.

## Limits and how to check a result

### Supported numerical contracts, not universal SPICE

- **Regular fixed storage range, index-1 constraints.** Declared storage and
  Jacobian ranks must agree; state-dependent changes to the storage range,
  singular/higher-index derivative solves and arbitrary DAE index reduction are
  not supported.
- **Nonlinear TD sources.** Nonlinear TD accepts constants,
  `SinusoidalSource`, `PulseSource` (including netlist PULSE), `PWLSource`,
  `ExpSource`, `SFFMSource` and callables `t -> value` (rate by `ForwardDiff`),
  honouring their breakpoints; events are not supported on this path. The
  dense `CompiledModelCircuit` TD path still accepts only constants and
  `SinusoidalSource`. Primitive linear TD has its own explicit source laws/breakpoints,
  including supported PULSE handling. The optional SciML linear adapter is
  narrower again: constant overrides, no PULSE/callbacks. A waveform supported
  by one path is not automatically supported by another.
- **Physical nonlinear branch currents.** Nonlinear branch assembly rejects
  mixing its constitutive models with `RealMultiport` RF wave blocks; use
  explicit supported R/L/C constraints for this path. `model_waves` does not
  silently convert nonlinear branch results into an RF-wave model.
- **No inferred device noise.** Energy/loss metadata do not synthesize thermal,
  shot or flicker noise. Nonlinear `model_noise` is unsupported. Separate network
  covariance APIs require their stated noise sources and normalization.
- **Primitive foundations, not complete pumped devices.** The diode, nonlinear
  capacitor, RCSJ junction and kinetic inductor do not implement complete
  JPA/KTWPA designs, automatic pumped-sideband/noise analysis or quantum noise.
  General nonlinear phase-winding/running-state HB is rejected; the RCSJ periodic
  branch requires the supported librating regime.
- **Optional adapters are linear-netlist adapters.**
  [Symbolics/SciML interfaces](../src/analysis/optional_linear.jl) accept the
  supported linear `Netlist`/`LinearCircuit` representation. They are not a
  universal ModelingToolkit model frontend or a promise of arbitrary nonlinear
  symbolic lowering.
- **Trusted model code.** [Catalog loading](../src/io/catalog.jl) selects factories
  from an explicit whitelist and validates schema fields; it does not scan a
  model directory or evaluate arbitrary data as Julia code. A user-supplied
  factory/kernel is trusted executable code, not safe untrusted netlist data.

### Convergence is only one check

Newton tolerance measures scaled equation residuals. It does not measure missing
harmonics, time-discretization error or model validity.

For TD, tighten `reltol` (adaptive nonlinear TD) or reduce `maxstep` (fixed-step
paths) and compare observable voltages/currents/energy; check startup decay and
the energy-balance residual (`energy=true` integrates power over every accepted
step). Backward Euler and BDF2/TR-BDF2 add numerical damping; trapezoidal stepping
can ring on stiff modes. The adaptive controller bounds the local error per step;
global error still has to be established by refinement.

For HB, increase retained harmonics **and** collocation samples, compare low-order
spectra and reconstructed waveforms, and check nonlinear residuals. Polynomial
mixing creates harmonics outside the retained band; sampling must be adequate
before truncation. A small residual at one \(H\) is not a harmonic-refinement study.

A converged HB solution is a periodic equation solution, **not a stability
certificate**. Likewise, a stationary Newton solution alone does not prove
stable physical bias. Respect model-specific checks and do not interpret lack of
HB convergence as a stability test. Compare nonlinear AC to small-amplitude HB,
and compare periodic HB to late-time/refined TD where their assumptions coincide.

### Source and example navigation

The model definitions live under [models](../models/catalog.toml), with
[primitive](../models/primitives/capacitor.jl),
[RF](../models/rf/amplifier.jl),
[nonlinear](../models/nonlinear/charge.jl), and
[superconducting](../models/superconducting/hotspot.jl) implementations.
The frontend/IR/elaboration code is under
[src/modeling](../src/modeling/definitions.jl), analysis under
[src/analysis](../src/analysis/ac/nonlinear.jl), and loaders under
[src/io](../src/io/catalog.jl).

Reusable circuit constructors are separate from runnable experiments:

- [Catalog amplifier circuit](../examples/circuits/model_catalog.jl) and
  [its experiment](../examples/experiments/model_catalog.jl).
- [Nonlinear circuit fixtures](../examples/circuits/nonlinear_integration.jl)
  and [their experiment](../examples/experiments/nonlinear_integration.jl).
- [Hierarchy construction](../examples/circuits/metacomponents.jl) and
  [its experiment](../examples/experiments/metacomponents.jl).
- The new [current/charge circuit constructors](../examples/circuits/current_law_capacitors.jl)
  and [current/charge experiment](../examples/experiments/current_law_capacitors.jl)
  use the public `@poly` frontend; their canonical RC/RLC workflows and
  reference/refinement checks are described above.

```sh
julia --project=. examples/experiments/model_catalog.jl
julia --project=. examples/experiments/nonlinear_integration.jl
julia --project=. examples/experiments/metacomponents.jl
```

The corresponding top-level legacy example files remain thin runnable wrappers;
new work should use the circuit/experiment separation. The actively developed
`examples/telegraph_ladder.jl` is an intentional root-script exception, not one of
those migrated wrappers.

Validation used Julia **1.11.1** at the explicit executable above. All fourteen
Julia blocks executed in document order in a fresh process with the root project,
`using CircuitDynamics` alone and no injected frontend includes. Both the catalog and
nonlinear-integration experiments completed successfully with their AC/TD/HB
assertions. Final current-law RC/RLC experiments passed their reference, affine
cache and refinement assertions, and all local relative file links resolved.
The plotting hierarchy experiment was not rerun during document-only validation
because its default invocation writes plot files; its hierarchy construction
block was executed. These checks validate the documented paths, not every
possible model/topology or a blanket full-package certification.
