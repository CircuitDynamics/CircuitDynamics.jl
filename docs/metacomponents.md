# Reusable circuit meta-components

This is the first **circuit composition** layer, not a full SPICE implementation.
A meta-component declares named pins, parameter defaults, an electrical body and
an optional schematic symbol key. Instances expand into the same primitive
netlist before DC, AC, transient, linear harmonics, HB embedding or RF extraction.
There is no second TD model to keep manually synchronized.

## Define components in Julia

```julia
using CircuitDynamics

cell = MetaComponent("rc_cell", ["in", "out", "ref"],
    "Rseries in out {R}\nCshunt out ref {C}";
    parameters=Dict("R"=>1000, "C"=>1e-6),
    symbol="rc_cell")
library = ComponentLibrary([cell])

fast = ComponentInstance("Xfast", cell,
    Dict("in"=>"drive", "out"=>"fast", "ref"=>"0"))
slow = ComponentInstance("Xslow", cell, ["drive", "slow", "0"];
    parameters=Dict("R"=>3000))

design = HierarchicalNetlist([
    NetlistElement("Vdrive", :V, "drive", "0"; dc=1, ac=1),
    fast, slow
]; components=library)

flat = flatten_netlist(design)
circuit = compile_netlist(design)
ac = solve_ac(circuit, Frequency([10, 100, 1000]))
node_voltage(ac, "fast")
branch_current(ac, "r:xslow/rseries")

td = solve_transient(design, range(0, 0.01; length=1001);
    initial=Dict("c:xfast/cshunt"=>0, "c:xslow/cshunt"=>0))
hb = solve_hb(HBProblem(100, 3, design; nodes=["fast", "slow"]))
```

Positional connections follow the definition's pin order. A dictionary requires
the `MetaComponent` object so that the order is unambiguous; it must bind exactly
the declared pins. Model and instance names are case-insensitive; instances
start with `X`. `register_component!` rejects duplicate definitions unless
`replace=true`. Designs take an owned library snapshot so subsequent edits to
another library do not silently change an already-created circuit.

Top-level body vectors may contain `NetlistElement`, `ComponentInstance` or
SPICE-like card strings. Use `ports=[NetlistPort(...)]` for top-level RF ports.
Nested instances may refer to other definitions in the same library.

## Define the same hierarchy in text

```julia
design = parse_netlist("""
.param GLOBAL_R=1k
.subckt rc_cell in out ref params: R=1k C=1u
Rseries in out {R}
Cshunt out ref {C}
.ends rc_cell
Vdrive drive 0 DC 1 AC 1
Xfast drive fast 0 rc_cell R={GLOBAL_R}
Xslow drive slow 0 rc_cell R={3 * GLOBAL_R}
.end
""")
ac = solve_ac(design, Frequency([100]))
```

`read_netlist(path)` and `read_netlist(io)` detect `.subckt`, `.param` and X
instances and return a `HierarchicalNetlist`. Existing flat inputs still return
`Netlist`. Alternatively supply `components=library` to any read/parse function
to resolve X instances against registered Julia definitions.

`.subckt NAME pin... [params:] name=value...` and `.ends [NAME]` declare a
definition. X cards use `Xname node... MODEL [params:] name=value...`.
Nested X instances are supported; nested `.subckt` declarations are not.
Full-line `*`, inline `;` and `+` continuation lines are accepted by the
hierarchical frontend. `.title`, `.port` and `.end` are top-level only.

## Parameters and names

- Parameters are finite real numbers with the existing SI suffix rules.
  Expressions support identifiers, `pi`, `+ - * / ^` and parentheses.
  Exponentiation is right-associative; `-2^2` means `-(2^2)`.
  Wrap expressions containing spaces in `{...}`; use `name=value` with no spaces
  around `=`. Julia evaluation, function calls and arbitrary code are not used.
- Component defaults and local `.param` definitions can depend on other local
  parameters or inherited caller parameters. Local names shadow caller names.
  Duplicate declarations and cyclic dependencies are rejected.
- Instance overrides are evaluated in the **caller** scope, then become local
  values. Override names must have been declared by that component. Top-level
  `parameters=Dict(...)` overrides declared top-level `.param` values and accepts
  numeric values or constant expressions; it does not reference the defaults.
- Parameter substitution covers R/L/C values, source DC/AC values and phases,
  all seven PULSE arguments, and top-level `.port` references.
- Ground (`0` or `gnd`) is global. External pins map to caller nodes; all other
  nodes are private to the instance.
- Internal nodes are named `xleft:internal`, or `xpair/xleft:internal` for nested
  instances. Elements keep a kind prefix, for example `c:xleft/cstore`.
  Those names work directly in voltage/current queries, transient initial
  conditions, waveform overrides and harmonic source spectra.
- `/` and `:` are reserved in hierarchical input names, preventing a top-level
  name from colliding with a generated internal namespace.

## Symbols and box fallbacks

The simulator's `symbol` is a presentation identifier, not electrical behavior.
`netlist_text(design)` exports the definitions and top-level cards so the
independent [NetlistSchematics helper](../helpers/NetlistSchematics/README.md)
has the model names and ordered pins needed for rendering. Top-level parameter overrides are
resolved on export; component defaults and expressions stay reusable.

**Renderer integration is a separate, pending schematic-agent task.** The core
metadata/export contract is implemented; this change does not implement X-card
rendering or custom component geometry in the helper itself. Until that work
lands, the helper may reject exported source containing X instances.

The intended contract is model-keyed geometry: an application can
resolve each component's `symbol` key from its own geometry registry and pass
that geometry under `component.name`. A component without geometry will use a
labeled pin-ordered box. No vendor symbol library is bundled.

An unknown X model can remain in hierarchical source for a future schematic placeholder,
but compilation fails with an **unresolved meta-component** error. Empty bodies
are not simulated as ideal wires or guessed loads. A symbol cannot substitute
for a model.

## Current boundaries

Bodies currently expand to R, L, C and independent V/I sources. Reusable
multi-pin and nested circuit topology is supported; this does not add transistor
compact models, dependent sources, arbitrary `.model` cards, `.include` file
resolution or general behavioral expressions. Existing nonlinear HB attachments
remain available after flattening; existing nanowire attachments use the
resolved element names. Optional Symbolics/SciML adapters accept hierarchical
designs but retain their current backend restrictions.

Ideal constraints, floating-circuit errors, initialization rules, supported
index-1 topology and the HB reduction's nonsingular DC elimination requirement
are unchanged. A primitive whose mapped terminals coincide is still rejected;
elaboration does not silently remove shorted devices. Default expansion limits
are 32 instance levels and 100,000 primitives; pass explicit limits to
`flatten_netlist` if needed.

## Runnable comparisons

```sh
julia --project=. examples/experiments/metacomponents.jl
```

The [example](../examples/experiments/metacomponents.jl) builds RC cells and nested coupled
resonators from reusable definitions, separately builds manually flat
references, and asserts equality of their relevant AC and transient responses.
The RC circuit also checks harmonic/HB agreement. It writes an offline
comparison dashboard under `examples/plots`. The equality demonstrated here is
**hierarchy versus flat topology**, not a new passivity, nonlinear-model or
finite-step accuracy certificate; those mathematical refinements remain future
work.
