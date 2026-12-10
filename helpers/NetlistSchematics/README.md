# NetlistSchematics.jl

A standalone, dependency-free Julia helper for **SPICE netlist to SVG
schematic** conversion. It displays flat circuits or top-level reusable-circuit
instances. It does not invoke LTspice or the RF solver, evaluate
expressions, or simulate a circuit.

Source: `helpers/NetlistSchematics` in [CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl); home page: [CircuitDynamics/NetlistSchematics.jl](https://github.com/CircuitDynamics/NetlistSchematics.jl); docs: [circuitdynamics.github.io/NetlistSchematics.jl](https://circuitdynamics.github.io/NetlistSchematics.jl/).

To simulate the same circuits, see the
[CircuitDynamics.jl SPICE and Julia circuit simulation documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/)
and the [schematic integration guide](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/companions/#NetlistSchematics.jl).
The [development documentation](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/)
tracks unreleased changes.

The pipeline is:

1. Parse component cards and retain their display values and ordered terminals.
2. Build a bipartite component/net incidence graph, including repeated terminals
   on the same net.
3. Recognize parallel branches, local ground-connected groups, and cyclic cores.
   Lay out their block-cut forest with separate subtree bands. Keep simple trees
   and chains on their existing placement path when that is more compact.
4. Route block interiors to their exposed ports, then connect blocks on an
   integer rectangular grid. Internal nets stay within their blocks; unrelated
   nets cannot run through a block. General routing uses an obstacle-aware search
   with bend and crossing penalties.
5. Validate connectivity and render a self-contained SVG. Junction dots mean
   connection; wire bridges mean no connection. Ground flags all denote net `0`.

Simple branched two-terminal trees with shunts only at the root/leaves receive a
tree-aware layout. Trees of parallel RLC groups, internal ground-connected
tanks, and tree branches attached to cyclic cores use hierarchical block-aware
layout. Tree bands can make a drawing taller, but avoid the crossings caused by
flattening a tree into a single row. Chains keep their compact layout.

Placement and routing are deterministic heuristics, **not an optimal layout or
a reconstruction of the author's original schematic**. Dense cyclic circuits may
require larger routing budgets or manual rearrangement in a future version.

## Usage

Requires Julia 1.10 or newer. This package is independent of `CircuitDynamics`.

```sh
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/test/runtests.jl
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/render.jl
```

On the development Mac, use
`/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia` if Julia is
not on `PATH`.

```julia
using NetlistSchematics

netlist = parse_netlist("""
.title Driven RLC
Vdrive source 0 AC 1
Rsource source input 50
Lres input cap 1u
Cres cap output 1p
Rload output 0 50
.end
""")

graph = circuit_graph(netlist)        # graph.incidence[net] => [(component, pin), ...]
schematic = layout_schematic(netlist)
validate_schematic(schematic)         # throws RoutingError on invalid geometry
write_svg("circuit.svg", schematic)
svg = render_svg(schematic; show_grid=true)
svg = netlist_to_svg("R1 input output 50")  # text, not a filename

netlist = read_netlist("circuit.cir")  # also accepts an IO
```

### Styling

`layout_schematic`, `render_svg`, `write_svg`, and `netlist_to_svg` accept a global
`style` and per-component `element_styles`. The export functions additionally
accept per-net `net_styles`:

```julia
style = SchematicStyle(
    color="#25364a", lw=5.4, text_color="#25364a",
    net_label_color="#436071", background="#f6f8fa", opacity=1,
    component_scale=2, font_scale=2)
elements = Dict(
    "Rsource" => ElementStyle(color="#cf5c36", lw=7, text_color="#a13b20"),
    "Lres" => ElementStyle(color="#296eb4"),
)
nets = Dict(
    "output" => ElementStyle(color="#14866d", lw=6, text_color="#116b57"),
    "0" => ElementStyle(color="#667482", lw=4),
)
schematic = layout_schematic(netlist; style, element_styles=elements)
write_svg("styled.svg", schematic; net_styles=nets)
```

- Default wire and component-symbol widths are now **3x wider**: `lw=5.4`
  pixels at the default `grid_size=12`, previously `1.8`. Dashed block outlines
  also scale from 1 to 3 pixels. Set `SchematicStyle(lw=1.8)` for the previous
  stroke weight. Widths scale proportionally with `grid_size`.
- Symbols and text default to **2x their original size**:
  at the default grid, component names are 26 px, values/symbol text 24 px, and
  net labels 22 px. This improves the component/text-to-wire ratio rather than
  magnifying the entire canvas. SVG remains a vector export with a dynamically
  circuit-sized canvas, not a fixed page size.
- Text bounds reserve only descent after the last line, rather than a whole
  additional blank row. Names/values sit closer to their symbols, and lines use
  a shared font-aware pitch. General layouts use shorter column/shunt gutters
  and geometry-sized row shifts; tree and hierarchical routing bands are also
  tighter. Ground flags retain their own clearance.
- Global `color` controls wires, symbols, ground flags, and junction dots;
  `text_color` controls component/symbol text, and `net_label_color` controls
  net labels. `background` also colors crossing masks so bridges work on
  nonwhite backgrounds.
- `ElementStyle` overrides `color`, `lw`, `text_color`, `opacity`,
  `component_scale`, and `font_scale`.
  Omitted fields inherit the global settings. Component overrides affect only
  that symbol and its labels, not the attached nets. They work for native,
  imported LTspice, and reusable-circuit symbols.
- Net overrides include wires, junction dots, bridges, and net labels. Net
  `"0"` also controls all ground flags. Junction sizes and bridge-mask widths
  adapt to stroke weight.
- Set component/font scales **before layout**; the same settings apply to
  symbol pins, graphics, label bounds, line spacing, and routing obstacles.
  They are retained in the schematic and used automatically on export.
  `netlist_to_svg` applies them end-to-end. Export-time changes to geometry
  scales are rejected rather than drawing enlarged text over existing routes.
  `net_styles` supports appearance fields only; it inherits the global font size.
- Component/net names are case-insensitive. Unknown names, duplicate keys
  ignoring case, invalid colors, and invalid widths/opacities raise errors.
  Colors accept CSS named colors, `#RGB`, or `#RRGGBB`; opacity is in `[0, 1]`,
  and line width must be finite and positive. `component_scale` is an integer
  from 1 to 8 to keep physical pins on the routing grid; `font_scale` is between
  0.5 and 4.
- Color, stroke weight, and opacity changes do not change placement or
  connectivity. Geometry scales reflow the layout while preserving all
  components and pins. For the previous symbol/text sizes, use
  `SchematicStyle(component_scale=1, font_scale=1)`. Extremely large custom line
  widths can obscure nearby details; reducing the entire exported figure to
  fit an arbitrarily small paper column will still reduce its physical text size.

Run [the styling example](examples/styling.jl) to generate
`examples/output/styled_rlc.svg`:

```sh
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/styling.jl
```

### Hierarchical, block-aware layout

```julia
hierarchy = block_hierarchy(netlist)
hierarchy.blocks       # original component indices, actual nets, exposed ports
hierarchy.incidence    # exposed non-ground net => block IDs
hierarchy.groups       # independent block-cut forest regions

schematic = layout_schematic(netlist; strategy=:auto)
write_svg("grouped.svg", schematic; show_blocks=true)
schematic.blocks       # block bounds and routed electrical port anchors

flat = layout_schematic(netlist; strategy=:flat)
forced = layout_schematic(netlist; strategy=:hierarchical)
```

- `:auto` selects hierarchy where grouping is useful, and keeps compact
  chain/simple-tree or general placement elsewhere. Disconnected regions can
  use different layouts in the same drawing.
- `:flat` disables both hierarchical and simple-tree placement, for comparison.
- `:hierarchical` forces block layout, including opaque regions.
- `show_blocks=true` adds dashed boundaries, group kinds/IDs, and component
  counts. It is optional; grouping and routing do not depend on the outlines.

Parallel two-terminal branches are grouped by their unordered pair of nets.
Ground-connected cards at each non-ground node form a local group, so a parallel
RLC tank can remain together without treating ground as a global structural edge.
Biconnected decomposition identifies cyclic cores and bridge/articulation
connections. A tree of those blocks is then placed in separate bands, while each
core retains its local circuit geometry.

Block padding and parallel-row spacing are sized from symbol/label geometry.
Each subtree advances by its own block widths rather than a shared maximum-width
depth column: a wide terminal tank no longer pushes every other branch farther
apart. Tighter routing gutters retain separate bands, block headers, pin escapes,
and ground-flag clearance. This compacts actual drawing geometry, not just the
gallery's CSS scaling.

This is **drawing hierarchy**, not SPICE `.subckt` expansion or electrical
reduction. Every original component, ordered pin, value, and net is preserved.
Port anchors are routing waypoints, not additional electrical terminals.
The validator checks physical pin connectivity, block membership, port coverage,
block containment, and crossings. External connections cross block boundaries
only at their exposed ports. Internal cyclic-core crossings can remain:
the layout is not globally optimal.

Regions containing X instances or multi-terminal cards remain **opaque** and use general
placement inside their block. Automatic decomposition does not yet extract
tree branches from those regions. Tied-terminal and ground-only cards are
preserved rather than silently discarded.

Run the [comparison generator](examples/hierarchical.jl):

```sh
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/hierarchical.jl
# Also compare with installed LTspice geometry:
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/hierarchical.jl \
  "$HOME/Library/Application Support/LTspice/lib/sym"
```

It writes a gallery, CSV, original netlists, and SVGs to
`examples/output/hierarchical/`. The gallery offers Fit/100% views and flat versus
hierarchical comparisons. Cases cover trees of ground-connected RLC tanks,
trees of parallel RLC branches, tree branches attached to a cyclic core, and
two cyclic cores sharing an articulation net.

Measured examples with native symbols:

| Circuit | Components | Flat crossings | Hierarchical crossings |
|---|---:|---:|---:|
| Depth-3 tree of RLC tanks | 60 | 30 | 0 |
| Tree of parallel RLC branches | 51 | 17 | 0 |
| Cyclic core with an RLC tank tree | 64 | 31 | 0 |
| Depth-5 tree of RLC tanks | 252 | Not run | 0 |

The same 252-component tree also routes with zero crossings using installed
LTspice symbols. These are example results, not a guarantee for arbitrary
netlists.

Compaction measurements versus the earlier hierarchical layout, in routing-grid
cells (native symbols). Current defaults include the larger symbols and fonts:

| Circuit | Previous width x height | Compact width x height | Area reduction |
|---|---:|---:|---:|
| Depth-3 tree of RLC tanks | 481 x 856 | 184 x 614 | 73% |
| Depth-5 tree of RLC tanks | 737 x 3616 | 260 x 2534 | 75% |
| Depth-3 tree of parallel RLC branches | 322 x 896 | 156 x 598 | 68% |

The 252-component LTspice version shrank from 777 x 3678 to 272 x 2786 cells
(73% less area), still with zero crossings. Relative to the preceding 1.5x-font
defaults, text is 33% larger and actual wire length drops from 83 to 73 grid units
in the styled RLC example (12%), 15,696 to 14,311 in the depth-5 native tank tree
(9%), and 3,145 to 2,612 in the parallel-branch tree (17%).
The comparison CSV includes `grid_width`, `grid_height`, `grid_area`, and
`wire_length` so geometry changes can be measured independently of display scaling.
Large opaque cyclic circuits can still exceed the default routing budget; the
97-component native CMOS ring does so with both these and the preceding defaults.

### Reusable circuits / metacomponent graphics

The helper can display the same hierarchical text accepted by a separate
simulator, without expanding or simulating its internals:

```julia
text = """
.subckt Tank positive negative params: R=100 L=1u C=1p
R1 positive negative {R}
L1 positive negative {L}
C1 positive negative {C}
.ends Tank
Xleft input 0 Tank params: R=200
Xright output 0 Tank
Ccouple input output 10f
Vdrive input 0 AC 1
.end
"""
netlist = parse_netlist(text)
netlist.components[1].kind      # :X
netlist.components[1].model     # "tank", canonical lowercase identity
netlist.components[1].nodes     # ["input", "0"], in instance pin order
netlist.components[1].value     # "Tank params: R=200", unevaluated display text
netlist.subcircuits["tank"].pins       # ["positive", "negative"], header order
netlist.subcircuits["tank"].parameters # "params: R=100 L=1u C=1p"
netlist.subcircuits["tank"].body       # Vector{Directive}, text + physical lines
write_svg("tanks.svg", layout_schematic(netlist))
```

`.subckt NAME pin1 pin2 ... [params: key=value ...]` and `.ends [NAME]`
are supported; definitions may precede or follow their X instances.
`Xname node1 node2 ... NAME [params: key=value ...]` has at least one explicit
terminal. Named assignments can also omit `params:`; spaces around `=` and
braced/quoted values are supported. Parameters and bodies are preserved, not
evaluated or expanded. Nested `.subckt` declarations, duplicate models/formal
pins/parameters, unbalanced definitions, and incorrect known-model pin counts
produce physical-line errors.

An X instance defaults to a labeled box with ordered formal pin names from
the matching header. Unknown models get visibly **unresolved**, numbered-pin
boxes using only the instance's explicit terminals. This is a display fallback,
not invented internal connectivity or a simulation model. A simulator must
resolve its model independently. Unsupported internal body cards are retained
as opaque text, including nested X calls; no files are read for `.include`
inside a definition. Top-level includes remain errors.

To supply your own graphics, map the **lowercase model name** to a
`CircuitSymbol`, optionally loaded from a local ASY file:

```julia
symbols = Dict("tank" => read_asy("/path/to/your/tank.asy"))
write_svg("custom-tanks.svg", layout_schematic(netlist; symbols))
svg = netlist_to_svg(text; symbols, strategy=:hierarchical)

# Combine primitive-kind and model-specific symbols:
symbols = Dict{Union{Symbol,String},CircuitSymbol}(
    :R => native_symbol(:R),
    "tank" => read_asy("/path/to/your/tank.asy"),
)
```

Custom symbol pins must match the X instance count and use contiguous
`SpiceOrder`/`SymbolPin.order` from 1 in the `.subckt` header order. Incorrect
counts, off-grid pins, or malformed mappings are explicit errors. Geometry does
not define electrical behavior. Model mappings use string keys (`"tank"`),
while primitive mappings keep symbol keys (`:R`); an `:X` entry is not a
model-specific override.

The existing five-argument `Component` and four-argument `Netlist` constructors
still work for flat circuits. Programmatic X cards use the six-argument
`Component(name, :X, nodes, display_value, line, model)` constructor; the
five-argument `Netlist` constructor additionally accepts
`Dict{String,Subcircuit}` definitions. SVG metadata retains definitions and
parameter text, while the visible graph contains only top-level components.

To use in another Julia environment, run `Pkg.develop(path=".../NetlistSchematics")`
there. No integration or changes to the RF solver's parser are required.

### Local LTspice symbols

Native R/L/C, source, and diode symbols are provided; other supported devices
use labeled, pin-ordered boxes. Optionally load **your local installed** LTspice
symbol geometry:

```julia
symdir = expanduser("~/Library/Application Support/LTspice/lib/sym")
symbols = load_ltspice_symbols(symdir)
schematic = layout_schematic(netlist; symbols)
write_svg("circuit-ltspice.svg", schematic)

symbol = read_asy(joinpath(symdir, "res.asy"))
# Custom mappings must have the correct netlist pin count and SpiceOrder:
symbols = load_ltspice_symbols(symdir; mapping=Dict(:R => "res.asy"))
```

The loader reads Version 4 CELL symbols, ordered `PIN`/`SpiceOrder` declarations,
and line/rectangle/circle/arc/text geometry. ASY coordinates are converted to
grid units at 8 LTspice units per grid cell. Off-grid pins and incorrect pin
counts are rejected during layout. Symbol windows and simulation metadata are
not used for placement; the renderer owns component/value labels.

Missing files and unsupported graphics are errors, not silent native-symbol
substitutions. LTspice itself and vendor symbol files are **not bundled,
copied, or required**. Rendering an installed symbol does not grant permission
to redistribute its source files.

Pass the symbol directory to the demo to render a second set using installed
symbols:

```sh
julia --project=helpers/NetlistSchematics \
  helpers/NetlistSchematics/examples/render.jl \
  "$HOME/Library/Application Support/LTspice/lib/sym"
```

## Netlist scope

- R/L/C, independent V/I, D, three-terminal Q, M, J, E/G, F/H, B, T, and X cards.
  Pin order follows the card, not display orientation. F/H controlling-source
  names are retained as metadata; they are not extra electrical terminals.
- Values, models, parameters, and waveform strings are displayed, not evaluated.
  This is deliberately broader than the RF solver's numerical netlist syntax.
- Case-insensitive node/element identity; `gnd` aliases `0`. Component display
  spelling is preserved. Duplicate names are errors.
- `*` comments, inline `;` comments, `+` continuations, `.title`, `.end`, and
  `.port name positive negative [reference]`. Port annotations are shown in
  a footer and retained in the graph's netlist.
- Common analysis/model/parameter directives are retained as SVG metadata, not
  executed. `.global` does not create new connectivity in a flat circuit.
- A conventional plain first-line SPICE title requires
  `parse_netlist(text; title_line=true)` / `read_netlist(path; title_line=true)`.
  Titles are not guessed, so a first component card is never silently lost.

Includes/libraries, node aliases/connect directives,
mutual-inductance K cards, and unknown cards are rejected with physical line
numbers. Optional-substrate Q cards are not supported: use three-terminal Q
cards or supply a different explicit representation. `.asc` export, hierarchy
expansion, nested `.subckt` declarations, editable placement, model resolution, and optimal/large-circuit
layout are outside this first version.

## Routing and failure behavior

`layout_schematic(...; max_search=200_000)` bounds expanded states per routing
attempt. It retries with increasing margins before raising `RoutingError`.
It never drops an element/net or returns a success-shaped incomplete drawing.
Symbols and component labels are routing obstacles. Different nets may share
a grid point **only** as a straight perpendicular crossing: no coincident
terminals, overlapping edges, or branch points.

`render_svg(...; show_net_labels=false)` hides visible net names but preserves
wire tooltips and connectivity. Visible net labels are fitted into free space;
if none is available the renderer reports an error explicitly.
`grid_size` controls SVG scale, and `show_grid` enables a faint grid.

Tests cover parser errors, synthetic ASY fixtures, native symbol pins, routing
invariants, disconnected and tied-terminal circuits, nonplanar graphs, explicit
crossing versus junction semantics, imported-symbol orientation, real project
netlists, XML escaping, proportional scaling, block-cut decomposition, trees of
parallel groups, attached cyclic cores, block containment, X definitions and
forward references, model-specific symbols, and file/IO output.

## Large-netlist stress tests

The [stress runner](examples/stress.jl) generates reproducible flat circuits
and writes netlists, SVGs, a measurements CSV, and a scrollable HTML gallery to
`examples/output/stress/`. It checks connectivity before rendering and exits
nonzero if a case fails. Known routing errors are recorded explicitly; unexpected
errors still propagate with their stack traces.

```sh
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/stress.jl
# Select cases:
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/stress.jl \
  tree_5 mesh_10 ladder_512
# Optional installed geometry and a different output directory:
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/stress.jl \
  --symbols="$HOME/Library/Application Support/LTspice/lib/sym" \
  --output=helpers/NetlistSchematics/examples/output/stress_ltspice
# Increase the per-attempt routing budget explicitly:
julia --project=helpers/NetlistSchematics helpers/NetlistSchematics/examples/stress.jl \
  --max-search=1000000 fanout_128
```

Cases include 62–1538-component RLC ladders, a 95-component depth-5 binary RC
tree, 97/281-component meshes, 129/257-component shared buses, 37/97-component
CMOS rings, a nonplanar K6,6 graph, and 500 components in disconnected banks.
The normal regression suite also parses a 12,290-component ladder and verifies
large-circuit pin coverage and connectivity independently of the layout
validator.

The depth-5 RC tree has an explicit **zero-crossing regression**, preserving all
95 components and 190 terminals. Search tie-breaking prefers progress toward
the goal on equal-cost plateaus; empty occupancy queries allocate no temporary
dictionaries. Ground connectivity is checked once per connected ground stub
group, rather than rebuilding the entire ground adjacency for each terminal.

Measurements report layout/render time, cumulative allocations (not peak RAM),
wire crossings/bends, grid dimensions, and SVG byte count. A routed circuit is
not automatically a readable one: dense cyclic graphs can still have many
crossings, and long ladders can produce very wide drawings.
