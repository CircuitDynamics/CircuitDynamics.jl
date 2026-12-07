module NetlistSchematics

export Component, Directive, Port, Netlist, CircuitGraph, NetlistParseError
export parse_netlist, read_netlist, circuit_graph
export SymbolPin, SymbolPrimitive, CircuitSymbol, native_symbol, read_asy
export load_ltspice_symbols, Schematic, Placement, NetRoute, RoutingError
export layout_schematic, validate_schematic, render_svg, write_svg, netlist_to_svg
export CircuitBlock, BlockHierarchy, BlockPlacement, block_hierarchy
export Subcircuit
export SchematicStyle, ElementStyle

const GridPoint = NTuple{2,Int}
include("styles.jl")

struct NetlistParseError <: Exception
    line::Int
    message::String
end
Base.showerror(io::IO, error::NetlistParseError) =
    print(io, "netlist line ", error.line, ": ", error.message)

"""A display-only SPICE card; nodes are canonical, labels and values are preserved."""
struct Component
    name::String
    kind::Symbol
    nodes::Vector{String}
    value::String
    line::Int
    model::Union{Nothing,String}
end
Component(name, kind, nodes, value, line) = Component(name, kind, nodes, value, line, nothing)

struct Directive
    text::String
    line::Int
end

struct Port
    name::String
    nodes::Tuple{String,String}
    value::String
    line::Int
end

"""Opaque display-only definition; parameter text and body cards are not evaluated."""
struct Subcircuit
    name::String
    pins::Vector{String}
    parameters::String
    body::Vector{Directive}
    line::Int
end

struct Netlist
    title::String
    components::Vector{Component}
    directives::Vector{Directive}
    ports::Vector{Port}
    subcircuits::Dict{String,Subcircuit}
end
Netlist(title, components, directives, ports) =
    Netlist(title, components, directives, ports, Dict{String,Subcircuit}())

"""Bipartite incidence graph retaining every (component index, pin index)."""
struct CircuitGraph
    netlist::Netlist
    nets::Vector{String}
    incidence::Dict{String,Vector{Tuple{Int,Int}}}
end

"""A layout-only group of original components and its exposed electrical nets."""
struct CircuitBlock
    id::Int
    kind::Symbol
    components::Vector{Int}
    nets::Vector{String}
    ports::Vector{String}
end

"""Block-cut forest; ground is a local flag, never a structural inter-block edge."""
struct BlockHierarchy
    graph::CircuitGraph
    blocks::Vector{CircuitBlock}
    incidence::Dict{String,Vector{Int}}
    groups::Vector{Vector{Int}}
end

struct SymbolPin
    name::String
    order::Int
    point::Tuple{Float64,Float64}
end

"""Geometry in grid units: line, rectangle, circle, arc (bbox/start/end), or text."""
struct SymbolPrimitive
    kind::Symbol
    coords::Vector{Float64}
    text::String
end

struct CircuitSymbol
    name::String
    pins::Vector{SymbolPin}
    primitives::Vector{SymbolPrimitive}
    component_scale::Int
    font_scale::Float64
end
CircuitSymbol(name, pins, primitives) = CircuitSymbol(name, pins, primitives, 1, 1.0)

struct Placement
    component::Int
    symbol::CircuitSymbol
    origin::GridPoint
    rotation::Int
    pins::Vector{GridPoint}
    bounds::NTuple{4,Int}
    label::GridPoint
end

"""Unit grid edges form an electrically separate tree for one named net."""
struct NetRoute
    net::String
    edges::Vector{Tuple{GridPoint,GridPoint}}
    terminals::Vector{GridPoint}
end

struct RoutingError <: Exception
    message::String
end
Base.showerror(io::IO, error::RoutingError) = print(io, error.message)

struct BlockPlacement
    block::CircuitBlock
    bounds::NTuple{4,Int}
    ports::Dict{String,GridPoint}
end

struct Schematic
    graph::CircuitGraph
    placements::Vector{Placement}
    routes::Vector{NetRoute}
    grounds::Vector{GridPoint}
    bounds::NTuple{4,Int}
    blocks::Vector{BlockPlacement}
    style::SchematicStyle
    element_styles::Dict{String,ElementStyle}
end
Schematic(graph, placements, routes, grounds, bounds, blocks) =
    Schematic(graph, placements, routes, grounds, bounds, blocks,
              SchematicStyle(component_scale=1, font_scale=1), Dict{String,ElementStyle}())
Schematic(graph, placements, routes, grounds, bounds) =
    Schematic(graph, placements, routes, grounds, bounds, BlockPlacement[])

include("parser.jl")
include("symbols.jl")
include("blocks.jl")
include("layout.jl")
include("hierarchical.jl")
include("svg.jl")

end
