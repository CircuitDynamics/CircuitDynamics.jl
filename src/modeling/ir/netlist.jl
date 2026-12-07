export Netlist, NetlistElement, NetlistPort, LinearCircuit, CircuitSolveError

_node_name(node) = lowercase(string(node)) in ("0", "gnd") ? "0" : lowercase(string(node))

function _reduction_override(first, second; default=nothing)
    first !== nothing && second !== nothing && first != second &&
        throw(ArgumentError("conflicting reduction policy keywords"))
    return second === nothing ? (first === nothing ? default : first) : second
end

function _netlist_name(value, description)
    name = lowercase(string(value))
    !isempty(name) && !any(isspace, name) ||
        throw(ArgumentError("$description must be a nonempty token"))
    return name
end

"""
Abstract supertype of netlist waveform laws defined outside `models/primitives/sources.jl`
(the SPICE frontend's delayed/damped SIN and repeating PWL). Subtypes are callable
`law(t)` and implement `source_breakpoints`.
"""
abstract type AbstractSpiceWaveform end

const _NETLIST_WAVEFORMS = Union{PulseSource,SinusoidalSource,PWLSource,ExpSource,SFFMSource,AbstractSpiceWaveform}
const _NETLIST_KINDS = (:R, :L, :C, :V, :I, :E, :G, :F, :H, :K, :T)

"""
One linear netlist element; terminals use SPICE polarity.

Real parameters and real/imaginary AC components are promoted to one floating
scalar type `T`, preserving ForwardDiff duals. `Netlist` promotes mixed element
types to homogeneous `NetlistElement{T}` storage.

- `:R`, `:L`, `:C` (`value` > 0) and independent `:V`/`:I` sources (`dc`, `ac`, `waveform`).
- `:E` VCVS (`value` = voltage gain) and `:G` VCCS (`value` = transconductance in S):
  controlled by `V(control_positive) - V(control_negative)`.
- `:F` CCCS (`value` = current gain) and `:H` CCVS (`value` = transresistance in Ω):
  controlled by the branch current of the element named `control_source` (a V, L,
  E or H element; current flows positive-to-negative through it, as SPICE `I(Vx)`).
  Output currents of G/F flow from `positive` through the element to `negative`.
- `:K` mutual coupling (`value` = coupling coefficient k, |k| ≤ 1) between the two
  inductors named in `coupled`; K has no terminals (`positive = negative = "0"`)
  and stamps `M = k*sqrt(L1*L2)` into the inductor branch rows of `E`.
- `:T` ideal lossless transmission line: port 1 is
  `positive`/`negative`, port 2 is `control_positive`/`control_negative`
  (keywords `control_positive`, `control_negative`), `value` = characteristic
  impedance `Z0` in Ω (> 0) and `delay` = one-way delay `TD` in s (> 0). It owns
  two branch-current unknowns (port currents into the line at the positive
  terminals: `branches` entries `name` and `name#2`).
"""
struct NetlistElement{T<:Real}
    name::String
    kind::Symbol
    positive::String
    negative::String
    value::T
    dc::T
    ac::Complex{T}
    waveform::Union{Nothing,_NETLIST_WAVEFORMS}
    reducible::Bool
    control_positive::String
    control_negative::String
    control_source::String
    coupled::Tuple{String,String}
    delay::T
    function NetlistElement(name, kind::Symbol, positive, negative;
                            value::Real=0, dc::Real=0, ac::Number=0, waveform=nothing,
                            reducible::Union{Nothing,Bool}=nothing,
                            reduction::Union{Nothing,Bool}=nothing,
                            control_positive=nothing, control_negative=nothing,
                            control_source=nothing, coupled=nothing, delay::Union{Nothing,Real}=nothing)
        kind in _NETLIST_KINDS || throw(ArgumentError("unsupported element kind: $kind"))
        label = _netlist_name(name, "element name")
        uppercase(first(label)) == first(string(kind)) ||
            throw(ArgumentError("element name must begin with $kind"))
        p = _node_name(_netlist_name(positive, "positive node"))
        n = _node_name(_netlist_name(negative, "negative node"))
        T = float(promote_type(typeof(value), typeof(dc), typeof(real(ac)),
            typeof(imag(ac)), typeof(delay === nothing ? 0 : delay)))
        v, d, a = T(value), T(dc), Complex{T}(ac)
        all(_circuit_finite, (v, d, a)) || throw(ArgumentError("element values and tangents must be finite"))
        waveform === nothing || waveform isa _NETLIST_WAVEFORMS ||
            throw(ArgumentError("waveform must be a supported source law (PulseSource, SinusoidalSource, PWLSource, ExpSource, SFFMSource) or nothing"))
        cp = cn = cs = ""
        pair = ("", "")
        if kind == :K
            p == "0" && n == "0" ||
                throw(ArgumentError("mutual coupling $label has no terminals; pass \"0\", \"0\" and coupled=(L1, L2)"))
        else
            p != n || throw(ArgumentError("element $label must connect distinct nodes"))
        end
        if kind in (:R, :L, :C)
            _circuit_primal(v) > 0 || throw(ArgumentError("$kind value must be positive; use a 0 V source for an ideal short"))
        elseif kind == :T
            _circuit_primal(v) > 0 || throw(ArgumentError("transmission line $label needs a positive characteristic impedance (value = Z0)"))
        elseif kind == :K
            abs(_circuit_primal(v)) <= 1 || throw(ArgumentError("coupling coefficient of $label must satisfy |k| <= 1, got $v"))
        elseif kind in (:V, :I)
            v == 0 || throw(ArgumentError("sources must use dc/ac, not value"))
        end
        if !(kind in (:V, :I))
            d == 0 && a == 0 || throw(ArgumentError("$kind elements cannot specify source values"))
            waveform === nothing || throw(ArgumentError("$kind elements cannot have a waveform"))
        end
        td = zero(T)
        if kind == :T
            delay === nothing && throw(ArgumentError("transmission line $label requires delay (TD in seconds)"))
            td = T(delay)
            _circuit_finite(td) && _circuit_primal(td) > 0 || throw(ArgumentError("transmission line $label needs a finite positive delay"))
            (control_positive === nothing || control_negative === nothing) && throw(ArgumentError(
                "transmission line $label requires port-2 nodes control_positive and control_negative"))
            cp = _node_name(_netlist_name(control_positive, "port-2 positive node"))
            cn = _node_name(_netlist_name(control_negative, "port-2 negative node"))
            cp != cn || throw(ArgumentError("transmission line $label port 2 must connect distinct nodes"))
        else
            delay === nothing || throw(ArgumentError("only T elements have a delay"))
        end
        if kind in (:E, :G)
            (control_positive === nothing || control_negative === nothing) && throw(ArgumentError("$kind element $label requires control_positive and control_negative nodes"))
            cp = _node_name(_netlist_name(control_positive, "control positive node"))
            cn = _node_name(_netlist_name(control_negative, "control negative node"))
            cp != cn || throw(ArgumentError("$kind element $label must sense distinct control nodes"))
        elseif kind != :T
            control_positive === nothing && control_negative === nothing ||
                throw(ArgumentError("only E/G elements have control nodes (T: port-2 nodes)"))
        end
        if kind in (:F, :H)
            control_source === nothing &&
                throw(ArgumentError("$kind element $label requires control_source (name of a V/L/E/H element)"))
            cs = _netlist_name(control_source, "control source")
            cs != label || throw(ArgumentError("$kind element $label cannot control itself"))
        else
            control_source === nothing || throw(ArgumentError("only F/H elements have a control_source"))
        end
        if kind == :K
            coupled isa Union{Tuple,AbstractVector} && length(coupled) == 2 ||
                throw(ArgumentError("K element $label requires coupled=(inductor1, inductor2)"))
            pair = (_netlist_name(coupled[1], "coupled inductor"), _netlist_name(coupled[2], "coupled inductor"))
            pair[1] != pair[2] || throw(ArgumentError("K element $label must couple two distinct inductors"))
            all(x -> startswith(x, "l"), pair) || throw(ArgumentError("K element $label must couple L elements"))
        else
            coupled === nothing || throw(ArgumentError("only K elements have coupled inductors"))
        end
        permitted = _reduction_override(reducible,reduction;default=true)
        new{T}(label, kind, p, n, v, d, a, waveform, permitted, cp, cn, cs, pair, td)
    end
    # R/L/C element from already validated names and normalized nodes (fast
    # lowering of catalog meta instances); values are still checked.
    function NetlistElement(::Val{:lumped}, name::String, kind::Symbol, p::String, n::String,
                            value::T, reducible::Bool) where {T<:AbstractFloat}
        kind in (:R, :L, :C) && isfinite(value) && value > 0 && p != n ||
            throw(ArgumentError("invalid lumped element $name"))
        new{T}(name, kind, p, n, value, zero(T), zero(Complex{T}), nothing,
            reducible, "", "", "", ("", ""), zero(T))
    end
    function NetlistElement{T}(e::NetlistElement) where {T<:Real}
        new{T}(e.name, e.kind, e.positive, e.negative, T(e.value), T(e.dc),
            Complex{T}(e.ac), e.waveform, e.reducible, e.control_positive,
            e.control_negative, e.control_source, e.coupled, T(e.delay))
    end
end
Base.convert(::Type{NetlistElement{T}}, e::NetlistElement{T}) where T = e
Base.convert(::Type{NetlistElement{T}}, e::NetlistElement) where T = NetlistElement{T}(e)

source_value(element::NetlistElement, time::Real) =
    element.waveform === nothing ? element.dc : element.waveform(time)
_waveform_nonzero(w::PulseSource) = w.low != 0 || w.high != 0
_waveform_nonzero(w::SinusoidalSource) = w.offset != 0 || w.amplitude != 0
_waveform_nonzero(w::PWLSource) = any(!iszero, w.values)
_waveform_nonzero(w::ExpSource) = w.v1 != 0 || w.v2 != 0
_waveform_nonzero(w::SFFMSource) = w.offset != 0 || w.amplitude != 0
_waveform_nonzero(w::AbstractSpiceWaveform) = true
_netlist_has_excitation(element::NetlistElement) =
    element.kind in (:V, :I) && (element.dc != 0 || element.ac != 0 ||
        (element.waveform !== nothing && _waveform_nonzero(element.waveform)))

"""Element kinds that own a branch-current unknown (`branches` order)."""
_has_branch(element::NetlistElement) = element.kind in (:L, :V, :E, :H, :T)
"""Name of the second branch unknown (port-2 current) of a `:T` line."""
_tline_port2(name::AbstractString) = string(name, "#2")
"""Circuit nodes an element references: terminals, then E/G control nodes (T: port-2 nodes)."""
_element_nodes(e::NetlistElement) = e.kind in (:E, :G, :T) ?
    (e.positive, e.negative, e.control_positive, e.control_negative) : (e.positive, e.negative)

"""Differential RF port metadata. Reference is real and positive, in ohms."""
struct NetlistPort
    name::String
    positive::String
    negative::String
    z0::Float64
    function NetlistPort(name, positive, negative="0"; z0::Real=50)
        label = _netlist_name(name, "port name")
        p = _node_name(_netlist_name(positive, "positive port node"))
        n = _node_name(_netlist_name(negative, "negative port node"))
        p != n || throw(ArgumentError("port $label must connect distinct nodes"))
        z = Float64(z0)
        isfinite(z) && z > 0 || throw(ArgumentError("port reference must be finite and positive"))
        new(label, p, n, z)
    end
end

"""Validate F/H control sources and K inductor references by element name."""
function _check_element_references(elements)
    any(e -> e.kind in (:F, :H, :K), elements) || return nothing
    kinds = Dict(e.name => e.kind for e in elements)
    pairs = Set{Tuple{String,String}}()
    for e in elements
        if e.kind in (:F, :H)
            kind = get(kinds, e.control_source, nothing)
            kind === nothing && throw(ArgumentError("$(e.name): unknown control source '$(e.control_source)'"))
            kind in (:V, :L, :E, :H) ||
                throw(ArgumentError("$(e.name): control source '$(e.control_source)' has no branch current (use a V, L, E or H element)"))
        elseif e.kind == :K
            for l in e.coupled
                get(kinds, l, nothing) == :L || throw(ArgumentError("$(e.name): unknown inductor '$l'"))
            end
            key = minmax(e.coupled...)
            key in pairs && throw(ArgumentError("$(e.name): inductors $(key[1]) and $(key[2]) are coupled twice"))
            push!(pairs, key)
        end
    end
    return nothing
end

"""
    Netlist(elements; ports=NetlistPort[], title="")

Validated flat netlist: unique element names (case-insensitive), unique port
names, ports on existing nodes, and F/H control sources and K coupled inductors
that name existing elements. Compile with `compile_netlist` (linear) or a
`ModelAssembly` (nonlinear). Mixed element scalar types are promoted to one
concrete type; dual-valued parameters support fixed-topology linear DC/AC AD.
"""
struct Netlist{T<:Real}
    elements::Vector{NetlistElement{T}}
    ports::Vector{NetlistPort}
    title::String
    function Netlist{T}(elements::AbstractVector{NetlistElement{T}};
                     ports::AbstractVector{NetlistPort}=NetlistPort[], title="") where {T<:Real}
        isempty(elements) && throw(ArgumentError("netlist must contain at least one element"))
        names = [element.name for element in elements]
        allunique(names) || throw(ArgumentError("element names must be unique, ignoring case"))
        allunique([port.name for port in ports]) || throw(ArgumentError("port names must be unique"))
        nodes = Set{String}()
        for e in elements
            union!(nodes, _element_nodes(e))
        end
        for port in ports, node in (port.positive, port.negative)
            node == "0" || node in nodes || throw(ArgumentError("port $(port.name) refers to unknown node $node"))
        end
        _check_element_references(elements)
        new{T}(copy(elements), copy(ports), String(title))
    end
end
Netlist(elements::AbstractVector{NetlistElement{T}}; kwargs...) where {T<:Real} =
    Netlist{T}(elements; kwargs...)
function Netlist(elements::AbstractVector{<:NetlistElement}; kwargs...)
    isempty(elements) && throw(ArgumentError("netlist must contain at least one element"))
    T = foldl(promote_type, (typeof(e.value) for e in elements))
    return Netlist{T}(NetlistElement{T}[convert(NetlistElement{T}, e) for e in elements]; kwargs...)
end

"""
Compiled linear descriptor `E*dx/dt + K*x = source`. Unknowns are node voltages,
then L/V branch currents. `solve_transient` integrates supported index-1 circuits.
`K` and `E` are `SparseMatrixCSC{T,Int}` (dense inputs are converted), where
`T` is the promoted real scalar type of the element parameters. Ordinary
floating-point circuits and ForwardDiff dual-valued circuits share the same
compilation and DC/AC algorithms.
"""
struct LinearCircuit{T<:Real}
    netlist::Netlist{T}
    nodes::Vector{String}
    branches::Vector{String}
    K::SparseMatrixCSC{T,Int}
    E::SparseMatrixCSC{T,Int}
    source_stamps::Dict{String,Vector{Float64}}
    LinearCircuit(netlist::Netlist{T}, nodes, branches, K::AbstractMatrix, E::AbstractMatrix, source_stamps) where T =
        new{T}(netlist, nodes, branches, convert(SparseMatrixCSC{T,Int}, K),
            convert(SparseMatrixCSC{T,Int}, E), source_stamps)
end

"""
    CircuitSolveError(message)

Numerical failure of a circuit analysis (singular or nonfinite systems,
inconsistent initial conditions, unresolved events, transient failures),
as opposed to an `ArgumentError` for invalid input.
"""
struct CircuitSolveError <: Exception
    message::String
end
Base.showerror(io::IO, e::CircuitSolveError) = print(io, e.message)
