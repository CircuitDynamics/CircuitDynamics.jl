const _SYMBOL_MAX_PINS = 1024
const _ASY_MAX_COORDINATE = 8_000_000.0
const _LTSPICE_SYMBOL_MAPPING = Dict(
    :R => "res.asy", :L => "ind.asy", :C => "cap.asy",
    :V => "voltage.asy", :I => "current.asy", :D => "diode.asy",
)

_symbol_primitive(kind::Symbol, coords::Real...; text::AbstractString="") =
    SymbolPrimitive(kind, Float64[coords...], String(text))

"""
    native_symbol(kind::Symbol, pin_count::Integer=2)::CircuitSymbol

Create independently authored, display-only geometry in grid units. R, L, C, V,
I, and D require two pins at (-4, 0) and (4, 0). Q, M, J, E, G, F, H, B, and T
are explicitly labeled generic boxes, not detailed device models; their supplied
pin count determines the ordered, integer-grid terminals outside the body.
X produces an unresolved, numbered-pin box; parsed X instances instead use their
model's formal pin names when available or a lowercase model-specific symbol.
"""
function native_symbol(kind::Symbol, pin_count::Integer=2)::CircuitSymbol
    1 <= pin_count <= _SYMBOL_MAX_PINS ||
        throw(ArgumentError("symbol pin_count must be between 1 and $_SYMBOL_MAX_PINS"))
    kind == :X && return _metacomponent_symbol("X (unresolved)", ["pin$i" for i in 1:pin_count])
    if kind in (:R, :L, :C, :V, :I, :D)
        pin_count == 2 || throw(ArgumentError("native $kind symbol requires exactly two pins"))
        names = kind in (:V, :I, :D) ? ("+", "-") : ("A", "B")
        pins = [SymbolPin(names[1], 1, (-4.0, 0.0)),
                SymbolPin(names[2], 2, (4.0, 0.0))]
        primitives = SymbolPrimitive[]
        line(coords...) = push!(primitives, _symbol_primitive(:line, coords...))
        if kind == :R
            points = [(-3.0, 0.0), (-2.5, 0.8), (-1.5, -0.8), (-0.5, 0.8),
                      (0.5, -0.8), (1.5, 0.8), (2.5, -0.8), (3.0, 0.0)]
            line(-4, 0, -3, 0)
            for (a, b) in zip(points, points[2:end])
                line(a..., b...)
            end
            line(3, 0, 4, 0)
        elseif kind == :L
            line(-4, 0, -3, 0)
            for x in (-3.0, -1.5, 0.0, 1.5)
                push!(primitives, _symbol_primitive(
                    :arc, x, -0.75, x + 1.5, 0.75, x, 0, x + 1.5, 0))
            end
            line(3, 0, 4, 0)
        elseif kind == :C
            line(-4, 0, -0.5, 0)
            line(-0.5, -1.5, -0.5, 1.5)
            line(0.5, -1.5, 0.5, 1.5)
            line(0.5, 0, 4, 0)
        elseif kind in (:V, :I)
            line(-4, 0, -2, 0)
            push!(primitives, _symbol_primitive(:circle, -2, -2, 2, 2))
            line(2, 0, 4, 0)
            if kind == :V
                push!(primitives, _symbol_primitive(:text, -1.25, 0; text="+"))
                push!(primitives, _symbol_primitive(:text, 1.25, 0; text="-"))
            else
                line(-1.2, 0, 1.2, 0)
                line(1.2, 0, 0.5, -0.5)
                line(1.2, 0, 0.5, 0.5)
            end
        else
            line(-4, 0, -1.5, 0)
            line(-1.5, -1.25, -1.5, 1.25)
            line(-1.5, -1.25, 1, 0)
            line(-1.5, 1.25, 1, 0)
            line(1, -1.25, 1, 1.25)
            line(1, 0, 4, 0)
        end
        return CircuitSymbol(String(kind), pins, primitives)
    end
    kind in (:Q, :M, :J, :E, :G, :F, :H, :B, :T) ||
        throw(ArgumentError("unsupported native symbol kind: $kind"))
    names = if kind == :Q
        ["C", "B", "E", "S"]
    elseif kind == :M
        ["D", "G", "S", "B"]
    elseif kind == :J
        ["D", "G", "S"]
    elseif kind in (:E, :G)
        ["+", "-", "control+", "control-"]
    elseif kind == :T
        ["primary+", "primary-", "secondary+", "secondary-"]
    else
        ["+", "-"]
    end
    rows = cld(Int(pin_count), 2)
    height = max(2, rows)
    pins = SymbolPin[]
    primitives = [
        _symbol_primitive(:rectangle, -4, -height, 4, height),
        _symbol_primitive(:text, 0, 0; text="$kind (generic)"),
    ]
    for order in 1:Int(pin_count)
        left = order <= rows
        row = left ? order : order - rows
        y = 2 * row - rows - 1
        x = left ? -5 : 5
        name = order <= length(names) ? names[order] : "pin$order"
        push!(pins, SymbolPin(name, order, (Float64(x), Float64(y))))
        push!(primitives, _symbol_primitive(:line, x, y, left ? -4 : 4, y))
    end
    CircuitSymbol(String(kind), pins, primitives)
end

function _metacomponent_symbol(model, pin_names)
    count = length(pin_names)
    1 <= count <= _SYMBOL_MAX_PINS ||
        throw(ArgumentError("metacomponent symbol must have between 1 and $_SYMBOL_MAX_PINS pins"))
    rows = cld(count, 2)
    width = max(6, ceil(Int, max(length(model)/2, maximum(length, pin_names))*0.7)+2)
    height = 2rows+4
    primitives = [
        _symbol_primitive(:rectangle, -width, -height, width, height),
        _symbol_primitive(:text, 0, -height+2; text=model),
    ]
    pins = SymbolPin[]
    for order in 1:count
        left = order <= rows
        row = left ? order : order-rows
        y = 4row-2rows-2+2
        x = left ? -width-1 : width+1
        push!(pins, SymbolPin(pin_names[order], order, (Float64(x), Float64(y))))
        push!(primitives, _symbol_primitive(:line, x, y, left ? -width : width, y))
        text_width = 0.7length(pin_names[order])
        label_x = left ? -width+1+text_width/2 : width-1-text_width/2
        push!(primitives, _symbol_primitive(:text, label_x, y; text=pin_names[order]))
    end
    return CircuitSymbol(model, pins, primitives)
end

function _component_symbol(component, netlist, symbols)
    if component.kind == :X
        component.model === nothing &&
            throw(ArgumentError("$(component.name): X instance must specify its model field"))
        key = lowercase(component.model)
        declaration = get(netlist.subcircuits, key, nothing)
        if declaration !== nothing && length(component.nodes) != length(declaration.pins)
            throw(ArgumentError("$(component.name): model $(declaration.name) requires $(length(declaration.pins)) pins"))
        end
        symbol = get(symbols, key, nothing)
        symbol !== nothing && return symbol
        pin_names = declaration === nothing ? ["pin$i" for i in eachindex(component.nodes)] : declaration.pins
        label = declaration === nothing ? "$(component.model) (unresolved)" : declaration.name
        return _metacomponent_symbol(label, pin_names)
    end
    symbol = get(symbols, component.kind, nothing)
    return symbol === nothing ? native_symbol(component.kind, length(component.nodes)) : symbol
end

struct _StyledSymbols{M,S,D}
    mappings::M
    style::S
    overrides::D
end

function _component_symbol(component, netlist, symbols::_StyledSymbols)
    original = _component_symbol(component, netlist, symbols.mappings)
    appearance = get(symbols.overrides, lowercase(component.name), symbols.style)
    factor = appearance.component_scale
    factor == 1 && appearance.font_scale == 1 && return original
    pins = [SymbolPin(pin.name, pin.order, pin.point .* factor) for pin in original.pins]
    primitives = [SymbolPrimitive(p.kind, p.coords .* factor, p.text) for p in original.primitives]
    return CircuitSymbol(original.name, pins, primitives, factor, appearance.font_scale)
end

function _validate_symbol_mappings(symbols)
    for (key, symbol) in symbols
        if key isa AbstractString
            !isempty(key) && key == lowercase(key) ||
                throw(ArgumentError("model symbol mapping keys must be nonempty lowercase names; got $(repr(key))"))
        elseif !(key isa Symbol)
            throw(ArgumentError("symbol mapping keys must be component-kind Symbols or lowercase model names"))
        end
        symbol isa CircuitSymbol ||
            throw(ArgumentError("symbol mapping $(repr(key)) must contain a CircuitSymbol"))
    end
    return nothing
end

_asy_error(source, line, message) =
    throw(ArgumentError("ASY $source:$line: $message"))

function _asy_number(token, source, line; field="coordinate")
    value = tryparse(Float64, token)
    value !== nothing && isfinite(value) ||
        _asy_error(source, line, "$field must be a finite number; got '$token'")
    abs(value) <= _ASY_MAX_COORDINATE ||
        _asy_error(source, line, "$field exceeds the supported bound ±$_ASY_MAX_COORDINATE")
    value
end

function _asy_integer(token, source, line; field="integer", minimum=0, maximum=_SYMBOL_MAX_PINS)
    value = tryparse(Int, token)
    value !== nothing && minimum <= value <= maximum ||
        _asy_error(source, line, "$field must be an integer in $minimum:$maximum; got '$token'")
    value
end

function _asy_alignment(token, source, line; pin=false)
    allowed = pin ? ("NONE", "LEFT", "RIGHT", "TOP", "BOTTOM",
                     "VLEFT", "VRIGHT", "VTOP", "VBOTTOM") :
                    ("LEFT", "RIGHT", "TOP", "BOTTOM", "CENTER",
                     "VLEFT", "VRIGHT", "VTOP", "VBOTTOM", "VCENTER")
    uppercase(token) in allowed ||
        _asy_error(source, line, "unsupported $(pin ? "pin" : "text") alignment '$token'")
end

function _asy_center(pins, primitives)
    xs = Float64[pin.point[1] for pin in pins]
    ys = Float64[pin.point[2] for pin in pins]
    for primitive in primitives
        primitive.kind == :text && continue
        append!(xs, primitive.coords[1:2:end])
        append!(ys, primitive.coords[2:2:end])
    end
    (round(Int, (minimum(xs) + maximum(xs)) / 2),
     round(Int, (minimum(ys) + maximum(ys)) / 2))
end

"""
    read_asy(path::AbstractString)::CircuitSymbol
    read_asy(io::IO; name="ASY", source="<IO>")::CircuitSymbol

Read a local LTspice Version 4, SymbolType CELL symbol without bundling vendor
resources. LINE, RECTANGLE, CIRCLE, ARC, and TEXT are supported. Coordinates are
divided by eight, then translated by an integer-grid offset centering the bounds
of pins and non-text drawings. Fractional coordinates are preserved, and pins
are sorted by contiguous, unique, mandatory SpiceOrder values starting at one.

SYMATTR, WINDOW, PIN label positioning, and other PINATTR metadata are
intentionally not rendered. TEXT alignment/font-size hints are validated but
the renderer uses its own typography. Optional drawing style 0 (solid) is
accepted; nonzero styles and unknown statements are rejected rather than
silently dropping graphics. Errors include the source and line number.
"""
function read_asy(io::IO; name::AbstractString="ASY", source::AbstractString="<IO>")::CircuitSymbol
    primitives = SymbolPrimitive[]
    pin_points = Tuple{Float64,Float64}[]
    pin_names = String[]
    pin_orders = Union{Nothing,Int}[]
    pin_lines = Int[]
    header = 0
    last_line = 0
    for (line_number, raw) in enumerate(eachline(io))
        last_line = line_number
        line = strip(line_number == 1 ? replace(raw, '\ufeff' => "") : raw)
        isempty(line) && continue
        fields = split(line)
        statement = first(fields)
        if header == 0
            fields == ["Version", "4"] ||
                _asy_error(source, line_number, "expected 'Version 4'")
            header = 1
            continue
        elseif header == 1
            fields == ["SymbolType", "CELL"] ||
                _asy_error(source, line_number, "expected 'SymbolType CELL'")
            header = 2
            continue
        end
        if statement in ("LINE", "RECTANGLE", "CIRCLE", "ARC")
            count = statement == "ARC" ? 8 : 4
            length(fields) in (count + 2, count + 3) ||
                _asy_error(source, line_number, "$statement requires $count coordinates and optional style 0")
            fields[2] == "Normal" ||
                _asy_error(source, line_number, "unsupported drawing mode '$(fields[2])'; expected Normal")
            if length(fields) == count + 3
                fields[end] == "0" ||
                    _asy_error(source, line_number, "unsupported drawing style '$(fields[end])'; only solid style 0 is supported")
            end
            coords = [_asy_number(field, source, line_number) / 8
                      for field in fields[3:count+2]]
            if statement != "LINE"
                x1, y1, x2, y2 = coords[1:4]
                x1 != x2 && y1 != y2 ||
                    _asy_error(source, line_number, "$statement bounding box must have positive width and height")
                coords[1:4] = [min(x1, x2), min(y1, y2), max(x1, x2), max(y1, y2)]
                if statement == "ARC"
                    center = [(x1 + x2) / 2, (y1 + y2) / 2]
                    coords[5:6] != center && coords[7:8] != center ||
                        _asy_error(source, line_number, "ARC start/end direction points must differ from the bounding-box center")
                end
            elseif coords[1:2] == coords[3:4]
                _asy_error(source, line_number, "LINE endpoints must be distinct")
            end
            push!(primitives, SymbolPrimitive(Symbol(lowercase(statement)), coords, ""))
        elseif statement == "TEXT"
            text_fields = split(line; limit=6)
            length(text_fields) == 6 ||
                _asy_error(source, line_number, "TEXT requires x y alignment size and nonempty text")
            x = _asy_number(text_fields[2], source, line_number) / 8
            y = _asy_number(text_fields[3], source, line_number) / 8
            _asy_alignment(text_fields[4], source, line_number)
            _asy_integer(text_fields[5], source, line_number; field="text size", maximum=7)
            push!(primitives, _symbol_primitive(:text, x, y; text=text_fields[6]))
        elseif statement == "PIN"
            length(fields) == 5 ||
                _asy_error(source, line_number, "PIN requires x y alignment label-offset")
            length(pin_points) < _SYMBOL_MAX_PINS ||
                _asy_error(source, line_number, "symbol exceeds $_SYMBOL_MAX_PINS pins")
            x = _asy_number(fields[2], source, line_number) / 8
            y = _asy_number(fields[3], source, line_number) / 8
            _asy_alignment(fields[4], source, line_number; pin=true)
            _asy_number(fields[5], source, line_number; field="pin label offset")
            push!(pin_points, (x, y))
            push!(pin_names, "")
            push!(pin_orders, nothing)
            push!(pin_lines, line_number)
        elseif statement == "PINATTR"
            length(fields) >= 3 ||
                _asy_error(source, line_number, "PINATTR requires an attribute name and value")
            isempty(pin_points) &&
                _asy_error(source, line_number, "PINATTR must follow a PIN")
            attribute_fields = split(line; limit=3)
            if fields[2] == "SpiceOrder"
                length(fields) == 3 ||
                    _asy_error(source, line_number, "SpiceOrder requires exactly one integer")
                pin_orders[end] === nothing ||
                    _asy_error(source, line_number, "duplicate SpiceOrder attribute for the preceding PIN")
                pin_orders[end] = _asy_integer(fields[3], source, line_number;
                                               field="SpiceOrder", minimum=1)
            elseif fields[2] == "PinName"
                pin_names[end] = String(attribute_fields[3])
            end
        elseif statement == "SYMATTR"
            length(fields) >= 3 ||
                _asy_error(source, line_number, "SYMATTR requires an attribute name and value")
        elseif statement == "WINDOW"
            length(fields) == 6 ||
                _asy_error(source, line_number, "WINDOW requires index x y alignment size")
            _asy_integer(fields[2], source, line_number; field="window index", maximum=1_000_000)
            _asy_number(fields[3], source, line_number)
            _asy_number(fields[4], source, line_number)
            _asy_alignment(fields[5], source, line_number)
            _asy_integer(fields[6], source, line_number; field="window size", maximum=7)
        else
            _asy_error(source, line_number, "unsupported statement '$statement'")
        end
    end
    header == 2 || _asy_error(source, last_line + 1, "missing Version 4 / SymbolType CELL header")
    isempty(pin_points) && _asy_error(source, last_line + 1, "CELL symbol must contain at least one PIN")
    seen = Set{Int}()
    pins = SymbolPin[]
    for index in eachindex(pin_points)
        order = pin_orders[index]
        order === nothing && _asy_error(source, pin_lines[index], "PIN is missing its SpiceOrder attribute")
        order in seen && _asy_error(source, pin_lines[index], "duplicate pin SpiceOrder $order")
        push!(seen, order)
        pin_name = isempty(pin_names[index]) ? string(order) : pin_names[index]
        push!(pins, SymbolPin(pin_name, order, pin_points[index]))
    end
    seen == Set(1:length(pins)) ||
        _asy_error(source, last_line + 1, "pin SpiceOrder values must be contiguous 1:$(length(pins)); got $(sort!(collect(seen)))")
    sort!(pins; by=pin -> pin.order)
    offset = _asy_center(pins, primitives)
    pins = [SymbolPin(pin.name, pin.order,
                      (pin.point[1] - offset[1], pin.point[2] - offset[2])) for pin in pins]
    primitives = [SymbolPrimitive(primitive.kind,
                                  [value - offset[isodd(index) ? 1 : 2]
                                   for (index, value) in enumerate(primitive.coords)],
                                  primitive.text) for primitive in primitives]
    CircuitSymbol(String(name), pins, primitives)
end

function read_asy(path::AbstractString)::CircuitSymbol
    isfile(path) || throw(ArgumentError("ASY file does not exist: $path"))
    open(path, "r") do io
        read_asy(io; name=first(splitext(basename(path))), source=String(path))
    end
end

"""
    load_ltspice_symbols(directory; mapping=Dict(:R=>"res.asy", ...))

Load each explicitly requested local ASY file into a `Dict{Symbol,CircuitSymbol}`.
The defaults request R, L, C, V, I, and D. Missing files, unsupported drawings,
and invalid mappings raise errors; there is no native-symbol fallback or copy
of installed resources. Use `mapping` to opt into additional supported symbols.
"""
function load_ltspice_symbols(directory::AbstractString; mapping=_LTSPICE_SYMBOL_MAPPING)
    isdir(directory) || throw(ArgumentError("LTspice symbol directory does not exist: $directory"))
    symbols = Dict{Symbol,CircuitSymbol}()
    for (kind, relative_path) in mapping
        kind isa Symbol || throw(ArgumentError("LTspice symbol mapping keys must be Symbols"))
        relative_path isa AbstractString ||
            throw(ArgumentError("LTspice symbol mapping values must be ASY path strings"))
        path = joinpath(directory, relative_path)
        isfile(path) || throw(ArgumentError("missing requested LTspice symbol $kind: $path"))
        symbols[kind] = read_asy(path)
    end
    symbols
end
