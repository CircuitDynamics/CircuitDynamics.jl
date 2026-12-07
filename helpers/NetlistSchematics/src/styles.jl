const _CSS_COLOR_NAMES = Set(split("""
aliceblue antiquewhite aqua aquamarine azure beige bisque black blanchedalmond blue
blueviolet brown burlywood cadetblue chartreuse chocolate coral cornflowerblue
cornsilk crimson cyan darkblue darkcyan darkgoldenrod darkgray darkgreen darkgrey
darkkhaki darkmagenta darkolivegreen darkorange darkorchid darkred darksalmon
darkseagreen darkslateblue darkslategray darkslategrey darkturquoise darkviolet
deeppink deepskyblue dimgray dimgrey dodgerblue firebrick floralwhite forestgreen
fuchsia gainsboro ghostwhite gold goldenrod gray green greenyellow grey honeydew
hotpink indianred indigo ivory khaki lavender lavenderblush lawngreen lemonchiffon
lightblue lightcoral lightcyan lightgoldenrodyellow lightgray lightgreen lightgrey
lightpink lightsalmon lightseagreen lightskyblue lightslategray lightslategrey
lightsteelblue lightyellow lime limegreen linen magenta maroon mediumaquamarine
mediumblue mediumorchid mediumpurple mediumseagreen mediumslateblue
mediumspringgreen mediumturquoise mediumvioletred midnightblue mintcream mistyrose
moccasin navajowhite navy oldlace olive olivedrab orange orangered orchid
palegoldenrod palegreen paleturquoise palevioletred papayawhip peachpuff peru pink
plum powderblue purple rebeccapurple red rosybrown royalblue saddlebrown salmon
sandybrown seagreen seashell sienna silver skyblue slateblue slategray slategrey
snow springgreen steelblue tan teal thistle tomato turquoise violet wheat white
whitesmoke yellow yellowgreen
"""))

function _style_color(value, field)
    value isa AbstractString || throw(ArgumentError("$field must be a CSS color name or hex color"))
    color = String(value)
    (lowercase(color) in _CSS_COLOR_NAMES ||
     occursin(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6})$", color)) ||
        throw(ArgumentError("$field must be a CSS color name, #RGB, or #RRGGBB"))
    return color
end

function _style_number(value, field; opacity=false)
    value isa Real || throw(ArgumentError("$field must be a real number"))
    number = Float64(value)
    isfinite(number) && (opacity ? 0 <= number <= 1 : number > 0) ||
        throw(ArgumentError(opacity ? "$field must be finite and between 0 and 1" :
                            "$field must be finite and positive"))
    return number
end

function _component_scale(value)
    value isa Integer && 1 <= value <= 8 ||
        throw(ArgumentError("component_scale must be an integer from 1 to 8 to preserve the routing grid"))
    return Int(value)
end

function _font_scale(value)
    scale = _style_number(value, "font_scale")
    0.5 <= scale <= 4 || throw(ArgumentError("font_scale must be between 0.5 and 4"))
    return scale
end

"""
    SchematicStyle(; color="#1c344b", lw=5.4, text_color="#172b3e",
                   net_label_color="#266a80", background="white", opacity=1,
                   component_scale=2, font_scale=2)

Global SVG appearance. `lw` is the wire/symbol line width in pixels at
`grid_size=12`; it scales with the grid. Colors accept CSS names or RGB hex.
Symbol and font scales are applied during layout to reserve clearance.
"""
struct SchematicStyle
    color::String
    lw::Float64
    text_color::String
    net_label_color::String
    background::String
    opacity::Float64
    component_scale::Int
    font_scale::Float64
    function SchematicStyle(; color="#1c344b", lw=5.4, text_color="#172b3e",
                            net_label_color="#266a80", background="white", opacity=1,
                            component_scale=2, font_scale=2)
        new(_style_color(color, "color"), _style_number(lw, "lw"),
            _style_color(text_color, "text_color"), _style_color(net_label_color, "net_label_color"),
            _style_color(background, "background"), _style_number(opacity, "opacity"; opacity=true),
            _component_scale(component_scale), _font_scale(font_scale))
    end
end

"""
    ElementStyle(; color=nothing, lw=nothing, text_color=nothing, opacity=nothing,
                 component_scale=nothing, font_scale=nothing)

Per-component or per-net SVG overrides. `nothing` inherits the global field.
Components include native, imported, and reusable-circuit symbols and their
labels. Net overrides include wires, junctions, crossing bridges, and net labels;
net `"0"` also styles ground flags.
"""
struct ElementStyle
    color::Union{Nothing,String}
    lw::Union{Nothing,Float64}
    text_color::Union{Nothing,String}
    opacity::Union{Nothing,Float64}
    component_scale::Union{Nothing,Int}
    font_scale::Union{Nothing,Float64}
    function ElementStyle(; color=nothing, lw=nothing, text_color=nothing, opacity=nothing,
                          component_scale=nothing, font_scale=nothing)
        new(color === nothing ? nothing : _style_color(color, "color"),
            lw === nothing ? nothing : _style_number(lw, "lw"),
            text_color === nothing ? nothing : _style_color(text_color, "text_color"),
            opacity === nothing ? nothing : _style_number(opacity, "opacity"; opacity=true),
            component_scale === nothing ? nothing : _component_scale(component_scale),
            font_scale === nothing ? nothing : _font_scale(font_scale))
    end
end

function _resolve_style(global_style, override; text_color=global_style.text_color)
    inherit(value, fallback) = value === nothing ? fallback : value
    return (; color=inherit(override.color, global_style.color),
            lw=inherit(override.lw, global_style.lw),
            text_color=inherit(override.text_color, text_color),
            opacity=inherit(override.opacity, global_style.opacity),
            component_scale=inherit(override.component_scale, global_style.component_scale),
            font_scale=inherit(override.font_scale, global_style.font_scale))
end

function _element_styles(mapping, names, global_style, field; text_color=global_style.text_color)
    mapping isa AbstractDict || throw(ArgumentError("$field must map names to ElementStyle values"))
    valid = Set(lowercase.(names))
    resolved = Dict{String,typeof(_resolve_style(global_style, ElementStyle()))}()
    for (name, override) in mapping
        name isa AbstractString || throw(ArgumentError("$field keys must be component/net names"))
        key = lowercase(name)
        key in valid || throw(ArgumentError("$field refers to unknown name '$name'"))
        haskey(resolved, key) && throw(ArgumentError("$field repeats name '$name' ignoring case"))
        override isa ElementStyle || throw(ArgumentError("$field values must be ElementStyle"))
        field == "net_styles" && (override.component_scale !== nothing || override.font_scale !== nothing) &&
            throw(ArgumentError("net_styles cannot change component_scale or font_scale; use the global style"))
        resolved[key] = _resolve_style(global_style, override; text_color)
    end
    return resolved
end

_stroke_style(style, scale) =
    "stroke:$(style.color);stroke-width:$(_num(style.lw*scale/12))"
_text_style(style) = "fill:$(style.text_color)"
