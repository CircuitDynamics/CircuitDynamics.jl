export MetaComponent, ComponentLibrary, ComponentInstance, HierarchicalNetlist
export register_component!, flatten_netlist, netlist_text

function _meta_name(value, description)
    name = _netlist_name(value, description)
    occursin(r"[:/{}()=;]", name) &&
        throw(ArgumentError("$description cannot contain reserved hierarchy/expression characters"))
    return name
end

function _parameter_text(value)
    if value isa AbstractString
        text = strip(value)
        startswith(text, "{") && endswith(text, "}") && (text = strip(text[2:end-1]))
        occursin(r"[\r\n;]", text) &&
            throw(ArgumentError("parameter expressions must stay on one card and cannot contain comments"))
        return String(text)
    end
    value isa Real && !(value isa Bool) && isfinite(value) ||
        throw(ArgumentError("parameters must be finite real values or scalar expression strings"))
    number = Float64(value)
    isfinite(number) || throw(ArgumentError("parameter is outside Float64 range"))
    return @sprintf("%.17g", number)
end

function _meta_parameters(values)
    values isa AbstractDict || throw(ArgumentError("parameters must be a name-to-value dictionary"))
    result = Dict{String,String}()
    for (name, value) in values
        key = lowercase(string(name))
        occursin(r"^[a-z_][a-z0-9_]*$", key) ||
            throw(ArgumentError("parameter names must be identifiers"))
        haskey(result, key) && throw(ArgumentError("duplicate parameter '$key'"))
        result[key] = _parameter_text(value)
    end
    return result
end

"""Reusable circuit body with ordered named pins, parameter defaults and optional
schematic symbol identifier. Body primitives and nested X instances share the
ordinary simulator; a symbol alone does not supply electrical behavior."""
struct MetaComponent
    name::String
    pins::Vector{String}
    body::String
    parameters::Dict{String,String}
    symbol::Union{Nothing,String}
    reducible::Bool
    function MetaComponent(name, pins, body::AbstractString; parameters=Dict(), symbol=nothing,
                           reducible::Union{Nothing,Bool}=nothing,
                           reduction::Union{Nothing,Bool}=nothing)
        label = _meta_name(name, "component model name")
        pins isa AbstractVector || pins isa Tuple ||
            throw(ArgumentError("component pins must be an ordered vector or tuple"))
        terminals = [_meta_name(pin, "component pin") for pin in pins]
        !isempty(terminals) && allunique(terminals) && all(p -> _node_name(p) != "0", terminals) ||
            throw(ArgumentError("component pins must be nonempty, distinct and not ground aliases"))
        symbol === nothing || symbol isa AbstractString ||
            throw(ArgumentError("symbol must be a schematic symbol identifier or nothing"))
        symbol === nothing || !isempty(strip(symbol)) ||
            throw(ArgumentError("symbol identifier must not be empty"))
        any(card -> !startswith(first(_meta_tokens(last(card))), "."), _meta_cards(body)) ||
            throw(ArgumentError("a meta-component requires electrical elements/instances, not just a symbol or empty body"))
        permitted = _reduction_override(reducible,reduction;default=true)
        new(label, terminals, String(body), _meta_parameters(parameters),
            symbol === nothing ? nothing : String(symbol), permitted)
    end
    # Owned copy of an already validated component.
    MetaComponent(::Val{:snapshot}, m::MetaComponent) = new(m.name, copy(m.pins), m.body,
        copy(m.parameters), m.symbol, m.reducible)
end

"""Mutable explicit component registry; duplicate registrations require replace=true."""
struct ComponentLibrary
    components::Dict{String,MetaComponent}
end
function ComponentLibrary(components::AbstractVector{MetaComponent}=MetaComponent[])
    library = ComponentLibrary(Dict{String,MetaComponent}())
    for component in components
        register_component!(library, component)
    end
    return library
end
"""
    register_component!(library, component::MetaComponent; replace=false)

Add a meta-component to a `ComponentLibrary` under its name; duplicates raise
unless `replace=true`.
"""
function register_component!(library::ComponentLibrary, component::MetaComponent; replace=false)
    haskey(library.components, component.name) && !replace &&
        throw(ArgumentError("component '$(component.name)' is already registered"))
    library.components[component.name] = MetaComponent(component.name, component.pins, component.body;
        parameters=component.parameters, symbol=component.symbol, reducible=component.reducible)
    return library
end

"""Named X instance. Connections follow the definition's pin order; parameters
override declared defaults and are evaluated in the calling scope.
`reduction=false` (alias `reduce=false`) retains this passive instance; `true` cannot override a definition
with `reducible=false`. Reduction policy is native metadata, not a SPICE card."""
struct ComponentInstance
    name::String
    component::String
    nodes::Vector{String}
    parameters::Dict{String,String}
    reduce::Union{Nothing,Bool}
    function ComponentInstance(name, component, nodes; parameters=Dict(), reduce::Union{Nothing,Bool}=nothing,
                               reduction::Union{Nothing,Bool}=nothing)
        reduce = _reduction_override(reduce,reduction)
        label = _meta_name(name, "instance name")
        startswith(label, "x") || throw(ArgumentError("component instance names must start with X"))
        nodes isa AbstractVector || nodes isa Tuple ||
            throw(ArgumentError("instance nodes must be an ordered vector or tuple"))
        terminals = [_node_name(_meta_name(node, "instance node")) for node in nodes]
        !isempty(terminals) || throw(ArgumentError("instances require at least one terminal"))
        new(label, _meta_name(component, "component model name"), terminals, _meta_parameters(parameters), reduce)
    end

    function ComponentInstance(name, component::MetaComponent, connections::AbstractDict; parameters=Dict(),
                               reduce::Union{Nothing,Bool}=nothing,reduction::Union{Nothing,Bool}=nothing)
        reduce = _reduction_override(reduce,reduction)
        bindings = Dict{String,String}()
        for (pin, node) in connections
            key = _meta_name(pin, "component pin binding")
            haskey(bindings, key) && throw(ArgumentError("duplicate pin binding '$key'"))
            bindings[key] = string(node)
        end
        Set(keys(bindings)) == Set(component.pins) ||
            throw(ArgumentError("named connections must bind exactly the component's declared pins"))
        reduce === true && !component.reducible &&
            throw(ArgumentError("component $(component.name) forbids reduction"))
        return ComponentInstance(name, component.name, [bindings[pin] for pin in component.pins]; parameters, reduce)
    end
    ComponentInstance(name, component::MetaComponent, nodes::Union{AbstractVector,Tuple}; kwargs...) =
        ComponentInstance(name, component.name, nodes; kwargs...)
end

function _meta_tokens(text)
    tokens, buffer = String[], IOBuffer()
    braces, parentheses = 0, 0
    for character in text
        if isspace(character) && braces == 0 && parentheses == 0
            position(buffer) > 0 && push!(tokens, String(take!(buffer)))
            continue
        end
        character == '{' && (braces += 1)
        character == '}' && (braces -= 1)
        character == '(' && (parentheses += 1)
        character == ')' && (parentheses -= 1)
        braces >= 0 && parentheses >= 0 ||
            throw(ArgumentError("unbalanced parameter expression or waveform"))
        write(buffer, character)
    end
    braces == 0 && parentheses == 0 ||
        throw(ArgumentError("unbalanced parameter expression or waveform"))
    position(buffer) > 0 && push!(tokens, String(take!(buffer)))
    return tokens
end

function _meta_cards(text)
    cards = Pair{Int,String}[]
    for (line, raw) in enumerate(split(text, '\n'))
        content = strip(first(split(raw, ';'; limit=2)))
        (isempty(content) || startswith(content, "*")) && continue
        if startswith(content, "+")
            isempty(cards) && throw(ArgumentError("netlist line $line: continuation without a preceding card"))
            first_line, previous = pop!(cards)
            push!(cards, first_line => previous * " " * strip(content[2:end]))
        else
            push!(cards, line => String(content))
        end
    end
    return cards
end

function _meta_assignments(tokens)
    result = Dict{String,String}()
    for token in tokens
        lowercase(token) == "params:" && continue
        fields = split(token, '='; limit=2)
        length(fields) == 2 && !isempty(fields[2]) ||
            throw(ArgumentError("parameters use name=value; wrap spaced expressions in braces"))
        parameter = _meta_parameters(Dict(fields[1] => fields[2]))
        key, value = only(parameter)
        haskey(result, key) && throw(ArgumentError("duplicate parameter '$key'"))
        result[key] = value
    end
    return result
end

function _meta_declaration(tokens, description)
    parameter_start = findfirst(t -> occursin('=', t) || lowercase(t) == "params:", tokens)
    split_at = parameter_start === nothing ? length(tokens)+1 : parameter_start
    split_at >= 2 || throw(ArgumentError("$description requires a model name and terminals"))
    return tokens[1:split_at-1], _meta_assignments(tokens[split_at:end])
end

"""Hierarchical circuit source plus an owned component-library snapshot.
Use flatten_netlist to inspect the resolved primitive netlist. Undefined models
can remain in the source for drawing, but cannot be simulated."""
struct HierarchicalNetlist
    body::String
    components::ComponentLibrary
    parameters::Dict{String,String}
    reduction_overrides::Dict{String,Bool}
end
HierarchicalNetlist(body::String, components::ComponentLibrary, parameters::Dict{String,String}) =
    HierarchicalNetlist(body, components, parameters, Dict{String,Bool}())

function HierarchicalNetlist(text::AbstractString; components=nothing, parameters=Dict())
    components === nothing || components isa ComponentLibrary ||
        throw(ArgumentError("components must be a ComponentLibrary"))
    library = ComponentLibrary()
    if components !== nothing
        for (name, component) in components.components
            name == component.name || throw(ArgumentError("registry key does not match component name"))
            register_component!(library, component)
        end
    end
    body, block = String[], String[]
    definition, ended = nothing, false
    for (line, content) in _meta_cards(text)
        try
            tokens = _meta_tokens(content)
            directive = lowercase(first(tokens))
            ended && throw(ArgumentError("data after .end"))
            if directive == ".subckt"
                definition === nothing || throw(ArgumentError("nested .subckt definitions are unsupported"))
                header, defaults = _meta_declaration(tokens[2:end], ".subckt")
                length(header) >= 2 || throw(ArgumentError(".subckt requires a model name and at least one pin"))
                definition = (; name=header[1], pins=header[2:end], defaults)
                empty!(block)
            elseif directive == ".ends"
                definition !== nothing || throw(ArgumentError(".ends without .subckt"))
                length(tokens) in (1, 2) || throw(ArgumentError(".ends accepts only an optional model name"))
                length(tokens) == 1 || lowercase(tokens[2]) == lowercase(definition.name) ||
                    throw(ArgumentError(".ends name does not match .subckt"))
                register_component!(library, MetaComponent(definition.name, definition.pins, join(block, "\n");
                    parameters=definition.defaults))
                definition = nothing
            elseif definition !== nothing
                directive == ".end" && throw(ArgumentError("use .ends to finish a component definition"))
                push!(block, content)
            else
                push!(body, content)
                directive == ".end" && (ended = true)
            end
        catch error
            error isa ArgumentError || rethrow()
            throw(ArgumentError("netlist line $line: $(error.msg)"))
        end
    end
    definition === nothing || throw(ArgumentError("unterminated .subckt '$(definition.name)'"))
    any(card -> !startswith(first(_meta_tokens(card)), "."), body) ||
        throw(ArgumentError("hierarchical netlist must contain at least one element or instance"))
    return HierarchicalNetlist(join(body, "\n"), library, _meta_parameters(parameters))
end

function _meta_card(instance::ComponentInstance)
    tokens = [instance.name; instance.nodes; instance.component]
    for name in sort!(collect(keys(instance.parameters)))
        push!(tokens, "$name={$(instance.parameters[name])}")
    end
    return join(tokens, " ")
end
function _meta_card(element::NetlistElement)
    element.kind in (:R, :L, :C, :V, :I) || throw(ArgumentError(
        "hierarchical cards support R/L/C/V/I elements; use the SPICE frontend (parse_spice) for $(element.kind) element $(element.name)"))
    element.waveform === nothing || element.waveform isa PulseSource || throw(ArgumentError(
        "hierarchical cards support only PULSE waveforms; use the SPICE frontend (parse_spice) for $(element.name)"))
    tokens = [element.name, element.positive, element.negative]
    number(x) = @sprintf("%.17g", x)
    if element.kind in (:R, :L, :C)
        push!(tokens, number(element.value))
    else
        append!(tokens, ["DC", number(element.dc), "AC", number(abs(element.ac)), number(rad2deg(angle(element.ac)))])
        if element.waveform !== nothing
            pulse = element.waveform
            values = (pulse.low, pulse.high, pulse.delay, pulse.rise, pulse.fall, pulse.width, pulse.period)
            push!(tokens, "PULSE(" * join(number.(values), " ") * ")")
        end
    end
    return join(tokens, " ")
end
_meta_card(text::AbstractString) = String(text)
_meta_card(value) = throw(ArgumentError("hierarchical body entries must be elements, instances or card strings"))

function HierarchicalNetlist(cards::AbstractVector; components=nothing, parameters=Dict(), ports=NetlistPort[], title="")
    body = _meta_card.(cards)
    occursin(r"[\r\n]", title) && throw(ArgumentError("circuit title must be a single line"))
    isempty(title) || pushfirst!(body, ".title $title")
    for port in ports
        port isa NetlistPort || throw(ArgumentError("ports must contain NetlistPort values"))
        _meta_name(port.name, "port name")
        push!(body, ".port $(port.name) $(port.positive) $(port.negative) $(@sprintf("%.17g", port.z0))")
    end
    hierarchy = HierarchicalNetlist(join(body, "\n"); components, parameters)
    for card in cards
        card isa ComponentInstance && card.reduce !== nothing &&
            (hierarchy.reduction_overrides[card.name] = card.reduce)
    end
    return hierarchy
end

"""Serialize component definitions and top-level source into SPICE-like text.
Symbol identifiers stay in the component registry, not in electrical cards.
Top-level parameter overrides are resolved on export; component expressions
remain reusable. The independent schematic helper can read this text."""
function netlist_text(hierarchy::HierarchicalNetlist)
    definitions = String[]
    for name in sort!(collect(keys(hierarchy.components.components)))
        component = hierarchy.components.components[name]
        defaults = ["$key={$(component.parameters[key])}" for key in sort!(collect(keys(component.parameters)))]
        header = join([".subckt"; component.name; component.pins; defaults], " ")
        push!(definitions, "$header\n$(component.body)\n.ends $(component.name)")
    end
    cards = _meta_cards(hierarchy.body)
    scope = _parameter_scope(_meta_defaults(cards, Dict{String,String}()), Dict{String,Float64}(), hierarchy.parameters)
    body = [content for (_, content) in cards if lowercase(first(_meta_tokens(content))) != ".param"]
    isempty(scope) || pushfirst!(body, ".param " * join(["$key=$(@sprintf("%.17g", scope[key]))"
        for key in sort!(collect(keys(scope)))], " "))
    return join(vcat(definitions, body), "\n") * "\n"
end

mutable struct _ScalarExpression
    tokens::Vector{String}
    index::Int
    depth::Int
end
function _expression_tokens(text)
    expression = strip(text)
    startswith(expression, "{") && endswith(expression, "}") &&
        (expression = strip(expression[2:end-1]))
    !isempty(expression) && ncodeunits(expression) <= 10000 ||
        throw(ArgumentError("parameter expression is empty or too long"))
    tokens = String[]
    index = firstindex(expression)
    while index <= lastindex(expression)
        character = expression[index]
        if isspace(character)
            index = nextind(expression, index)
            continue
        end
        matched = match(r"(?i)^(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[ed][+-]?[0-9]+)?(?:meg|[tgkmunpf])?",
                        SubString(expression, index))
        if matched === nothing
            matched = match(r"^[A-Za-z_][A-Za-z0-9_]*", SubString(expression, index))
        end
        token = if matched !== nothing
            matched.match
        elseif character in ('+', '-', '*', '/', '^', '(', ')')
            string(character)
        else
            throw(ArgumentError("unsupported character '$character' in parameter expression"))
        end
        push!(tokens, lowercase(token))
        length(tokens) <= 256 || throw(ArgumentError("parameter expression has too many tokens"))
        index = nextind(expression, index, length(token))
    end
    return _ScalarExpression(tokens, 1, 0)
end
_peek(expression) = expression.index > length(expression.tokens) ? "" : expression.tokens[expression.index]
function _consume!(expression)
    token = _peek(expression)
    expression.index += 1
    return token
end
function _scalar_result(value)
    isfinite(value) || throw(ArgumentError("parameter arithmetic produced a nonfinite value"))
    return value
end
function _scalar_primary!(expression, resolve)
    expression.depth += 1
    expression.depth <= 64 || throw(ArgumentError("parameter expression nesting is too deep"))
    token = _consume!(expression)
    value = if token == "("
        number = _scalar_sum!(expression, resolve)
        _consume!(expression) == ")" || throw(ArgumentError("unclosed parameter parentheses"))
        number
    elseif occursin(r"^(?:[0-9]|\.)", token)
        _netlist_number(token)
    elseif occursin(r"^[a-z_][a-z0-9_]*$", token)
        resolve(token)
    else
        throw(ArgumentError("expected a number, parameter or parenthesized expression"))
    end
    expression.depth -= 1
    return value
end
function _scalar_power!(expression, resolve)
    value = _scalar_primary!(expression, resolve)
    if _peek(expression) == "^"
        _consume!(expression)
        exponent = _scalar_unary!(expression, resolve)
        value = try
            _scalar_result(value^exponent)
        catch error
            error isa DomainError || rethrow()
            throw(ArgumentError("parameter exponentiation has no finite real result"))
        end
    end
    return value
end
function _scalar_unary!(expression, resolve)
    if _peek(expression) in ("+", "-")
        sign = _consume!(expression)
        value = _scalar_unary!(expression, resolve)
        return sign == "-" ? -value : value
    end
    return _scalar_power!(expression, resolve)
end
function _scalar_product!(expression, resolve)
    value = _scalar_unary!(expression, resolve)
    while _peek(expression) in ("*", "/")
        operation = _consume!(expression)
        right = _scalar_unary!(expression, resolve)
        operation == "/" && right == 0 && throw(ArgumentError("parameter division by zero"))
        value = _scalar_result(operation == "*" ? value*right : value/right)
    end
    return value
end
function _scalar_sum!(expression, resolve)
    value = _scalar_product!(expression, resolve)
    while _peek(expression) in ("+", "-")
        operation = _consume!(expression)
        right = _scalar_product!(expression, resolve)
        value = _scalar_result(operation == "+" ? value+right : value-right)
    end
    return value
end
function _scalar_value(text, resolve)
    expression = _expression_tokens(text)
    value = _scalar_sum!(expression, resolve)
    _peek(expression) == "" || throw(ArgumentError("unexpected token '$(_peek(expression))' in parameter expression"))
    return _scalar_result(value)
end

function _parameter_scope(defaults, parent, overrides)
    all(name -> haskey(defaults, name), keys(overrides)) ||
        throw(ArgumentError("parameter override names must be declared by the circuit/component"))
    values, active = Dict{String,Float64}(), Set{String}()
    parent_value(name) = haskey(parent, name) ? parent[name] :
        name == "pi" ? Float64(pi) : throw(ArgumentError("undefined parameter '$name'"))
    for (name, expression) in overrides
        values[name] = _scalar_value(expression, parent_value)
    end
    function resolve(name)
        haskey(values, name) && return values[name]
        haskey(defaults, name) || return parent_value(name)
        name in active && throw(ArgumentError("cyclic parameter definition involving '$name'"))
        length(active) < 64 || throw(ArgumentError("parameter dependency chain is too deep"))
        push!(active, name)
        value = _scalar_value(defaults[name], resolve)
        delete!(active, name)
        values[name] = value
        return value
    end
    for name in keys(defaults)
        resolve(name)
    end
    return merge(parent, values)
end

function _meta_defaults(cards, defaults)
    declarations = copy(defaults)
    for (_, content) in cards
        tokens = _meta_tokens(content)
        lowercase(first(tokens)) == ".param" || continue
        assignments = _meta_assignments(tokens[2:end])
        isempty(assignments) && throw(ArgumentError(".param requires at least one assignment"))
        for (name, value) in assignments
            haskey(declarations, name) && throw(ArgumentError("duplicate parameter declaration '$name'"))
            declarations[name] = value
        end
    end
    return declarations
end

function _expanded_source(tokens, scope)
    result = String[]
    number(token) = @sprintf("%.17g", _scalar_value(token, name ->
        haskey(scope, name) ? scope[name] : name == "pi" ? Float64(pi) :
        throw(ArgumentError("undefined parameter '$name'"))))
    index = 1
    while index <= length(tokens)
        token = tokens[index]
        if uppercase(token) in ("DC", "AC")
            push!(result, uppercase(token))
        elseif startswith(uppercase(token), "PULSE")
            if uppercase(token) == "PULSE" && index < length(tokens)
                index += 1
                token *= tokens[index]
            end
            matched = match(r"(?i)^PULSE\((.*)\)$", token)
            matched === nothing && throw(ArgumentError("invalid PULSE expression"))
            arguments = _meta_tokens(replace(matched.captures[1], ',' => ' '))
            length(arguments) == 7 || throw(ArgumentError("PULSE requires seven arguments"))
            push!(result, "PULSE(" * join(number.(arguments), " ") * ")")
        else
            push!(result, number(token))
        end
        index += 1
    end
    return result
end
