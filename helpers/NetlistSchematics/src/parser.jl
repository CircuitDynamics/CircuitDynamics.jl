const _PARSER_PIN_COUNTS = Dict(
    :R => 2, :L => 2, :C => 2, :V => 2, :I => 2, :D => 2,
    :Q => 3, :M => 4, :J => 3, :E => 4, :G => 4, :F => 2,
    :H => 2, :B => 2, :T => 4,
)

const _PARSER_METADATA = Set([
    ".param", ".params", ".model", ".ac", ".tran", ".op",
    ".options", ".option", ".save", ".plot", ".print", ".meas",
    ".measure", ".ic", ".nodeset", ".temp", ".global", ".backanno",
    ".step", ".dc", ".noise", ".four", ".fourier", ".sens", ".tf",
    ".pz", ".disto", ".width", ".probe", ".func", ".csparam",
])

const _PARSER_NONFLAT = Set([
    ".include", ".inc", ".lib", ".connect", ".alias",
])

mutable struct _ParserLexState
    quote_char::Char
    quote_line::Int
    braces::Vector{Int}
end
_ParserLexState() = _ParserLexState('\0', 0, Int[])

function _parser_strip_comment(text::AbstractString, state::_ParserLexState, line::Int)
    output = IOBuffer()
    escaped = false
    for char in text
        if state.quote_char != '\0'
            if escaped
                escaped = false
            elseif char == '\\'
                escaped = true
            elseif char == state.quote_char
                state.quote_char = '\0'
            end
        elseif char == '"' || char == '\''
            state.quote_char = char
            state.quote_line = line
        elseif char == '{'
            push!(state.braces, line)
        elseif char == '}'
            isempty(state.braces) &&
                throw(NetlistParseError(line, "unmatched closing brace"))
            pop!(state.braces)
        elseif char == ';' && isempty(state.braces)
            break
        end
        print(output, char)
    end
    return String(strip(String(take!(output))))
end

function _parser_check_balanced(state::_ParserLexState)
    state.quote_char == '\0' ||
        throw(NetlistParseError(state.quote_line, "unterminated quoted string"))
    isempty(state.braces) ||
        throw(NetlistParseError(first(state.braces), "unterminated braced expression"))
end

function _parser_tokens(text::String)
    tokens = Tuple{String,Int}[]
    start = 0
    quote_char = '\0'
    depth = 0
    escaped = false
    for index in eachindex(text)
        char = text[index]
        if isspace(char) && quote_char == '\0' && depth == 0
            if start != 0
                push!(tokens, (String(SubString(text, start, prevind(text, index))), start))
                start = 0
            end
            continue
        end
        start == 0 && (start = index)
        if quote_char != '\0'
            if escaped
                escaped = false
            elseif char == '\\'
                escaped = true
            elseif char == quote_char
                quote_char = '\0'
            end
        elseif char == '"' || char == '\''
            quote_char = char
        elseif char == '{'
            depth += 1
        elseif char == '}'
            depth -= 1
        end
    end
    start == 0 || push!(tokens, (String(SubString(text, start)), start))
    return tokens
end

function _parser_net(name::String, line::Int)
    any(char -> char in ('{', '}', '"', '\''), name) &&
        throw(NetlistParseError(line, "expected an unquoted net name, got $(repr(name))"))
    canonical = lowercase(name)
    return canonical == "gnd" ? "0" : canonical
end

function _parser_q_parameters(tokens, line::Int)
    index = 6
    while index <= length(tokens)
        token = tokens[index][1]
        if lowercase(token) == "off"
            index += 1
            continue
        end
        assignment = match(r"^[A-Za-z_][A-Za-z_0-9]*=(.*)$", token)
        if assignment !== nothing
            if isempty(assignment.captures[1])
                index < length(tokens) ||
                    throw(NetlistParseError(line, "Q parameter $token is missing its value"))
                index += 1
            end
            index += 1
            continue
        end
        if occursin(r"^[A-Za-z_][A-Za-z_0-9]*$", token) &&
                index < length(tokens) && startswith(tokens[index + 1][1], "=")
            index += 1
            if tokens[index][1] == "="
                index < length(tokens) ||
                    throw(NetlistParseError(line, "Q parameter $token is missing its value"))
                index += 1
            end
            index += 1
            continue
        end
        throw(NetlistParseError(line,
            "ambiguous Q card: only three terminals, a model, and OFF or named " *
            "parameters are supported; use AREA=value instead of positional area, " *
            "and flatten/remove any fourth substrate terminal"))
    end
end

function _parser_component(text::String, tokens, line::Int)
    name = tokens[1][1]
    kind = Symbol(uppercase(string(first(name))))
    kind == :X && return _parser_instance(text, tokens, line)
    haskey(_PARSER_PIN_COUNTS, kind) ||
        throw(NetlistParseError(line,
            "unsupported $(kind) card $name; replace K coupling " *
            "with explicit display elements, or remove unsupported connectivity"))
    count = _PARSER_PIN_COUNTS[kind]
    length(tokens) >= count + 2 ||
        throw(NetlistParseError(line,
            "$name requires $count terminals followed by a value, model, or source expression"))
    if kind in (:E, :G, :F, :H) &&
            any(token -> occursin(r"(?i)^poly(?:\(|$)", token[1]), tokens[2:end])
        throw(NetlistParseError(line,
            "$name uses unsupported variable-connectivity POLY syntax; " *
            "rewrite it as a flat $(kind) card with $count terminals"))
    end
    if kind in (:E, :G) &&
            any(token -> occursin(r"(?i)^(?:value|table|laplace)(?:[=(]|$)", token[1]),
                tokens[2:count + 1])
        throw(NetlistParseError(line,
            "$name requires four explicit terminals; rewrite alternate behavioral " *
            "source syntax as a two-terminal B card"))
    end
    if kind in (:F, :H) && length(tokens) < count + 3
        throw(NetlistParseError(line,
            "$name requires two terminals, a controlling source name, and a gain"))
    end
    kind == :Q && _parser_q_parameters(tokens, line)
    nodes = [_parser_net(tokens[index][1], line) for index in 2:count + 1]
    value = String(SubString(text, tokens[count + 2][2]))
    return Component(name, kind, nodes, value, line)
end

function _parser_model(token::String, line::Int)
    if isempty(token) || startswith(token, ".") ||
       any(char -> char in ('{', '}', '"', '\'', '=', ':'), token)
        throw(NetlistParseError(line, "expected an unquoted subcircuit model name, got $(repr(token))"))
    end
    return token
end

function _parser_parameter_index(tokens, start)
    for i in start:length(tokens)
        token = tokens[i][1]
        (lowercase(token) == "params:" || occursin('=', token) ||
         (i < length(tokens) && startswith(tokens[i+1][1], "="))) && return i
    end
    return length(tokens)+1
end

function _parser_parameters(text, tokens, start, line)
    start > length(tokens) && return ""
    marker = lowercase(tokens[start][1]) == "params:"
    index = start + Int(marker)
    index <= length(tokens) || throw(NetlistParseError(line, "params: requires named assignments"))
    seen = Set{String}()
    while index <= length(tokens)
        token = tokens[index][1]
        assignment = match(r"^([A-Za-z_][A-Za-z_0-9]*)=(.*)$", token)
        if assignment !== nothing
            name = assignment.captures[1]
            if isempty(assignment.captures[2])
                index += 1
                index <= length(tokens) ||
                    throw(NetlistParseError(line, "parameter $name is missing its value"))
                value = tokens[index][1]
            else
                value = assignment.captures[2]
            end
        elseif occursin(r"^[A-Za-z_][A-Za-z_0-9]*$", token) &&
               index < length(tokens) && startswith(tokens[index+1][1], "=")
            name = token
            index += 1
            value = tokens[index][1][2:end]
            if isempty(value)
                index += 1
                index <= length(tokens) ||
                    throw(NetlistParseError(line, "parameter $name is missing its value"))
                value = tokens[index][1]
            end
        else
            throw(NetlistParseError(line, "expected named parameter assignment, got $(repr(token))"))
        end
        if (occursin('=', value) && !(startswith(value, "{") || startswith(value, "\"") || startswith(value, "'"))) ||
           lowercase(value) == "params:"
            throw(NetlistParseError(line, "parameter $name is missing a valid value"))
        end
        key = lowercase(name)
        key in seen && throw(NetlistParseError(line, "duplicate parameter $name"))
        push!(seen, key)
        index += 1
    end
    return String(SubString(text, tokens[start][2]))
end

function _parser_instance(text, tokens, line)
    start = _parser_parameter_index(tokens, 2)
    model_index = start-1
    model_index >= 3 ||
        throw(NetlistParseError(line, "$(tokens[1][1]) requires at least one terminal and a model name before parameters"))
    model = _parser_model(tokens[model_index][1], line)
    nodes = [_parser_net(tokens[i][1], line) for i in 2:model_index-1]
    _parser_parameters(text, tokens, start, line)
    value = String(SubString(text, tokens[model_index][2]))
    return Component(tokens[1][1], :X, nodes, value, line, lowercase(model))
end

function _parser_subcircuit(text, tokens, line)
    start = _parser_parameter_index(tokens, 3)
    start >= 4 && length(tokens) >= 3 ||
        throw(NetlistParseError(line, ".subckt requires a model name and at least one formal pin"))
    name = _parser_model(tokens[2][1], line)
    pins = [tokens[i][1] for i in 3:start-1]
    canonical = [_parser_net(pin, line) for pin in pins]
    allunique(canonical) ||
        throw(NetlistParseError(line, ".subckt $name has duplicate formal pins"))
    parameters = _parser_parameters(text, tokens, start, line)
    return Subcircuit(name, pins, parameters, Directive[], line)
end

"""
    parse_netlist(text::AbstractString; title_line::Bool=false) -> Netlist

Parse display-only SPICE without evaluating values, models, or expressions.
Supported cards are R/L/C/V/I/D/F/H/B (two terminals), Q/J (three), and
M/E/G/T (four). F/H retain the controlling source and gain in `value`.
X instances retain explicit top-level terminals, a canonical lowercase `model`,
and model/parameter display text in `value`. `.subckt NAME pins... [params: ...]`
and `.ends [NAME]` retain opaque definitions in `netlist.subcircuits`; bodies
are never expanded or simulated. Definitions may precede or follow instances.
Known model pin counts are checked; unknown models use their declared instance
terminals only. Nested definitions are rejected.
Q accepts a model followed only by OFF or named parameters; positional area and
four-terminal/substrate forms are rejected as ambiguous. E/G/F/H POLY forms
and alternate E/G connectivity are unsupported.

Blank lines, leading `*` comments, quote/brace-aware `;` comments, and `+`
continuations are accepted. Continuations may span quoted/braced expressions.
Names of components and ports retain their spelling; nets are lowercase and
`gnd` aliases `0`. `.port name positive negative [reference]` creates a Port.
`.title` sets the title, and `.end` forbids subsequent non-comment data.
With `title_line=true`, exactly the first physical line is consumed as an
uninterpreted title (trimmed, but not comment-stripped); titles are never guessed.
Recognized analysis/model/parameter directives are retained in `directives`;
`.title`, `.port`, and `.end` instead populate/affect their dedicated fields.
The retained directive whitelist is `.param`, `.params`, `.model`, `.ac`,
`.tran`, `.op`, `.options`, `.option`, `.save`, `.plot`, `.print`, `.meas`,
`.measure`, `.ic`, `.nodeset`, `.temp`, `.global`, `.backanno`, `.step`, `.dc`,
`.noise`, `.four`, `.fourier`, `.sens`, `.tf`, `.pz`, `.disto`, `.width`,
`.probe`, `.func`, and `.csparam`. All card/directive keywords are case-insensitive.
Unsupported top-level directives/cards, duplicate names, and
malformed input raise `NetlistParseError` with a physical line number.
"""
function parse_netlist(text::AbstractString; title_line::Bool=false)
    title = ""
    components = Component[]
    directives = Directive[]
    ports = Port[]
    subcircuits = Dict{String,Subcircuit}()
    definition = nothing
    element_names = Dict{String,Int}()
    port_names = Dict{String,Int}()
    state = _ParserLexState()
    pending = ""
    pending_line = 0
    ended = false

    function consume_pending!()
        pending_line == 0 && return
        _parser_check_balanced(state)
        tokens = _parser_tokens(pending)
        command = lowercase(tokens[1][1])
        if definition !== nothing
            if command == ".ends"
                length(tokens) in (1, 2) ||
                    throw(NetlistParseError(pending_line, ".ends takes at most a model name"))
                length(tokens) == 2 && lowercase(tokens[2][1]) != lowercase(definition.name) &&
                    throw(NetlistParseError(pending_line, ".ends model does not match .subckt $(definition.name)"))
                definition = nothing
            elseif command == ".subckt"
                throw(NetlistParseError(pending_line, "nested .subckt declarations are not supported by the display helper"))
            elseif command == ".end"
                throw(NetlistParseError(pending_line, ".subckt $(definition.name) must close with .ends before .end"))
            else
                push!(definition.body, Directive(pending, pending_line))
            end
            pending = ""
            pending_line = 0
            return
        end
        if startswith(command, ".")
            if command == ".subckt"
                declaration = _parser_subcircuit(pending, tokens, pending_line)
                key = lowercase(declaration.name)
                haskey(subcircuits, key) &&
                    throw(NetlistParseError(pending_line, "duplicate subcircuit model $(declaration.name)"))
                subcircuits[key] = declaration
                definition = declaration
            elseif command == ".ends"
                throw(NetlistParseError(pending_line, "unmatched .ends; no open .subckt"))
            elseif command in _PARSER_NONFLAT
                throw(NetlistParseError(pending_line,
                    "unsupported $command connectivity; flatten the netlist first " *
                    "(expand includes/libraries/subcircuits and resolve net aliases)"))
            elseif command == ".title"
                length(tokens) >= 2 ||
                    throw(NetlistParseError(pending_line, ".title requires title text"))
                title = String(SubString(pending, tokens[2][2]))
            elseif command == ".port"
                length(tokens) in (4, 5) ||
                    throw(NetlistParseError(pending_line,
                        ".port syntax is .port name positive negative [reference]"))
                name = tokens[2][1]
                key = lowercase(name)
                haskey(port_names, key) &&
                    throw(NetlistParseError(pending_line,
                        "duplicate port name $name (first declared on line $(port_names[key]))"))
                nodes = (_parser_net(tokens[3][1], pending_line),
                    _parser_net(tokens[4][1], pending_line))
                value = length(tokens) == 5 ? tokens[5][1] : ""
                push!(ports, Port(name, nodes, value, pending_line))
                port_names[key] = pending_line
            elseif command == ".end"
                length(tokens) == 1 ||
                    throw(NetlistParseError(pending_line, ".end takes no arguments"))
                ended = true
            elseif command in _PARSER_METADATA
                push!(directives, Directive(pending, pending_line))
            else
                throw(NetlistParseError(pending_line,
                    "unsupported directive $command; remove it or flatten any " *
                    "connectivity/conditional constructs before parsing"))
            end
        else
            name = tokens[1][1]
            key = lowercase(name)
            haskey(element_names, key) &&
                throw(NetlistParseError(pending_line,
                    "duplicate element name $name (first declared on line $(element_names[key]))"))
            push!(components, _parser_component(pending, tokens, pending_line))
            element_names[key] = pending_line
        end
        pending = ""
        pending_line = 0
    end

    physical_lines = split(text, '\n'; keepempty=true)
    for (line, physical) in enumerate(physical_lines)
        if title_line && line == 1
            title = String(strip(physical))
            continue
        end
        stripped = lstrip(physical)
        (isempty(stripped) || startswith(stripped, "*")) && continue
        # A new card closes the previous logical line; a continuation shares its lexer state.
        continuation = startswith(stripped, "+")
        if !continuation
            startswith(stripped, ";") && continue
            consume_pending!()
        end
        ended && throw(NetlistParseError(line, "data after .end; move all cards before .end"))
        if continuation
            pending_line != 0 ||
                throw(NetlistParseError(line, "continuation has no preceding card"))
            rest = SubString(stripped, nextind(stripped, firstindex(stripped)))
            clean = _parser_strip_comment(rest, state, line)
            isempty(clean) || (pending *= " " * clean)
        else
            clean = _parser_strip_comment(physical, state, line)
            isempty(clean) && continue
            pending = clean
            pending_line = line
            if lowercase(first(_parser_tokens(clean))[1]) == ".end"
                consume_pending!()
            end
        end
    end
    consume_pending!()
    definition === nothing ||
        throw(NetlistParseError(definition.line, ".subckt $(definition.name) is missing .ends"))
    isempty(components) &&
        throw(NetlistParseError(max(1, length(physical_lines)),
            "netlist must contain at least one component"))
    for component in components
        if component.kind == :X && haskey(subcircuits, component.model)
            declaration = subcircuits[component.model]
            length(component.nodes) == length(declaration.pins) ||
                throw(NetlistParseError(component.line,
                    "$(component.name) model $(declaration.name) requires $(length(declaration.pins)) terminals, got $(length(component.nodes))"))
        end
    end
    return Netlist(title, components, directives, ports, subcircuits)
end

"""
    read_netlist(path::AbstractString; title_line::Bool=false)
    read_netlist(io::IO; title_line::Bool=false)

Read UTF-8 netlist text from a path or stream and call [`parse_netlist`](@ref).
The caller's stream is not closed.
"""
read_netlist(io::IO; title_line::Bool=false) =
    parse_netlist(read(io, String); title_line=title_line)

function read_netlist(path::AbstractString; title_line::Bool=false)
    return open(io -> read_netlist(io; title_line=title_line), path, "r")
end

"""
    circuit_graph(netlist::Netlist) -> CircuitGraph

Build deterministic bipartite net/component incidence. Every component pin is
retained, including repeated connections to the same net. Port-only nets are
included with empty incidence. Nets are lexically sorted, with ground (`0`) last.
"""
function circuit_graph(netlist::Netlist)
    incidence = Dict{String,Vector{Tuple{Int,Int}}}()
    for (component_index, component) in enumerate(netlist.components)
        for (pin_index, net) in enumerate(component.nodes)
            push!(get!(incidence, net, Tuple{Int,Int}[]), (component_index, pin_index))
        end
    end
    for port in netlist.ports
        for net in port.nodes
            get!(incidence, net, Tuple{Int,Int}[])
        end
    end
    nets = sort!(collect(keys(incidence)); by=net -> (net == "0", net))
    return CircuitGraph(netlist, nets, incidence)
end
