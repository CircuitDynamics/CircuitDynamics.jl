# SPICE deck reading: title line, comments, `+` continuations, `.include`,
# `.lib file [section]`, `.subckt` definitions, `.model`, `.param` and `.func`.

export SpiceDeck, parse_spice, read_spice

"""One logical SPICE card (continuations joined) with its source location."""
struct SpiceCard
    tokens::Vector{String}
    file::String
    line::Int
end
Base.show(io::IO, c::SpiceCard) = print(io, "SpiceCard(", join(c.tokens, " "), " @", c.file, ":", c.line, ")")

struct _SpiceSubcircuit
    name::String
    pins::Vector{String}
    defaults::Vector{Pair{String,String}}
    body::Vector{SpiceCard}
end

"""
Parsed SPICE deck (see `parse_spice`). `cards` holds top-level element and
analysis/control cards in order; parameters, functions, models and subcircuit
definitions are collected separately. Nothing is evaluated until elaboration.
"""
struct SpiceDeck
    title::String
    source::String
    cards::Vector{SpiceCard}
    parameters::Vector{SpiceCard}
    functions::Vector{SpiceCard}
    models::Dict{String,SpiceCard}
    subcircuits::Dict{String,_SpiceSubcircuit}
end

_spice_error(card::SpiceCard, message) =
    ArgumentError("$(card.file):$(card.line): $message")

function _spice_located(f, card::SpiceCard)
    try
        return f()
    catch e
        e isa ArgumentError || rethrow()
        startswith(e.msg, "$(card.file):") && rethrow()
        throw(_spice_error(card, e.msg))
    end
end

"""
Split a card into tokens. Whitespace separates tokens; `(`, `)`, `,` and `=` are
separate tokens (`==`, `<=`, `>=`, `!=` stay operators); `{...}` and `'...'`
expressions are single tokens (quotes become braces); `"..."` strings drop quotes.
"""
function _spice_card_tokens(text::AbstractString)
    tokens = String[]
    buffer = IOBuffer()
    flush!() = position(buffer) > 0 && push!(tokens, String(take!(buffer)))
    chars = collect(text)
    i = 1
    while i <= length(chars)
        c = chars[i]
        if c == '{'
            depth = 0
            start = i
            while i <= length(chars)
                chars[i] == '{' && (depth += 1)
                chars[i] == '}' && (depth -= 1)
                depth == 0 && break
                i += 1
            end
            i > length(chars) && throw(ArgumentError("unbalanced '{' in expression"))
            write(buffer, String(chars[start:i]))
        elseif c == '\''
            j = findnext(==('\''), chars, i + 1)
            j === nothing && throw(ArgumentError("unterminated quoted expression"))
            write(buffer, "{", String(chars[i+1:j-1]), "}")
            i = j
        elseif c == '"'
            j = findnext(==('"'), chars, i + 1)
            j === nothing && throw(ArgumentError("unterminated string"))
            write(buffer, String(chars[i+1:j-1]))
            i = j
        elseif isspace(c)
            flush!()
        elseif c in ('(', ')', ',')
            flush!()
            push!(tokens, string(c))
        elseif c == '='
            if i < length(chars) && chars[i+1] == '='
                flush!(); push!(tokens, "=="); i += 1
            elseif position(buffer) > 0 && let s = String(take!(copy(buffer))); last(s) in ('<', '>', '!') end
                write(buffer, '=')
            else
                flush!(); push!(tokens, "=")
            end
        elseif c == '}'
            throw(ArgumentError("unbalanced '}'"))
        else
            write(buffer, c)
        end
        i += 1
    end
    flush!()
    return tokens
end

"""Logical lines `(line, text)`: comments removed, continuations joined."""
function _spice_logical_lines(text::AbstractString; title::Bool)
    lines = Pair{Int,String}[]
    heading = ""
    for (number, raw) in enumerate(split(replace(text, "\r\n" => "\n", '\r' => '\n'), '\n'))
        if title && number == 1
            heading = strip(raw)
            continue
        end
        line = strip(_spice_strip_comment(raw))
        (isempty(line) || startswith(line, "*")) && continue
        if startswith(line, "+")
            isempty(lines) && throw(ArgumentError("line $number: continuation '+' without a preceding card"))
            previous = pop!(lines)
            push!(lines, previous.first => previous.second * " " * strip(line[2:end]))
        else
            push!(lines, number => String(line))
        end
    end
    return heading, lines
end

function _spice_strip_comment(raw)
    depth = 0
    quoted = false
    for (k, c) in pairs(raw)
        c == '{' && (depth += 1)
        c == '}' && (depth -= 1)
        c == '"' && (quoted = !quoted)
        if c == ';' && depth <= 0 && !quoted
            return SubString(raw, firstindex(raw), prevind(raw, k))
        end
    end
    return raw
end

_spice_directive(tokens) = isempty(tokens) ? "" : lowercase(tokens[1])

function _spice_resolve_path(name, directory)
    path = expanduser(name)
    isabspath(path) || (path = joinpath(directory, path))
    isfile(path) || throw(ArgumentError("included file '$name' not found (looked for $path)"))
    return abspath(path)
end

"""Expand `.include`/`.lib` recursively into a flat card list."""
function _spice_expand_cards!(cards, lines, file, directory, stack)
    for (number, text) in lines
        tokens = _spice_card_tokens(text)
        isempty(tokens) && continue
        card = SpiceCard(tokens, file, number)
        directive = _spice_directive(tokens)
        if directive in (".include", ".inc", ".incl")
            _spice_located(card) do
                length(tokens) == 2 || throw(ArgumentError("$directive takes one file name"))
                path = _spice_resolve_path(tokens[2], directory)
                _spice_include!(cards, path, nothing, stack)
            end
        elseif directive == ".lib"
            _spice_located(card) do
                length(tokens) in (2, 3) || throw(ArgumentError(".lib syntax: .lib file [section]"))
                path = _spice_resolve_path(tokens[2], directory)
                _spice_include!(cards, path, length(tokens) == 3 ? lowercase(tokens[3]) : nothing, stack)
            end
        elseif directive == ".endl"
            throw(_spice_error(card, ".endl outside a .lib section"))
        else
            push!(cards, card)
        end
    end
    return cards
end

function _spice_include!(cards, path, section, stack)
    key = (path, section)
    key in stack && throw(ArgumentError("recursive .include/.lib of $path"))
    length(stack) < 32 || throw(ArgumentError(".include/.lib nesting is too deep"))
    _, lines = _spice_logical_lines(read(path, String); title=false)
    end_index = findfirst(l -> _spice_directive(_spice_card_tokens(l.second)) == ".end", lines)
    end_index === nothing || (lines = lines[1:end_index-1])
    if section !== nothing
        selected = Pair{Int,String}[]
        inside, found = false, false
        for (number, text) in lines
            tokens = _spice_card_tokens(text)
            directive = _spice_directive(tokens)
            if !inside && directive == ".lib" && length(tokens) == 2 && lowercase(tokens[2]) == section
                inside, found = true, true
            elseif inside && directive == ".endl"
                inside = false
            elseif inside
                push!(selected, number => text)
            end
        end
        found || throw(ArgumentError(".lib section '$section' not found in $path"))
        inside && throw(ArgumentError(".lib section '$section' in $path lacks .endl"))
        lines = selected
    end
    _spice_expand_cards!(cards, lines, path, dirname(path), vcat(stack, [key]))
    return cards
end

"""Split `name=value` assignments (values may span several tokens)."""
function _spice_assignments(tokens::AbstractVector{<:AbstractString}; context="parameters")
    result = Pair{String,String}[]
    i = 1
    while i <= length(tokens)
        lowercase(tokens[i]) == "params:" && (i += 1; continue)
        i + 2 <= length(tokens) && tokens[i+1] == "=" ||
            throw(ArgumentError("$context use name=value assignments, got '$(join(tokens[i:end], " "))'"))
        name = lowercase(tokens[i])
        occursin(r"^[a-z_][a-z0-9_.]*$", name) || throw(ArgumentError("invalid parameter name '$(tokens[i])'"))
        j = i + 2
        value = String[tokens[j]]
        j += 1
        while j <= length(tokens) && !(j + 1 <= length(tokens) && tokens[j+1] == "=") &&
                lowercase(tokens[j]) != "params:"
            push!(value, tokens[j])
            j += 1
        end
        any(p -> p.first == name, result) && throw(ArgumentError("duplicate parameter '$name'"))
        push!(result, name => join(value, " "))
        i = j
    end
    return result
end

"""
    parse_spice(text; title=true, directory=pwd(), source="<string>") -> SpiceDeck
    read_spice(path; title=true) -> SpiceDeck

SPICE-compatible deck reader (LTspice/ngspice subset). As in SPICE, the first
line is the title (`title=false` disables this). Names are case-insensitive;
`*` starts a comment line, `;` an inline comment, `+` continues a card.
`.include file`, `.lib file` (whole file) and `.lib file section` are expanded
relative to `directory` (the deck's folder for `read_spice`). `.subckt`
definitions, `.model`, `.param` and `.func` are collected; everything after
`.end` is ignored. Elaborate with `spice_circuit`, simulate with `run_netlist`.
"""
function parse_spice(text::AbstractString; title::Bool=true, directory=pwd(), source="<string>")
    heading, lines = _spice_logical_lines(text; title)
    # Lines after `.end` are ignored (SPICE); find it before expanding includes.
    end_index = findfirst(l -> _spice_directive(_spice_card_tokens(l.second)) == ".end", lines)
    end_index === nothing || (lines = lines[1:end_index-1])
    cards = _spice_expand_cards!(SpiceCard[], lines, String(source), String(directory), Tuple{String,Any}[])
    return _spice_structure(heading, String(source), cards)
end

"""
    read_spice(path; title=true) -> SpiceDeck

Read a SPICE deck file with `parse_spice`, resolving `.include`/`.lib` paths
relative to the deck's folder. A missing file raises `ArgumentError`.
"""
function read_spice(path::AbstractString; title::Bool=true)
    full = abspath(path)
    isfile(full) || throw(ArgumentError("SPICE deck '$path' not found"))
    return parse_spice(read(full, String); title, directory=dirname(full), source=full)
end

function _spice_structure(heading, source, cards)
    top, parameters, functions = SpiceCard[], SpiceCard[], SpiceCard[]
    models = Dict{String,SpiceCard}()
    subcircuits = Dict{String,_SpiceSubcircuit}()
    title = heading
    stack = Tuple{String,Vector{String},Vector{Pair{String,String}},Vector{SpiceCard},SpiceCard}[]
    for card in cards
        directive = _spice_directive(card.tokens)
        _spice_located(card) do
            if directive == ".subckt"
                length(card.tokens) >= 3 || throw(ArgumentError(".subckt requires a name and at least one pin"))
                last_pin = length(card.tokens)
                for k in 3:length(card.tokens)
                    if lowercase(card.tokens[k]) == "params:" || (k < length(card.tokens) && card.tokens[k+1] == "=")
                        last_pin = k - 1
                        break
                    end
                end
                pins = lowercase.(card.tokens[3:last_pin])
                isempty(pins) && throw(ArgumentError(".subckt requires at least one pin"))
                allunique(pins) || throw(ArgumentError(".subckt pins must be distinct"))
                any(p -> _node_name(p) == "0", pins) && throw(ArgumentError(".subckt pins cannot be ground"))
                defaults = _spice_assignments(card.tokens[last_pin+1:end]; context=".subckt parameters")
                push!(stack, (lowercase(card.tokens[2]), pins, defaults, SpiceCard[], card))
            elseif directive == ".ends"
                isempty(stack) && throw(ArgumentError(".ends without .subckt"))
                name, pins, defaults, body, _ = pop!(stack)
                length(card.tokens) <= 2 || throw(ArgumentError(".ends takes an optional name"))
                length(card.tokens) == 1 || lowercase(card.tokens[2]) == name ||
                    throw(ArgumentError(".ends $(card.tokens[2]) does not match .subckt $name"))
                haskey(subcircuits, name) && throw(ArgumentError("duplicate .subckt '$name'"))
                subcircuits[name] = _SpiceSubcircuit(name, pins, defaults, body)
            elseif !isempty(stack)
                push!(stack[end][4], card)
            elseif directive == ".param"
                push!(parameters, card)
            elseif directive == ".func"
                push!(functions, card)
            elseif directive == ".model"
                length(card.tokens) >= 3 || throw(ArgumentError(".model syntax: .model name type(params)"))
                name = lowercase(card.tokens[2])
                haskey(models, name) && throw(ArgumentError("duplicate .model '$name'"))
                models[name] = card
            elseif directive == ".title"
                length(card.tokens) >= 2 || throw(ArgumentError(".title requires text"))
                title = join(card.tokens[2:end], " ")
            else
                push!(top, card)
            end
        end
    end
    isempty(stack) || throw(_spice_error(stack[end][5], "unterminated .subckt '$(stack[end][1])'"))
    return SpiceDeck(title, source, top, parameters, functions, models, subcircuits)
end
