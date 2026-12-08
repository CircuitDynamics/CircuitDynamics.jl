# Elaboration of a SpiceDeck: parameter scopes, subcircuit expansion, linear
# elements (R L C V I E G F H K), device lines (D Q M J S W B) bound to registry
# ids, `.ic`/`.nodeset`/`.port`.

export SpiceCircuit, SpiceDevice, spice_circuit

"""
SPICE device bound to a registry model id (`spice.diode`, `spice.npn`, ...,
`spice.vswitch`) or a behavioral B source (`id == "behavioral"`). `terminals` are
flattened circuit nodes in the id's terminal order; `parameters` use lowercase
SPICE names (model card values plus instance parameters such as `area`, `w`, `l`).
"""
struct SpiceDevice
    name::String
    instance::String
    id::String
    model::String
    terminals::Vector{String}
    parameters::Dict{String,Float64}
    expression::String
    kind::Symbol
end

"""
Elaborated SPICE circuit: the flattened linear `netlist` (nothing if the deck has
only devices), bound `devices`, resolved top-level `parameters`, `.ic` node
voltages, element `ic=` values (C volts / L amperes) and `.nodeset` guesses.
"""
struct SpiceCircuit
    title::String
    netlist::Union{Nothing,Netlist}
    devices::Vector{SpiceDevice}
    parameters::Dict{String,Float64}
    ic::Dict{String,Float64}
    element_ic::Dict{String,Float64}
    nodeset::Dict{String,Float64}
end

mutable struct _SpiceContext
    deck::SpiceDeck
    elements::Vector{NetlistElement{Float64}}
    devices::Vector{SpiceDevice}
    element_ic::Dict{String,Float64}
    names::Set{String}
    timing::NamedTuple{(:tstep, :tstop),Tuple{Union{Nothing,Float64},Union{Nothing,Float64}}}
    maxdepth::Int
    maxelements::Int
    source_overrides::Dict{String,Float64}
    used_overrides::Set{String}
    # Per-subcircuit element names and whether the body declares local
    # .model/.func cards (computed once, not per instance).
    bodies::Dict{String,Tuple{Set{String},Bool}}
end

const _SPICE_WAVEFORM_KEYWORDS = ("PULSE", "SIN", "SINE", "EXP", "PWL", "SFFM")

function _spice_function(card::SpiceCard)
    t = card.tokens
    length(t) >= 5 && t[3] == "(" || throw(ArgumentError(".func syntax: .func name(args) {expression}"))
    close = findnext(==(")"), t, 3)
    close === nothing && throw(ArgumentError(".func argument list is not closed"))
    arguments = lowercase.(filter(!=(","), t[4:close-1]))
    all(a -> occursin(r"^[a-z_][a-z0-9_]*$", a), arguments) || throw(ArgumentError(".func arguments must be identifiers"))
    allunique(arguments) || throw(ArgumentError(".func arguments must be distinct"))
    body = t[close+1:end]
    !isempty(body) && body[1] == "=" && (body = body[2:end])
    isempty(body) && throw(ArgumentError(".func requires a body expression"))
    name = lowercase(t[2])
    occursin(r"^[a-z_][a-z0-9_]*$", name) || throw(ArgumentError("invalid .func name '$(t[2])'"))
    name in ("v", "i") && throw(ArgumentError(".func cannot redefine V() or I()"))
    return _SpiceFunction(name, arguments, _spice_parse_expression(join(body, " ")))
end

"""Global parameter scope of a deck plus overrides (overrides may introduce names)."""
function _spice_global_scope(deck::SpiceDeck, overrides)
    scope = _SpiceScope()
    for card in deck.functions
        _spice_located(card) do
            f = _spice_function(card)
            haskey(scope.functions, f.name) && throw(ArgumentError("duplicate .func '$(f.name)'"))
            scope.functions[f.name] = f
        end
    end
    for card in deck.parameters
        _spice_located(card) do
            assignments = _spice_assignments(card.tokens[2:end]; context=".param")
            isempty(assignments) && throw(ArgumentError(".param requires at least one assignment"))
            for (name, text) in assignments
                haskey(scope.definitions, name) && throw(ArgumentError("duplicate parameter '$name'"))
                scope.definitions[name] = _spice_parse_expression(text)
            end
        end
    end
    for (name, value) in overrides
        key = lowercase(string(name))
        v = value isa AbstractString ? _spice_parameter_value(value, scope) : Float64(value)
        isfinite(v) || throw(ArgumentError("parameter override $key must be finite"))
        scope.values[key] = v
    end
    return scope
end

function _spice_timing(deck::SpiceDeck, scope)
    for card in deck.cards
        _spice_directive(card.tokens) == ".tran" || continue
        args = filter(t -> lowercase(t) != "uic", card.tokens[2:end])
        values = _spice_located(() -> [_spice_value(a, scope) for a in args], card)
        length(values) >= 2 || throw(_spice_error(card, ".tran requires tstep and tstop"))
        return (tstep=values[1] > 0 ? values[1] : values[2] / 50, tstop=values[2])
    end
    return (tstep=nothing, tstop=nothing)
end

"""
    spice_circuit(deck_or_text; parameters=Dict(), sources=Dict(), maxdepth=32,
                  maxelements=1_000_000) -> SpiceCircuit

Elaborate a deck: evaluate `.param`/`.func`, expand `.subckt` instances
(internal nodes `xinst:node`, elements `r:xinst/rname`, as `flatten_netlist`),
build `NetlistElement`s and bind device lines to registry ids via `.model`.
`parameters` overrides/introduces top-level parameters (`.step param`);
`sources` overrides top-level independent source DC values (`.dc`, `.step`).
"""
function spice_circuit(deck::SpiceDeck; parameters=Dict(), sources=Dict(),
                       maxdepth::Integer=32, maxelements::Integer=1_000_000)
    scope = _spice_global_scope(deck, parameters)
    timing = _spice_timing(deck, scope)
    overrides = Dict{String,Float64}(lowercase(string(k)) => Float64(v) for (k, v) in sources)
    ctx = _SpiceContext(deck, NetlistElement{Float64}[], SpiceDevice[], Dict{String,Float64}(), Set{String}(),
        timing, maxdepth, maxelements, overrides, Set{String}(), Dict{String,Tuple{Set{String},Bool}}())
    element_cards = [c for c in deck.cards if !startswith(_spice_directive(c.tokens), ".")]
    models = Dict{String,Tuple{SpiceCard,_SpiceScope}}(name => (card, scope) for (name, card) in deck.models)
    local_names = Set(lowercase(c.tokens[1]) for c in element_cards)
    _spice_expand!(ctx, element_cards, scope, "", Dict{String,String}(), models, local_names, String[])
    for name in keys(overrides)
        name in ctx.used_overrides || throw(ArgumentError("source override '$name' is not a top-level V/I source"))
    end
    ic, nodeset, ports = Dict{String,Float64}(), Dict{String,Float64}(), NetlistPort[]
    for card in deck.cards
        directive = _spice_directive(card.tokens)
        _spice_located(card) do
            if directive in (".ic", ".nodeset")
                target = directive == ".ic" ? ic : nodeset
                for (node, value) in _spice_node_assignments(card.tokens[2:end], scope)
                    target[node] = value
                end
            elseif directive == ".port"
                t = card.tokens
                length(t) in (4, 5) || throw(ArgumentError(".port syntax: .port name positive negative [z0]"))
                push!(ports, NetlistPort(t[2], t[3], t[4]; z0=length(t) == 5 ? _spice_value(t[5], scope) : 50))
            end
        end
    end
    netlist = isempty(ctx.elements) ? nothing : Netlist(ctx.elements; ports, title=deck.title)
    netlist === nothing && !isempty(ports) && throw(ArgumentError(".port requires linear elements"))
    resolved = Dict{String,Float64}()
    _scope_resolve!(scope)
    merge!(resolved, scope.values)
    return SpiceCircuit(deck.title, netlist, ctx.devices, resolved, ic, ctx.element_ic, nodeset)
end
spice_circuit(text::AbstractString; kwargs...) = spice_circuit(_spice_deck(text); kwargs...)

"""A deck from a path (existing file) or SPICE text."""
function _spice_deck(source::AbstractString)
    (occursin('\n', source) || !isfile(source)) || return read_spice(source)
    occursin('\n', source) || throw(ArgumentError("'$source' is neither an existing SPICE file nor netlist text"))
    return parse_spice(source)
end

"""`V(node)=value` lists of `.ic`/`.nodeset`."""
function _spice_node_assignments(tokens, scope)
    result = Pair{String,Float64}[]
    i = 1
    while i <= length(tokens)
        i + 5 <= length(tokens) && lowercase(tokens[i]) == "v" && tokens[i+1] == "(" &&
            tokens[i+3] == ")" && tokens[i+4] == "=" ||
            throw(ArgumentError("expected V(node)=value, got '$(join(tokens[i:end], " "))'"))
        node = _node_name(tokens[i+2])
        node == "0" && throw(ArgumentError("cannot set the ground voltage"))
        push!(result, node => _spice_value(tokens[i+5], scope))
        i += 6
    end
    isempty(result) && throw(ArgumentError("expected at least one V(node)=value"))
    return result
end

function _spice_expand!(ctx, cards, scope, path, pinmap, models, local_names, stack)
    node(label) = begin
        name = _node_name(lowercase(label))
        name == "0" ? "0" : get(pinmap, name, isempty(path) ? name : "$path:$name")
    end
    flat(label) = (l = lowercase(label); isempty(path) ? l : "$(l[1]):$path/$l")
    element(label) = (l = lowercase(label); l in local_names ? flat(l) : l)
    # Local .param/.model/.func (subcircuit bodies only; top-level ones are in the deck).
    for card in cards
        directive = _spice_directive(card.tokens)
        directive in (".param", ".model", ".func") || continue
        _spice_located(card) do
            if directive == ".param"
                for (name, text) in _spice_assignments(card.tokens[2:end]; context=".param")
                    haskey(scope.definitions, name) && throw(ArgumentError("duplicate parameter '$name'"))
                    scope.definitions[name] = _spice_parse_expression(text)
                end
            elseif directive == ".func"
                f = _spice_function(card)
                scope.functions === (scope.parent === nothing ? nothing : scope.parent.functions) &&
                    (scope.functions = copy(scope.functions))
                scope.functions[f.name] = f
            else
                name = lowercase(card.tokens[2])
                models[name] = (card, scope)
            end
        end
    end
    for card in cards
        directive = _spice_directive(card.tokens)
        directive in (".param", ".model", ".func") && continue
        _spice_located(card) do
            startswith(directive, ".") &&
                throw(ArgumentError("directive $(card.tokens[1]) is not allowed inside .subckt"))
            label = lowercase(card.tokens[1])
            name = flat(label)
            name in ctx.names && throw(ArgumentError("duplicate element '$(card.tokens[1])'"))
            letter = label[1]
            if letter == 'x'
                push!(ctx.names, name)
                _spice_instance!(ctx, card, scope, path, node, stack, models)
            else
                length(ctx.elements) + length(ctx.devices) < ctx.maxelements ||
                    throw(ArgumentError("expanded circuit exceeds maxelements=$(ctx.maxelements)"))
                push!(ctx.names, name)
                _spice_element!(ctx, card, scope, path, name, node, element, models)
            end
        end
    end
    return ctx
end

function _spice_instance!(ctx, card, scope, path, node, stack, models)
    t = card.tokens
    split_at = length(t) + 1
    for k in 2:length(t)
        if lowercase(t[k]) == "params:" || (k < length(t) && t[k+1] == "=")
            split_at = k
            break
        end
    end
    header = t[2:split_at-1]
    length(header) >= 2 || throw(ArgumentError("X instance requires nodes and a subcircuit name"))
    model = lowercase(header[end])
    sub = get(ctx.deck.subcircuits, model, nothing)
    if sub === nothing && occursin('.', model)
        # `X<name> nodes… <registered.id> [name=value …]`: a registered catalog
        # or `@device` model, resolved against the registry by `spice_compile`.
        label = lowercase(t[1])
        name = isempty(path) ? label : "$(label[1]):$path/$label"
        parameters = Dict{String,Float64}()
        for (key, text) in _spice_assignments(t[split_at:end]; context="X instance parameters")
            haskey(parameters, key) && throw(ArgumentError("duplicate parameter '$key'"))
            parameters[key] = _spice_parameter_value(text, scope)
        end
        _spice_add_device!(ctx, SpiceDevice(name, _spice_instance_name(name), model, model,
            [node(x) for x in header[1:end-1]], parameters, "", :none))
        return nothing
    end
    sub === nothing && throw(ArgumentError("unknown subcircuit '$(header[end])'"))
    length(header) - 1 == length(sub.pins) ||
        throw(ArgumentError("subcircuit '$model' has $(length(sub.pins)) pins, instance $(t[1]) connects $(length(header)-1)"))
    model in stack && throw(ArgumentError("recursive subcircuit hierarchy: $(join(vcat(stack, [model]), " -> "))"))
    length(stack) < ctx.maxdepth || throw(ArgumentError("subcircuit hierarchy exceeds maxdepth=$(ctx.maxdepth)"))
    overrides = _spice_assignments(t[split_at:end]; context="X instance parameters")
    declared = Set(first.(sub.defaults))
    inner = _SpiceScope(scope)
    for (name, text) in overrides
        name in declared || throw(ArgumentError("subcircuit '$model' does not declare parameter '$name'"))
        inner.values[name] = _spice_parameter_value(text, scope)
    end
    for (name, text) in sub.defaults
        haskey(inner.values, name) || (inner.definitions[name] = _spice_parse_expression(text))
    end
    label = lowercase(t[1])
    instance_path = isempty(path) ? label : "$path/$label"
    pinmap = Dict(pin => node(actual) for (pin, actual) in zip(sub.pins, header[1:end-1]))
    names, local_models = get!(ctx.bodies, model) do
        (Set(lowercase(c.tokens[1]) for c in sub.body if !startswith(_spice_directive(c.tokens), ".")),
         any(c -> _spice_directive(c.tokens) in (".model", ".func"), sub.body))
    end
    _spice_expand!(ctx, sub.body, inner, instance_path, pinmap, local_models ? copy(models) : models,
        names, vcat(stack, [model]))
    return nothing
end

"""`name=value` instance options after the positional tokens of an element card."""
function _spice_options(tokens, scope; allowed)
    options = Dict{String,Float64}()
    for (name, text) in _spice_assignments(tokens; context="element options")
        name in allowed || throw(ArgumentError("unsupported element parameter '$name'"))
        options[name] = _spice_parameter_value(text, scope)
    end
    return options
end

function _spice_element!(ctx, card, scope, path, name, node, element, models)
    t = card.tokens
    letter = lowercase(t[1][1])
    kind = Symbol(uppercase(string(letter)))
    if kind in (:R, :L, :C)
        length(t) >= 4 || throw(ArgumentError("$kind requires two nodes and a value"))
        value = _spice_value(t[4], scope)
        options = _spice_options(t[5:end], scope; allowed=kind == :R ? ("m",) : ("m", "ic"))
        m = get(options, "m", 1.0)
        m > 0 || throw(ArgumentError("multiplier m must be positive"))
        value = kind == :C ? value * m : value / m
        push!(ctx.elements, NetlistElement(name, kind, node(t[2]), node(t[3]); value))
        haskey(options, "ic") && (ctx.element_ic[name] = options["ic"])
    elseif kind in (:V, :I)
        length(t) >= 3 || throw(ArgumentError("$kind requires two nodes"))
        dc, ac, waveform = _spice_source_spec(t[4:end], scope, ctx.timing)
        if isempty(path) && haskey(ctx.source_overrides, name)
            dc = ctx.source_overrides[name]
            push!(ctx.used_overrides, name)
        end
        push!(ctx.elements, NetlistElement(name, kind, node(t[2]), node(t[3]); dc, ac, waveform))
    elseif kind in (:E, :G)
        length(t) >= 4 || throw(ArgumentError("$kind requires output nodes and a control specification"))
        upper = uppercase(t[4])
        keyword = length(t) >= 5 && (t[5] in ("=", "(") || startswith(t[5], "{"))
        if keyword && upper in ("VALUE", "POLY", "TABLE", "LAPLACE")
            upper in ("POLY", "TABLE", "LAPLACE") &&
                throw(ArgumentError("$kind $(upper) sources are not supported; use a B source or linear gain"))
            rest = t[5:end]
            !isempty(rest) && rest[1] == "=" && (rest = rest[2:end])
            isempty(rest) && throw(ArgumentError("$kind VALUE requires an expression"))
            _spice_behavioral!(ctx, name, kind == :E ? :V : :I, node(t[2]), node(t[3]),
                join(rest, " "), scope, node, element)
            return
        end
        length(t) == 6 || throw(ArgumentError("$kind syntax: $(kind)name out+ out- ctrl+ ctrl- gain"))
        push!(ctx.elements, NetlistElement(name, kind, node(t[2]), node(t[3]);
            control_positive=node(t[4]), control_negative=node(t[5]), value=_spice_value(t[6], scope)))
    elseif kind in (:F, :H)
        length(t) == 5 || throw(ArgumentError("$kind syntax: $(kind)name out+ out- Vcontrol gain (POLY is unsupported)"))
        push!(ctx.elements, NetlistElement(name, kind, node(t[2]), node(t[3]);
            control_source=element(t[4]), value=_spice_value(t[5], scope)))
    elseif kind == :K
        length(t) >= 4 || throw(ArgumentError("K syntax: Kname L1 L2 [L3 ...] coupling"))
        inductors = [element(x) for x in t[2:end-1]]
        allunique(inductors) || throw(ArgumentError("K couples each inductor once"))
        k = _spice_value(t[end], scope)
        if length(inductors) == 2
            push!(ctx.elements, NetlistElement(name, :K, "0", "0"; coupled=Tuple(inductors), value=k))
        else
            for a in 1:length(inductors)-1, b in a+1:length(inductors)
                pair_name = "$name/$(inductors[a])/$(inductors[b])"
                push!(ctx.elements, NetlistElement(pair_name, :K, "0", "0";
                    coupled=(inductors[a], inductors[b]), value=k))
            end
        end
    elseif kind in (:D, :Q, :M, :J, :S, :W)
        _spice_device!(ctx, card, kind, name, scope, node, element, models)
    elseif kind == :B
        length(t) >= 5 || throw(ArgumentError("B syntax: Bname n+ n- V={expression} or I={expression}"))
        which = uppercase(t[4])
        which in ("V", "I") && t[5] == "=" ||
            throw(ArgumentError("B syntax: Bname n+ n- V={expression} or I={expression}"))
        length(t) >= 6 || throw(ArgumentError("B source requires an expression"))
        _spice_behavioral!(ctx, name, Symbol(which), node(t[2]), node(t[3]), join(t[6:end], " "),
            scope, node, element)
    elseif kind == :T
        # Ideal lossless line: Tname p1 n1 p2 n2 Z0=z TD=t | Z0=z F=f [NL=0.25]
        length(t) >= 6 || throw(ArgumentError("T syntax: Tname p1 n1 p2 n2 Z0=value TD=value (or F=freq [NL=length])"))
        options = _spice_options(t[6:end], scope; allowed=("z0", "zo", "td", "f", "nl"))
        haskey(options, "z0") && haskey(options, "zo") && throw(ArgumentError("T $name: give Z0 once"))
        z0 = get(options, "z0", get(options, "zo", NaN))
        isnan(z0) && throw(ArgumentError("T $name requires Z0"))
        td = if haskey(options, "td")
            haskey(options, "f") && throw(ArgumentError("T $name: give TD or F/NL, not both"))
            options["td"]
        elseif haskey(options, "f")
            f = options["f"]
            f > 0 || throw(ArgumentError("T $name: F must be positive"))
            get(options, "nl", 0.25) / f
        else
            throw(ArgumentError("T $name requires TD or F (with optional NL)"))
        end
        haskey(options, "nl") && !haskey(options, "f") && throw(ArgumentError("T $name: NL requires F"))
        push!(ctx.elements, NetlistElement(name, :T, node(t[2]), node(t[3]); value=z0, delay=td,
            control_positive=node(t[4]), control_negative=node(t[5])))
    else
        throw(ArgumentError("unsupported element '$(t[1])'"))
    end
    return nothing
end

"""Parse `[DC] v [AC mag [phase]] [waveform]` tokens into `(dc, ac, waveform)`."""
function _spice_source_spec(tokens, scope, timing)
    dc, ac, waveform = 0.0, zero(ComplexF64), nothing
    seen_dc = seen_ac = false
    is_keyword(t) = uppercase(t) in ("DC", "AC") || uppercase(t) in _SPICE_WAVEFORM_KEYWORDS
    i = 1
    while i <= length(tokens)
        token = tokens[i]
        upper = uppercase(token)
        if upper == "DC"
            seen_dc && throw(ArgumentError("duplicate DC value"))
            i < length(tokens) || throw(ArgumentError("DC requires a value"))
            dc = _spice_value(tokens[i+1], scope)
            seen_dc = true
            i += 2
        elseif upper == "AC"
            seen_ac && throw(ArgumentError("duplicate AC value"))
            magnitude, phase = 1.0, 0.0
            i += 1
            if i <= length(tokens) && !is_keyword(tokens[i]) && tokens[i] != "="
                magnitude = _spice_value(tokens[i], scope)
                i += 1
                if i <= length(tokens) && !is_keyword(tokens[i]) && !(i < length(tokens) && tokens[i+1] == "=")
                    phase = _spice_value(tokens[i], scope)
                    i += 1
                end
            end
            magnitude >= 0 || throw(ArgumentError("AC magnitude must be nonnegative"))
            ac = magnitude * cis(deg2rad(phase))
            seen_ac = true
        elseif upper in _SPICE_WAVEFORM_KEYWORDS
            waveform === nothing || throw(ArgumentError("duplicate waveform $upper"))
            i += 1
            args = String[]
            if i <= length(tokens) && tokens[i] == "("
                depth = 1
                i += 1
                while i <= length(tokens)
                    tokens[i] == "(" && (depth += 1)
                    tokens[i] == ")" && (depth -= 1)
                    depth == 0 && break
                    tokens[i] == "," || push!(args, tokens[i])
                    i += 1
                end
                depth == 0 || throw(ArgumentError("$upper argument list is not closed"))
                i += 1
            else
                while i <= length(tokens) && !is_keyword(tokens[i]) && !(i < length(tokens) && tokens[i+1] == "=")
                    tokens[i] == "," || push!(args, tokens[i])
                    i += 1
                end
            end
            options = Dict{String,Float64}()
            file = nothing
            while i + 2 <= length(tokens) && tokens[i+1] == "=" && !is_keyword(tokens[i])
                key = lowercase(tokens[i])
                if upper == "PWL" && key == "file"
                    file = tokens[i+2]
                else
                    upper == "PWL" && key in ("r", "td") ||
                        throw(ArgumentError("unsupported $upper option '$(tokens[i])'"))
                    options[key] = _spice_value(tokens[i+2], scope)
                end
                i += 3
            end
            if upper == "PWL" && !isempty(args) && lowercase(args[1]) == "file"
                throw(ArgumentError("PWL file syntax: PWL file=name"))
            end
            waveform = _spice_waveform(upper, args, options, file, scope, timing)
        elseif i == 1 && !is_keyword(token)
            dc = _spice_value(token, scope)
            seen_dc = true
            i += 1
        else
            i + 2 <= length(tokens) && tokens[i+1] == "=" &&
                throw(ArgumentError("unsupported source parameter '$(token)'"))
            throw(ArgumentError("unsupported source token '$token'"))
        end
    end
    !seen_dc && waveform !== nothing && (dc = waveform(0.0))
    return dc, ac, waveform
end

function _spice_waveform(kind, args, options, file, scope, timing)
    if kind == "PWL"
        pairs = if file !== nothing
            isempty(args) || throw(ArgumentError("PWL takes either pairs or file=, not both"))
            isfile(file) || throw(ArgumentError("PWL file '$file' not found"))
            text = replace(read(file, String), ',' => ' ')
            values = [spice_number(x) for x in split(text) if !isempty(x)]
            values
        else
            [_spice_value(a, scope) for a in args]
        end
        return _spice_pwl(pairs, get(options, "td", 0.0), get(options, "r", nothing))
    end
    values = [_spice_value(a, scope) for a in args]
    kind == "PULSE" && return _spice_pulse(values, timing)
    kind in ("SIN", "SINE") && return _spice_sine(values, timing)
    kind == "EXP" && return _spice_exp(values, timing)
    return _spice_sffm(values, timing)
end
