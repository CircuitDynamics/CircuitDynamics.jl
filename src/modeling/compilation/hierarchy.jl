"""
    flatten_netlist(hierarchy; maxdepth=32, maxelements=100_000)

Resolve parameters and recursively expand X instances into supported primitives.
Internal nodes are `xinstance:node`; internal elements are `r:xinstance/rname`
(with the actual kind prefix). Ground is global; external pins map positionally.
Unknown definitions, cyclic hierarchy/parameters, pin mismatches and unsupported
primitive models fail explicitly. Symbol metadata never changes simulation.

Meta components and `.subckt` share one elaboration path: the hierarchical
language (R/L/C/V/I elements, X instances of library components, `.param`,
top-level `.port`/`.title`/`.end`, arithmetic `+ - * / ^` parameter
expressions) is checked here and then elaborated by the SPICE subcircuit
elaborator (`spice_circuit`), which also expands SPICE decks.
"""
function flatten_netlist(hierarchy::HierarchicalNetlist; maxdepth=32, maxelements=100_000)
    depth_limit = _hb_integer(maxdepth, "maxdepth"; minimum=1)
    element_limit = _hb_integer(maxelements, "maxelements"; minimum=1)
    deck, title, declared, paths = _meta_spice_deck(hierarchy)
    for name in keys(hierarchy.parameters)
        name in declared || throw(ArgumentError("parameter override names must be declared by the circuit/component"))
    end
    circuit = _meta_located() do
        spice_circuit(deck; parameters=hierarchy.parameters, maxdepth=depth_limit, maxelements=element_limit)
    end
    circuit.netlist === nothing && throw(ArgumentError("hierarchical netlist has no elements"))
    for (path, requested) in hierarchy.reduction_overrides
        model = _meta_instance_model(paths, path)
        component = model === nothing ? nothing : hierarchy.components.components[model]
        requested === true && component !== nothing && !component.reducible &&
            throw(ArgumentError("component '$(component.name)' forbids reduction; instance cannot override eligibility"))
    end
    elements = [_meta_reduction_flag(e, hierarchy, paths) for e in circuit.netlist.elements]
    ports = [NetlistPort(p.name, _node_name(lowercase(p.positive)), _node_name(lowercase(p.negative)); z0=p.z0)
        for p in circuit.netlist.ports]
    return Netlist(elements; ports, title)
end

# SPICE locations `file:line: msg` read as the hierarchical `context line N: msg`.
function _meta_located(f)
    try
        return f()
    catch error
        error isa ArgumentError || rethrow()
        m = match(r"^(top level|component [^:]+):(\d+): (.*)$"s, error.msg)
        m === nothing && rethrow()
        throw(ArgumentError("$(m.captures[1]) line $(m.captures[2]): $(m.captures[3])"))
    end
end

const _META_EXPRESSION_OPERATORS = ("+", "-", "*", "/", "^", "neg")

# Hierarchical parameter expressions are arithmetic only (no functions,
# comparisons, ternaries or probes; those need the SPICE frontend).
function _meta_check_expression(text)
    tree = _spice_parse_expression(_spice_unwrap(text))
    check(e) = if e isa _SCall
        e.name in _META_EXPRESSION_OPERATORS || throw(ArgumentError(
            "hierarchical parameter expressions support + - * / ^ and parentheses only; " *
            "'$(e.name)' needs the SPICE frontend (parse_spice)"))
        foreach(check, e.args)
    elseif !(e isa _SNum || e isa _SVar)
        throw(ArgumentError("unsupported hierarchical parameter expression '$text'"))
    end
    check(tree)
    return nothing
end

_meta_identifier(token) = occursin(r"^[A-Za-z_][A-Za-z0-9_]*$", token)

# A value token in SPICE form: bare parameter names become `{name}`.
function _meta_value(token)
    _meta_check_expression(token)
    return _meta_identifier(token) ? "{$token}" : token
end

function _meta_source_tokens(tokens)
    out = String[]
    for token in tokens
        upper = uppercase(token)
        if upper in ("DC", "AC", "PULSE")
            push!(out, token)
        elseif startswith(upper, "PULSE")
            m = match(r"(?i)^PULSE\((.*)\)$", token)
            m === nothing && throw(ArgumentError("invalid PULSE expression"))
            arguments = _meta_tokens(replace(m.captures[1], ',' => ' '))
            length(arguments) == 7 || throw(ArgumentError("PULSE requires seven arguments"))
            push!(out, "PULSE(" * join(_meta_value.(arguments), " ") * ")")
        elseif startswith(token, "(")
            m = match(r"^\((.*)\)$", token)
            m === nothing && throw(ArgumentError("invalid PULSE expression"))
            arguments = _meta_tokens(replace(m.captures[1], ',' => ' '))
            length(arguments) == 7 || throw(ArgumentError("PULSE requires seven arguments"))
            push!(out, "(" * join(_meta_value.(arguments), " ") * ")")
        else
            push!(out, _meta_value(token))
        end
    end
    return out
end

function _meta_assignment_tokens(assignments)
    return ["$k={$(v)}" for (k, v) in sort!(collect(assignments); by=first)]
end

# One hierarchical card (meta tokens) checked and rewritten as SPICE text.
function _meta_spice_card(tokens, top::Bool, library, title)
    label = lowercase(first(tokens))
    if label == ".param"
        assignments = _meta_assignments(tokens[2:end])
        isempty(assignments) && throw(ArgumentError(".param requires at least one assignment"))
        foreach(_meta_check_expression, values(assignments))
        return join([".param"; _meta_assignment_tokens(assignments)], " ")
    elseif top && label == ".end"
        length(tokens) == 1 || throw(ArgumentError(".end takes no arguments"))
        return nothing
    elseif top && label == ".title"
        length(tokens) >= 2 && isempty(title[]) ||
            throw(ArgumentError(".title requires text and may appear only once"))
        title[] = join(tokens[2:end], " ")
        return nothing
    elseif top && label == ".port"
        length(tokens) in (4, 5) || throw(ArgumentError("invalid .port declaration"))
        _meta_name(tokens[2], "port name"); _meta_name(tokens[3], "node"); _meta_name(tokens[4], "node")
        return join([tokens[1:4]; length(tokens) == 5 ? [_meta_value(tokens[5])] : String[]], " ")
    elseif label == ".end"
        throw(ArgumentError(".end is not allowed inside a meta-component body"))
    elseif startswith(label, ".")
        throw(ArgumentError("unsupported hierarchical directive '$label'"))
    end
    _meta_name(label, "element/instance name")
    if startswith(label, "x")
        header, parameters = _meta_declaration(tokens[2:end], "X instance")
        length(header) >= 2 || throw(ArgumentError("X instance requires terminals and a model name"))
        model = lowercase(last(header))
        haskey(library.components, model) ||
            throw(ArgumentError("unresolved meta-component '$model'; define its circuit before simulation"))
        foreach(n -> _meta_name(n, "node"), header[1:end-1])
        foreach(_meta_check_expression, values(parameters))
        return join([tokens[1]; header; _meta_assignment_tokens(parameters)], " ")
    end
    kind = Symbol(uppercase(string(first(label))))
    kind in (:R, :L, :C, :V, :I) ||
        throw(ArgumentError("unsupported primitive '$label'; use a defined X component for composite models"))
    length(tokens) >= 4 || throw(ArgumentError("primitive requires terminals and a value"))
    _meta_name(tokens[2], "node"); _meta_name(tokens[3], "node")
    if kind in (:R, :L, :C)
        length(tokens) == 4 || throw(ArgumentError("$kind requires exactly one value"))
        return join([tokens[1:3]; _meta_value(tokens[4])], " ")
    end
    return join([tokens[1:3]; _meta_source_tokens(tokens[4:end])], " ")
end

"""
The hierarchical netlist as a `SpiceDeck` (validated hierarchical language,
locations `top level`/`component <name>` with the source line numbers), its
title, the declared top-level parameters and the instance path → component
map of every reachable X instance.
"""
function _meta_spice_deck(h::HierarchicalNetlist)
    library = h.components
    title = Ref("")
    cards = SpiceCard[]
    declared = Set{String}()
    reachable, pending = Set{String}(), String[]
    children = Dict{String,Dict{String,String}}()   # body → X label → model
    addcard(text, file, line) = append!(cards, [SpiceCard(_spice_card_tokens(text), file, line)])
    function body!(text, file, top, key)
        instances = get!(children, key, Dict{String,String}())
        for (line, content) in _meta_cards(text)
            try
                tokens = _meta_tokens(content)
                lowercase(first(tokens)) == ".param" && top &&
                    union!(declared, keys(_meta_assignments(tokens[2:end])))
                card = _meta_spice_card(tokens, top, library, title)
                card === nothing || addcard(card, file, line)
                if startswith(lowercase(first(tokens)), "x")
                    model = lowercase(last(first(_meta_declaration(tokens[2:end], "X instance"))))
                    instances[lowercase(first(tokens))] = model
                    model in reachable || (push!(reachable, model); push!(pending, model))
                end
            catch error
                error isa ArgumentError || rethrow()
                throw(ArgumentError("$file line $line: $(error.msg)"))
            end
        end
    end
    body!(h.body, "top level", true, "")
    while !isempty(pending)
        name = pop!(pending)
        component = library.components[name]
        file = "component $name"
        defaults = _meta_assignment_tokens(component.parameters)
        addcard(join([".subckt"; component.name; component.pins;
            isempty(defaults) ? String[] : ["params:"; defaults]], " "), file, 0)
        foreach(_meta_check_expression, values(component.parameters))
        body!(component.body, file, false, name)
        addcard(".ends $(component.name)", file, 0)
    end
    deck = _meta_located(() -> _spice_structure("", "hierarchical netlist", cards))
    return deck, title[], declared, children
end

# Instance path → component name of the X instances enclosing `path` (from the
# per-body X lists; elaboration has already rejected cycles and depth).
function _meta_instance_model(children, path)
    key = ""
    for segment in split(path, '/')
        key = get(get(children, key, Dict{String,String}()), segment, nothing)
        key === nothing && return nothing
    end
    return key
end

# Passive primitives inside components are reducible only if every enclosing
# component allows it and no instance on the path is retained
# (`reduction=false`); `reduction=true` cannot override a component.
function _meta_reduction_flag(e::NetlistElement, h, paths)
    e.kind in (:R, :L, :C) || return e
    m = match(r"^[a-z]:(.*)/[^/]+$", e.name)
    m === nothing && return e
    segments = split(m.captures[1], '/')
    allowed = true
    for k in eachindex(segments)
        path = join(segments[1:k], "/")
        component = h.components.components[_meta_instance_model(paths, path)]
        requested = get(h.reduction_overrides, path, nothing)
        requested === true && !component.reducible &&
            throw(ArgumentError("component '$(component.name)' forbids reduction; instance cannot override eligibility"))
        allowed &= component.reducible && requested !== false
    end
    allowed == e.reducible && return e
    return NetlistElement(e.name, e.kind, e.positive, e.negative; value=e.value, reducible=allowed)
end

flatten_netlist(netlist::Netlist; kwargs...) =
    isempty(kwargs) ? Netlist(netlist.elements; ports=netlist.ports, title=netlist.title) :
    throw(ArgumentError("flattening limits apply only to hierarchical netlists"))
compile_netlist(hierarchy::HierarchicalNetlist) = compile_netlist(flatten_netlist(hierarchy))

# Fast lowering of catalog-style meta instances (bodies made only of R/L/C
# cards whose values are numbers or a single declared parameter `{name}`): the
# body is parsed once per component and each instance is lowered directly to
# its primitive elements, with exactly the names, nodes, values and reduction
# flags that `flatten_netlist(HierarchicalNetlist(...))` produces (`%.17g`
# parameter text round-trips exactly). When any instance needs the general
# path, the compiler flattens all meta instances through it instead.
struct _MetaTemplate
    kinds::Vector{Symbol}
    suffixes::Vector{String}               # "/<card label>"
    prefixes::Vector{String}               # "<kind>:"
    nodes::Vector{NTuple{2,Tuple{Int,String}}}  # (pin index or 0, internal name / "0")
    values::Vector{Union{Float64,String}}
end

function _meta_primitive_template(component::MetaComponent)
    kinds, suffixes, prefixes = Symbol[], String[], String[]
    nodes, values = NTuple{2,Tuple{Int,String}}[], Union{Float64,String}[]
    labels = String[]
    for (_, content) in _meta_cards(component.body)
        tokens = _meta_tokens(content)
        label = lowercase(first(tokens))
        kind = Symbol(uppercase(string(first(label))))
        kind in (:R, :L, :C) && length(tokens) == 4 && !(label in labels) || return nothing
        push!(labels, label)
        token = strip(tokens[4])
        value = if startswith(token, "{") && endswith(token, "}")
            name = lowercase(strip(token[2:end-1]))
            haskey(component.parameters, name) || return nothing
            name
        else
            x = tryparse(Float64, token)
            x === nothing && return nothing
            x
        end
        spec(t) = (node = _node_name(_meta_name(t, "node")); k = findfirst(==(node), component.pins);
            node == "0" ? (0, "0") : k === nothing ? (0, node) : (k, node))
        push!(kinds, kind); push!(suffixes, "/" * label); push!(prefixes, lowercase(string(kind)) * ":")
        push!(nodes, (spec(tokens[2]), spec(tokens[3]))); push!(values, value)
    end
    return isempty(kinds) ? nothing : _MetaTemplate(kinds, suffixes, prefixes, nodes, values)
end

# Pin index of each port terminal (positive, negative) of a definition.
function _meta_port_pins(component::MetaComponent, ports)
    map(ports) do port
        p, n = findfirst(==(port.positive), component.pins), findfirst(==(port.negative), component.pins)
        p === nothing || n === nothing ? nothing : (p, n)
    end
end

const _MetaFastEntry = Tuple{_MetaTemplate,Vector{ModelPort},Vector{Union{Nothing,Tuple{Int,Int}}}}

# Lowers meta instances one at a time (`_flatten_meta_fast!`), caching the
# template of the last component; the compiler calls it while copying each
# instance.
mutable struct _MetaFlattener
    templates::Dict{Tuple{String,String},Union{Nothing,_MetaFastEntry}}
    pinnode::Vector{String}
    component::Union{Nothing,MetaComponent}
    entry::Union{Nothing,_MetaFastEntry}
end
_MetaFlattener() = _MetaFlattener(Dict{Tuple{String,String},Union{Nothing,_MetaFastEntry}}(), String[],
    nothing, nothing)

# Appends the primitive elements of meta instance `m` to `elements`; false (and
# nothing appended) when the instance needs the general path.
function _flatten_meta_fast!(elements, f::_MetaFlattener, m::ModelInstance)
    c = m.implementation::MetaComponent
    last = f.component
    entry = if last !== nothing && c === last
        f.entry
    else
        key = (c.name, c.body)
        cached = get(f.templates, key, missing)
        if cached === missing
            t = _meta_primitive_template(c)
            cached = t === nothing ? nothing :
                (t, m.definition.ports, Vector{Union{Nothing,Tuple{Int,Int}}}(_meta_port_pins(c, m.definition.ports)))
            f.templates[key] = cached
        end
        f.component, f.entry = c, cached
        cached
    end
    entry === nothing && return false
    start = length(elements)
    _flatten_meta_one!(elements, f.pinnode, m, c, entry...) && return true
    resize!(elements, start)
    return false
end

function _flatten_meta_one!(elements, pinnode::Vector{String}, m::ModelInstance, c::MetaComponent,
                            template::_MetaTemplate, ports::Vector{ModelPort},
                            pins::Vector{Union{Nothing,Tuple{Int,Int}}})
    m.definition.ports === ports || m.definition.ports == ports || return false
    length(m.parameters) >= length(c.parameters) || return false
    resize!(pinnode, length(c.pins)); fill!(pinnode, "")
    for k in eachindex(m.ports)
        pp = pins[k]
        pp === nothing && return false
        actual = m.ports[k]
        for (pin, node) in ((pp[1], actual.positive), (pp[2], actual.negative))
            isempty(pinnode[pin]) || pinnode[pin] == node || return false
            pinnode[pin] = node
        end
    end
    any(isempty, pinnode) && return false
    path = m.name
    reduce = m.definition.reducible && c.reducible ? m.reduce : false
    allowed = c.reducible && reduce !== false
    for j in eachindex(template.kinds)
        value = template.values[j]
        v = value isa Float64 ? value : get(m.parameters, value, NaN)
        isnan(v) && return false
        a, b = template.nodes[j]
        na = a[1] > 0 ? pinnode[a[1]] : a[2] == "0" ? "0" : path * ":" * a[2]
        nb = b[1] > 0 ? pinnode[b[1]] : b[2] == "0" ? "0" : path * ":" * b[2]
        push!(elements, NetlistElement(Val(:lumped), template.prefixes[j] * path * template.suffixes[j],
            template.kinds[j], na, nb, v, allowed))
    end
    return true
end
