"""
    flatten_netlist(hierarchy; maxdepth=32, maxelements=100_000)

Resolve parameters and recursively expand X instances into supported primitives.
Internal nodes are `xinstance:node`; internal elements are `r:xinstance/rname`
(with the actual kind prefix). Ground is global; external pins map positionally.
Unknown definitions, cyclic hierarchy/parameters, pin mismatches and unsupported
primitive models fail explicitly. Symbol metadata never changes simulation.
"""
function flatten_netlist(hierarchy::HierarchicalNetlist; maxdepth=32, maxelements=100_000)
    depth_limit = _hb_integer(maxdepth, "maxdepth"; minimum=1)
    element_limit = _hb_integer(maxelements, "maxelements"; minimum=1)
    elements, ports = NetlistElement[], NetlistPort[]
    title = Ref("")
    # Bodies shared by many instances (catalog primitives) are parsed once.
    parsed = Dict{String,Any}()
    function expand(body, defaults, parent, overrides, pinmap, path, stack, allowed)
        cards, tokenized, bodydefaults = get!(parsed, body) do
            c = _meta_cards(body)
            t = map(c) do (line, content)
                try
                    _meta_tokens(content)
                catch error
                    error isa ArgumentError || rethrow()
                    error
                end
            end
            (c, t, Dict{Any,Any}())
        end
        resolved = get!(() -> _meta_defaults(cards, defaults), bodydefaults, defaults)
        scope = _parameter_scope(resolved, parent, overrides)
        seen, ended = Set{String}(), false
        node(label) = begin
            name = _node_name(_meta_name(label, "node"))
            name == "0" ? "0" : get(pinmap, name, isempty(path) ? name : "$path:$name")
        end
        value(token) = _scalar_value(token, name -> haskey(scope, name) ? scope[name] :
            name == "pi" ? Float64(pi) : throw(ArgumentError("undefined parameter '$name'")))
        for (index, (line, content)) in enumerate(cards)
            try
                tokens = tokenized[index]
                tokens isa Exception && throw(tokens)
                label = lowercase(first(tokens))
                ended && throw(ArgumentError("data after .end"))
                if label == ".param"
                    continue
                elseif label == ".end"
                    isempty(path) || throw(ArgumentError(".end is not allowed inside a meta-component body"))
                    length(tokens) == 1 || throw(ArgumentError(".end takes no arguments"))
                    ended = true
                    continue
                elseif label == ".title" && isempty(path)
                    length(tokens) >= 2 && isempty(title[]) ||
                        throw(ArgumentError(".title requires text and may appear only once"))
                    title[] = join(tokens[2:end], " ")
                    continue
                elseif label == ".port" && isempty(path)
                    length(tokens) in (4, 5) || throw(ArgumentError("invalid .port declaration"))
                    push!(ports, NetlistPort(tokens[2], node(tokens[3]), node(tokens[4]);
                        z0=length(tokens) == 5 ? value(tokens[5]) : 50))
                    continue
                elseif startswith(label, ".")
                    throw(ArgumentError("unsupported hierarchical directive '$label'"))
                end
                _meta_name(label, "element/instance name")
                label in seen && throw(ArgumentError("duplicate element/instance '$label'"))
                push!(seen, label)
                if startswith(label, "x")
                    header, parameters = _meta_declaration(tokens[2:end], "X instance")
                    length(header) >= 2 || throw(ArgumentError("X instance requires terminals and a model name"))
                    model = lowercase(last(header))
                    component = get(hierarchy.components.components, model, nothing)
                    component === nothing && throw(ArgumentError("unresolved meta-component '$model'; define its circuit before simulation"))
                    length(header)-1 == length(component.pins) ||
                        throw(ArgumentError("component '$model' expects $(length(component.pins)) pins, got $(length(header)-1)"))
                    model in stack && throw(ArgumentError("recursive component hierarchy: $(join(vcat(stack, [model]), " -> "))"))
                    length(stack) < depth_limit || throw(ArgumentError("component hierarchy exceeds maxdepth"))
                    connections = Dict(pin => node(actual) for (pin, actual) in zip(component.pins, header[1:end-1]))
                    instance_path = isempty(path) ? label : "$path/$label"
                    requested = get(hierarchy.reduction_overrides, instance_path, nothing)
                    requested === true && !component.reducible &&
                        throw(ArgumentError("component '$model' forbids reduction; instance cannot override eligibility"))
                    expand(component.body, component.parameters, scope, parameters, connections,
                           instance_path, vcat(stack, [model]),
                           allowed && component.reducible && requested !== false)
                else
                    kind = Symbol(uppercase(string(first(label))))
                    kind in (:R, :L, :C, :V, :I) ||
                        throw(ArgumentError("unsupported primitive '$label'; use a defined X component for composite models"))
                    length(tokens) >= 4 || throw(ArgumentError("primitive requires terminals and a value"))
                    name = isempty(path) ? label : "$(lowercase(string(kind))):$path/$label"
                    positive, negative = node(tokens[2]), node(tokens[3])
                    element = if kind in (:R, :L, :C)
                        length(tokens) == 4 || throw(ArgumentError("$kind requires exactly one value"))
                        NetlistElement(name, kind, positive, negative; value=value(tokens[4]), reducible=allowed)
                    else
                        expanded = vcat([name, positive, negative], _expanded_source(tokens[4:end], scope))
                        dc, ac, waveform = _netlist_source(expanded)
                        NetlistElement(name, kind, positive, negative; dc, ac, waveform)
                    end
                    length(elements) < element_limit || throw(ArgumentError("expanded circuit exceeds maxelements"))
                    push!(elements, element)
                end
            catch error
                error isa ArgumentError || rethrow()
                context = isempty(path) ? "top level" : path
                throw(ArgumentError("$context line $line: $(error.msg)"))
            end
        end
    end
    expand(hierarchy.body, Dict{String,String}(), Dict{String,Float64}(),
           hierarchy.parameters, Dict{String,String}(), "", String[], true)
    return Netlist(elements; ports, title=title[])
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
# parameter text round-trips exactly). Returns `nothing` when any instance
# needs the general path.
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
        spec(t) = (name = _node_name(_meta_name(t, "node")); k = findfirst(==(name), component.pins);
            name == "0" ? (0, "0") : k === nothing ? (0, name) : (k, name))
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

function _flatten_meta_fast(meta)
    templates = Dict{Tuple{String,String},Union{Nothing,Tuple{_MetaTemplate,Vector{ModelPort},Vector{Union{Nothing,Tuple{Int,Int}}}}}}()
    elements = NetlistElement[]
    sizehint!(elements, length(meta))
    pinnode = String[]
    for m in meta
        c = m.implementation
        entry = get!(templates, (c.name, c.body)) do
            t = _meta_primitive_template(c)
            t === nothing ? nothing :
                (t, m.definition.ports, Vector{Union{Nothing,Tuple{Int,Int}}}(_meta_port_pins(c, m.definition.ports)))
        end
        entry === nothing && return nothing
        _flatten_meta_one!(elements, pinnode, m, c, entry...) || return nothing
    end
    return elements
end

function _flatten_meta_one!(elements, pinnode::Vector{String}, m::ModelInstance, c::MetaComponent,
                            template::_MetaTemplate, ports::Vector{ModelPort},
                            pins::Vector{Union{Nothing,Tuple{Int,Int}}})
    m.definition.ports == ports || return false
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
