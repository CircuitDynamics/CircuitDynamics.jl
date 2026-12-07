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
    function expand(body, defaults, parent, overrides, pinmap, path, stack, allowed)
        cards = _meta_cards(body)
        scope = _parameter_scope(_meta_defaults(cards, defaults), parent, overrides)
        seen, ended = Set{String}(), false
        node(label) = begin
            name = _node_name(_meta_name(label, "node"))
            name == "0" ? "0" : get(pinmap, name, isempty(path) ? name : "$path:$name")
        end
        value(token) = _scalar_value(token, name -> haskey(scope, name) ? scope[name] :
            name == "pi" ? Float64(pi) : throw(ArgumentError("undefined parameter '$name'")))
        for (line, content) in cards
            try
                tokens = _meta_tokens(content)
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
