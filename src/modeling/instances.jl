export ModelInstance, instantiate_model

"""Owned validated parameter/port/realization snapshot with an explicit energy reservoir.
N-terminal `TerminalDevice` instances have no oriented `ports`; `terminals` lists
the bound circuit nodes in the device's declared terminal order (`"0"` = ground)."""
struct ModelInstance
    name::String
    definition::ModelDefinition
    parameters::Dict{String,Float64}
    ports::Vector{ModelPort}
    implementation::Union{MetaComponent,RealMultiport,AbstractConstitutiveModel}
    reservoir::Union{Nothing,String}
    reduce::Union{Nothing,Bool}
    terminals::Vector{String}
end
ModelInstance(name, definition, parameters, ports, implementation, reservoir) =
    ModelInstance(name, definition, parameters, ports, implementation, reservoir, nothing, String[])
ModelInstance(name, definition, parameters, ports, implementation, reservoir, reduce) =
    ModelInstance(name, definition, parameters, ports, implementation, reservoir, reduce, String[])

"""
    instantiate_model(registry, id, "xname"; version=1, parameters=Dict(),
                      ports=Dict("port" => ("positive", "negative")), reservoir=nothing,
                      reduction=nothing)
    instantiate_model(registry, id, "xname"; parameters=Dict(), terminals=["n1", "n2", ...])

N-terminal device definitions (e.g. `spice.nmos`) are bound with `terminals`,
ordered as the definition declares (`definition.terminals`; `"0"`/`"gnd"` is
ground). Optional trailing terminals (beyond `definition.required_terminals`,
e.g. the BJT substrate) default to ground. Two-terminal catalog models keep the
oriented `ports` binding.

Numeric parameter overrides use declared SI units; `SIValue` additionally checks
unit tags. Scalar expression strings reuse the meta parser. External/unverified
energy models require a named reservoir; no supply efficiency or noise is inferred.
`reduction=false` (also spelled `reduce=false`) retains this instance's
coordinates, including in trained kinetic sections; `reduction=true` cannot
override definition/implementation ineligibility. Full TD ignores this policy.
"""
function instantiate_model(registry::ModelRegistry, id, name; version=1, parameters=Dict(),
                           ports=nothing, terminals=nothing, reservoir=nothing,
                           reduce::Union{Nothing,Bool}=nothing,
                           reduction::Union{Nothing,Bool}=nothing)
    reduce = _reduction_override(reduce,reduction)
    v = _hb_integer(version, "model version"; minimum=1)
    definition = get(registry.definitions, (String(id), v), nothing)
    definition === nothing && throw(ArgumentError("unknown model ID/version $(id)/$version"))
    reduce === true && !definition.reducible &&
        throw(ArgumentError("definition $(definition.id) forbids reduction; instance cannot override eligibility"))
    # Flattened SPICE device names may contain hierarchy separators (`x_x1:d1`);
    # only meta/port models need hierarchy-safe names.
    label = isempty(definition.terminals) ? _meta_name(name, "model instance") : _device_instance_name(name)
    startswith(label, "x") || throw(ArgumentError("model instance names must start with X, like meta instances"))
    parameters isa AbstractDict || throw(ArgumentError("parameters must be a mapping"))
    overrides = Dict{String,Any}()
    for (key, value) in parameters
        parameter_name = lowercase(string(key))
        haskey(overrides, parameter_name) && throw(ArgumentError("duplicate parameter $parameter_name"))
        spec = findfirst(p -> p.name == parameter_name, definition.parameters)
        spec === nothing && throw(ArgumentError("unknown parameter $parameter_name"))
        if value isa SIValue
            value.unit == definition.parameters[spec].unit || throw(ArgumentError("wrong SI unit for $parameter_name"))
            value = value.value
        end
        overrides[parameter_name] = value
    end
    values = _parameter_scope(_meta_parameters(Dict(p.name => p.default for p in definition.parameters)),
        Dict{String,Float64}(), _meta_parameters(overrides))
    for spec in definition.parameters
        value = values[spec.name]
        (spec.strict_lower ? value > spec.lower : value >= spec.lower) &&
            (spec.strict_upper ? value < spec.upper : value <= spec.upper) ||
            throw(ArgumentError("parameter $(spec.name) is outside its SI bounds"))
    end
    if !isempty(definition.terminals)
        ports === nothing || throw(ArgumentError("$(definition.id) is an N-terminal device; bind it with terminals=[...]"))
        return _instantiate_terminal(definition, label, values, terminals, reservoir, reduce)
    end
    terminals === nothing || throw(ArgumentError("$(definition.id) binds oriented ports, not terminals"))
    ports === nothing && throw(ArgumentError("bind every named oriented model port"))
    bindings = _transient_overrides(ports, [p.name for p in definition.ports], "port")
    Set(keys(bindings)) == Set(p.name for p in definition.ports) ||
        throw(ArgumentError("bind every named oriented model port"))
    pairs = ModelPort[]
    for spec in definition.ports
        nodes = bindings[spec.name]
        nodes isa Tuple || nodes isa AbstractVector || throw(ArgumentError("port bindings are (positive, negative) pairs"))
        length(nodes) == 2 || throw(ArgumentError("port bindings need two oriented terminals"))
        ref = spec.reference isa String ? values[spec.reference] : spec.reference
        push!(pairs, ModelPort(spec.name, string(nodes[1]), string(nodes[2]); reference=ref))
    end
    implementation = definition.factory(values)
    if implementation isa RealMultiport
        (implementation.energy == definition.energy ||
            (definition.energy == :passive && implementation.energy == :lossless)) ||
            throw(ArgumentError("realization changes its declared energy contract"))
        all(p -> p.reference isa Float64, pairs) || throw(ArgumentError("RF ports require fixed positive real references"))
        [p.reference for p in pairs] == implementation.references ||
            throw(ArgumentError("bound references disagree with realization"))
        any(cap -> cap in (:ac, :linear_hb), definition.capabilities) && !implementation.stable &&
            throw(ArgumentError("stationary capabilities require a certified stable realization"))
        implementation = _copy_multiport(implementation)
    elseif implementation isa MetaComponent
        reduce === true && !implementation.reducible &&
            throw(ArgumentError("implementation $(implementation.name) forbids reduction"))
        _validate_lumped_model(implementation, registry.components, values)
        implementation = MetaComponent(implementation.name, implementation.pins, implementation.body;
            parameters=implementation.parameters, symbol=implementation.symbol,
            reducible=definition.reducible && implementation.reducible)
    elseif implementation isa BranchConstitutive
        (implementation.energy == definition.energy ||
            (definition.energy == :passive && implementation.energy == :lossless)) ||
            throw(ArgumentError("constitutive energy metadata disagrees"))
        length(pairs) == 1 || throw(ArgumentError("constitutive IR supports one branch port"))
        implementation = _copy_constitutive(implementation)
    else
        throw(ArgumentError("invalid trusted realization"))
    end
    definition.energy in (:external, :unverified) && reservoir === nothing &&
        throw(ArgumentError("this model requires an explicit external reservoir binding"))
    reservoir === nothing || (reservoir isa AbstractString && !isempty(strip(reservoir))) ||
        throw(ArgumentError("reservoir must be a nonempty identifier"))
    snapshot = _model_definition_snapshot(definition)
    return ModelInstance(label, snapshot, copy(values), pairs, implementation,
        reservoir === nothing ? nothing : String(reservoir), reduce)
end

_model_definition_snapshot(definition) = ModelDefinition(definition.id, definition.version,
    definition.factory; description=definition.description, parameters=definition.parameters,
    ports=definition.ports, capabilities=definition.capabilities, validity=definition.validity,
    energy=definition.energy, noise=definition.noise, reducible=definition.reducible,
    terminals=definition.terminals,
    required_terminals=isempty(definition.terminals) ? nothing : definition.required_terminals)

function _device_instance_name(name)
    label = _netlist_name(name, "device instance")
    occursin(r"[{}()=;,]", label) &&
        throw(ArgumentError("device instance names cannot contain expression characters"))
    return label
end

function _check_reservoir(definition, reservoir)
    definition.energy in (:external, :unverified) && reservoir === nothing &&
        throw(ArgumentError("this model requires an explicit external reservoir binding"))
    reservoir === nothing || (reservoir isa AbstractString && !isempty(strip(reservoir))) ||
        throw(ArgumentError("reservoir must be a nonempty identifier"))
    return reservoir === nothing ? nothing : String(reservoir)
end

function _instantiate_terminal(definition, label, values, terminals, reservoir, reduce)
    terminals === nothing && throw(ArgumentError("bind the device terminals of $(definition.id) with terminals=[...]"))
    terminals isa Union{AbstractVector,Tuple} ||
        throw(ArgumentError("terminals must be an ordered list of node names"))
    count = length(terminals)
    definition.required_terminals <= count <= length(definition.terminals) ||
        throw(ArgumentError("$(definition.id) needs $(definition.required_terminals)" *
            (definition.required_terminals == length(definition.terminals) ? "" :
                "-$(length(definition.terminals))") *
            " terminals ordered as ($(join(definition.terminals, ", ")))"))
    nodes = String[_node_name(_netlist_name(t, "device terminal binding")) for t in terminals]
    append!(nodes, fill("0", length(definition.terminals)-count))
    reduce === true && throw(ArgumentError("N-terminal device instances cannot be reduced"))
    implementation = definition.factory(values)
    implementation isa TerminalDevice ||
        throw(ArgumentError("factory of $(definition.id) must return a TerminalDevice"))
    length(implementation.terminals) == length(definition.terminals) ||
        throw(ArgumentError("realization terminal count disagrees with $(definition.id)"))
    implementation.energy == definition.energy ||
        throw(ArgumentError("device energy metadata disagrees with $(definition.id)"))
    res = _check_reservoir(definition, reservoir)
    return ModelInstance(label, _model_definition_snapshot(definition), copy(values), ModelPort[],
        implementation, res, reduce, nodes)
end
