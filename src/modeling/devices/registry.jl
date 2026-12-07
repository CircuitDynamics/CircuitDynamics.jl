export register_device!, device_instance, device_currents, behavioral_instance

function _check_terminal_definition(definition::ModelDefinition)
    isempty(definition.terminals) &&
        throw(ArgumentError("N-terminal device definitions must declare terminals"))
    defaults = Dict(p.name => p.default for p in definition.parameters)
    implementation = definition.factory(defaults)
    implementation isa TerminalDevice ||
        throw(ArgumentError("device factories must return a TerminalDevice"))
    length(implementation.terminals) == length(definition.terminals) ||
        throw(DimensionMismatch("definition terminals disagree with the device realization"))
    implementation.energy == definition.energy ||
        throw(ArgumentError("device energy metadata disagrees with the definition"))
    definition.reducible && throw(ArgumentError("N-terminal devices are never reducible"))
    :linear_hb in definition.capabilities && throw(ArgumentError("nonlinear devices cannot promise linear_hb"))
    return implementation
end

"""Register a validated N-terminal device definition (factory returns a `TerminalDevice`)."""
function _register_terminal_definition!(registry::ModelRegistry, definition::ModelDefinition)
    key = (definition.id, definition.version)
    haskey(registry.definitions, key) && throw(ArgumentError("duplicate model ID/version $key"))
    _check_terminal_definition(definition)
    registry.definitions[key] = _model_definition_snapshot(definition)
    return registry
end

"""
    register_device!(registry, template::DeviceTemplate; id, version=1,
                     capabilities=[:dc, :ac, :td, :hb], description, validity,
                     energy=template.energy, units=Dict(), bounds=Dict(),
                     required_terminals=nothing)
    register_device!(registry, factory::Function; id, terminals, parameters,
                     version=1, capabilities, description, validity, energy,
                     required_terminals=nothing)

Create and register a `ModelDefinition` for an N-terminal device, so it can be
instantiated by id (`instantiate_model(registry, id, "xname"; terminals=[...],
parameters=...)`). For a `@device` template the numeric keyword parameters
become catalog parameters named in lowercase, with unit `units[name]`
(default `:one`) and `(lower, upper)` bounds from `bounds[name]` (default
unbounded). A plain `factory(parameters::Dict{String,Float64}) -> TerminalDevice`
needs explicit `parameters::Vector{ModelParameter}` and `terminals`.
Noise is `:unsupported`; energy defaults to the device's declaration.
"""
function register_device!(registry::ModelRegistry, template::DeviceTemplate; id, version=1,
                          capabilities=[:dc, :ac, :td, :hb],
                          description="User N-terminal device $(template.name)",
                          validity="User-supplied device equations; smooth within the authored domain",
                          energy::Symbol=template.energy, units=Dict(), bounds=Dict(),
                          required_terminals=nothing)
    energy == template.energy ||
        throw(ArgumentError("registered energy metadata must match the device declaration"))
    params = ModelParameter[]
    names = Dict{String,Symbol}()
    for (key, value) in pairs(template.defaults)
        value isa Real && !(value isa Bool) ||
            throw(ArgumentError("register_device! needs numeric defaults; parameter $key has none"))
        name = lowercase(string(key))
        haskey(names, name) && throw(ArgumentError("parameters $key and $(names[name]) collide in lowercase"))
        names[name] = key
        unit = Symbol(get(units, name, get(units, string(key), get(units, key, :one))))
        lo, hi = get(bounds, name, get(bounds, string(key), get(bounds, key, (-Inf, Inf))))
        push!(params, ModelParameter(name, unit, value; lower=lo, upper=hi))
    end
    factory = p -> template(; (names[k] => v for (k, v) in p)...)
    definition = ModelDefinition(id, version, factory; description, parameters=params,
        capabilities, validity, energy, terminals=template.terminals, required_terminals)
    return _register_terminal_definition!(registry, definition)
end

function register_device!(registry::ModelRegistry, factory::Function; id, terminals,
                          parameters=ModelParameter[], version=1, capabilities=[:dc, :ac, :td, :hb],
                          description="User N-terminal device", energy::Symbol=:unverified,
                          validity="User-supplied device equations; smooth within the authored domain",
                          required_terminals=nothing)
    definition = ModelDefinition(id, version, factory; description, parameters,
        capabilities, validity, energy, terminals, required_terminals)
    return _register_terminal_definition!(registry, definition)
end

"""
    device_instance(device::TerminalDevice, "xname"; terminals=default bindings,
                    reservoir=nothing, capabilities=[:dc, :ac, :td, :hb])

Wrap one concrete `TerminalDevice` (e.g. from `behavioral_device`) as a
`ModelInstance` for a `ModelAssembly`, without a registry. Terminals bind in the
device's declared order (by default its own terminal names, which for behavioral
devices are the circuit nodes; a behavioral `time` terminal binds the reserved
exact-time node `#time` and such devices default to `[:dc, :ac, :td]`).
Bindings may also be the reserved `#time` (exact simulation time) and
`#i:<element>` (read-only branch current of a V/L/E/H element). Active
(`:external`) and `:unverified` devices need an explicit `reservoir` name, as in
`instantiate_model`.
"""
function device_instance(device::TerminalDevice, name; terminals=_device_default_bindings(device),
                         reservoir=nothing, capabilities=_device_default_capabilities(device))
    label = _device_instance_name(name)
    startswith(label, "x") || throw(ArgumentError("model instance names must start with X, like meta instances"))
    base = replace(lowercase(device.name), r"[^a-z0-9_.]" => "_")
    id = occursin(r"^[a-z]", base) ? "device.$base" : "device.d$base"
    definition = ModelDefinition(id, 1, _ -> device; description="Concrete device $(device.name)",
        capabilities, validity="Concrete device realization supplied by the caller",
        energy=device.energy, terminals=collect(device.terminals))
    _check_terminal_definition(definition)
    return _instantiate_terminal(definition, label, Dict{String,Float64}(), terminals, reservoir, nothing)
end

"""
    device_currents(circuit, name, state[, derivative]) -> Vector{Float64}

Terminal currents of N-terminal device instance `name` (flowing from each
terminal node into the device, in declared terminal order) at a full MNA
`state`; with the state `derivative` the displacement currents `dq/dt` are
included (otherwise the static currents only, i.e. the DC value). Results from
`solve_dc` (`.state`) and `solve_transient` (`.state[:, k]`, `.derivative[:, k]`)
can be passed directly.
"""
function device_currents(c::CompiledNonlinearCircuit, name, x::AbstractVector,
                         xdot::Union{Nothing,AbstractVector}=nothing)
    key = lowercase(string(name))
    k = findfirst(b -> b.instance.name == key, c.devices)
    k === nothing && throw(ArgumentError("unknown N-terminal device instance $name"))
    b = c.devices[k]
    m = b.instance.implementation
    _validate_nonlinear_vector(x, length(c.unknown_names), "MNA state")
    y = [j == 0 ? 0.0 : Float64(x[j]) for j in b.cols]
    v = device_values(m, y)
    current = copy(v.f)
    if xdot !== nothing
        _validate_nonlinear_vector(xdot, length(c.unknown_names), "MNA derivative")
        ydot = [j == 0 ? 0.0 : Float64(xdot[j]) for j in b.cols]
        current .+= v.dq*ydot
    end
    return current[1:length(m.terminals)]
end

"""
    behavioral_instance(registry, name, kind, expression, terminals; parameters=Dict(),
                        reservoir=name) -> ModelInstance

SPICE `B` element adapter: compile `expression` with `behavioral_device(kind, ...)`
(`kind` `:V`/`:I`, also `"V"`, `"I"`, `"BV"`, `"BI"`) for the output pair
`terminals[1:2]` and return an instance named `"x_" * name` (like the SPICE
reader's other devices; names already starting with `x_` are kept). `terminals` lists the output pair followed by the nodes
referenced in `V(...)` in any order; every referenced node must be listed (the
device binds its terminals by node name). `I(Vname)` and `time` use reserved
bindings (`#i:vname`, `#time`) that need not be listed. Behavioral sources are active, so the
energy reservoir defaults to the instance name. `registry` is not consulted
(behavioral sources need no catalog entry).
"""
function behavioral_instance(registry, name, kind, expression::AbstractString, terminals;
                             parameters=Dict(), reservoir=nothing)
    k = uppercase(string(kind))
    k in ("V", "I", "BV", "BI") || throw(ArgumentError("behavioral source kind must be V or I, got $kind"))
    text = String(expression)
    m = match(r"^\s*([VvIi])\s*=(.*)$"s, text)
    if m !== nothing
        uppercase(m.captures[1]) == string(last(k)) ||
            throw(ArgumentError("behavioral expression '$text' disagrees with kind $kind"))
        text = m.captures[2]
    end
    nodes = [_node_name(_netlist_name(t, "behavioral terminal")) for t in terminals]
    length(nodes) >= 2 || throw(ArgumentError("behavioral sources need an output terminal pair"))
    device = behavioral_device(Symbol(last(k)), text; terminals=(nodes[1], nodes[2]),
        parameters=Dict{String,Any}(lowercase(string(p)) => v for (p, v) in parameters), current_control=true)
    for node in device_terminals(device)
        node == "time" || startswith(node, "#") || node in nodes ||
            throw(ArgumentError("behavioral source $name references node $node that is not among its terminals"))
    end
    label = lowercase(string(name))
    startswith(label, "x_") || (label = "x_" * label)
    return device_instance(device, label; reservoir=reservoir === nothing ? label : reservoir)
end

"""
    _spice_behavioral_instance(registry, d) -> ModelInstance

Hook for the SPICE netlist reader: `d` provides `name`, `kind`,
`expression`, `terminals` and optionally `parameters`; see `behavioral_instance`.
"""
_spice_behavioral_instance(registry, d) = behavioral_instance(registry, d.name, d.kind,
    d.expression, d.terminals; parameters=hasproperty(d, :parameters) && d.parameters !== nothing ?
        d.parameters : Dict())

"""SPICE device ids whose junctions carry a `gmin` parallel conductance."""
const _SPICE_GMIN_IDS = ("spice.diode", "spice.npn", "spice.pnp", "spice.nmos", "spice.pmos",
    "spice.njf", "spice.pjf")

"""
    _spice_device_gmin!(devices, gmin, registry) -> devices

`.options gmin=...` (SPICE GMIN) for the netlist reader: set the `gmin`
parameter of every SPICE junction device whose model card does not set it
(only for ids registered in `registry`, so fallback models are untouched).
"""
function _spice_device_gmin!(devices, gmin, registry)
    g = _transient_real(gmin, "gmin"; minimum=0)
    for d in devices
        d.id in _SPICE_GMIN_IDS || continue
        registry isa ModelRegistry && any(k -> first(k) == d.id, keys(registry.definitions)) || continue
        haskey(d.parameters, "gmin") || (d.parameters["gmin"] = g)
    end
    return devices
end
