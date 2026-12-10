# Device lines (D Q M J S W B) and `.model` binding to registry ids.

export spice_compile

"""SPICE element letter → (.model type → registry id)."""
const _SPICE_DEVICE_IDS = Dict(
    'd' => Dict("d" => "spice.diode"),
    'q' => Dict("npn" => "spice.npn", "pnp" => "spice.pnp"),
    'm' => Dict("nmos" => "spice.nmos", "pmos" => "spice.pmos"),
    'j' => Dict("njf" => "spice.njf", "pjf" => "spice.pjf"),
    's' => Dict("sw" => "spice.vswitch"),
    'w' => Dict("csw" => "spice.vswitch"))

"""Model-card keys without simulation effect at the nominal temperature (27 °C = TNOM):
vendor metadata, temperature coefficients and flicker-noise parameters."""
const _SPICE_MODEL_IGNORED = Set(["mfg", "type", "vpk", "iave", "vceo", "icrating", "vds", "qg",
    "xti", "xtb", "eg", "trs", "trs1", "trs2", "tbv", "tbv1", "tbv2", "tikf", "tre", "trb", "trc",
    "tcv", "bex", "ute", "kf", "af"])
const _SPICE_MODEL_ALIASES = Dict("cj0" => "cjo", "cj" => "cjo")

const _SPICE_THERMAL_VOLTAGE = 1.380649e-23 * 300.15 / 1.602176634e-19

"""`.model name type(params)` → `(type, parameters)` evaluated in the model's scope."""
function _spice_model_card(card::SpiceCard, scope)
    t = card.tokens
    length(t) >= 3 || throw(ArgumentError(".model syntax: .model name type(params)"))
    type = lowercase(t[3])
    occursin(':', type) && throw(ArgumentError(".model AKO/derived models are unsupported"))
    rest = filter(!=(","), t[4:end])
    if !isempty(rest) && rest[1] == "("
        rest[end] == ")" || throw(ArgumentError(".model parameter list is not closed"))
        rest = rest[2:end-1]
    end
    parameters = Dict{String,Float64}()
    for (name, text) in _spice_assignments(rest; context=".model parameters")
        key = get(_SPICE_MODEL_ALIASES, name, name)
        if key == "tnom"
            value = _spice_parameter_value(text, scope)
            value == 27 || throw(ArgumentError("model TNOM=$value differs from the 27 °C simulation temperature; temperature scaling is unsupported"))
            continue
        end
        key in _SPICE_MODEL_IGNORED && continue
        haskey(parameters, key) && throw(ArgumentError("duplicate model parameter '$name'"))
        parameters[key] = _spice_parameter_value(text, scope)
    end
    return type, parameters
end

function _spice_lookup_model(models, name)
    entry = get(models, lowercase(name), nothing)
    entry === nothing && throw(ArgumentError("unknown .model '$name'"))
    card, scope = entry
    return _spice_located(() -> _spice_model_card(card, scope), card)
end

_spice_instance_name(name) = "x_" * replace(name, r"[^a-z0-9_.]" => ".")

function _spice_add_device!(ctx, device)
    any(d -> d.instance == device.instance, ctx.devices) &&
        throw(ArgumentError("device instance name collision for $(device.name)"))
    push!(ctx.devices, device)
    return device
end

function _spice_device!(ctx, card, kind, name, scope, node, element, models)
    t = card.tokens
    letter = lowercase(string(kind))[1]
    # Positional node count: D 2, J 3, S 4, W 2 (+ control source), M 4, Q 3 or 4.
    nodes_required = Dict('d' => 2, 'j' => 3, 's' => 4, 'w' => 2, 'm' => 4)
    count = if letter == 'q'
        length(t) >= 5 || throw(ArgumentError("Q syntax: Qname c b e [s] model [area]"))
        haskey(models, lowercase(t[5])) ? 3 : 4
    elseif letter == 'm' && length(t) >= 5 && haskey(models, lowercase(t[5]))
        throw(ArgumentError("M devices need four nodes (d g s b); three-terminal VDMOS models are unsupported"))
    else
        nodes_required[letter]
    end
    model_index = 2 + count + (letter == 'w' ? 1 : 0)
    length(t) >= model_index || throw(ArgumentError("$(uppercase(letter)) device requires $count nodes and a model name"))
    model = lowercase(t[model_index])
    type, parameters = _spice_lookup_model(models, model)
    ids = _SPICE_DEVICE_IDS[letter]
    id = get(ids, type, nothing)
    id === nothing && throw(ArgumentError(
        "model '$model' has type $(uppercase(type)); $(uppercase(letter)) devices need $(join(uppercase.(collect(keys(ids))), "/"))"))
    terminals = [node(x) for x in t[2:1+count]]
    tail = t[model_index+1:end]
    if letter in ('d', 'q', 'j') && !isempty(tail) && !(length(tail) >= 2 && tail[2] == "=")
        parameters["area"] = _spice_value(tail[1], scope)
        tail = tail[2:end]
    end
    any(x -> lowercase(x) in ("off", "on"), tail) &&
        throw(ArgumentError("initial-state hints (on/off) are unsupported; use .nodeset or .ic"))
    allowed = letter == 'm' ? ("l", "w", "m") : letter in ('d', 'q', 'j') ? ("area",) : ()
    for (key, value) in _spice_options(tail, scope; allowed)
        haskey(parameters, key) && key == "area" && throw(ArgumentError("duplicate area"))
        parameters[key] = value
    end
    if letter == 'm'
        level = pop!(parameters, "level", 1.0)
        level == 1 || throw(ArgumentError("MOS level $(level) is unsupported; spice.nmos/pmos implement level 1"))
    end
    if letter == 'w'
        # Current-controlled switch: an exact 1 Ω CCVS turns I(Vctrl) into a control voltage.
        control = "$(name)#ctl"
        helper = "h:$(name)#ctl"
        helper in ctx.names && throw(ArgumentError("internal helper name collision for $name"))
        push!(ctx.names, helper)
        push!(ctx.elements, NetlistElement(helper, :H, control, "0"; control_source=element(t[4]), value=1.0))
        push!(terminals, control, "0")
        it, ih = pop!(parameters, "it", 0.0), pop!(parameters, "ih", 0.0)
        parameters["vt"], parameters["vh"] = it, ih
    end
    _spice_add_device!(ctx, SpiceDevice(name, _spice_instance_name(name), id, model, terminals, parameters, "", :none))
    return nothing
end

"""Inline `.func` calls so a behavioral expression is self-contained."""
_spice_inline(e::_SExpr, functions, depth=0) = e
function _spice_inline(e::_SCall, functions, depth=0)
    depth <= 64 || throw(ArgumentError("user function nesting is too deep"))
    args = _SExpr[_spice_inline(a, functions, depth) for a in e.args]
    f = get(functions, e.name, nothing)
    f === nothing && return _SCall(e.name, args)
    length(args) == length(f.arguments) || throw(ArgumentError("function $(e.name) expects $(length(f.arguments)) arguments"))
    bindings = Dict(zip(f.arguments, args))
    return _spice_inline(_spice_bind(f.body, bindings), functions, depth + 1)
end
_spice_bind(e::_SNum, b) = e
_spice_bind(e::_SProbe, b) = e
_spice_bind(e::_SVar, b) = get(b, e.name, e)
_spice_bind(e::_SCall, b) = _SCall(e.name, _SExpr[_spice_bind(a, b) for a in e.args])

function _spice_behavioral!(ctx, name, kind, p, n, text, scope, node, element)
    ast = _spice_parse_expression(text)
    ast = _spice_inline(ast, scope.functions)
    ast = _spice_rename(ast, node, element)
    ast = _spice_substitute(ast, scope, Set(["time"]))
    terminals = [p, n]
    # V(...) nodes become device terminals; I(Vname) senses the branch current
    # of the (flattened) element through the reserved `#i:<name>` binding and
    # `time` reads the exact simulation time (`#time`), both resolved by
    # `compile_nonlinear`.
    for probe in _spice_probes!(Set{_SProbe}(), ast)
        if probe.kind == 'V'
            for x in probe.args
                x == "0" || x in terminals || push!(terminals, x)
            end
        else
            length(probe.args) == 1 ||
                throw(ArgumentError("B source $name: I(...) takes exactly one element name"))
            sense = _BRANCH_SENSE * probe.args[1]
            sense in terminals || push!(terminals, sense)
        end
    end
    _spice_add_device!(ctx, SpiceDevice(name, _spice_instance_name(name), "behavioral", "",
        terminals, Dict{String,Float64}(), _spice_string(ast), kind))
    return nothing
end

_registry_has(registry, id) = any(key -> key[1] == id, keys(registry.definitions))

"""
Instantiate a behavioral B source through the `behavioral_instance`
helper, using the flattened instance name so hierarchical B sources stay unique.
"""
function _spice_behavioral_instance(registry, device::SpiceDevice)
    return behavioral_instance(registry, device.instance, device.kind, device.expression,
        device.terminals; parameters=device.parameters)
end

# `X… <registered.id>` lines: nodes bind the definition's terminals (devices)
# or its ports as consecutive (positive, negative) pairs, in declared order;
# the newest registered version is used and active/unverified models get the
# instance as their energy reservoir.
function _spice_registered_instance(registry, device::SpiceDevice)
    version = maximum(key[2] for key in keys(registry.definitions) if key[1] == device.id)
    definition = registry.definitions[(device.id, version)]
    nodes = device.terminals
    reservoir = definition.energy in (:external, :unverified) ? device.instance : nothing
    if isempty(definition.terminals)
        length(nodes) == 2length(definition.ports) || throw(ArgumentError(
            "$(device.name): model '$(device.id)' has $(length(definition.ports)) ports " *
            "($(2length(definition.ports)) nodes), the X line connects $(length(nodes))"))
        ports = Dict(p.name => (nodes[2k-1], nodes[2k]) for (k, p) in enumerate(definition.ports))
        return instantiate_model(registry, device.id, device.instance; version,
            parameters=device.parameters, ports, reservoir)
    end
    return instantiate_model(registry, device.id, device.instance; version,
        parameters=device.parameters, terminals=nodes, reservoir)
end

function _spice_model_instance(registry, device::SpiceDevice)
    device.id == "behavioral" && return _spice_behavioral_instance(registry, device)
    if _registry_has(registry, device.id) && device.name[1] == 'x'
        return _spice_registered_instance(registry, device)
    end
    if _registry_has(registry, device.id)
        return instantiate_model(registry, device.id, device.instance;
            parameters=device.parameters, terminals=device.terminals)
    end
    if device.id == "spice.diode" && _registry_has(registry, "nonlinear.diode")
        supported = ["is", "n", "cjo", "tt", "area"]
        # Grading M=0 makes the junction capacitance exactly constant (CJO), so VJ has no effect.
        get(device.parameters, "m", nothing) == 0 && append!(supported, ["m", "vj"])
        extra = setdiff(keys(device.parameters), supported)
        isempty(extra) || throw(ArgumentError(
            "diode $(device.name): model parameters $(join(sort!(uppercase.(collect(extra))), ", ")) need the " *
            "spice.diode device, which is not registered; the nonlinear.diode fallback supports IS, N, CJO, TT, area (and M=0)"))
        area = get(device.parameters, "area", 1.0)
        area > 0 || throw(ArgumentError("diode $(device.name): area must be positive"))
        parameters = Dict("saturation_current" => get(device.parameters, "is", 1e-14) * area,
            "ideality" => get(device.parameters, "n", 1.0),
            "capacitance" => get(device.parameters, "cjo", 0.0) * area,
            "transit_time" => get(device.parameters, "tt", 0.0),
            "thermal_voltage" => _SPICE_THERMAL_VOLTAGE)
        return instantiate_model(registry, "nonlinear.diode", device.instance; parameters,
            ports=Dict("branch" => (device.terminals[1], device.terminals[2])))
    end
    device.name[1] == 'x' && throw(ArgumentError("X instance $(device.name): '$(device.id)' is neither a " *
        "subcircuit nor a registered model id (pass registry= to run_netlist/spice_compile)" * _package_hint(device.id)))
    throw(ArgumentError("SPICE device $(device.name) (model $(device.model)) requires model id '$(device.id)', " *
        "which is not registered in the model registry (SPICE devices)" * _package_hint(device.id)))
end

"""
    spice_compile(circuit::SpiceCircuit; registry=load_model_catalog(), engine=:auto)

Compile an elaborated circuit: a `LinearCircuit` when there are no devices
(`engine=:auto`/`:linear`), otherwise (or with `engine=:nonlinear`) a
`CompiledNonlinearCircuit` from a `ModelAssembly` of the netlist and the device
instances. Unregistered device ids raise `ArgumentError` naming the id; D lines
fall back to `nonlinear.diode` (IS, N, CJO→capacitance, TT) when `spice.diode`
is not registered.
"""
spice_compile(circuit::SpiceCircuit; registry=nothing, engine::Symbol=:auto) =
    _spice_compile(circuit, registry, engine, nothing)

# `instances`: the instances of `circuit.devices` from an earlier compile of
# the same devices (the `.ic` hold circuit of `run_netlist`), or `nothing`.
function _spice_compile(circuit::SpiceCircuit, registry, engine::Symbol, instances)
    engine in (:auto, :linear, :nonlinear) || throw(ArgumentError("engine must be :auto, :linear or :nonlinear"))
    if isempty(circuit.devices) && engine != :nonlinear
        circuit.netlist === nothing && throw(ArgumentError("SPICE circuit has no elements"))
        return compile_netlist(circuit.netlist)
    end
    engine == :linear && throw(ArgumentError("circuit has nonlinear devices; the linear engine cannot simulate it"))
    registry = registry === nothing ? _default_model_catalog() : registry
    instances === nothing && (instances = _spice_instances(registry, circuit))
    return compile_nonlinear(ModelAssembly(registry, circuit.netlist; instances))
end
_spice_instances(registry, circuit::SpiceCircuit) = [_spice_model_instance(registry, d) for d in circuit.devices]
