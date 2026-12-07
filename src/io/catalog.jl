export load_model_catalog, load_nonlinear_catalog

const BUILTIN_NONLINEAR_FACTORIES = Dict{String,Function}(
    "diode"=>_catalog_diode, "rcsj"=>_catalog_rcsj,
    "kinetic_inductor"=>_catalog_kinetic_inductor, "nonlinear_capacitor"=>_catalog_nonlinear_capacitor)
const BUILTIN_MODEL_FACTORIES = merge(Dict{String,Function}(
    "resistor"=>_catalog_resistor, "inductor"=>_catalog_inductor,
    "capacitor"=>_catalog_capacitor, "lossy_capacitor"=>_catalog_lossy_capacitor,
    "series_rlc"=>_catalog_series_rlc,
    "attenuator"=>_catalog_attenuator, "amplifier_lowpass"=>_catalog_amplifier,
    "circulator"=>_catalog_circulator, "circulator_lowpass"=>_catalog_circulator_lowpass),
    BUILTIN_NONLINEAR_FACTORIES)
# N-terminal SPICE device factories (`models/semiconductor`, defined after this
# file is loaded, hence the forwarding closures).
const BUILTIN_DEVICE_FACTORIES = Dict{String,Function}(
    "spice_diode"=>p -> _catalog_spice_diode(p), "spice_npn"=>p -> _catalog_spice_npn(p),
    "spice_pnp"=>p -> _catalog_spice_pnp(p), "spice_nmos"=>p -> _catalog_spice_nmos(p),
    "spice_pmos"=>p -> _catalog_spice_pmos(p), "spice_njf"=>p -> _catalog_spice_njf(p),
    "spice_pjf"=>p -> _catalog_spice_pjf(p), "spice_vswitch"=>p -> _catalog_spice_vswitch(p))
merge!(BUILTIN_MODEL_FACTORIES, BUILTIN_DEVICE_FACTORIES)

const _MAIN_CATALOG = joinpath(@__DIR__, "..", "..", "models", "catalog.toml")
const _SEMICONDUCTOR_CATALOG = joinpath(@__DIR__, "..", "..", "models", "semiconductor", "catalog.toml")

"""Load the shipped definitions: the thirteen catalog models and, by default,
the SPICE N-terminal devices of `models/semiconductor/catalog.toml`
(`spice.diode`, `spice.npn`, `spice.pnp`, `spice.nmos`, `spice.pmos`,
`spice.njf`, `spice.pjf`, `spice.vswitch`). An explicit `path` loads only that
catalog unless `semiconductor=true`. Custom paths still require factories
whitelisted in `definitions`; no model data or source directories are scanned
or evaluated dynamically."""
function load_model_catalog(path=nothing; definitions=BUILTIN_MODEL_FACTORIES,
                            semiconductor::Bool=path === nothing)
    registry = _load_model_catalog(TOML.parsefile(path === nothing ? _MAIN_CATALOG : path); definitions)
    if semiconductor
        devices = _load_model_catalog(TOML.parsefile(_SEMICONDUCTOR_CATALOG); definitions)
        for (key, definition) in devices.definitions
            haskey(registry.definitions, key) && throw(ArgumentError("duplicate model ID/version $key"))
            registry.definitions[key] = definition
        end
    end
    return registry
end

"""Backward-compatible four-entry nonlinear view of the consolidated catalog."""
function load_nonlinear_catalog(path=joinpath(@__DIR__, "..", "..", "models", "catalog.toml"))
    data = TOML.parsefile(path)
    # Preserve strict schema validation before selecting the legacy view.
    registry = _load_model_catalog(data; definitions=BUILTIN_MODEL_FACTORIES)
    nonlinear = ModelRegistry()
    for key in model_ids(registry)
        definition = registry.definitions[key]
        definition.factory in values(BUILTIN_NONLINEAR_FACTORIES) || continue
        register_model!(nonlinear,definition)
    end
    isempty(nonlinear.definitions) &&
        throw(ArgumentError("catalog must contain nonlinear models"))
    return nonlinear
end

function _load_model_catalog(data; definitions=BUILTIN_MODEL_FACTORIES)
    Set(keys(data)) == Set(["schema_version", "models"]) ||
        throw(ArgumentError("unknown or missing catalog schema fields"))
    data["schema_version"] isa Integer && !(data["schema_version"] isa Bool) &&
        data["schema_version"] == 1 || throw(ArgumentError("unsupported catalog schema version"))
    data["models"] isa AbstractVector || throw(ArgumentError("models must be catalog tables"))
    registry = ModelRegistry()
    for entry in data["models"]
        entry isa AbstractDict || throw(ArgumentError("models must be catalog tables"))
        device = haskey(entry, "terminals")
        base = Set(["id", "version", "description", "definition", "parameters",
            device ? "terminals" : "ports", "capabilities", "validity", "energy", "noise"])
        setdiff(Set(keys(entry)), Set([device ? "required_terminals" : "reducible"])) == base ||
            throw(ArgumentError("unknown or missing model schema fields"))
        all(key -> entry[key] isa AbstractString,
            ("id", "description", "definition", "validity", "energy", "noise")) &&
            all(key -> entry[key] isa AbstractVector, ("parameters", device ? "terminals" : "ports", "capabilities")) ||
            throw(ArgumentError("invalid model schema value types"))
        get(entry,"reducible",false) isa Bool ||
            throw(ArgumentError("model reducible metadata must be boolean"))
        factory = get(definitions, entry["definition"], nothing)
        factory isa Function || throw(ArgumentError("unknown trusted model definition"))
        parameters = ModelParameter[]
        for p in entry["parameters"]
            p isa AbstractDict && all(key -> haskey(p, key), ("name", "unit", "default")) ||
                throw(ArgumentError("parameter tables require name, unit and default"))
            p["name"] isa AbstractString && p["unit"] isa AbstractString ||
                throw(ArgumentError("parameter names/units must be strings"))
            all(key -> key in ("name", "unit", "default", "lower", "upper", "strict_lower", "strict_upper"), keys(p)) ||
                throw(ArgumentError("unknown parameter schema field"))
            push!(parameters, ModelParameter(p["name"], Symbol(p["unit"]), p["default"];
                lower=get(p, "lower", -Inf), upper=get(p, "upper", Inf),
                strict_lower=get(p, "strict_lower", false), strict_upper=get(p, "strict_upper", false)))
        end
        ports = ModelPort[]
        if device
            all(t -> t isa AbstractString, entry["terminals"]) ||
                throw(ArgumentError("device terminals must be strings"))
            required = get(entry, "required_terminals", nothing)
            required === nothing || (required isa Integer && !(required isa Bool)) ||
                throw(ArgumentError("required_terminals must be an integer"))
            all(cap -> cap isa AbstractString, entry["capabilities"]) ||
                throw(ArgumentError("capabilities must be named strings"))
            _register_terminal_definition!(registry, ModelDefinition(entry["id"], entry["version"], factory;
                description=entry["description"], parameters, capabilities=entry["capabilities"],
                validity=entry["validity"], energy=Symbol(entry["energy"]), noise=Symbol(entry["noise"]),
                terminals=entry["terminals"], required_terminals=required))
            continue
        end
        for p in entry["ports"]
            p isa AbstractDict || throw(ArgumentError("ports must be tables"))
            Set(keys(p)) in (Set(["name", "positive", "negative"]),
                Set(["name", "positive", "negative", "reference"])) ||
                throw(ArgumentError("invalid port schema"))
            all(key -> p[key] isa AbstractString, ("name", "positive", "negative")) ||
                throw(ArgumentError("port names/terminals must be strings"))
            push!(ports, ModelPort(p["name"], p["positive"], p["negative"]; reference=get(p, "reference", nothing)))
        end
        all(cap -> cap isa AbstractString, entry["capabilities"]) ||
            throw(ArgumentError("capabilities must be named strings"))
        register_model!(registry, ModelDefinition(entry["id"], entry["version"], factory;
            description=entry["description"], parameters, ports, capabilities=entry["capabilities"],
            validity=entry["validity"], energy=Symbol(entry["energy"]), noise=Symbol(entry["noise"]),
            reducible=get(entry,"reducible",Symbol(entry["energy"]) == :lumped_passive)))
    end
    isempty(registry.definitions) && throw(ArgumentError("catalog must contain models"))
    return registry
end
