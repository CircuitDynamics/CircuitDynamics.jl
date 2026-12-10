export load_model_catalog, load_nonlinear_catalog, write_model_catalog

# Trusted factories of the shipped models, declared next to their physics
# (`_declare_catalog!`): the `definition` keys a TOML catalog may reference.
# Filled as the model files are loaded (semiconductor devices after this file).
const BUILTIN_MODEL_FACTORIES = _BUILTIN_FACTORIES
const BUILTIN_NONLINEAR_FACTORIES = _BUILTIN_NONLINEAR_FACTORIES
const BUILTIN_DEVICE_FACTORIES = _BUILTIN_DEVICE_FACTORIES

const _MAIN_CATALOG = joinpath(@__DIR__, "..", "..", "models", "catalog.toml")
const _SEMICONDUCTOR_CATALOG = joinpath(@__DIR__, "..", "..", "models", "semiconductor", "catalog.toml")

"""Load the shipped definitions: the built-in catalog models, the models of
loaded model packages (registered with [`register_catalog_model!`](@ref), e.g.
the Josephson junction and kinetic inductor of SuperconductingDevices) and, by
default, the SPICE N-terminal devices (`spice.diode`, `spice.npn`, `spice.pnp`,
`spice.nmos`, `spice.pmos`, `spice.njf`, `spice.pjf`, `spice.vswitch`). Without
`path` the registry is built from the models' Julia declarations (the
checked-in `models/catalog.toml` and `models/semiconductor/catalog.toml` are
generated from them, see `write_model_catalog`). An explicit `path` loads only
that TOML catalog unless `semiconductor=true`. Custom paths still require
factories whitelisted in `definitions`; no model data or source directories are
scanned or evaluated dynamically."""
function load_model_catalog(path=nothing; definitions=BUILTIN_MODEL_FACTORIES,
                            semiconductor::Bool=path === nothing)
    registry = _load_model_catalog(path === nothing ? _declared_default_catalog() : TOML.parsefile(path);
        definitions)
    if semiconductor
        devices = _load_model_catalog(_declared_catalog(:semiconductor); definitions)
        for (key, definition) in devices.definitions
            haskey(registry.definitions, key) && throw(ArgumentError("duplicate model ID/version $key"))
            registry.definitions[key] = definition
        end
    end
    return registry
end

# Default registry of `run_netlist` and `spice_compile` (`registry=nothing`):
# `load_model_catalog()` validates and builds every definition (about 1 ms,
# comparable to a whole small-deck run), so it is built once and rebuilt only
# when the declarations or the trusted factories change. Each call gets its
# own dictionaries; the definitions themselves are shared (registries store
# snapshots and instances snapshot them again).
const _DEFAULT_CATALOG = Ref{Any}(nothing)
const _DEFAULT_CATALOG_LOCK = ReentrantLock()

function _default_model_catalog()
    registry = lock(_DEFAULT_CATALOG_LOCK) do
        cached = _DEFAULT_CATALOG[]
        if cached === nothing || cached.declarations != length(_CATALOG_DECLARATIONS) ||
                cached.factories != BUILTIN_MODEL_FACTORIES
            cached = (declarations=length(_CATALOG_DECLARATIONS), factories=copy(BUILTIN_MODEL_FACTORIES),
                registry=load_model_catalog())
            _DEFAULT_CATALOG[] = cached
        end
        cached.registry::ModelRegistry
    end
    return ModelRegistry(registry.schema_version, copy(registry.definitions),
        ComponentLibrary(copy(registry.components.components)))
end

# The declared catalog as the dictionary `TOML.parse` returns for its file.
_declared_catalog(catalog::Symbol) = Dict{String,Any}("schema_version" => 1,
    "models" => Any[Dict{String,Any}(d.fields) for d in _CATALOG_DECLARATIONS if d.catalog == catalog])
# The default two-terminal catalog: the built-in `:main` models and every
# package catalog (`register_catalog_model!`), without the SPICE devices.
_declared_default_catalog() = Dict{String,Any}("schema_version" => 1,
    "models" => Any[Dict{String,Any}(d.fields) for d in _CATALOG_DECLARATIONS if d.catalog != :semiconductor])

const _CATALOG_HEADERS = Dict(
    :main => "# Generated from the model declarations (`_declare_catalog!` in models/*);\n" *
             "# regenerate with `CircuitDynamics.write_model_catalog`.\n",
    :semiconductor => "# SPICE compact models: N-terminal devices bound with\n" *
             "# instantiate_model(...; terminals=[...]). Loaded by load_model_catalog() together\n" *
             "# with ../catalog.toml. Parameters use lowercase SPICE names.\n" *
             "# Generated from the model declarations (`_declare_catalog!` in models/semiconductor/*);\n" *
             "# regenerate with `CircuitDynamics.write_model_catalog`.\n")

_toml_value(x::AbstractString) = repr(String(x))
_toml_value(x::Bool) = string(x)
_toml_value(x::Integer) = string(x)
_toml_value(x::AbstractFloat) = replace(repr(Float64(x)), r"\.0e" => "e")
_toml_value(x::AbstractVector) = "[" * join(_toml_value.(x), ", ") * "]"
_toml_value(x::AbstractDict) = error("nested tables are written by _toml_table")
_toml_table(fields) = "{" * join(["$k=$(_toml_value(v))" for (k, v) in fields], ", ") * "}"

"""
    write_model_catalog(io::IO, catalog=:main)
    write_model_catalog(path, catalog=:main)

Write the TOML catalog (`:main` → `models/catalog.toml`, `:semiconductor` →
`models/semiconductor/catalog.toml`, or a package catalog registered with
[`register_catalog_model!`](@ref)) generated from the model declarations. The
checked-in files are this output; a test keeps them in sync.
"""
function write_model_catalog(io::IO, catalog::Symbol=:main)
    header = get(_CATALOG_HEADERS, catalog) do
        any(d -> d.catalog == catalog, _CATALOG_DECLARATIONS) ||
            throw(ArgumentError("unknown model catalog $catalog"))
        "# Generated from the package's model declarations (`register_catalog_model!`);\n" *
        "# regenerate with `CircuitDynamics.write_model_catalog(path, :$catalog)`.\n"
    end
    print(io, header, "schema_version = 1\n")
    for d in _CATALOG_DECLARATIONS
        d.catalog == catalog || continue
        print(io, "\n[[models]]\n")
        for (key, value) in d.fields
            if value isa AbstractVector && !isempty(value) && first(value) isa AbstractDict
                print(io, key, " = [\n")
                tables = [_toml_table(_catalog_table_fields(key, t)) for t in value]
                print(io, join(("  " * t for t in tables), ",\n"), "\n]\n")
            else
                print(io, key, " = ", _toml_value(value), "\n")
            end
        end
    end
    return nothing
end
write_model_catalog(path::AbstractString, catalog::Symbol=:main) =
    open(io -> write_model_catalog(io, catalog), path, "w")

const _CATALOG_TABLE_ORDER = Dict(
    "parameters" => ("name", "unit", "default", "lower", "upper", "strict_lower", "strict_upper"),
    "ports" => ("name", "positive", "negative", "reference"))
_catalog_table_fields(key, t) = [k => t[k] for k in _CATALOG_TABLE_ORDER[key] if haskey(t, k)]

"""Backward-compatible nonlinear view (`nonlinear.*` models) of the consolidated
catalog: the diode and nonlinear capacitor, plus the Josephson junction and
kinetic inductor when SuperconductingDevices is loaded."""
function load_nonlinear_catalog(path=nothing)
    data = path === nothing ? _declared_default_catalog() : TOML.parsefile(path)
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
        _catalog_register!(registry, entry, definitions)
    end
    isempty(registry.definitions) && throw(ArgumentError("catalog must contain models"))
    return registry
end

# One catalog table, behind a function barrier: the tables are dictionaries of
# `Any` values, and these methods compile once for their concrete type instead
# of dispatching every lookup at run time.
function _catalog_register!(registry, entry::AbstractDict, definitions)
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
    factory isa Function || throw(ArgumentError("unknown trusted model definition" * _package_hint(entry["definition"])))
    parameters = ModelParameter[]
    for p in entry["parameters"]
        p isa AbstractDict || throw(ArgumentError("parameter tables require name, unit and default"))
        push!(parameters, _catalog_parameter(p))
    end
    ports = ModelPort[]
    if device
        _catalog_strings(entry["terminals"]) || throw(ArgumentError("device terminals must be strings"))
        required = get(entry, "required_terminals", nothing)
        required === nothing || (required isa Integer && !(required isa Bool)) ||
            throw(ArgumentError("required_terminals must be an integer"))
        _catalog_strings(entry["capabilities"]) || throw(ArgumentError("capabilities must be named strings"))
        register_model!(registry, ModelDefinition(entry["id"], entry["version"], factory;
            description=entry["description"], parameters, capabilities=entry["capabilities"],
            validity=entry["validity"], energy=Symbol(entry["energy"]), noise=Symbol(entry["noise"]),
            terminals=entry["terminals"], required_terminals=required))
        return nothing
    end
    for p in entry["ports"]
        p isa AbstractDict || throw(ArgumentError("ports must be tables"))
        push!(ports, _catalog_port(p))
    end
    _catalog_strings(entry["capabilities"]) || throw(ArgumentError("capabilities must be named strings"))
    register_model!(registry, ModelDefinition(entry["id"], entry["version"], factory;
        description=entry["description"], parameters, ports, capabilities=entry["capabilities"],
        validity=entry["validity"], energy=Symbol(entry["energy"]), noise=Symbol(entry["noise"]),
        reducible=get(entry,"reducible",Symbol(entry["energy"]) == :lumped_passive)))
    return nothing
end

# `all(x -> x isa AbstractString, v)` as a loop (the higher-order `all` does
# not specialize on the predicate and would be compiled in every session).
function _catalog_strings(v)
    for x in v
        x isa AbstractString || return false
    end
    return true
end

function _catalog_parameter(p::AbstractDict)
    all(key -> haskey(p, key), ("name", "unit", "default")) ||
        throw(ArgumentError("parameter tables require name, unit and default"))
    p["name"] isa AbstractString && p["unit"] isa AbstractString ||
        throw(ArgumentError("parameter names/units must be strings"))
    all(key -> key in ("name", "unit", "default", "lower", "upper", "strict_lower", "strict_upper"), keys(p)) ||
        throw(ArgumentError("unknown parameter schema field"))
    return ModelParameter(p["name"], Symbol(p["unit"]), p["default"];
        lower=get(p, "lower", -Inf), upper=get(p, "upper", Inf),
        strict_lower=get(p, "strict_lower", false), strict_upper=get(p, "strict_upper", false))
end

function _catalog_port(p::AbstractDict)
    Set(keys(p)) in (Set(["name", "positive", "negative"]),
        Set(["name", "positive", "negative", "reference"])) ||
        throw(ArgumentError("invalid port schema"))
    all(key -> p[key] isa AbstractString, ("name", "positive", "negative")) ||
        throw(ArgumentError("port names/terminals must be strings"))
    return ModelPort(p["name"], p["positive"], p["negative"]; reference=get(p, "reference", nothing))
end
