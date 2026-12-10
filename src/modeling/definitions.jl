export SIValue, ModelParameter, ModelDefinition, ModelRegistry, model_ids

const _MODEL_UNITS = (:one, :ohm, :henry, :farad, :radian_per_second,
    :volt, :ampere, :second, :hertz, :sqrt_watt, :radian, :weber, :coulomb,
    :joule, :farad_per_volt_squared, :siemens, :meter, :per_volt, :sqrt_volt,
    :ampere_per_volt_squared, :farad_per_meter)

"""A finite scalar explicitly tagged with its declared SI unit."""
struct SIValue
    value::Float64
    unit::Symbol
    function SIValue(value, unit::Symbol)
        unit in _MODEL_UNITS || throw(ArgumentError("unsupported SI unit $unit"))
        new(_check_real(value, "SI value"), unit)
    end
end

"""Declared SI scalar with a finite default and explicit inclusive/strict bounds."""
struct ModelParameter
    name::String
    unit::Symbol
    default::Float64
    lower::Float64
    upper::Float64
    strict_lower::Bool
    strict_upper::Bool
    function ModelParameter(name, unit::Symbol, default; lower=-Inf, upper=Inf,
                            strict_lower=false, strict_upper=false)
        key = only(keys(_meta_parameters(Dict(name => default))))
        unit in _MODEL_UNITS || throw(ArgumentError("unsupported parameter unit $unit"))
        lower isa Real && upper isa Real && !(lower isa Bool) && !(upper isa Bool) &&
            strict_lower isa Bool && strict_upper isa Bool || throw(ArgumentError("bounds must be real and strictness flags boolean"))
        lo, hi = Float64(lower), Float64(upper)
        !isnan(lo) && !isnan(hi) && lo <= hi || throw(ArgumentError("invalid parameter bounds"))
        value = _check_real(default, "default $key")
        (strict_lower ? value > lo : value >= lo) &&
            (strict_upper ? value < hi : value <= hi) || throw(ArgumentError("default $key is outside bounds"))
        new(key, unit, value, lo, hi, strict_lower, strict_upper)
    end
end

"""Stable ID/version, typed parameters, oriented ports, capabilities and trusted
factory. `reducible` permits passive primitive TD projection or explicitly trained
kinetic-section reduction; defaults true only for lumped-passive definitions.
Unsupported realizations cannot opt in.

N-terminal device definitions (`TerminalDevice` factories, see `register_device!`)
declare ordered `terminals` instead of oriented `ports`; the first
`required_terminals` must be bound, the remaining ones default to ground `"0"`."""
struct ModelDefinition
    id::String
    version::Int
    description::String
    parameters::Vector{ModelParameter}
    ports::Vector{ModelPort}
    capabilities::Vector{Symbol}
    validity::String
    energy::Symbol
    noise::Symbol
    reducible::Bool
    factory::Function
    terminals::Vector{String}
    required_terminals::Int
    function ModelDefinition(id, version, factory::Function; description, parameters=ModelParameter[],
                             ports=ModelPort[], capabilities=[:td, :ac, :linear_hb], validity,
                             energy=:unverified, noise=:unsupported,
                             reducible::Union{Nothing,Bool}=nothing,
                             reduction::Union{Nothing,Bool}=nothing,
                             terminals=String[], required_terminals=nothing)
        label = String(id)
        occursin(r"^[a-z][a-z0-9_.]*$", label) || throw(ArgumentError("model IDs must be stable lowercase identifiers"))
        v = _hb_integer(version, "model version"; minimum=1)
        params, pairs = collect(ModelParameter, parameters), collect(ModelPort, ports)
        terms = String[_netlist_name(t, "device terminal") for t in terminals]
        any(t -> occursin(r"[{}()=;,]", t), terms) &&
            throw(ArgumentError("device terminal names cannot contain expression characters"))
        isempty(terms) || isempty(pairs) ||
            throw(ArgumentError("a definition declares either oriented ports or device terminals"))
        allunique(terms) || throw(ArgumentError("duplicate device terminal names"))
        required = required_terminals === nothing ? length(terms) :
            _hb_integer(required_terminals, "required terminals"; minimum=1)
        isempty(terms) && required_terminals !== nothing &&
            throw(ArgumentError("required_terminals needs declared device terminals"))
        required <= length(terms) || throw(ArgumentError("required terminals exceed declared terminals"))
        allunique([p.name for p in params]) && !(isempty(pairs) && isempty(terms)) &&
            allunique([p.name for p in pairs]) || throw(ArgumentError("duplicate parameter/port names or empty ports"))
        caps = Symbol[Symbol(c) for c in capabilities]
        !isempty(caps) && allunique(caps) && all(x -> x in (:td, :ac, :linear_hb, :dc, :hb), caps) ||
            throw(ArgumentError("unsupported model capabilities"))
        !isempty(strip(description)) && !isempty(strip(validity)) ||
            throw(ArgumentError("description and validity must be explicit"))
        energy in (:lumped_passive, :passive, :lossless, :external, :unverified) ||
            throw(ArgumentError("unsupported energy metadata"))
        noise in (:unsupported, :external) || throw(ArgumentError("noise must be unsupported or externally supplied"))
        for port in pairs
            if port.reference isa String
                parameter = findfirst(p -> p.name == port.reference, params)
                parameter !== nothing && params[parameter].unit == :ohm ||
                    throw(ArgumentError("wave references must name an ohmic parameter"))
            end
        end
        permitted = _reduction_override(reducible,reduction;default=energy == :lumped_passive)
        new(label, v, String(description), copy(params), copy(pairs), caps,
            String(validity), energy, noise, permitted, factory, terms, required)
    end
    # Owned copy of an already validated definition (snapshots, assembly copies).
    ModelDefinition(::Val{:snapshot}, d::ModelDefinition) = new(d.id, d.version, d.description,
        copy(d.parameters), copy(d.ports), copy(d.capabilities), d.validity, d.energy, d.noise,
        d.reducible, d.factory, copy(d.terminals), d.required_terminals)
end

"""Explicit definitions keyed by `(id, version)` and the shared meta-component library."""
struct ModelRegistry
    schema_version::Int
    definitions::Dict{Tuple{String,Int},ModelDefinition}
    components::ComponentLibrary
end
ModelRegistry() = ModelRegistry(1, Dict{Tuple{String,Int},ModelDefinition}(), ComponentLibrary())
"""
    model_ids(registry) -> Vector{Tuple{String,Int}}

Sorted `(id, version)` keys of every model definition in a `ModelRegistry`.
"""
model_ids(registry::ModelRegistry) = sort!(collect(keys(registry.definitions)))

# ---------------------------------------------------------------------------
# Built-in catalog declarations. Every shipped model declares its catalog entry
# next to its physics (`_declare_catalog!` in models/*); `load_model_catalog()`
# builds the registry from these declarations and `write_model_catalog`
# generates the checked-in `models/catalog.toml` and
# `models/semiconductor/catalog.toml` from them (a test keeps them in sync).
# Model packages add their own catalogs at load time (`register_catalog_model!`).

struct _CatalogDeclaration
    catalog::Symbol                      # :main, :semiconductor or a package catalog
    definition::String                   # trusted factory key (TOML `definition`)
    factory::Function
    fields::Vector{Pair{String,Any}}     # TOML entry fields in written order
end

const _CATALOG_DECLARATIONS = _CatalogDeclaration[]
const _BUILTIN_FACTORIES = Dict{String,Function}()
const _BUILTIN_NONLINEAR_FACTORIES = Dict{String,Function}()
const _BUILTIN_DEVICE_FACTORIES = Dict{String,Function}()

# Catalog models and trusted definitions provided by the packages in this
# repository (lib/): an unknown model ID or definition from this table names
# the package that provides it.
const _PACKAGE_MODELS = Dict(
    "nonlinear.josephson_rcsj" => "SuperconductingDevices",
    "nonlinear.kinetic_inductor" => "SuperconductingDevices",
    "rcsj" => "SuperconductingDevices",
    "kinetic_inductor" => "SuperconductingDevices")

function _package_hint(key)
    package = get(_PACKAGE_MODELS, lowercase(string(key)), nothing)
    package === nothing && return ""
    return "; it is provided by $package.jl (run `using $package`)"
end

_catalog_value(x::NamedTuple) = Dict{String,Any}(string(k) => _catalog_value(v) for (k, v) in pairs(x))
_catalog_value(x::AbstractVector) = Any[_catalog_value(v) for v in x]
_catalog_value(x) = x

"""
    _declare_catalog!(factory, catalog, definition; id, version, description, ...)

Declare one shipped catalog model: `factory(parameters::Dict)` realizes it and
the keywords are its catalog entry (TOML schema field names and values, in
written order; parameter/port/terminal tables as named tuples).
"""
function _declare_catalog!(factory::Function, catalog::Symbol, definition::AbstractString; fields...)
    catalog in (:main, :semiconductor) || throw(ArgumentError("unknown built-in catalog $catalog"))
    return _add_catalog_declaration!(factory, catalog, definition, fields; replace=false)
end

# Shared by the built-in declarations and `register_catalog_model!`: with
# `replace=true` a definition already declared in the same catalog is replaced
# in place (package `__init__` may run again, e.g. under Revise).
function _add_catalog_declaration!(factory::Function, catalog::Symbol, definition::AbstractString,
                                   fields; replace::Bool)
    key = String(definition)
    entry = Pair{String,Any}[string(k) => _catalog_value(v) for (k, v) in pairs(fields)]
    length(entry) >= 3 && first.(entry[1:3]) == ["id", "version", "description"] ||
        throw(ArgumentError("catalog declaration $key must start with id, version and description"))
    insert!(entry, 4, "definition" => key)
    d = _CatalogDeclaration(catalog, key, factory, entry)
    previous = findfirst(x -> x.definition == key, _CATALOG_DECLARATIONS)
    if previous === nothing
        push!(_CATALOG_DECLARATIONS, d)
    elseif replace && _CATALOG_DECLARATIONS[previous].catalog == catalog
        _CATALOG_DECLARATIONS[previous] = d
        delete!(_BUILTIN_NONLINEAR_FACTORIES, key)
    else
        throw(ArgumentError("duplicate built-in definition $key"))
    end
    _BUILTIN_FACTORIES[key] = factory
    id = String(Dict(entry)["id"])
    startswith(id, "nonlinear.") && (_BUILTIN_NONLINEAR_FACTORIES[key] = factory)
    catalog == :semiconductor && (_BUILTIN_DEVICE_FACTORIES[key] = factory)
    return d
end

# Declared parameter tables: `(name=(unit="…", default=…, lower=…, upper=…,
# strict_lower=…, strict_upper=…), …)` (bounds optional). One table per model
# is the single source of units, defaults and bounds: constructors read it with
# `_declared_values` and the catalog declaration with `_parameter_table`.

_parameter_table(specs::NamedTuple) = [(; name=string(k), s...) for (k, s) in pairs(specs)]

# Bounds are checked on the primal value; with `generic=true` a forward-mode
# dual (finite value and partials) is returned unchanged so device parameters
# can carry tangents (forward parameter AD), otherwise a `Float64`.
function _check_declared(name::Symbol, s::NamedTuple, value; generic::Bool=false)
    dual = generic && value isa ForwardDiff.Dual
    dual && !_circuit_finite(value) && throw(ArgumentError("$name must be finite (value and partials)"))
    x = _check_real(dual ? _circuit_primal(value) : value, string(name))
    lo, hi = Float64(get(s, :lower, -Inf)), Float64(get(s, :upper, Inf))
    slo, shi = get(s, :strict_lower, false), get(s, :strict_upper, false)
    (slo ? x > lo : x >= lo) || throw(ArgumentError("$name must be $(slo ? ">" : "≥") $lo, got $x"))
    (shi ? x < hi : x <= hi) || throw(ArgumentError("$name must be $(shi ? "<" : "≤") $hi, got $x"))
    return dual ? value : x
end

"""
    _declared_values(specs, kw; generic=false) -> NamedTuple

Validated values of every declared parameter (`kw` overrides the declared
defaults; unknown names are an `ArgumentError`): `Float64`, or with
`generic=true` forward-mode duals kept as given.
"""
function _declared_values(specs::NamedTuple{names}, kw; generic::Bool=false) where names
    for k in keys(kw)
        k in names || throw(ArgumentError("unknown parameter $k (declared: $(join(names, ", ")))"))
    end
    return NamedTuple{names}(map(names, values(specs)) do name, s
        _check_declared(name, s, haskey(kw, name) ? kw[name] : s.default; generic)
    end)
end
