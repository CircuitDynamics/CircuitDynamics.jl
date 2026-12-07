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
        new(_transient_real(value, "SI value"), unit)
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
        value = _transient_real(default, "default $key")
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
        caps = Symbol.(capabilities)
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
