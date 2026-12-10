"""
    SuperconductingDevices

Superconducting device models for CircuitDynamics.jl: the RCSJ Josephson
junction, the kinetic inductor, lumped electrothermal nanowires (SNSPD, n-tron
surrogates) and netlist hotspots with a moving normal domain. The models are
written against the public CircuitDynamics model API (constitutive branches,
terminal devices, event devices and package catalogs); `using
SuperconductingDevices` registers the `nonlinear.josephson_rcsj` and
`nonlinear.kinetic_inductor` catalog models with `load_model_catalog()`, SPICE
decks and `run_netlist`.
"""
module SuperconductingDevices

using CircuitDynamics
using CircuitDynamics: check_real, check_integer, declared_values, parameter_table, primal_value,
    AbstractTransientEvent
import CircuitDynamics: hb_backend_descriptor, lc_section_descriptor, solve_inductor_attachments,
    event_count, event_device, event_guards!, event_apply!, event_initialize!, event_freeze!,
    event_state, event_state!, event_guard_scale
using StaticArrays: SVector, SMatrix

# Coordinate and equation quantities of two-terminal constitutive branches.
const _VOLTAGE = ConstitutiveQuantity("voltage", :voltage, :volt)
const _CURRENT = ConstitutiveQuantity("current", :current, :ampere)
const _CHARGE = ConstitutiveQuantity("charge", :charge, :coulomb)
const _FLUX = ConstitutiveQuantity("flux", :flux, :weber)

# Catalog entries, declared next to each model and registered with the
# CircuitDynamics model catalog (catalog `:superconducting`) when the package
# is loaded: registrations made while precompiling are not saved.
const _CATALOG = Tuple{Function,String,NamedTuple}[]
_declare_catalog!(factory::Function, definition::String; fields...) =
    push!(_CATALOG, (factory, definition, NamedTuple(fields)))

function _register_catalog!()
    for (factory, definition, fields) in _CATALOG
        register_catalog_model!(factory, definition; catalog=:superconducting, fields...)
    end
    return nothing
end

# Small helpers with the semantics of the CircuitDynamics netlist conventions.
_law_value(law::Real, t) = Float64(law)
_law_value(law, t) = law(t)
_td_close(a, b) = abs(a-b) <= 8eps(max(abs(a), abs(b)))

function _token_name(value, description)
    name = lowercase(string(value))
    !isempty(name) && !any(isspace, name) ||
        throw(ArgumentError("$description must be a nonempty token"))
    return name
end

# Name-to-value overrides with case-insensitive netlist names.
function _name_overrides(overrides, names, description)
    overrides isa AbstractDict || throw(ArgumentError("$description must be a name-to-value dictionary"))
    normalized = Dict(lowercase(string(name)) => value for (name, value) in overrides)
    length(normalized) == length(overrides) || throw(ArgumentError("duplicate $description names"))
    for name in keys(normalized)
        name in names || throw(ArgumentError("unknown $description name '$name'"))
    end
    return normalized
end

include("josephson.jl")
include("kinetic_inductor.jl")
include("compact_nanowire.jl")
include("moving_boundary.jl")
include("hotspot.jl")
include("event_devices.jl")
include("nanowire_simulation.jl")

function __init__()
    _register_catalog!()
end

end
