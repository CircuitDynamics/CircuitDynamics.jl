export register_model!

function _model_psd(matrix, description)
    isempty(matrix) && return nothing
    isapprox(matrix, transpose(matrix); rtol=1e-12, atol=0) ||
        throw(ArgumentError("$description must be symmetric"))
    scale = maximum(abs, matrix)
    tolerance = 128eps(Float64) * size(matrix, 1) * scale
    minimum(eigvals(Symmetric(matrix))) >= -tolerance ||
        throw(ArgumentError("$description must be positive semidefinite"))
    return nothing
end

# Validations of primitive-only bodies (R/L/C cards, no X instances: the
# result depends only on the component and its parameter values) are memoized,
# so instantiating many identical catalog primitives elaborates one of them.
const _LUMPED_VALIDATED = Set{Any}()
const _LUMPED_VALIDATED_LOCK = ReentrantLock()

function _validate_lumped_model(component, library, parameters)
    primitive = _meta_primitive_template(component) !== nothing
    existing = get(library.components, component.name, nothing)
    key = primitive ? (component.name, component.body, Tuple(component.pins),
        sort!(collect(component.parameters)), sort!(collect(parameters)),
        existing === nothing ? nothing : (existing.body, Tuple(existing.pins), sort!(collect(keys(existing.parameters))))) :
        nothing
    if primitive && lock(() -> key in _LUMPED_VALIDATED, _LUMPED_VALIDATED_LOCK)
        return nothing
    end
    _validate_lumped_model_uncached(component, library, parameters)
    primitive && lock(_LUMPED_VALIDATED_LOCK) do
        length(_LUMPED_VALIDATED) >= 10_000 && empty!(_LUMPED_VALIDATED)
        push!(_LUMPED_VALIDATED, key)
    end
    return nothing
end

function _validate_lumped_model_uncached(component, library, parameters)
    pins = [j == length(component.pins) ? "0" : "verify_$pin" for (j, pin) in enumerate(component.pins)]
    local_library = ComponentLibrary(collect(values(library.components)))
    if haskey(local_library.components, component.name)
        existing = local_library.components[component.name]
        existing.pins == component.pins && existing.body == component.body &&
            Set(keys(existing.parameters)) == Set(keys(component.parameters)) ||
            throw(ArgumentError("versioned meta models need distinct names for different electrical bodies"))
    else
        register_component!(local_library, component)
    end
    netlist = flatten_netlist(HierarchicalNetlist(
        [ComponentInstance("xverify", component, pins; parameters)]; components=local_library))
    any(_netlist_has_excitation, netlist.elements) &&
        throw(ArgumentError("lumped-passive catalog models cannot hide independent source excitation"))
    return local_library
end

# ---------------------------------------------------------------------------
# One registration path for every realization kind. A trusted factory returns a
# `MetaComponent` (lumped primitive subcircuit), `BranchConstitutive` (two-node
# branch law), `RealMultiport` (power-wave RF block) or `TerminalDevice`
# (N-terminal device); each kind contributes only its specific checks.

const _REALIZATION_KINDS = "MetaComponent, BranchConstitutive, RealMultiport or TerminalDevice"

_terminal_realization(m) = m isa TerminalDevice

# Kinds whose coordinates TD reduction may project: passive primitive metas and
# trained lossless kinetic sections.
_realization_reducible(m) = false
_realization_reducible(::MetaComponent) = true
_realization_reducible(m::BranchConstitutive) = m.kernel isa _KineticInductorKernel && m.energy == :lossless

# Definition-time checks of the default realization (per kind).
_check_definition_realization(m, d, defaults, registry) =
    throw(ArgumentError("trusted factories must return $_REALIZATION_KINDS"))

function _check_definition_realization(m::MetaComponent, d, defaults, registry)
    d.energy == :lumped_passive || throw(ArgumentError("meta primitives require lumped-passive metadata"))
    pins = Set(vcat([p.positive for p in d.ports], [p.negative for p in d.ports]))
    pins == Set(m.pins) || throw(ArgumentError("meta pins do not match catalog oriented ports"))
    Set(keys(m.parameters)) == Set(keys(defaults)) ||
        throw(ArgumentError("meta defaults must match catalog parameters"))
    _validate_lumped_model(m, registry.components, defaults)
    haskey(registry.components.components, m.name) || register_component!(registry.components, m)
    return nothing
end

function _check_definition_realization(m::BranchConstitutive, d, defaults, registry)
    length(d.ports) == 1 || throw(ArgumentError("constitutive IR supports one oriented branch port"))
    m.energy == d.energy || throw(ArgumentError("constitutive energy metadata disagrees"))
    :linear_hb in d.capabilities && throw(ArgumentError("nonlinear models cannot promise linear_hb"))
    constitutive_values(m, zeros(length(m.coordinates)))
    return nothing
end

function _check_definition_realization(m::RealMultiport, d, defaults, registry)
    m.energy == d.energy || throw(ArgumentError("energy metadata disagrees with realization"))
    length(d.ports) == length(m.references) || throw(DimensionMismatch("catalog ports disagree with realization"))
    any(cap -> cap in (:ac, :linear_hb), d.capabilities) && !m.stable &&
        throw(ArgumentError("stationary capabilities require a certified stable realization"))
    return nothing
end

function _check_definition_realization(m::TerminalDevice, d, defaults, registry)
    length(m.terminals) == length(d.terminals) ||
        throw(DimensionMismatch("definition terminals disagree with the device realization"))
    m.energy == d.energy || throw(ArgumentError("device energy metadata disagrees with the definition"))
    :linear_hb in d.capabilities && throw(ArgumentError("nonlinear devices cannot promise linear_hb"))
    return nothing
end

"""
Validate a definition's default realization without registering it (shared by
`register_model!`, catalog loading and `device_instance`); returns it.
"""
function _check_model_definition(definition::ModelDefinition, registry=nothing)
    defaults = Dict(p.name => p.default for p in definition.parameters)
    implementation = definition.factory(defaults)
    device = isempty(definition.ports)
    device == _terminal_realization(implementation) || throw(ArgumentError(device ?
        "device factories (definitions with terminals) must return a TerminalDevice" :
        "trusted factories of port definitions must return $_REALIZATION_KINDS other than TerminalDevice"))
    definition.reducible && !_realization_reducible(implementation) && throw(ArgumentError(
        "TD reduction eligibility supports passive primitive metas and trained lossless kinetic sections only; " *
        "other constitutive, RF wave and N-terminal device models must be retained"))
    _check_definition_realization(implementation, definition, defaults, registry)
    return implementation
end

"""
    register_model!(registry, definition::ModelDefinition)

Validate and add a model definition under `(id, version)`; duplicates raise.
One path for every realization kind (meta primitive, branch law, RF multiport,
N-terminal device; `register_device!` builds device definitions from `@device`).
"""
function register_model!(registry::ModelRegistry, definition::ModelDefinition)
    key = (definition.id, definition.version)
    haskey(registry.definitions, key) && throw(ArgumentError("duplicate model ID/version $key"))
    _check_model_definition(definition, registry)
    registry.definitions[key] = _model_definition_snapshot(definition)
    return registry
end
