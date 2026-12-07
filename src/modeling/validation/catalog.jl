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

function _validate_lumped_model(component, library, parameters)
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

"""
    register_model!(registry, definition::ModelDefinition)

Validate and add a model definition under `(id, version)`; duplicates raise.
For N-terminal devices see `register_device!`.
"""
function register_model!(registry::ModelRegistry, definition::ModelDefinition)
    key = (definition.id, definition.version)
    haskey(registry.definitions, key) && throw(ArgumentError("duplicate model ID/version $key"))
    defaults = Dict(p.name => p.default for p in definition.parameters)
    implementation = definition.factory(defaults)
    implementation isa Union{MetaComponent,RealMultiport,BranchConstitutive} ||
        throw(ArgumentError("trusted factories must return MetaComponent, RealMultiport or BranchConstitutive"))
    kinetic_section = implementation isa BranchConstitutive &&
        implementation.kernel isa _KineticInductorKernel && implementation.energy==:lossless
    definition.reducible && !(implementation isa MetaComponent || kinetic_section) &&
        throw(ArgumentError("TD reduction eligibility supports passive primitive metas and trained lossless kinetic sections only; other constitutive/RF wave models must be retained"))
    if implementation isa MetaComponent
        definition.energy == :lumped_passive || throw(ArgumentError("meta primitives require lumped-passive metadata"))
        pins = Set(vcat([p.positive for p in definition.ports], [p.negative for p in definition.ports]))
        pins == Set(implementation.pins) || throw(ArgumentError("meta pins do not match catalog oriented ports"))
        Set(keys(implementation.parameters)) == Set(keys(defaults)) ||
            throw(ArgumentError("meta defaults must match catalog parameters"))
        _validate_lumped_model(implementation, registry.components, defaults)
        haskey(registry.components.components, implementation.name) ||
            register_component!(registry.components, implementation)
    elseif implementation isa BranchConstitutive
        length(definition.ports) == 1 || throw(ArgumentError("constitutive IR supports one oriented branch port"))
        implementation.energy == definition.energy || throw(ArgumentError("constitutive energy metadata disagrees"))
        :linear_hb in definition.capabilities && throw(ArgumentError("nonlinear models cannot promise linear_hb"))
        constitutive_values(implementation, zeros(length(implementation.coordinates)))
    else
        implementation.energy == definition.energy || throw(ArgumentError("energy metadata disagrees with realization"))
        length(definition.ports) == length(implementation.references) ||
            throw(DimensionMismatch("catalog ports disagree with realization"))
        any(cap -> cap in (:ac, :linear_hb), definition.capabilities) && !implementation.stable &&
            throw(ArgumentError("stationary capabilities require a certified stable realization"))
    end
    registry.definitions[key] = ModelDefinition(definition.id, definition.version, definition.factory;
        description=definition.description, parameters=definition.parameters, ports=definition.ports,
        capabilities=definition.capabilities, validity=definition.validity,
        energy=definition.energy, noise=definition.noise, reducible=definition.reducible)
    return registry
end
