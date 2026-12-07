export ModelAssembly

# Definitions/instances also carry N-terminal device terminals;
# immutable `TerminalDevice` realizations are shared.
_copy_model_definition(d) = _model_definition_snapshot(d)
function _copy_model_instance(m)
    implementation = m.implementation isa RealMultiport ? _copy_multiport(m.implementation) :
        m.implementation isa BranchConstitutive ? _copy_constitutive(m.implementation) :
        m.implementation isa TerminalDevice ? m.implementation :
        MetaComponent(m.implementation.name, m.implementation.pins, m.implementation.body;
            parameters=m.implementation.parameters, symbol=m.implementation.symbol,
            reducible=m.implementation.reducible)
    return ModelInstance(m.name, _copy_model_definition(m.definition), copy(m.parameters),
        copy(m.ports), implementation, m.reservoir, m.reduce, copy(m.terminals))
end

"""Owned catalog instances plus a genuine flattened primitive netlist, never fabricated loads."""
struct ModelAssembly
    registry::ModelRegistry
    base::Union{Nothing,Netlist}
    instances::Vector{ModelInstance}
    function ModelAssembly(registry::ModelRegistry, base=nothing; instances=ModelInstance[])
        base === nothing || base isa Union{Netlist,HierarchicalNetlist} ||
            throw(ArgumentError("assembly base must be a netlist or hierarchy"))
        snapshot = base === nothing ? nothing : flatten_netlist(base)
        models = [_copy_model_instance(m) for m in instances]
        allunique([m.name for m in models]) || throw(ArgumentError("duplicate model instance names"))
        !isempty(models) || snapshot !== nothing || throw(ArgumentError("assembly is empty"))
        library = ComponentLibrary(collect(values(registry.components.components)))
        definitions = Dict(key => _copy_model_definition(value) for (key, value) in registry.definitions)
        new(ModelRegistry(registry.schema_version, definitions, library), snapshot, models)
    end
end
