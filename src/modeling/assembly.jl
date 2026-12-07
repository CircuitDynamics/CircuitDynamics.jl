export ModelAssembly

# Definitions/instances also carry N-terminal device terminals;
# immutable `TerminalDevice` realizations are shared.
_copy_model_definition(d) = _model_definition_snapshot(d)
function _copy_model_instance(m)
    implementation = m.implementation isa RealMultiport ? _copy_multiport(m.implementation) :
        m.implementation isa BranchConstitutive ? _copy_constitutive(m.implementation) :
        m.implementation isa TerminalDevice ? m.implementation :
        MetaComponent(Val(:snapshot), m.implementation)
    return ModelInstance(m.name, _copy_model_definition(m.definition), copy(m.parameters),
        copy(m.ports), implementation, m.reservoir, m.reduce, copy(m.terminals))
end

"""
    ModelAssembly(registry, base=nothing; instances=[])

Owned catalog instances plus a genuine flattened primitive netlist, never
fabricated loads. `instances` holds `ModelInstance`s and frequency-domain
`LinearBlock`s; blocks become part of the compiled circuit (`linear_blocks`)
and are embedded automatically by its DC, AC and HB analyses.
"""
struct ModelAssembly
    registry::ModelRegistry
    base::Union{Nothing,Netlist}
    instances::Vector{ModelInstance}
    linear_blocks::Vector{Any}
    function ModelAssembly(registry::ModelRegistry, base=nothing; instances=ModelInstance[])
        base === nothing || base isa Union{Netlist,HierarchicalNetlist} ||
            throw(ArgumentError("assembly base must be a netlist or hierarchy"))
        snapshot = base === nothing ? nothing : flatten_netlist(base)
        blocks = Any[m for m in instances if m isa LinearBlock]
        models = [_copy_model_instance(m) for m in instances if !(m isa LinearBlock)]
        allunique([m.name for m in models]) || throw(ArgumentError("duplicate model instance names"))
        !isempty(models) || !isempty(blocks) || snapshot !== nothing || throw(ArgumentError("assembly is empty"))
        library = ComponentLibrary(collect(values(registry.components.components)))
        definitions = Dict(key => _copy_model_definition(value) for (key, value) in registry.definitions)
        new(ModelRegistry(registry.schema_version, definitions, library), snapshot, models, blocks)
    end
end
