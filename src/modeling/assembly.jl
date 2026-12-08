export ModelAssembly

# Definitions/instances also carry N-terminal device terminals;
# immutable `TerminalDevice` realizations are shared.
_copy_model_definition(d) = _model_definition_snapshot(d)

# Owned snapshots shared by the instances of one owner (an assembly or a compiled
# circuit): instances of the same definition/meta realization (structurally
# equal, typically thousands of catalog instances) reference one owned copy
# instead of one copy each. Per-instance data (parameters, ports, terminals)
# is still copied.
mutable struct _SnapshotMemo
    definitions::Dict{Tuple{String,Int},ModelDefinition}
    components::Dict{String,MetaComponent}
    # Last (source => snapshot) pairs: consecutive instances usually share one
    # source object, recognized by identity without hashing or comparing.
    definition_source::Union{Nothing,ModelDefinition}
    definition::Union{Nothing,ModelDefinition}
    component_source::Union{Nothing,MetaComponent}
    component::Union{Nothing,MetaComponent}
end
_SnapshotMemo() = _SnapshotMemo(Dict{Tuple{String,Int},ModelDefinition}(), Dict{String,MetaComponent}(),
    nothing, nothing, nothing, nothing)

_same_definition(a::ModelDefinition, b::ModelDefinition) = a === b ||
    (a.factory === b.factory && a.id == b.id && a.version == b.version && a.description == b.description &&
     a.parameters == b.parameters && a.ports == b.ports && a.capabilities == b.capabilities &&
     a.validity == b.validity && a.energy === b.energy && a.noise === b.noise &&
     a.reducible == b.reducible && a.terminals == b.terminals &&
     a.required_terminals == b.required_terminals)
_same_component(a::MetaComponent, b::MetaComponent) = a === b ||
    (a.name == b.name && a.pins == b.pins && a.body == b.body && a.parameters == b.parameters &&
     a.symbol == b.symbol && a.reducible == b.reducible)

_copy_model_definition(d::ModelDefinition, ::Nothing) = _copy_model_definition(d)
function _copy_model_definition(d::ModelDefinition, memo::_SnapshotMemo)
    source, last = memo.definition_source, memo.definition
    source !== nothing && last !== nothing && source === d && return last
    key = (d.id, d.version)
    shared = get(memo.definitions, key, nothing)
    snapshot = shared === nothing ? (memo.definitions[key] = _copy_model_definition(d)) :
        _same_definition(shared, d) ? shared : _copy_model_definition(d)
    memo.definition_source, memo.definition = d, snapshot
    return snapshot
end
_copy_meta_component(m::MetaComponent, ::Nothing) = MetaComponent(Val(:snapshot), m)
function _copy_meta_component(m::MetaComponent, memo::_SnapshotMemo)
    source, last = memo.component_source, memo.component
    source !== nothing && last !== nothing && source === m && return last
    shared = get(memo.components, m.name, nothing)
    snapshot = shared === nothing ? (memo.components[m.name] = MetaComponent(Val(:snapshot), m)) :
        _same_component(shared, m) ? shared : MetaComponent(Val(:snapshot), m)
    memo.component_source, memo.component = m, snapshot
    return snapshot
end

function _copy_model_instance(m, memo::Union{Nothing,_SnapshotMemo}=nothing)
    implementation = m.implementation isa RealMultiport ? _copy_multiport(m.implementation) :
        m.implementation isa BranchConstitutive ? _copy_constitutive(m.implementation) :
        m.implementation isa TerminalDevice ? m.implementation :
        _copy_meta_component(m.implementation, memo)
    # Concrete-device definitions (`device_instance`) close over their own device,
    # so they are never shared and are copied directly.
    definition = _copy_model_definition(m.definition, m.implementation isa TerminalDevice ? nothing : memo)
    return ModelInstance(m.name, definition, copy(m.parameters),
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
        memo = _SnapshotMemo()
        models = [_copy_model_instance(m, memo) for m in instances if !(m isa LinearBlock)]
        allunique([m.name for m in models]) || throw(ArgumentError("duplicate model instance names"))
        !isempty(models) || !isempty(blocks) || snapshot !== nothing || throw(ArgumentError("assembly is empty"))
        library = ComponentLibrary(collect(values(registry.components.components)))
        definitions = Dict(key => _copy_model_definition(value) for (key, value) in registry.definitions)
        new(ModelRegistry(registry.schema_version, definitions, library), snapshot, models, blocks)
    end
end
