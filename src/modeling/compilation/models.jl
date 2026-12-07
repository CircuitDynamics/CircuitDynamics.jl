export compile_models

function _meta_model_instance(instance)
    bindings = Dict{String,String}()
    for (declared, actual) in zip(instance.definition.ports, instance.ports)
        for (pin, node) in ((declared.positive, actual.positive), (declared.negative, actual.negative))
            haskey(bindings, pin) && bindings[pin] != node &&
                throw(ArgumentError("inconsistent shared meta pin binding"))
            bindings[pin] = node
        end
    end
    return ComponentInstance(instance.name, instance.implementation, bindings;
        parameters=instance.parameters,
        reduce=instance.definition.reducible && instance.implementation.reducible ? instance.reduce : false)
end

"""
    compile_models(assembly; simplify=false, keep=String[])

Lower actual meta primitives and real multiports into one owned joint-analysis
descriptor. `simplify=true` (opt-in) first applies the exact
[`simplify_netlist`](@ref) to the base netlist, keeping every node bound to a
model instance plus the `keep` nodes/elements; nodes and elements removed by
the simplification are then absent from the compiled circuit (use
`simplify_netlist` + `reconstruct` directly to recover them).
"""
function compile_models(assembly::ModelAssembly; simplify::Bool=false, keep=String[])
    simplify && return compile_models(_simplified_assembly(assembly, keep))
    isempty(keep) || throw(ArgumentError("keep is only meaningful with simplify=true"))
    any(m -> m.implementation isa Union{BranchConstitutive,TerminalDevice}, assembly.instances) &&
        return compile_nonlinear(assembly)
    instances = [_copy_model_instance(m) for m in assembly.instances]
    meta = [m for m in instances if m.implementation isa MetaComponent]
    base = assembly.base
    elements = base === nothing ? NetlistElement[] : copy(base.elements)
    ports = base === nothing ? NetlistPort[] : copy(base.ports)
    if !isempty(meta)
        hierarchy = HierarchicalNetlist([_meta_model_instance(m) for m in meta];
            components=assembly.registry.components)
        append!(elements, flatten_netlist(hierarchy).elements)
    end
    allunique([e.name for e in elements]) || throw(ArgumentError("duplicate assembled primitive names"))
    primitive = isempty(elements) ? nothing : compile_netlist(Netlist(elements; ports))
    nodes = primitive === nothing ? String[] : copy(primitive.nodes)
    branches = primitive === nothing ? String[] : copy(primitive.branches)
    rf = [m for m in instances if m.implementation isa RealMultiport]
    for instance in rf, port in instance.ports, node in (port.positive, port.negative)
        node == "0" || node in nodes || push!(nodes, node)
    end
    node_count, branch_count = length(nodes), length(branches)
    port_count = sum(length(m.ports) for m in rf; init=0)
    state_count = sum(size(m.implementation.A, 1) for m in rf; init=0)
    dimension = node_count + branch_count + port_count + state_count
    dimension > 0 || throw(ArgumentError("assembly has no electrical unknowns"))
    K, E = zeros(dimension, dimension), zeros(dimension, dimension)
    sources = Dict{String,Vector{Float64}}()
    if primitive !== nothing
        original_nodes = length(primitive.nodes)
        indices = vcat(collect(1:original_nodes), node_count .+ collect(1:branch_count))
        K[indices, indices] .= primitive.K
        E[indices, indices] .= primitive.E
        for (name, stamp) in primitive.source_stamps
            owned = zeros(dimension)
            owned[indices] .= stamp
            sources[name] = owned
        end
    end
    unknown_names = vcat(["v:$node" for node in nodes], ["i:$branch" for branch in branches])
    unknown_kinds = vcat(fill(:voltage, node_count), fill(:branch_current, branch_count))
    blocks = _ModelBlock[]
    next_port, next_state = node_count + branch_count, node_count + branch_count + port_count
    for instance in rf
        model = instance.implementation
        p, n = length(instance.ports), size(model.A, 1)
        currents, states = collect(next_port .+ (1:p)), collect(next_state .+ (1:n))
        next_port += p
        next_state += n
        incidence = hcat([_incidence(nodes, port.positive, port.negative, dimension) for port in instance.ports]...)
        incoming = Diagonal(1 ./ (2 .* sqrt.(model.references))) * transpose(incidence)
        outgoing = copy(incoming)
        incoming[:, currents] .+= Diagonal(sqrt.(model.references) ./ 2)
        outgoing[:, currents] .-= Diagonal(sqrt.(model.references) ./ 2)
        K[:, currents] .+= incidence
        K[currents, :] .+= outgoing - model.D * incoming
        K[currents, states] .-= model.C
        K[states, :] .-= model.B * incoming
        K[states, states] .-= model.A
        E[states, states] .= model.E
        push!(blocks, _ModelBlock(instance, currents, states, incoming, outgoing))
    end
    append!(unknown_names, ["i:$(b.instance.name).$(port.name)" for b in blocks for port in b.instance.ports])
    append!(unknown_kinds, fill(:port_current, port_count))
    append!(unknown_names, ["$(b.instance.name).$name" for b in blocks for name in b.instance.implementation.state_names])
    append!(unknown_kinds, fill(:model_state, state_count))
    storage_rows, storage_names, storage_units = Vector{Float64}[], String[], Symbol[]
    for element in elements
        if element.kind == :C
            push!(storage_rows, _incidence(nodes, element.positive, element.negative, dimension))
            push!(storage_names, element.name)
            push!(storage_units, :volt)
        elseif element.kind == :L
            row = zeros(dimension)
            row[node_count + findfirst(==(element.name), branches)] = 1
            push!(storage_rows, row)
            push!(storage_names, element.name)
            push!(storage_units, :ampere)
        end
    end
    for block in blocks, (j, index) in enumerate(block.states)
        row = zeros(dimension)
        row[index] = 1
        push!(storage_rows, row)
        push!(storage_names, "$(block.instance.name).$(block.instance.implementation.state_names[j])")
        push!(storage_units, block.instance.implementation.state_units[j])
    end
    storage = isempty(storage_rows) ? zeros(0, dimension) : reduce(vcat, transpose.(storage_rows))
    all(isfinite, K) && all(isfinite, E) || throw(ArgumentError("assembled descriptor coefficients overflowed"))
    result = CompiledModelCircuit(_ModelPrimitiveData(copy(elements), ports, base === nothing ? "" : base.title),
        nodes, branches, K, E, sources, instances, blocks, unknown_names, unknown_kinds,
        storage, storage_names, storage_units, all(b -> b.instance.implementation.dissipation !== nothing, blocks),
        ComplexF64[], :unclassified)
    descriptor = _descriptor_split(result, storage)
    dynamics = _descriptor_dynamics(result, descriptor)
    poles = ComplexF64.(eigvals(dynamics.A))
    tolerance = 128eps(Float64) * max(1, maximum(abs, poles; init=0.0))
    stationarity = any(p -> real(p) > tolerance, poles) ? :unstable :
        any(p -> real(p) >= -tolerance, poles) ? :marginal : :stable
    return CompiledModelCircuit(result.netlist, nodes, branches, K, E, sources, instances, blocks,
        unknown_names, unknown_kinds, storage, storage_names, storage_units, result.energy_supported, poles, stationarity)
end
