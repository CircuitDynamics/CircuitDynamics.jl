export model_waves, model_state, model_power

function node_voltage(result::Union{ModelFrequencyResult,ModelTransientResult}, positive, negative="0")
    a = _incidence(result.circuit.nodes, _node_name(positive), _node_name(negative), size(result.state, 1))
    return vec(transpose(a)*result.state)
end
"""
Current of a controlled source (E/G/F/H) from positive to negative terminal,
for every column of `state` (vector input gives a scalar). E/H use their branch
unknowns, G `gm*(vc⁺-vc⁻)`, F `gain*i_ctrl`. K couplings have no current.
"""
function _controlled_current(circuit, element, state)
    row(name) = length(circuit.nodes) + findfirst(==(name), circuit.branches)
    take(i) = state isa AbstractVector ? state[i] : vec(state[i, :])
    if element.kind in (:E, :H)
        return copy(take(row(element.name)))
    elseif element.kind == :F
        return element.value .* take(row(element.control_source))
    elseif element.kind == :G
        difference = _incidence(circuit.nodes, element.control_positive, element.control_negative, size(state, 1))
        value = state isa AbstractVector ? dot(difference, state) : vec(transpose(difference) * state)
        return element.value .* value
    elseif element.kind == :K
        throw(ArgumentError("mutual coupling $(element.name) has no branch current; query the coupled inductors"))
    end
    throw(ArgumentError("element $(element.name) of kind $(element.kind) is not a controlled source"))
end

function branch_current(result::ModelFrequencyResult, name)
    key = lowercase(string(name))
    element = findfirst(e -> e.name == key, result.circuit.netlist.elements)
    element === nothing && throw(ArgumentError("unknown primitive element $name"))
    e = result.circuit.netlist.elements[element]
    if e.kind in (:L, :V)
        return copy(vec(result.state[length(result.circuit.nodes) + findfirst(==(key), result.circuit.branches), :]))
    elseif e.kind == :R
        return node_voltage(result, e.positive, e.negative) ./ e.value
    elseif e.kind == :C
        return 2pi*im .* result.frequency.hz .* e.value .* node_voltage(result, e.positive, e.negative)
    elseif e.kind in (:E, :G, :F, :H, :K)
        return _controlled_current(result.circuit, e, result.state)
    end
    return copy(result.sources[key])
end
function branch_current(result::ModelTransientResult, name)
    key = lowercase(string(name))
    haskey(result.currents, key) || throw(ArgumentError("unknown primitive element $name"))
    return copy(result.currents[key])
end
function _model_block(circuit, name)
    key = lowercase(string(name))
    index = findfirst(b -> b.instance.name == key, circuit.blocks)
    index === nothing && throw(ArgumentError("unknown RF model instance $name"))
    return circuit.blocks[index]
end

"""
Return oriented voltage/current, sqrt(watt) incoming/outgoing waves, and fixed
reference for a named RF port. Current is positive entering the device.
"""
function model_waves(result::Union{ModelFrequencyResult,ModelTransientResult}, instance, port)
    block = _model_block(result.circuit, instance)
    key = lowercase(string(port))
    index = findfirst(p -> p.name == key, block.instance.ports)
    index === nothing && throw(ArgumentError("unknown model port $port"))
    p = block.instance.ports[index]
    return (; voltage=node_voltage(result, p.positive, p.negative),
        current=copy(vec(result.state[block.currents[index], :])),
        incoming=vec(transpose(block.incoming[index, :])*result.state),
        outgoing=vec(transpose(block.outgoing[index, :])*result.state),
        reference=p.reference)
end

"""Owned declared model-state×sample matrix; ideal memoryless models have zero rows."""
model_state(result::Union{ModelFrequencyResult,ModelTransientResult}, instance) =
    copy(result.state[_model_block(result.circuit, instance).states, :])

"""RF power entering, explicit reservoir supply and certified dissipation, in watts."""
function model_power(result::ModelTransientResult, instance)
    block = _model_block(result.circuit, instance)
    terms = [_model_energy_terms(block, result.state[:, j]) for j in axes(result.state, 2)]
    return (; rf=[x.rf for x in terms], reservoir=block.instance.reservoir,
        supply=block.instance.implementation.dissipation === nothing ? nothing : [x.supply for x in terms],
        dissipation=block.instance.implementation.dissipation === nothing ? nothing : [x.dissipated for x in terms])
end

"""
Per-frequency average powers using the result's peak/DC/Fourier normalization.
`average` sums harmonic contributions only for Fourier results, or returns the
single-frequency value; it is `nothing` for an unrelated AC frequency sweep.
"""
function model_power(result::ModelFrequencyResult, instance)
    block = _model_block(result.circuit, instance)
    incoming, outgoing = block.incoming*result.state, block.outgoing*result.state
    factors = result.convention == :peak ? fill(0.5, length(result.frequency)) :
        result.convention == :dc ? ones(length(result.frequency)) : vcat(1.0, fill(2.0, length(result.frequency)-1))
    rf = factors .* vec(sum(abs2, incoming; dims=1) - sum(abs2, outgoing; dims=1))
    model = block.instance.implementation
    supply = model.dissipation === nothing ? nothing :
        [factors[k]*real(dot(incoming[:, k], model.supply*incoming[:, k])) for k in eachindex(factors)]
    coordinates = vcat(result.state[block.states, :], incoming)
    dissipation = model.dissipation === nothing ? nothing :
        [factors[k]*real(dot(coordinates[:, k], model.dissipation*coordinates[:, k])) for k in eachindex(factors)]
    average = result.convention == :fourier ? sum(rf) : length(rf) == 1 ? only(rf) : nothing
    return (; rf, reservoir=block.instance.reservoir, supply, dissipation,
        convention=result.convention, average)
end
