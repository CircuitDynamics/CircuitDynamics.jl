function node_voltage(r::Union{NonlinearFrequencyResult,NonlinearTransientResult,NonlinearHBResult},
                      positive,negative="0")
    a = _incidence(r.circuit.nodes,_node_name(positive),_node_name(negative),size(r.state,1))
    return vec(a'*r.state)
end
function node_voltage(r::NonlinearOperatingPoint,positive,negative="0")
    return dot(_incidence(r.circuit.nodes,_node_name(positive),_node_name(negative),length(r.state)),r.state)
end
function model_state(r::Union{NonlinearOperatingPoint,NonlinearFrequencyResult,NonlinearTransientResult,NonlinearHBResult},name)
    key=lowercase(string(name))
    index=findfirst(==(key),r.circuit.unknown_names)
    index===nothing && throw(ArgumentError("unknown physical MNA coordinate $name"))
    return r.state isa AbstractVector ? r.state[index] : vec(copy(r.state[index,:]))
end
branch_current(r::NonlinearTransientResult,name) =
    haskey(r.currents,lowercase(string(name))) ? copy(r.currents[lowercase(string(name))]) :
    throw(ArgumentError("unknown branch $name"))
function branch_current(r::Union{NonlinearOperatingPoint,NonlinearFrequencyResult,NonlinearHBResult},name)
    c,key=r.circuit,lowercase(string(name))
    b=findfirst(b->b.instance.name==key,c.blocks)
    if b!==nothing
        index=c.blocks[b].current
        return r.state isa AbstractVector ? r.state[index] : vec(copy(r.state[index,:]))
    end
    e=findfirst(e->e.name==key,c.netlist.elements)
    e===nothing && throw(ArgumentError("unknown branch $name"))
    element=c.netlist.elements[e]
    if element.kind in (:V,:L)
        return model_state(r,"i:$key")
    elseif element.kind==:R
        return node_voltage(r,element.positive,element.negative)./element.value
    elseif element.kind==:I
        return r isa NonlinearHBResult ? copy(r.problem.sources[key]) : r.sources[key]
    elseif element.kind in (:E,:G,:F,:H,:K)
        return _controlled_current(c,element,r.state)
    elseif r isa NonlinearOperatingPoint
        return 0.0
    end
    frequencies = r isa NonlinearHBResult ? (0:r.problem.harmonics).*r.f0 : r.frequency.hz
    return 2π*im.*frequencies.*element.value.*node_voltage(r,element.positive,element.negative)
end
model_noise(::BranchConstitutive) = throw(ArgumentError("constitutive noise is unsupported; no noise is inferred"))
model_waves(::Union{NonlinearOperatingPoint,NonlinearFrequencyResult,NonlinearTransientResult,NonlinearHBResult},args...) =
    throw(ArgumentError("nonlinear branch IR uses physical voltage/current, not RF wave mixing"))
