_nl_instance_capable(m,analysis) = analysis in m.definition.capabilities ||
    (m.implementation isa MetaComponent && analysis in (:dc,:hb) && :linear_hb in m.definition.capabilities) ||
    (m.implementation isa RealMultiport && analysis == :dc && :ac in m.definition.capabilities)
# Frequency-domain `LinearBlock`s have no time-domain realization.
_nl_capabilities(instances; frequency_blocks::Bool=false) =
    Symbol[a for a in (:dc,:ac,:td,:hb) if all(m -> _nl_instance_capable(m,a), instances) &&
        !(frequency_blocks && a == :td)]
function _nl_capability(c,analysis)
    analysis == :td && hasproperty(c,:linear_blocks) && !isempty(c.linear_blocks) &&
        throw(ArgumentError("frequency-domain LinearBlocks have no transient realization; use " *
            "LinearStateSpaceBlock/state_space_instance (or vector_fit + state_space) for TD"))
    capable = hasproperty(c,:capabilities) ? analysis in c.capabilities :
        all(m->_nl_instance_capable(m,analysis),c.instances)
    capable || throw(ArgumentError("one catalog instance does not declare $analysis capability"))
end
function _nl_static_sources(c,overrides,field)
    elements = filter(e->e.kind in (:I,:V),c.netlist.elements)
    values = _transient_overrides(overrides,getfield.(elements,:name),"source")
    result = Dict{String,Float64}()
    for e in elements
        value = get(values,e.name,getfield(e,field))
        result[e.name] = _transient_real(value,"DC source $(e.name)")
    end
    return result
end
function _nl_rhs(c,values)
    rhs = zeros(length(c.unknown_names))
    for (name,value) in values
        rhs .+= c.source_stamps[name].*value
    end
    all(isfinite,rhs) || throw(DomainError(rhs,"source overflow"))
    return rhs
end
function _nl_guess(c,initial)
    initial === nothing && return zeros(length(c.unknown_names))
    initial isa NonlinearOperatingPoint && (initial = initial.state)
    if initial isa AbstractDict
        values = _transient_overrides(initial,c.unknown_names,"unknown")
        return [_transient_real(get(values,name,0.0),"initial $name") for name in c.unknown_names]
    end
    initial isa AbstractVector{<:Real} && length(initial)==length(c.unknown_names) ||
        throw(DimensionMismatch("initial guess must be a full real MNA vector or named unknown mapping"))
    return [_transient_real(v,"initial guess") for v in initial]
end
function _nl_stationary_branch(c,x)
    for b in c.blocks
        _branch_stationary_check(b.instance.implementation, b, x)
    end
end
