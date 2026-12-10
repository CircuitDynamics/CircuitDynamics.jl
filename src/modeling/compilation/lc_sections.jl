export LCSection, ReducedLCSection, compile_lc_section, assemble_section_chain

abstract type _AbstractLCSection end

# Cubic kinetic flux law of a section inductor (`lc_section_descriptor`):
# Φ(i) = (Lg+Lk)·i + Lk·i³/(3·I*²); linear L cards are `Lk = 0`.
struct _KineticFluxLaw
    geometric::Float64
    kinetic::Float64
    current_scale::Float64
end

# Current, differential inverse inductance and energy at branch flux `flux`.
function _kinetic_from_flux(k::_KineticFluxLaw,flux)
    total = k.geometric+k.kinetic
    fraction = k.kinetic/total
    current = if iszero(fraction)
        flux/total
    else
        root = sqrt(fraction)
        2k.current_scale/root*sinh(asinh(1.5root*flux/(total*k.current_scale))/3)
    end
    slope = inv(total+k.kinetic*(current/k.current_scale)^2)
    energy = total*current^2/2+k.kinetic*current^2*(current/k.current_scale)^2/4
    all(isfinite,(current,slope,energy)) && slope>0 ||
        throw(DomainError(flux,"kinetic flux inversion overflowed"))
    return (; current,slope,energy)
end

# Section flux law of a lossless constitutive inductor model, or `nothing`.
function _section_flux_law(model)
    model isa BranchConstitutive && model.energy==:lossless || return nothing
    d = lc_section_descriptor(model)
    d === nothing && return nothing
    return _KineticFluxLaw(d.geometric_inductance,d.kinetic_inductance,d.current_scale)
end

"""Explicit passive nodal-flux section. Ports are electrical nodes, not RF loads.
Only positive-definite capacitive storage and linear/kinetic inductors are
supported; nodal flux selects the zero trapped-loop-flux sector."""
struct LCSection <: _AbstractLCSection
    name::String
    nodes::Vector{String}
    ports::Vector{Int}
    C::SparseMatrixCSC{Float64,Int}
    G::SparseMatrixCSC{Float64,Int}
    stiffness::SparseMatrixCSC{Float64,Int}
    incidence::SparseMatrixCSC{Float64,Int}
    kernels::Vector{_KineticFluxLaw}
    branch_names::Vector{String}
    weights::Vector{Float64}
    reducible::Bool
end

"""
Trained POD (optionally POD + ECSW) approximation of an `LCSection`, returned by
`train_reduced_section`. `source` is the original full section (restored with
`assemble_section_chain(...; reduction=false)`); `basis` maps reduced flux
coordinates to section node flux (the two ports are retained exactly as the
first columns, `ports == [1, 2]`); `C`, `G`, `stiffness` are the projected
capacitance, conductance and linear stiffness; `incidence`, `kernels`,
`branch_names` and nonnegative `weights` describe the (sampled) kinetic
branches whose weighted energies form the reduced potential. `metadata` holds
`pod_error`, `sampling_error`, `stiffness_error`, orders and branch counts
(training-domain evidence, not a trajectory bound). Use it wherever an
`LCSection` is accepted by `assemble_section_chain` and `solve_transient`.
"""
struct ReducedLCSection <: _AbstractLCSection
    source::LCSection
    basis::Matrix{Float64}
    C::SparseMatrixCSC{Float64,Int}
    G::SparseMatrixCSC{Float64,Int}
    stiffness::SparseMatrixCSC{Float64,Int}
    incidence::SparseMatrixCSC{Float64,Int}
    kernels::Vector{_KineticFluxLaw}
    branch_names::Vector{String}
    weights::Vector{Float64}
    ports::Vector{Int}
    metadata::NamedTuple
end

struct LCSectionChain
    sections::Vector{_AbstractLCSection}
    maps::Vector{Vector{Int}}
    C::SparseMatrixCSC{Float64,Int}
    G::SparseMatrixCSC{Float64,Int}
    stiffness::SparseMatrixCSC{Float64,Int}
    incidence::SparseMatrixCSC{Float64,Int}
    kernels::Vector{_KineticFluxLaw}
    weights::Vector{Float64}
    output_names::Vector{String}
    full_coordinates::Int
end

function _section_incidence(nodes,p,n)
    a = spzeros(length(nodes))
    p == "0" || (a[findfirst(==(p),nodes)] = 1)
    n == "0" || (a[findfirst(==(n),nodes)] = -1)
    return a
end

function _section_spd(matrix,description)
    values = matrix isa SparseMatrixCSC ? nonzeros(matrix) : matrix
    all(isfinite,values) || throw(ArgumentError("$description contains nonfinite coefficients"))
    try
        return cholesky(Symmetric(matrix))
    catch e
        e isa PosDefException || rethrow()
        throw(ArgumentError("$description must be positive definite; algebraic/floating storage is unsupported"))
    end
end

function _section_reachable(nodes,elements,kind,anchors)
    neighbors = Dict(node=>String[] for node in vcat(nodes,["0"]))
    for e in elements
        e.kind==kind || continue
        push!(neighbors[e.positive],e.negative)
        push!(neighbors[e.negative],e.positive)
    end
    visited = Set(anchors)
    queue = collect(anchors)
    for node in queue
        for neighbor in neighbors[node]
            if !(neighbor in visited)
                push!(visited,neighbor)
                push!(queue,neighbor)
            end
        end
    end
    return all(node->node in visited,nodes)
end

"""
    compile_lc_section(netlist; ports, kinetic_inductors=Dict(), name="section",
                       reducible=true)

Extract C, loss G, inductor incidence and energy directly from a source-free
R/L/C netlist. An explicit name-to-model mapping replaces L cards with lossless
kinetic inductors (`KineticInductor` of SuperconductingDevices, or any model
implementing [`CircuitDynamics.lc_section_descriptor`](@ref)); their
zero-current inductance must match. Arbitrary device inference is not
performed. Primitive/section reduction prohibitions are preserved.
"""
function compile_lc_section(input::Netlist; ports,kinetic_inductors=Dict(),
                            name="section",reducible::Bool=true)
    isempty(input.ports) ||
        throw(ArgumentError("section ports must be declared with ports, not loaded RF port cards"))
    all(e->e.kind in (:R,:L,:C),input.elements) ||
        throw(ArgumentError("sections must be source-free RLC; attach drives at retained ports"))
    nodes = unique(vcat(getfield.(input.elements,:positive),getfield.(input.elements,:negative)))
    filter!(!=("0"),nodes)
    labels = _node_name.(collect(ports))
    length(labels)==2 && allunique(labels) && all(p->p in nodes,labels) ||
        throw(ArgumentError("a chain section requires two distinct known non-ground ports"))
    _section_reachable(nodes,input.elements,:C,["0"]) ||
        throw(ArgumentError("section capacitance must be grounded and nonsingular; floating capacitor storage is unsupported"))
    _section_reachable(nodes,input.elements,:L,vcat(labels,["0"])) ||
        throw(ArgumentError("every interior node must have an inductive path to a retained port or ground"))
    replacements = _transient_overrides(kinetic_inductors,
        [e.name for e in input.elements if e.kind==:L],"kinetic inductor")
    n = length(nodes)
    C,G,K = spzeros(n,n),spzeros(n,n),spzeros(n,n)
    incidence = SparseVector{Float64,Int}[]
    kernels = _KineticFluxLaw[]
    names = String[]
    for e in input.elements
        a = _section_incidence(nodes,e.positive,e.negative)
        if e.kind == :C
            C += e.value*(a*a')
        elseif e.kind == :R
            G += inv(e.value)*(a*a')
        else
            model = get(replacements,e.name,nothing)
            kernel = if model === nothing
                _KineticFluxLaw(e.value,0.0,1.0)
            else
                law = _section_flux_law(model)
                law === nothing &&
                    throw(ArgumentError("$(e.name) replacement must be a KineticInductor (a lossless model implementing lc_section_descriptor)"))
                isapprox(law.geometric+law.kinetic,e.value;rtol=1e-12,atol=0) ||
                    throw(ArgumentError("$(e.name) L card disagrees with zero-current kinetic inductance"))
                law
            end
            if iszero(kernel.kinetic)
                K += inv(kernel.geometric)*(a*a')
            else
                push!(incidence,a); push!(kernels,kernel); push!(names,e.name)
            end
        end
    end
    all(isfinite,nonzeros(G)) && all(isfinite,nonzeros(K)) ||
        throw(ArgumentError("section loss/stiffness stamps overflowed"))
    _section_spd(C,"section capacitance")
    A = isempty(incidence) ? spzeros(0,n) : sparse(reduce(hcat,incidence)')
    return LCSection(_meta_name(name,"section name"),nodes,
        [findfirst(==(p),nodes) for p in labels],C,G,K,A,kernels,names,
        ones(length(kernels)),reducible && all(e->e.reducible,input.elements))
end

compile_lc_section(input::Union{HierarchicalNetlist,AbstractString};kwargs...) =
    compile_lc_section(flatten_netlist(input isa AbstractString ? parse_netlist(input) : input);kwargs...)
compile_lc_section(input;kwargs...) =
    throw(ArgumentError("compile_lc_section accepts a source-free netlist, hierarchy or kinetic ModelAssembly"))

"""Extract kinetic ModelAssembly instances without running dense MNA compilation.
Only kinetic inductor models (`lc_section_descriptor`, e.g. `KineticInductor`)
are accepted. Definition/instance reduction eligibility remains authoritative."""
function compile_lc_section(assembly::ModelAssembly;ports,name="section",reducible::Bool=true)
    assembly.base===nothing || isempty(assembly.base.ports) ||
        throw(ArgumentError("section extraction does not discard or interpret loaded RF port cards"))
    elements = assembly.base === nothing ? NetlistElement[] : copy(assembly.base.elements)
    replacements = Dict{String,BranchConstitutive}()
    permitted = reducible
    for instance in assembly.instances
        model = instance.implementation
        k = _section_flux_law(model)
        k === nothing &&
            throw(ArgumentError("section model extraction supports KineticInductor only"))
        port = only(instance.ports)
        label = "l_"*instance.name
        push!(elements,NetlistElement(label,:L,port.positive,port.negative;
            value=k.geometric+k.kinetic,
            reducible=instance.definition.reducible && instance.reduce!==false))
        replacements[label] = model
        permitted &= instance.definition.reducible && instance.reduce!==false
    end
    return compile_lc_section(Netlist(elements);ports,kinetic_inductors=replacements,
        name,reducible=permitted)
end

function _section_scatter(matrix,map,n)
    i,j,v = findnz(matrix)
    return sparse(map[i],map[j],v,n,n)
end

"""
Wire two-port sections by sharing boundary flux/voltage coordinates and adding
their capacitive/loss stamps. A supplied reduced model can be explicitly reverted
to its source, including per-instance reduction=false in the policy vector.
"""
function assemble_section_chain(sections;reduction=true)
    list = collect(sections)
    !isempty(list) && all(s->s isa _AbstractLCSection,list) ||
        throw(ArgumentError("provide at least one compiled LC section"))
    flags = reduction isa Bool ? fill(reduction,length(list)) : collect(reduction)
    length(flags)==length(list) && all(f->f isa Bool,flags) ||
        throw(ArgumentError("reduction must be boolean or one boolean per section instance"))
    chosen = _AbstractLCSection[
        s isa ReducedLCSection && !flag ? s.source : s for (s,flag) in zip(list,flags)]
    for s in chosen
        s isa ReducedLCSection && !s.source.reducible &&
            throw(ArgumentError("section definition forbids reduction"))
    end
    dimension = length(chosen)+1
    maps = Vector{Int}[]
    for (j,s) in enumerate(chosen)
        map = zeros(Int,size(s.C,1))
        map[s.ports] = [j,j+1]
        for k in eachindex(map)
            if iszero(map[k])
                dimension+=1
                map[k]=dimension
            end
        end
        push!(maps,map)
    end
    C,G,K = spzeros(dimension,dimension),spzeros(dimension,dimension),spzeros(dimension,dimension)
    ai,aj,av = Int[],Int[],Float64[]
    kernels,weights = _KineticFluxLaw[],Float64[]
    offset = 0
    for (s,map) in zip(chosen,maps)
        C += _section_scatter(s.C,map,dimension)
        G += _section_scatter(s.G,map,dimension)
        K += _section_scatter(s.stiffness,map,dimension)
        i,j,v = findnz(s.incidence)
        append!(ai,i .+ offset); append!(aj,map[j]); append!(av,v)
        append!(kernels,s.kernels); append!(weights,s.weights)
        offset+=length(s.kernels)
    end
    _section_spd(C,"assembled capacitance")
    names = vcat(["left"],["junction:$j" for j in 1:length(chosen)-1],["right"])
    full = length(chosen)+1+sum(
        size(s isa ReducedLCSection ? s.source.C : s.C,1)-2 for s in chosen)
    return LCSectionChain(chosen,maps,C,G,K,sparse(ai,aj,av,offset,dimension),
        kernels,weights,names,full)
end
