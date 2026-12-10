export TD, ReducedTD, ReductionOptions, ReductionToleranceError
export CompiledTDModel, ReducedTransientResult, compile_td, compile_reduced_td, td_transfer

"""Explicit full physical-coordinate transient compilation (sparse RLC path)."""
struct TD end
"""Explicit projection of eligible passive states; constitutive devices are retained."""
struct ReducedTD end

"""
    ReductionOptions(; rtol=1e-3, atol=1e-6, max_order=64, bandwidth=1e9,
                       validation_points=65)

Tolerance applies to each source/probe transfer entry on a finite sampled band,
including retained nonlinear interface current-to-voltage transfers. An entry's
threshold is `atol + rtol*maximum(abs, full_entry_on_band)`. This is not a global
time-domain or nonlinear-trajectory error certificate. `bandwidth` is in Hz.
`max_order` includes mandatory retained passive coordinates, not device states.
"""
struct ReductionOptions
    rtol::Float64
    atol::Float64
    max_order::Int
    bandwidth::Float64
    validation_points::Int
    function ReductionOptions(; rtol=1e-3, atol=1e-6, max_order=64,
                              bandwidth=1e9, validation_points=65)
        r = _check_real(rtol, "reduction rtol"; minimum=0)
        a = _check_real(atol, "reduction atol"; minimum=0)
        isfinite(r+a) && r+a > 0 ||
            throw(ArgumentError("reduction tolerances must have a finite positive sum"))
        new(r, a, _hb_integer(max_order, "max_order"; minimum=1),
            _check_real(bandwidth, "bandwidth"; minimum=0, strict=true),
            _hb_integer(validation_points, "validation_points"; minimum=3))
    end
end

"""Finite sampled-band validation failed; no reduced model was returned."""
struct ReductionToleranceError <: Exception
    order::Int
    max_order::Int
    error_ratio::Float64
    message::String
end
Base.showerror(io::IO, e::ReductionToleranceError) =
    print(io, e.message, " (order ", e.order, "/", e.max_order,
          ", maximum error/tolerance ", e.error_ratio, ")")

struct _TDRetainedDevice
    instance::ModelInstance
    map::SparseMatrixCSC{Float64,Int}
    rows::Vector{Int}
    current::Int
end

"""
Owned reusable physical RLC descriptor or reduced passive descriptor with exact
constitutive device laws. `M` is physical positive energy storage, never signed
MNA `E`. Only compiled probes are reconstructed. Metadata describes the finite
validation criterion, eligibility, state counts and limitations.
"""
struct CompiledTDModel
    M::Union{Matrix{Float64},SparseMatrixCSC{Float64,Int}}
    K::Union{Matrix{Float64},SparseMatrixCSC{Float64,Int}}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    probes::Vector{Tuple{String,String,String}}
    sources::Vector{NetlistElement{Float64}}
    devices::Vector{_TDRetainedDevice}
    row_scales::Vector{Float64}
    metadata::NamedTuple
end

"""
Result of `solve_transient` on a `CompiledTDModel` (`compile_td`,
`compile_reduced_td`) or `ReducedLinearCircuit`: `outputs` are the compiled
probes by sample `time` (access with `node_voltage`/`branch_current`; other
observables are not reconstructed), `state` the compiled coordinates at the
samples (empty with `save_state=false`), `sources` the source values,
`stored_energy` the passive plus retained-device stored energy, `method`,
`steps`, `refinements`; `metadata` merges the model metadata with solver
counters (`corrector`, `device_evaluations`, `jacobian_factorizations`,
`adaptive`, `rejected_steps`, `device_kernel_evaluations`, `device_bypassed`,
`partition`).
"""
struct ReducedTransientResult
    circuit::CompiledTDModel
    time::Vector{Float64}
    state::Matrix{Float64}
    outputs::Matrix{Float64}
    sources::Dict{String,Vector{Float64}}
    stored_energy::Vector{Float64}
    method::Symbol
    steps::Int
    refinements::Int
    metadata::NamedTuple
end

function _td_input(input)
    if input isa ModelAssembly
        isempty(input.linear_blocks) ||
            throw(ArgumentError("ReducedTD/compile_td has no time-domain realization of frequency-domain LinearBlocks"))
        any(m -> m.implementation isa RealMultiport, input.instances) &&
            throw(ArgumentError("ReducedTD/compile_td supports passive RLC blocks and retained constitutive devices, not RF wave realizations"))
        for m in input.instances
            m.implementation isa Union{MetaComponent,BranchConstitutive} ||
                throw(ArgumentError("ReducedTD/compile_td does not support $(typeof(m.implementation)) instances ($(m.name)) yet"))
        end
        elements = input.base === nothing ? NetlistElement[] : copy(input.base.elements)
        meta = filter(m -> m.implementation isa MetaComponent, input.instances)
        if !isempty(meta)
            append!(elements, flatten_netlist(HierarchicalNetlist(_meta_model_instance.(meta);
                components=input.registry.components)).elements)
        end
        any(m -> m.implementation isa TerminalDevice, input.instances) &&
            throw(ArgumentError("ReducedTD/compile_td does not support N-terminal devices yet; use the full nonlinear TD"))
        devices = [_copy_model_instance(m) for m in input.instances if m.implementation isa BranchConstitutive]
        for m in devices
            :td in m.definition.capabilities || throw(ArgumentError("$(m.name) does not declare TD capability"))
        end
        return Netlist(elements), devices
    elseif input isa CompiledNonlinearCircuit
        isempty(input.linear_blocks) ||
            throw(ArgumentError("ReducedTD/compile_td has no time-domain realization of frequency-domain LinearBlocks"))
        isempty(input.devices) ||
            throw(ArgumentError("ReducedTD/compile_td does not support N-terminal devices yet; use the full nonlinear TD"))
        return Netlist(input.netlist.elements), [_copy_model_instance(b.instance) for b in input.blocks]
    elseif input isa LinearCircuit
        return flatten_netlist(input.netlist), ModelInstance[]
    elseif input isa Union{Netlist,HierarchicalNetlist}
        return flatten_netlist(input), ModelInstance[]
    elseif input isa AbstractString
        return _td_input(read_netlist(input))
    end
    throw(ArgumentError("TD compilation needs a Netlist, hierarchy, ModelAssembly or primitive compiled circuit"))
end

function _td_probes(probes)
    result = Tuple{String,String,String}[]
    for probe in probes
        probe isa Tuple || probe isa AbstractVector ||
            throw(ArgumentError("probes are tuples (\"voltage\", positive, negative) or (\"current\", name)"))
        kind = lowercase(string(first(probe)))
        if kind == "voltage" && length(probe) == 3
            push!(result, (kind, _node_name(probe[2]), _node_name(probe[3])))
        elseif kind == "current" && length(probe) == 2
            push!(result, (kind, lowercase(string(probe[2])), ""))
        else
            throw(ArgumentError("unsupported TD probe $probe"))
        end
    end
    !isempty(result) && allunique(result) || throw(ArgumentError("provide distinct, nonempty TD probes"))
    return result
end

function _td_sparse_factor(A, context)
    coefficients = A isa SparseMatrixCSC ? nonzeros(A) : A
    all(isfinite,coefficients) || throw(CircuitSolveError("$context contains nonfinite coefficients"))
    try
        factor = lu(A; check=false)
        issuccess(factor) || throw(CircuitSolveError("$context is singular"))
        return factor
    catch e
        e isa CircuitSolveError && rethrow()
        e isa LinearAlgebra.SingularException || e isa LinearAlgebra.ZeroPivotException || rethrow()
        throw(CircuitSolveError("$context is singular"))
    end
end

function _td_passive(netlist, models, probes)
    elements = netlist.elements
    sources = filter(e -> e.kind in (:V, :I), elements)
    isempty(sources) && throw(ArgumentError("TD reduction requires at least one explicit independent source"))
    source_index = Dict(e.name => j for (j,e) in enumerate(sources))
    fixed = Dict{String,Tuple{Int,Float64}}()
    for e in sources
        e.kind == :I && continue
        (e.positive == "0" || e.negative == "0") ||
            throw(ArgumentError("TD physical reduction currently requires ground-referenced voltage sources; ideal floating voltage constraints are unsupported"))
        node, sign = e.negative == "0" ? (e.positive, 1.0) : (e.negative, -1.0)
        haskey(fixed, node) && throw(CircuitSolveError("redundant ideal voltage sources at $node"))
        fixed[node] = (source_index[e.name], sign)
    end
    for e in elements
        e.kind in _PRIMITIVE_KINDS || throw(ArgumentError("TD physical reduction supports R/L/C/V/I elements; $(e.name) has kind $(e.kind)"))
    end
    nodes = String[]
    node_index = Dict{String,Int}()
    for e in elements, node in (e.positive, e.negative)
        node == "0" || haskey(fixed,node) || haskey(node_index,node) ||
            (push!(nodes,node); node_index[node] = length(nodes))
    end
    for m in models, port in m.ports, node in (port.positive,port.negative)
        haskey(fixed,node) && throw(ArgumentError("nonlinear terminal on an ideal source is unsupported in ReducedTD: input-dependent constitutive storage requires an explicit source-rate contract"))
        node == "0" || haskey(node_index,node) || (push!(nodes,node); node_index[node] = length(nodes))
    end
    nn = length(nodes)
    inductors = filter(e -> e.kind == :L, elements)
    ni = length(inductors)
    inductor_index = Dict(e.name => nn+j for (j,e) in enumerate(inductors))
    n, nu = nn+ni, length(sources)
    n > 0 || throw(ArgumentError("TD reduction needs a passive or nonlinear electrical unknown"))
    kr, kc, kv = Int[], Int[], Float64[]
    mr, mc, mv = Int[], Int[], Float64[]
    F = zeros(n,nu)
    # Sparse incidence: state entries (index, sign) and source entries (index, sign).
    function incidence(p, q)
        a, b = Tuple{Int,Float64}[], Tuple{Int,Float64}[]
        for (node, sign) in ((p,1.0),(q,-1.0))
            node == "0" && continue
            if haskey(fixed,node)
                j,s = fixed[node]
                push!(b,(j,sign*s))
            else
                haskey(node_index,node) || throw(ArgumentError("unknown TD probe node '$node'"))
                push!(a,(node_index[node],sign))
            end
        end
        return a,b
    end
    function outerstamp!(rows,cols,vals,a,value)
        for (j,aj) in a, (i,ai) in a
            push!(rows,i); push!(cols,j); push!(vals,value*ai*aj)
        end
    end
    mandatory = Set{Int}()
    retained = String[]
    for e in elements
        a,b = incidence(e.positive,e.negative)
        if e.kind == :R
            outerstamp!(kr,kc,kv,a,inv(e.value))
            for (i,ai) in a, (j,bj) in b
                F[i,j] -= (ai*bj)/e.value
            end
        elseif e.kind == :C
            isempty(b) ||
                throw(ArgumentError("capacitor $(e.name) touches an ideal source: input-storage mixing is unsupported; drive through a resistor/inductor"))
            outerstamp!(mr,mc,mv,a,e.value)
        elseif e.kind == :L
            j = inductor_index[e.name]
            push!(mr,j); push!(mc,j); push!(mv,e.value)
            for (i,ai) in a
                push!(kr,i); push!(kc,j); push!(kv,ai)
                push!(kr,j); push!(kc,i); push!(kv,-ai)
            end
            for (k,bk) in b
                F[j,k] += bk
            end
        elseif e.kind == :I
            for (i,ai) in a
                F[i,source_index[e.name]] -= ai
            end
        end
        if e.kind in (:R,:L,:C) && !e.reducible
            union!(mandatory,first.(a))
            e.kind == :L && push!(mandatory,inductor_index[e.name])
            push!(retained,e.name)
        end
    end
    K,M = sparse(kr,kc,kv,n,n), sparse(mr,mc,mv,n,n)
    all(isfinite,nonzeros(K)) && all(isfinite,nonzeros(M)) &&
        all(isfinite,F) || throw(ArgumentError("TD physical coefficients overflowed"))
    terminal_maps = Vector{Tuple{Int,Float64}}[]
    terminal_nodes = Set{Int}()
    for m in models
        a,_ = incidence(only(m.ports).positive,only(m.ports).negative)
        push!(terminal_maps,a)
        union!(terminal_nodes,first.(a))
        union!(mandatory,first.(a))
    end
    dynamic = findall(>(0),diag(M))
    algebraic = setdiff(1:n,dynamic)
    keep = sort!(collect(intersect(Set(algebraic),terminal_nodes)))
    eliminated = setdiff(algebraic,keep)
    s = vcat(dynamic,keep)
    TI,TJ,TV = collect(s),collect(1:length(s)),ones(length(s))
    U = zeros(n,nu)
    if !isempty(eliminated)
        # Zero-storage interior nodes are eliminated exactly, before projection.
        length(eliminated)*length(s) <= 5_000_000 ||
            throw(ArgumentError("algebraic elimination would create excessive fill; partition the RLC block explicitly"))
        factor = _td_sparse_factor(K[eliminated,eliminated],
            "TD zero-storage interior block (floating/higher-index topology)")
        wi,wj,wv = findnz(sparse(-(factor \ Matrix(K[eliminated,s]))))
        append!(TI,eliminated[wi]); append!(TJ,wj); append!(TV,wv)
        U[eliminated,:] .= factor \ F[eliminated,:]
    end
    T = sparse(TI,TJ,TV,n,length(s))
    Ks = sparse(T' * K * T)
    Ms = sparse(T' * M * T)
    Fs = Matrix(T'*(F-K*U))
    nd = length(dynamic)
    if nd > 0
        try
            cholesky(Symmetric(Ms[1:nd,1:nd]))
        catch e
            e isa PosDefException || rethrow()
            throw(ArgumentError("floating capacitor storage is singular; use independent grounded storage coordinates or partition this topology"))
        end
    end
    scale = vcat(inv.(sqrt.(diag(Ms)[1:nd])),ones(length(keep)))
    S = spdiagm(0=>scale)
    Kb,Mb,Bb = sparse(S*Ks*S),sparse(S*Ms*S),Matrix(S*Fs)
    all(isfinite,nonzeros(Kb)) && all(isfinite,nonzeros(Mb)) && all(isfinite,Bb) ||
        throw(ArgumentError("energy-scaled TD coefficients overflowed Float64"))
    OI,OJ,OV = Int[],Int[],Float64[]
    Du = zeros(length(probes),nu)
    function probe_row!(j,a,b,scale)
        for (i,ai) in a
            push!(OI,j); push!(OJ,i); push!(OV,ai*scale)
        end
        for (k,bk) in b
            Du[j,k] += bk*scale
        end
    end
    device_probes = Dict{Int,String}()
    element_index = Dict(e.name => e for e in elements)
    for (j,p) in enumerate(probes)
        if p[1] == "voltage"
            probe_row!(j,incidence(p[2],p[3])...,1.0)
        else
            name = p[2]
            e = get(element_index,name,nothing)
            if e !== nothing
                if e.kind == :L
                    push!(OI,j); push!(OJ,inductor_index[name]); push!(OV,1.0)
                elseif e.kind == :R
                    probe_row!(j,incidence(e.positive,e.negative)...,inv(e.value))
                elseif e.kind == :I
                    Du[j,source_index[name]] = 1
                else
                    throw(ArgumentError("TD current probes currently support R/L/I and retained nonlinear branches, not $(e.kind)"))
                end
            elseif any(m -> m.name == name,models)
                device_probes[j] = name
            else
                throw(ArgumentError("unknown TD branch current probe '$name'"))
            end
        end
    end
    O = sparse(OI,OJ,OV,length(probes),n)
    Cb,Db = Matrix(O*T*S),Matrix(O*U+Du)
    II,IJ,IV = Int[],Int[],Float64[]
    for (j,a) in enumerate(terminal_maps), (i,ai) in a
        push!(II,j); push!(IJ,i); push!(IV,ai)
    end
    interface = sparse(II,IJ,IV,length(terminal_maps),n)
    interface_C = Matrix(interface*T*S)
    interface_B = Matrix(S*T'*interface')
    validation_B = hcat(Bb,interface_B)
    validation_C = vcat(Cb,interface_C)
    validation_D = zeros(size(validation_C,1),size(validation_B,2))
    validation_D[1:length(probes),1:nu] .= Db
    validation_D[length(probes)+1:end,1:nu] .= interface*U
    mandatory_dynamic = [j for (j,i) in enumerate(dynamic) if i in mandatory]
    return (; K=Kb,M=Mb,B=Bb,C=Cb,D=Db,nd,keep,scale,T,U,
        models,terminal_maps,interface_C,validation_B,validation_C,validation_D,
        mandatory_dynamic,retained,sources,device_probes,
        original_dimension=n,eliminated_count=length(eliminated))
end

function _td_basis_add!(basis, candidates, mass, limit)
    for column in eachcol(candidates)
        size(basis,2) >= limit && break
        v = copy(column)
        original = sqrt(max(0.0,dot(v,mass*v)))
        original == 0 && continue
        for _ in 1:2
            v .-= basis*(basis'*(mass*v))
        end
        magnitude = sqrt(max(0.0,dot(v,mass*v)))
        magnitude > 1e-11*original || continue
        basis = hcat(basis,v/magnitude)
    end
    return basis
end

function _td_projection(basis, nd, na)
    r = size(basis,2)
    Q = zeros(nd+na,r+na)
    Q[1:nd,1:r] .= basis
    for j in 1:na
        Q[nd+j,r+j] = 1
    end
    return Q
end

function _td_reduce(p, options)
    nd,na = p.nd,length(p.keep)
    frequencies = sort!(unique(vcat(0.0,
        collect(range(0,options.bandwidth;length=options.validation_points)),
        options.bandwidth .* 10.0 .^ range(-6,0;length=options.validation_points))))
    limit = min(nd,options.max_order-na)
    length(p.mandatory_dynamic) <= limit ||
        throw(ReductionToleranceError(length(p.mandatory_dynamic)+na,options.max_order,Inf,
            "max_order is smaller than definition/instance-retained passive coordinates"))
    mass = p.M[1:nd,1:nd]
    basis = zeros(nd,0)
    for i in p.mandatory_dynamic
        v = zeros(nd,1); v[i,1] = 1
        basis = _td_basis_add!(basis,v,mass,limit)
    end
    snapshots = Matrix{ComplexF64}[]
    exact = Array{ComplexF64}(undef,size(p.validation_C,1),size(p.validation_B,2),length(frequencies))
    for (j,f) in enumerate(frequencies)
        factor = _td_sparse_factor(p.K+(2pi*im*f)*p.M,"sampled-band passive reference at $f Hz")
        x = factor \ p.validation_B
        all(isfinite,x) || throw(CircuitSolveError("sampled-band passive reference overflowed at $f Hz"))
        push!(snapshots,Matrix(x[1:nd,:]))
        exact[:,:,j] .= p.validation_C*x+p.validation_D
    end
    all(isfinite,exact) || throw(CircuitSolveError("sampled-band observable transfer overflowed"))
    denominator = options.atol .+ options.rtol .* dropdims(maximum(abs.(exact);dims=3);dims=3)
    all(isfinite,denominator) || throw(ArgumentError("sampled-band tolerance scaling overflowed"))
    ratio,absolute,worst = Inf,Inf,1
    while true
        Q = _td_projection(basis,nd,na)
        Kr,Mr = Q'*p.K*Q,Q'*p.M*Q
        Br,Cr = Q'*p.validation_B,p.validation_C*Q
        ratio,absolute,worst = 0.0,0.0,1
        for (j,f) in enumerate(frequencies)
            approximation = if isempty(Kr)
                p.validation_D
            else
                Cr*(_td_sparse_factor(Kr+(2pi*im*f)*Mr,"reduced passive validation") \ Br)+p.validation_D
            end
            all(isfinite,approximation) || throw(CircuitSolveError("reduced sampled-band transfer overflowed at $f Hz"))
            delta = abs.(approximation-exact[:,:,j])
            ratios = ifelse.(denominator .== 0,
                ifelse.(delta .== 0,0.0,Inf),delta./denominator)
            local_ratio = maximum(ratios;init=0.0)
            absolute = max(absolute,maximum(delta;init=0.0))
            if local_ratio > ratio
                ratio,worst = local_ratio,j
            end
        end
        ratio <= 1 && return Q,(; frequencies,validation_error=absolute,
            validation_ratio=ratio,validation_status=:passed)
        old = size(basis,2)
        old >= limit && throw(ReductionToleranceError(old+na,options.max_order,ratio,
            "sampled-band transfer tolerance not met; raise max_order or narrow the validated band (no waveform/global nonlinear guarantee)"))
        x = snapshots[worst]
        basis = _td_basis_add!(basis,hcat(real.(x),imag.(x)),mass,limit)
        if size(basis,2) == old
            # Resolve an invariant-subspace stagnation without an n-by-n eigensolve.
            for j in eachindex(snapshots)
                x = snapshots[j]
                basis = _td_basis_add!(basis,hcat(real.(x),imag.(x)),mass,limit)
                size(basis,2) > old && break
            end
        end
        size(basis,2) > old || throw(ReductionToleranceError(old+na,options.max_order,ratio,
            "Krylov space stagnated before satisfying the requested transfer tolerance"))
    end
end

"""
    compile_td(input; probes, mode=TD(), options=ReductionOptions())
    compile_reduced_td(input; probes, options=ReductionOptions())

Sparse, energy-scaled passive RLC compilation with exact elimination of ideal
ground-referenced source voltages and zero-storage interior nodes. ReducedTD
uses adaptive real rational Krylov snapshots and passive congruence projection.
Floating ideal voltage constraints, singular capacitor storage, input-storage
mixing and RF wave realizations fail explicitly. Nonlinear devices keep every
constitutive state, terminal and law; only their passive surroundings reduce.
"""
function compile_td(input; probes, mode=TD(), options=ReductionOptions())
    mode isa TD || mode isa ReducedTD || throw(ArgumentError("mode must be TD() or ReducedTD()"))
    options isa ReductionOptions || throw(ArgumentError("options must be ReductionOptions"))
    netlist,models = _td_input(input)
    normalized = _td_probes(probes)
    p = _td_passive(netlist,models,normalized)
    n = size(p.K,1)
    if mode isa ReducedTD
        Q,validation = _td_reduce(p,options)
        K,M,B,C = Q'*p.K*Q,Q'*p.M*Q,Q'*p.B,p.C*Q
    else
        Q = spdiagm(0=>ones(n))
        K,M,B,C = p.K,p.M,p.B,p.C
        validation = (; frequencies=Float64[],validation_error=0.0,
            validation_ratio=0.0,validation_status=:full_reference)
    end
    passive_dimension = size(K,1)
    extra = sum(length(m.implementation.rows) for m in models;init=0)
    dimension = passive_dimension+extra
    Bnew,Cnew = zeros(dimension,size(B,2)),zeros(size(C,1),dimension)
    Bnew[1:passive_dimension,:] .= B
    Cnew[:,1:passive_dimension] .= C
    blocks = _TDRetainedDevice[]
    row_scales = ones(dimension)
    if extra > 0
        # Sparse fixed-pattern assembly: the passive block (sparse full or
        # small dense reduced) plus device rows/columns; no dense n-by-n storage.
        KI,KJ,KV = findnz(sparse(K))
        MI,MJ,MV = findnz(sparse(M))
        next = passive_dimension
        for (j,instance) in enumerate(models)
            model = instance.implementation
            rows = collect(next .+ (1:length(model.rows)))
            current = first(rows)
            AI,AJ,AV = Int[],Int[],Float64[]
            terminal = vec(transpose(Q)*p.interface_C[j,:])
            for (i,v) in enumerate(terminal)
                iszero(v) || (push!(AI,1); push!(AJ,i); push!(AV,v))
            end
            push!(AI,2); push!(AJ,current); push!(AV,1.0)
            for k in 3:length(model.coordinates)
                push!(AI,k); push!(AJ,rows[k-1]); push!(AV,1.0)
            end
            map = sparse(AI,AJ,AV,length(model.coordinates),dimension)
            # Power-conjugate terminal injection is projected with the same basis.
            injection = vec(transpose(Q)*p.validation_B[:,length(p.sources)+j])
            for (i,v) in enumerate(injection)
                iszero(v) || (push!(KI,i); push!(KJ,current); push!(KV,v))
            end
            row_scales[rows] .= _nl_scale.(getfield.(model.rows,:unit))
            for (probe,name) in p.device_probes
                name == instance.name && (Cnew[probe,current] = 1)
            end
            push!(blocks,_TDRetainedDevice(instance,map,rows,current))
            next += length(rows)
        end
        K = sparse(KI,KJ,KV,dimension,dimension)
        M = sparse(MI,MJ,MV,dimension,dimension)
    end
    reduced_dynamic = passive_dimension-length(p.keep)
    # Do not double-count a charge law and a primitive capacitor on the same
    # already-retained voltage coordinate. Only independent added storage counts.
    storage_rows = sum(length(m.implementation.storage_indices) for m in models;init=0)
    additional_storage = zeros(storage_rows,length(p.keep)+extra)
    retained_columns = vcat(collect(reduced_dynamic+1:passive_dimension),
        collect(passive_dimension+1:dimension))
    row = 0
    for b in blocks, index in b.instance.implementation.storage_indices
        row += 1
        additional_storage[row,:] .= b.map[index,retained_columns]
    end
    nonlinear_storage = isempty(additional_storage) ? 0 : rank(additional_storage)
    metadata = (; mode=mode isa TD ? :full_td : :reduced_td,
        full_state_count=p.nd+nonlinear_storage,
        reduced_state_count=reduced_dynamic+nonlinear_storage,
        full_dimension=n+extra,dimension,chosen_order=passive_dimension,
        algebraic_eliminated=p.eliminated_count,
        retained_elements=copy(p.retained),retained_nonlinear=getfield.(models,:name),
        retained_device_coordinates=extra,
        mandatory_passive_states=length(p.mandatory_dynamic)+length(p.keep),
        eligibility=:passive_rlc_only,
        method=mode isa TD ? :energy_scaled_sparse_descriptor : :real_rational_krylov_congruence,
        bandwidth=options.bandwidth,rtol=options.rtol,atol=options.atol,max_order=options.max_order,
        validation...,
        criterion="per-entry sampled-band transfer abs(error) <= atol + rtol*max_band(abs(full)); sources plus nonlinear interface current inputs; probes plus interface voltages",
        limitations="finite sampled-frequency validation only, not a global waveform/nonlinear trajectory bound; nonlinear constitutive laws and states retained; validate finite excitations and timestep convergence",
        initialization="DC equilibrium or consistent zero only; arbitrary full-storage initialization is not projected")
    return CompiledTDModel(M,K,Bnew,Cnew,p.D,normalized,copy(p.sources),blocks,row_scales,metadata)
end

"""
    compile_reduced_td(input; probes, options=ReductionOptions()) -> CompiledTDModel

`compile_td(input; probes, mode=ReducedTD(), options)`: Krylov (real rational,
congruence) projection of the eligible passive RLC coordinates of a netlist,
hierarchy, `ModelAssembly` or compiled circuit, adaptively ordered until every
sampled source/probe (and retained-device interface) transfer meets
`options` on `[0, options.bandwidth]`, else `ReductionToleranceError`.
Nonlinear constitutive devices, their terminals and states are retained
exactly; instances/elements marked non-reducible keep their coordinates.
Integrate with `solve_transient` (see [Reduced transient models](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/reduction/#Reduced-transient-models)).
"""
compile_reduced_td(input; kwargs...) = compile_td(input; mode=ReducedTD(),kwargs...)

"""Passive source-to-probe transfer `[probe, source, frequency]`; nonlinear laws require operating-point AC instead."""
function td_transfer(c::CompiledTDModel,frequencies)
    isempty(c.devices) || throw(ArgumentError("td_transfer is the passive linear transfer; use the retained full nonlinear AC solver for operating-point response"))
    fs = frequencies isa Real ? [frequencies] : collect(frequencies)
    fs = [_check_real(f,"frequency";minimum=0) for f in fs]
    H = zeros(ComplexF64,size(c.C,1),size(c.B,2),length(fs))
    for (j,f) in enumerate(fs)
        H[:,:,j] .= c.C*(_td_sparse_factor(c.K+(2pi*im*f)*c.M,"TD transfer") \ c.B)+c.D
        all(isfinite,view(H,:,:,j)) || throw(CircuitSolveError("TD observable transfer overflowed at $f Hz"))
    end
    return H
end

"""
Fixed-pattern sparse evaluator of a compiled TD descriptor
`d/dt (M*x + q_dev(x)) + K*x + f_dev(x) = B*u`, in the style of
`NonlinearEvaluator`: `M`/`K` are scattered once into the union pattern of
`M`, `K`, every device footprint and the diagonal; device kernels add their
local Jacobians through precomputed stamp indices. No dense `n×n` storage.
"""
mutable struct _TDEvaluator
    M::SparseMatrixCSC{Float64,Int}
    K::SparseMatrixCSC{Float64,Int}
    q::Vector{Float64}
    f::Vector{Float64}
    dq::SparseMatrixCSC{Float64,Int}
    df::SparseMatrixCSC{Float64,Int}
    dq0::Vector{Float64}
    df0::Vector{Float64}
    devices::Vector{_TDRetainedDevice}
    local_coordinates::Vector{Vector{Float64}}
    entries::Vector{Tuple{Vector{Int},Vector{Int},Vector{Float64}}}
    stamps::Vector{Matrix{Int}}
    storage::Vector{BitVector}
    evaluations::Int
    # Opt-in device bypass (latency): cached local coordinates/outputs per device
    # at its last Jacobian evaluation; see `_td_bypass_ok`.
    bypass::Bool
    bypass_tolerances::NTuple{4,Float64}
    cy::Vector{Vector{Float64}}
    cq::Vector{Vector{Float64}}
    cf::Vector{Vector{Float64}}
    cdq::Vector{Matrix{Float64}}
    cdf::Vector{Matrix{Float64}}
    bq::Vector{Vector{Float64}}
    bf::Vector{Vector{Float64}}
    cvalid::Vector{Bool}
    device_evaluations::Int
    bypassed::Int
end

function _td_nzindex(A::SparseMatrixCSC, i::Int, j::Int)
    range = nzrange(A, j)
    k = searchsortedfirst(view(rowvals(A), range), i)
    k <= length(range) && rowvals(A)[range[k]] == i ||
        throw(ArgumentError("entry ($i,$j) is outside the TD Jacobian pattern"))
    return range[k]
end

function _td_scatter(pattern::SparseMatrixCSC, A::SparseMatrixCSC)
    values = zeros(nnz(pattern))
    for j in 1:size(A, 2), k in nzrange(A, j)
        values[_td_nzindex(pattern, rowvals(A)[k], j)] += nonzeros(A)[k]
    end
    return values
end

function _td_evaluator(c::CompiledTDModel; bypass::Bool=false,
                       bypass_tolerances::NTuple{4,Float64}=(1e-3, 1e-6, 1e-12, 1e-14))
    M, K = sparse(c.M), sparse(c.K)
    n = size(K, 1)
    PI, PJ = Int[], Int[]
    for A in (M, K), j in 1:n, k in nzrange(A, j)
        push!(PI, rowvals(A)[k]); push!(PJ, j)
    end
    append!(PI, 1:n); append!(PJ, 1:n)
    entries = [findnz(b.map) for b in c.devices]
    for (b, (_, J, _)) in zip(c.devices, entries), row in b.rows, col in unique(J)
        push!(PI, row); push!(PJ, col)
    end
    pattern = sparse(PI, PJ, zeros(length(PI)), n, n)
    stamps = [[_td_nzindex(pattern, row, col) for row in b.rows, col in J]
        for (b, (_, J, _)) in zip(c.devices, entries)]
    storage = [BitVector([k in b.instance.implementation.storage_indices
        for k in 1:length(b.instance.implementation.coordinates)]) for b in c.devices]
    dq0, df0 = _td_scatter(pattern, M), _td_scatter(pattern, K)
    dq = SparseMatrixCSC(n, n, copy(pattern.colptr), copy(rowvals(pattern)), copy(dq0))
    df = SparseMatrixCSC(n, n, copy(pattern.colptr), copy(rowvals(pattern)), copy(df0))
    coordinates = [zeros(size(b.map, 1)) for b in c.devices]
    N = [size(b.map, 1) for b in c.devices]
    R = [length(b.rows) for b in c.devices]
    return _TDEvaluator(M, K, zeros(n), zeros(n), dq, df, dq0, df0, c.devices,
        coordinates, entries, stamps, storage, 0, bypass, bypass_tolerances,
        [zeros(k) for k in N], [zeros(r) for r in R], [zeros(r) for r in R],
        [zeros(r, k) for (r, k) in zip(R, N)], [zeros(r, k) for (r, k) in zip(R, N)],
        [zeros(r) for r in R], [zeros(r) for r in R], fill(false, length(N)), 0, 0)
end

# SPICE-style bypass test for retained device `d` at local coordinates `y`: every
# coordinate moved by at most `reltol*max(|y|,|y_old|) + tol` (vntol for
# voltages, abstol for currents/other) since its last Jacobian evaluation, and
# the linearly predicted outputs stay within `reltol*|out| + abstol/chgtol`.
# On success the predicted (linearized) outputs are left in `bq`/`bf`.
function _td_bypass_ok(ev::_TDEvaluator, d::Int, y::Vector{Float64}, model)
    reltol, vntol, abstol, chgtol = ev.bypass_tolerances
    cy = ev.cy[d]
    @inbounds for j in eachindex(y)
        tol = model.coordinates[j].quantity == :current ? abstol : vntol
        abs(y[j] - cy[j]) <= reltol * max(abs(y[j]), abs(cy[j])) + tol || return false
    end
    cq, cf, cdq, cdf, bq, bf = ev.cq[d], ev.cf[d], ev.cdq[d], ev.cdf[d], ev.bq[d], ev.bf[d]
    @inbounds for i in eachindex(cq)
        dq, df = 0.0, 0.0
        for j in eachindex(y)
            delta = y[j] - cy[j]
            dq += cdq[i, j] * delta
            df += cdf[i, j] * delta
        end
        bq[i] = cq[i] + dq
        bf[i] = cf[i] + df
        current_row = model.rows[i].quantity == :current
        abs(df) <= reltol * max(abs(bf[i]), abs(cf[i])) + (current_row ? abstol : vntol) || return false
        abs(dq) <= reltol * max(abs(bq[i]), abs(cq[i])) + (current_row ? chgtol : vntol * 1e-12) || return false
    end
    return true
end

function _td_kernel(model, y)
    out = model.kernel(y)
    q, f, dq, df = out
    R, N = length(model.rows), length(y)
    size(q) == (R,) && size(f) == (R,) && size(dq) == (R, N) && size(df) == (R, N) ||
        throw(DimensionMismatch("constitutive kernel returned inconsistent q/f/Jacobian shapes"))
    all(isfinite, q) && all(isfinite, f) && all(isfinite, dq) && all(isfinite, df) ||
        throw(DomainError(y, "constitutive q/f or analytic derivatives are nonfinite"))
    return q, f, dq, df
end

function _td_evaluate!(ev::_TDEvaluator, x::AbstractVector; jacobian::Bool=true)
    mul!(ev.q, ev.M, x)
    mul!(ev.f, ev.K, x)
    if jacobian
        copyto!(nonzeros(ev.dq), ev.dq0)
        copyto!(nonzeros(ev.df), ev.df0)
    end
    dqv, dfv = nonzeros(ev.dq), nonzeros(ev.df)
    for (d, b) in enumerate(ev.devices)
        I, J, V = ev.entries[d]
        y = ev.local_coordinates[d]
        fill!(y, 0.0)
        @inbounds for e in eachindex(I)
            y[I[e]] += V[e] * x[J[e]]
        end
        model = b.instance.implementation
        if ev.bypass && ev.cvalid[d] && _td_bypass_ok(ev, d, y, model)
            lq, lf, ldq, ldf = ev.bq[d], ev.bf[d], ev.cdq[d], ev.cdf[d]
            ev.bypassed += 1
        else
            lq, lf, ldq, ldf = _td_kernel(model, y)
            ev.device_evaluations += 1
            if ev.bypass && jacobian
                copyto!(ev.cy[d], y); copyto!(ev.cq[d], lq); copyto!(ev.cf[d], lf)
                copyto!(ev.cdq[d], ldq); copyto!(ev.cdf[d], ldf)
                ev.cvalid[d] = true
            end
        end
        rows, stored = b.rows, ev.storage[d]
        @inbounds for i in eachindex(rows)
            ev.q[rows[i]] += lq[i]
            ev.f[rows[i]] += lf[i]
        end
        for j in eachindex(stored)
            stored[j] && continue
            all(i -> iszero(ldq[i, j]), axes(ldq, 1)) ||
                throw(ArgumentError("q depends on an undeclared storage coordinate"))
        end
        jacobian || continue
        stamp = ev.stamps[d]
        @inbounds for e in eachindex(I)
            j, w = I[e], V[e]
            for i in eachindex(rows)
                k = stamp[i, e]
                dfv[k] += ldf[i, j] * w
                stored[j] && (dqv[k] += ldq[i, j] * w)
            end
        end
    end
    all(isfinite, ev.q) && all(isfinite, ev.f) || throw(DomainError(x, "TD constitutive overflow"))
    ev.evaluations += 1
    return ev
end

"""`J .= alpha*dq + beta*df` on the evaluator's fixed pattern."""
function _td_combine!(J::SparseMatrixCSC, ev::_TDEvaluator, alpha, beta)
    Jv, dqv, dfv = nonzeros(J), nonzeros(ev.dq), nonzeros(ev.df)
    @inbounds @simd for k in eachindex(Jv)
        Jv[k] = alpha * dqv[k] + beta * dfv[k]
    end
    return J
end

"""Rows of `dq` that are identically zero at the last evaluation (algebraic rows)."""
function _td_algebraic_rows(ev::_TDEvaluator)
    dynamic = falses(size(ev.dq, 1))
    rv, v = rowvals(ev.dq), nonzeros(ev.dq)
    for k in eachindex(v)
        iszero(v[k]) || (dynamic[rv[k]] = true)
    end
    return findall(!, dynamic)
end

function _td_source_values(c,laws,t)
    return [_check_real(law isa Real ? law : law(t),"source $(c.sources[j].name) at $t s")
        for (j,law) in enumerate(laws)]
end

# Half-octave step ladder below `limit` (factor reuse on the linear path).
_td_quantize(h, limit) = h >= limit ? limit : limit * 2.0^(-ceil(2 * log2(limit / h)) / 2)

# Divided differences of the newest `m+1` points (m = 2 or 3) of a history.
function _td_divided(ts, vs, m)
    k = length(ts)
    if m == 2
        t0, t1, t2 = ts[k-2], ts[k-1], ts[k]
        v0, v1, v2 = vs[k-2], vs[k-1], vs[k]
        return @. ((v2 - v1) / (t2 - t1) - (v1 - v0) / (t1 - t0)) / (t2 - t0)
    end
    t0, t1, t2, t3 = ts[k-3], ts[k-2], ts[k-1], ts[k]
    v0, v1, v2, v3 = vs[k-3], vs[k-2], vs[k-1], vs[k]
    a = @. ((v2 - v1) / (t2 - t1) - (v1 - v0) / (t1 - t0)) / (t2 - t0)
    b = @. ((v3 - v2) / (t3 - t2) - (v2 - v1) / (t2 - t1)) / (t3 - t1)
    return @. (b - a) / (t3 - t0)
end

# Weighted local-truncation-error ratio of the candidate `(tn, xn, yn)` and the
# order `p` of the estimate (0: not enough history, accept).
function _td_lte_ratio(hist_t, hist_x, hist_y, tn, xn, yn, theta, lte, voltage, xpeak)
    k = length(hist_t)
    h = tn - hist_t[end]
    if k >= 3 && theta == 0.5
        m, factor, p = 3, h^3 / 2, 2
    elseif k >= 2
        m, factor, p = 2, h^2, 1
    else
        return 0.0, 0
    end
    ts = vcat(hist_t[end-m+1:end], tn)
    ex = _td_divided(ts, vcat(hist_x[end-m+1:end], [xn]), m)
    ey = _td_divided(ts, vcat(hist_y[end-m+1:end], [yn]), m)
    xold, yold = hist_x[end], hist_y[end]
    ratio = 0.0
    for j in eachindex(ey)
        scale = lte.reltol * max(abs(yn[j]), abs(yold[j])) + (voltage[j] ? lte.vntol : lte.abstol)
        ratio = max(ratio, factor * abs(ey[j]) / max(scale, floatmin()))
    end
    xscale = lte.reltol * max(norm(xn, Inf), norm(xold, Inf), 1e-3 * xpeak)
    ratio = max(ratio, factor * norm(ex, Inf) / max(xscale, floatmin()))
    return ratio, p
end

# Adaptive (LTE-controlled) stepping of `solve_transient(::CompiledTDModel)`;
# updates `x`, `u`, `rhs`, `qold`, `fold` in place and records output samples.
function _td_adaptive_run!(c, ev, J, cache, x, u, rhs, laws, t, events, breaks, qold, fold, theta,
        limit, floorstep, budget, lte, atol, rtol, maxiter, record!, nonlinear, factors)
    n = length(x)
    residual, trial_residual = zeros(n), zeros(n)
    voltage = [p[1] == "voltage" for p in c.probes]
    C = c.C
    hist_t, hist_x, hist_y = Float64[], Vector{Float64}[], Vector{Float64}[]
    function remember!(tt)
        push!(hist_t, tt); push!(hist_x, copy(x)); push!(hist_y, C * x)
        if length(hist_t) > 3
            popfirst!(hist_t); popfirst!(hist_x); popfirst!(hist_y)
        end
    end
    function restart!(tt)
        empty!(hist_t); empty!(hist_x); empty!(hist_y)
        remember!(tt)
    end
    restart!(first(t))
    start = min(lte.start, limit)
    hnext = start
    xpeak = norm(x, Inf)
    steps, refinements, rejected = 0, 0, 0
    current, output = first(t), 2
    breakset = Set(breaks)
    retry = false
    for stop in events[2:end]
        while current < stop
            steps + rejected < budget || throw(CircuitSolveError("TD maxsteps exhausted (accepted plus rejected steps)"))
            remaining = stop - current
            # Stretch onto a close stop, but never after a rejection.
            h = !retry && remaining <= 1.2hnext ? remaining : min(hnext, remaining)
            right = h == remaining ? stop : current + h
            right > current || throw(CircuitSolveError("TD step is not representable"))
            next_u = _td_source_values(c, laws, right == stop && stop in breakset ? prevfloat(stop) : right)
            next_rhs = c.B * next_u
            z = nothing
            if !nonlinear
                hs = round(h; sigdigits=12)
                factor, explicit = get!(factors, hs) do
                    length(factors) > 256 && empty!(factors)
                    (_td_sparse_factor(c.M / hs + theta * c.K, "TD implicit step"), c.M / hs - (1 - theta) * c.K)
                end
                z = factor \ (explicit * x + (1 - theta) * rhs + theta * next_rhs)
            else
                step = w -> begin
                    _td_evaluate!(ev, w)
                    @. residual = (ev.q - qold) / h + theta * (ev.f - next_rhs) + (1 - theta) * (fold - rhs)
                    (residual, _td_combine!(J, ev, 1 / h, theta))
                end
                step_residual = w -> begin
                    _td_evaluate!(ev, w; jacobian=false)
                    @. trial_residual = (ev.q - qold) / h + theta * (ev.f - next_rhs) + (1 - theta) * (fold - rhs)
                    trial_residual
                end
                try
                    z = _nl_newton(step, x, c.row_scales; analysis=:td, atol, rtol, maxiter,
                        linear_cache=cache, residual_evaluate=step_residual).x
                catch e
                    e isa NonlinearConvergenceError || rethrow()
                    hnext = h / 2
                    retry = true
                    refinements += 1
                    hnext >= floorstep || throw(NonlinearConvergenceError(:td, :minstep,
                        steps, e.residual_norm, "Newton failed at t=$current after refinement: $(e.message)"))
                    continue
                end
            end
            all(isfinite, z) || throw(CircuitSolveError("TD step produced nonfinite state"))
            ratio, p = _td_lte_ratio(hist_t, hist_x, hist_y, right, z, C * z, theta, lte, voltage, xpeak)
            if ratio > 1 && h > floorstep * (1 + 1e-9)
                rejected += 1
                hnext = max(floorstep, min(0.9h, h * max(0.2, 0.9 * ratio^(-1 / (p + 1)))))
                retry = true
                continue
            end
            retry = false
            x .= z; u .= next_u; rhs .= next_rhs
            if nonlinear
                _td_evaluate!(ev, x; jacobian=false)
                qold .= ev.q; fold .= ev.f
            end
            current = right
            remember!(current)
            xpeak = max(xpeak, norm(x, Inf))
            steps += 1
            grow = p == 0 || ratio <= 0 ? 2.0 : min(2.0, 0.9 * ratio^(-1 / (p + 1)))
            plan = clamp(h * grow, floorstep, limit)
            h < hnext && (plan = max(plan, hnext))
            hnext = max(floorstep, _td_quantize(plan, limit))
        end
        u .= _td_source_values(c, laws, stop)
        rhs .= c.B * u
        if output <= length(t) && stop == t[output]
            record!(output)
            output += 1
        end
        if stop in breakset
            restart!(stop)
            hnext = min(hnext, start)
        end
    end
    return steps, refinements, rejected
end

"""
Integrate only compiled coordinates using stable implicit trapezoidal or backward
Euler stepping. Nonlinear terminal/device equations are solved self-consistently
with damped Newton on a fixed sparse pattern (`_TDEvaluator` + KLU
`LinearSolveCache` reusing its symbolic analysis across steps), not replayed
from a full trajectory. Source PULSE corners and explicit breakpoints are
honored; a nominal step that fails Newton is halved down to `minstep`.
`initial=nothing` means DC equilibrium at the first sample; `initial=:zero`
requires consistent algebraic and device zero state. Other storage
initialization is deliberately rejected. `save_state=false` stores
probes/energy only, without full state reconstruction. Solver/Newton
tolerances do not change the reduction validation tolerance.

Local error control (opt-in, `adaptive=true`): steps still land on every
output sample and breakpoint, but inside each interval the step size is chosen
from a divided-difference estimate of the local truncation error (trapezoidal:
`h³|x⁽³⁾|/12` from the third divided difference of the last accepted points;
backward Euler and the second step after a restart: `h²|x⁽²⁾|/2`). A step is
accepted when every probe's state part `C*x` satisfies
`|LTE| <= reltol*max(|y_new|,|y_old|) + tol` (`tol = vntol` for voltage probes,
`abstol` for current probes) and the state vector satisfies
`‖LTE‖∞ <= reltol*max(‖x_new‖∞,‖x_old‖∞)` (with a `1e-3*reltol` floor relative
to the largest state norm so far); otherwise it is rejected and retried with
`h*max(0.2, 0.9*err^(-1/(p+1)))`. Accepted steps grow by at most 2×; after
`t0` and every breakpoint the history restarts at `initial_step` (default
`maxstep/16`). Planned steps are quantized to half-octaves of `maxstep` so the
linear (device-free) path reuses its factorizations; `maxsteps` bounds accepted
plus rejected steps. `adaptive=false` (default)
is the fixed nominal grid above, unchanged.

Latency options (opt-in): `bypass=true` skips the kernel of a retained device
whose local coordinates moved less than `bypass_reltol*|y| + bypass_vntol`
(`bypass_abstol` for currents) since its last Jacobian evaluation and stamps its
cached Jacobian with linearly predicted values (SPICE `BYPASS`); results then
agree with the unbypassed run to these tolerances. `partition`,
`domain_size`, `latency_tol` are passed to the corrector's `LinearSolveCache`
(partial refactorization of the blocks whose values changed; with bypass, the
blocks around latent devices keep their factors). `metadata` reports
`rejected_steps`, `device_bypassed`, `device_kernel_evaluations` and
`partition` statistics.
"""
function solve_transient(c::CompiledTDModel,times;waveforms=Dict(),initial=nothing,
        method=:trapezoidal,maxstep=nothing,minstep=nothing,maxsteps=1_000_000,
        breakpoints=Float64[],save_state::Bool=true,atol=1e-10,rtol=1e-8,maxiter=80,
        adaptive::Bool=false,reltol=1e-3,vntol=1e-6,abstol=1e-12,initial_step=nothing,
        bypass::Bool=false,bypass_reltol=1e-3,bypass_vntol=1e-6,bypass_abstol=1e-12,
        bypass_chgtol=1e-14,partition=nothing,domain_size=nothing,latency_tol=nothing)
    method in (:trapezoidal,:backward_euler) || throw(ArgumentError("TD supports trapezoidal/backward_euler"))
    t = [_check_real(v,"sample time";minimum=0) for v in times]
    length(t)>=2 && all(>(0),diff(t)) || throw(ArgumentError("TD samples must increase strictly"))
    limit = maxstep === nothing ? minimum(diff(t)) : _check_real(maxstep,"maxstep";minimum=0,strict=true)
    floorstep = minstep === nothing ? limit/2^20 : _check_real(minstep,"minstep";minimum=0,strict=true)
    floorstep <= limit || throw(ArgumentError("minstep exceeds maxstep"))
    budget = _hb_integer(maxsteps,"maxsteps";minimum=1)
    overrides = _transient_overrides(waveforms,getfield.(c.sources,:name),"waveform")
    laws = [get(overrides,e.name,e.waveform === nothing ? e.dc : e.waveform) for e in c.sources]
    for law in laws
        law isa Real && !(law isa Bool) || applicable(law,first(t)) ||
            throw(ArgumentError("source law must be real or callable"))
    end
    breaks = [_check_real(v,"breakpoint";minimum=first(t)) for v in breakpoints]
    all(<=(last(t)),breaks) || throw(ArgumentError("breakpoints must be inside sample interval"))
    for law in laws
        append!(breaks,source_breakpoints(law,first(t),last(t)))
    end
    # Source-corner arithmetic and sample-grid arithmetic may differ by one ulp.
    # Do not create a physically meaningless near-zero Newton step between them.
    for j in eachindex(breaks)
        i = searchsortedfirst(t,breaks[j])
        for k in (i-1,i)
            1 <= k <= length(t) || continue
            if abs(t[k]-breaks[j]) <= 8eps(max(abs(t[k]),abs(breaks[j])))
                breaks[j] = t[k]
                break
            end
        end
    end
    events = sort!(unique(vcat(t,breaks)))
    u = _td_source_values(c,laws,first(t))
    rhs = c.B*u
    n = size(c.K,1)
    x = zeros(n)
    nonlinear = !isempty(c.devices)
    ev = _td_evaluator(c;bypass,bypass_tolerances=(
        _check_real(bypass_reltol,"bypass_reltol";minimum=0),
        _check_real(bypass_vntol,"bypass_vntol";minimum=0),
        _check_real(bypass_abstol,"bypass_abstol";minimum=0),
        _check_real(bypass_chgtol,"bypass_chgtol";minimum=0)))
    J = SparseMatrixCSC(n,n,copy(ev.dq.colptr),copy(rowvals(ev.dq)),zeros(nnz(ev.dq)))
    cache_options = (; (k=>v for (k,v) in pairs((; partition,domain_size,latency_tol)) if v !== nothing)...)
    cache = LinearSolveCache(; context="TD corrector Jacobian",cache_options...)
    lte = adaptive ? (; reltol=_check_real(reltol,"reltol";minimum=0,strict=true),
        vntol=_check_real(vntol,"vntol";minimum=0),abstol=_check_real(abstol,"abstol";minimum=0),
        start=initial_step === nothing ? limit/16 :
            _check_real(initial_step,"initial_step";minimum=0,strict=true)) : nothing
    residual, trial_residual = zeros(n), zeros(n)
    if initial === nothing
        if !nonlinear
            x .= _td_sparse_factor(c.K,"TD DC equilibrium; provide initial=:zero if DC is underdetermined") \ rhs
        else
            dc = z -> begin
                _td_evaluate!(ev,z)
                residual .= ev.f .- rhs
                (residual,_td_combine!(J,ev,0.0,1.0))
            end
            dc_residual = z -> (_td_evaluate!(ev,z;jacobian=false); trial_residual .= ev.f .- rhs; trial_residual)
            x .= _nl_newton(dc,x,c.row_scales;analysis=:td,atol,rtol,maxiter,
                linear_cache=cache,residual_evaluate=dc_residual).x
        end
    elseif initial === :zero
        _td_evaluate!(ev,x)
        for row in _td_algebraic_rows(ev)
            abs(ev.f[row]-rhs[row]) <= atol+rtol*max(1.0,abs(rhs[row])) ||
                throw(ArgumentError("initial=:zero is inconsistent with algebraic/device constraints and the starting source"))
        end
    else
        throw(ArgumentError("TD compilation supports initial=nothing (DC) or initial=:zero only; arbitrary full storage cannot be silently projected"))
    end
    nt = length(t)
    states = zeros(n,save_state ? nt : 0)
    outputs = zeros(size(c.C,1),nt)
    source_samples = Dict(e.name=>zeros(nt) for e in c.sources)
    energy = zeros(nt)
    work = zeros(n)
    function record!(k)
        save_state && (states[:,k] .= x)
        outputs[:,k] .= c.C*x+c.D*u
        for (j,e) in enumerate(c.sources)
            source_samples[e.name][k] = u[j]
        end
        mul!(work,c.M,x)
        energy[k] = dot(x,work)/2
        for (d,b) in enumerate(c.devices)
            # Local coordinates from the map's nonzeros (b.map*x would cost O(dimension)).
            local rows_,cols_,vals_ = ev.entries[d]
            local y = zeros(size(b.map,1))
            for e in eachindex(rows_)
                y[rows_[e]] += vals_[e]*x[cols_[e]]
            end
            energy[k] += constitutive_energy(b.instance.implementation,y)
        end
    end
    record!(1)
    theta = method == :trapezoidal ? 0.5 : 1.0
    factors = Dict{Float64,Any}()
    qold, fold = zeros(n), zeros(n)
    if nonlinear
        _td_evaluate!(ev,x;jacobian=false)
        qold .= ev.q; fold .= ev.f
    end
    steps,refinements,output = 0,0,2
    current = first(t)
    rejected = 0
    if adaptive
        steps,refinements,rejected = _td_adaptive_run!(c,ev,J,cache,x,u,rhs,laws,t,events,breaks,
            qold,fold,theta,limit,floorstep,budget,lte,atol,rtol,maxiter,record!,nonlinear,factors)
        events = Float64[]
    end
    for stop in events[2:end]
        pieces = max(1,ceil(Int,(stop-current)/limit))
        nominal = (stop-current)/pieces
        while current < stop
            steps < budget || throw(CircuitSolveError("TD maxsteps exhausted"))
            h = min(nominal,stop-current)
            while true
                right = current+h
                # Accumulated grid round-off may leave a remainder just above the
                # snapping tolerance below; a ~1e-18 s step would only amplify
                # round-off, so the step is stretched onto the stop instead.
                gap = stop-right
                if 8eps(max(abs(right),abs(stop))) < gap <= 1e-9*h
                    right = stop; h = stop-current
                end
                right > current || throw(CircuitSolveError("TD step is not representable"))
                next_u = _td_source_values(c,laws,right == stop && stop in breaks ? prevfloat(stop) : right)
                next_rhs = c.B*next_u
                if !nonlinear
                    # Reuse factors despite harmless sample-grid roundoff.
                    hs = round(h;sigdigits=12)
                    factor,explicit = get!(factors,hs) do
                        length(factors)>256 && empty!(factors)
                        (_td_sparse_factor(c.M/hs+theta*c.K,"TD implicit step"),c.M/hs-(1-theta)*c.K)
                    end
                    mul!(work,explicit,x)
                    z = factor \ (work+(1-theta)*rhs+theta*next_rhs)
                else
                    step = z -> begin
                        _td_evaluate!(ev,z)
                        @. residual = (ev.q-qold)/h+theta*(ev.f-next_rhs)+(1-theta)*(fold-rhs)
                        (residual,_td_combine!(J,ev,1/h,theta))
                    end
                    step_residual = z -> begin
                        _td_evaluate!(ev,z;jacobian=false)
                        @. trial_residual = (ev.q-qold)/h+theta*(ev.f-next_rhs)+(1-theta)*(fold-rhs)
                        trial_residual
                    end
                    try
                        z = _nl_newton(step,x,c.row_scales;analysis=:td,atol,rtol,maxiter,
                            linear_cache=cache,residual_evaluate=step_residual).x
                    catch e
                        e isa NonlinearConvergenceError || rethrow()
                        h /= 2; refinements += 1
                        h >= floorstep || throw(NonlinearConvergenceError(:td,:minstep,
                            steps,e.residual_norm,"Newton failed at t=$current after refinement: $(e.message)"))
                        continue
                    end
                end
                all(isfinite,z) || throw(CircuitSolveError("TD step produced nonfinite state"))
                x,u,rhs = z,next_u,next_rhs
                if nonlinear
                    _td_evaluate!(ev,x;jacobian=false)
                    qold .= ev.q; fold .= ev.f
                end
                current = right
                abs(current-stop) <= 8eps(max(abs(current),abs(stop))) && (current=stop)
                steps += 1
                break
            end
        end
        u = _td_source_values(c,laws,stop); rhs = c.B*u
        if output <= nt && stop == t[output]
            record!(output)
            output += 1
        end
    end
    metadata = merge(c.metadata,(; corrector=nonlinear ? :sparse_newton_klu : :linear_factor_reuse,
        device_evaluations=ev.evaluations,jacobian_factorizations=cache.factorizations,
        adaptive,rejected_steps=rejected,device_kernel_evaluations=ev.device_evaluations,
        device_bypassed=ev.bypassed,partition=partition_statistics(cache)))
    return ReducedTransientResult(c,t,states,outputs,source_samples,energy,method,steps,refinements,metadata)
end

function node_voltage(result::ReducedTransientResult,positive,negative="0")
    key = ("voltage",_node_name(positive),_node_name(negative))
    index = findfirst(==(key),result.circuit.probes)
    if index === nothing
        reverse = (key[1],key[3],key[2])
        index = findfirst(==(reverse),result.circuit.probes)
        index === nothing && throw(ArgumentError("voltage probe $key was not compiled; arbitrary full-state reconstruction is disabled"))
        return -copy(vec(result.outputs[index,:]))
    end
    return copy(vec(result.outputs[index,:]))
end

function branch_current(result::ReducedTransientResult,name)
    key = ("current",lowercase(string(name)),"")
    index = findfirst(==(key),result.circuit.probes)
    index === nothing && throw(ArgumentError("current probe '$name' was not compiled"))
    return copy(vec(result.outputs[index,:]))
end
