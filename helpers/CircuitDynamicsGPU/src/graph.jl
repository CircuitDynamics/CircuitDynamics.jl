struct NodeTerm{T}
    kind::Int32
    other::Int32
    index::Int32
    value::T
    sign::T
end

struct InductorTerm{T}
    positive::Int32
    negative::Int32
    law::BranchLaw{T}
end

struct BranchProbe{T}
    kind::Int32
    positive::Int32
    negative::Int32
    index::Int32
    value::T
end

"""CSR incidence and local storage; arbitrary branching and cycles are permitted."""
struct GraphAdapter{T} <: AbstractSimulationAdapter
    node_names::Vector{String}
    branch_names::Vector{String}
    node_codes::Vector{Int32}
    sources::Vector{CircuitDynamics.NetlistElement}
    source_signs::Vector{T}
    capacitance::Vector{T}
    pointers::Vector{Int32}
    terms::Vector{NodeTerm{T}}
    inductors::Vector{InductorTerm{T}}
    shunt_pointers::Vector{Int32}
    shunt_laws::Vector{BranchLaw{T}}
    probes::Vector{BranchProbe{T}}
    suggested_step::Float64
    topology::Symbol
end

"""A verified path graph, reordered in electrical path order before CSR lowering."""
struct ChainAdapter{T} <: AbstractSimulationAdapter
    graph::GraphAdapter{T}
end
function Base.getproperty(a::ChainAdapter, key::Symbol)
    return key == :graph ? getfield(a, :graph) : getproperty(getfield(a, :graph), key)
end
graph_data(a::GraphAdapter) = a
graph_data(a::ChainAdapter) = a.graph

function path_order(names, connections)
    isempty(names) && return nothing
    adjacent = Dict(name => Set{String}() for name in names)
    for (p, n) in connections
        p == "0" || n == "0" || begin
            push!(adjacent[p], n)
            push!(adjacent[n], p)
        end
    end
    length(names) == 1 && return copy(names)
    endpoints = sort!([name for name in names if length(adjacent[name]) == 1])
    length(endpoints) == 2 && all(n -> 1 <= length(adjacent[n]) <= 2, names) || return nothing
    order, previous, current = String[], "", first(endpoints)
    while true
        push!(order, current)
        next = [n for n in adjacent[current] if n != previous]
        isempty(next) && break
        previous, current = current, only(next)
        length(order) > length(names) && return nothing
    end
    return length(order) == length(names) ? order : nothing
end

function try_build_graph(snapshot, ::Type{T}) where T
    elements, instances = snapshot.elements, snapshot.instances
    laws = [adapt_law(m.implementation, T; name=m.name) for m in instances]
    sources = filter(e -> e.kind in (:I, :V), elements)
    source_index = Dict(e.name => j for (j, e) in enumerate(sources))
    fixed = Dict{String,Int}()
    signs = ones(T, length(sources))
    for e in sources
        e.kind == :V || continue
        e.positive == "0" || e.negative == "0" ||
            return (; adapter=nothing, reason="floating ideal voltage constraints require MNA")
        node = e.positive == "0" ? e.negative : e.positive
        haskey(fixed, node) &&
            throw(GPUCompileError(:topology, "redundant ideal voltage sources at $node"))
        j = source_index[e.name]
        fixed[node] = j
        signs[j] = e.positive == "0" ? -one(T) : one(T)
    end
    pairs = [(e.positive, e.negative) for e in elements]
    append!(pairs, [(only(m.ports).positive, only(m.ports).negative) for m in instances])
    names = unique([node for pair in pairs for node in pair if node != "0"])
    connections = [(e.positive, e.negative) for e in elements if e.kind in (:R, :L)]
    append!(connections, [(only(m.ports).positive, only(m.ports).negative)
        for (m, law) in zip(instances, laws) if law.kind == Int32(2)])
    order = path_order(names, connections)
    order === nothing || (names = order)
    free = filter(n -> !haskey(fixed, n), names)
    isempty(free) && return (; adapter=nothing, reason="no free local-storage nodes")
    length(free) + length(elements) + length(instances) < typemax(Int32) ||
        throw(GPUCompileError(:size, "graph exceeds 32-bit device index limits"))
    free_index = Dict(n => j for (j, n) in enumerate(free))
    code(n) = n == "0" ? Int32(0) : haskey(fixed, n) ? -Int32(fixed[n]) : Int32(free_index[n])
    c = zeros(T, length(free))
    term_lists = [NodeTerm{T}[] for _ in free]
    shunts = [BranchLaw{T}[] for _ in free]
    inductors = InductorTerm{T}[]
    probes = BranchProbe{T}[]
    branch_names = String[]
    function add_term(p, n, kind, index, value)
        p > 0 && push!(term_lists[p], NodeTerm(Int32(kind), n, Int32(index), value, one(T)))
        n > 0 && push!(term_lists[n], NodeTerm(Int32(kind), p, Int32(index), value, -one(T)))
    end
    for e in elements
        p, n = code(e.positive), code(e.negative)
        kind, index, value = Int32(0), Int32(0), zero(T)
        if e.kind == :C
            (p == 0 && n > 0) || (n == 0 && p > 0) ||
                return (; adapter=nothing, reason="$(e.name): capacitor is not grounded at a free node")
            j = max(p, n)
            value = checked_cast(T, e.value, "$(e.name) capacitance"; positive=true)
            c[j] += value
            kind = Int32(3)
        elseif e.kind == :R
            value = checked_cast(T, inv(e.value), "$(e.name) conductance"; positive=true)
            add_term(p, n, 1, 0, value)
            kind = Int32(1)
        elseif e.kind == :L
            push!(inductors, InductorTerm(p, n, linear_inductor(T, e.value, e.name)))
            index = Int32(length(inductors))
            add_term(p, n, 2, index, zero(T))
            kind = Int32(2)
        elseif e.kind == :I
            index = Int32(source_index[e.name])
            add_term(p, n, 3, index, zero(T))
            kind = Int32(4)
        else
            kind, index = Int32(5), Int32(source_index[e.name])
        end
        push!(probes, BranchProbe(kind, p, n, index, value))
        push!(branch_names, e.name)
    end
    for (m, law) in zip(instances, laws)
        port = only(m.ports)
        p, n = code(port.positive), code(port.negative)
        if law.kind == Int32(1)
            (p == 0 && n > 0) || (n == 0 && p > 0) ||
                return (; adapter=nothing, reason="$(m.name): nonlinear charge is not local grounded storage")
            push!(shunts[max(p, n)], law)
            push!(probes, BranchProbe(Int32(6), p, n, Int32(max(p, n)), zero(T)))
        else
            push!(inductors, InductorTerm(p, n, law))
            j = Int32(length(inductors))
            add_term(p, n, 2, j, zero(T))
            push!(probes, BranchProbe(Int32(2), p, n, j, zero(T)))
        end
        push!(branch_names, m.name)
    end
    all(isfinite, c) || throw(GPUCompileError(:precision, "summed capacitance overflowed"))
    c0 = [c[j]+sum(law.charge[2]/law.voltage_scale for law in shunts[j]; init=zero(T)) for j in eachindex(c)]
    all(v -> isfinite(v) && v > 0, c0) ||
        return (; adapter=nothing, reason="free nodes without positive local capacitive storage require MNA")
    pointers, terms = Int32[1], NodeTerm{T}[]
    shunt_pointers, shunt_laws = Int32[1], BranchLaw{T}[]
    for j in eachindex(free)
        append!(terms, term_lists[j]); push!(pointers, Int32(length(terms)+1))
        append!(shunt_laws, shunts[j]); push!(shunt_pointers, Int32(length(shunt_laws)+1))
    end
    ordinals = zeros(Int, length(free))
    for j in eachindex(probes)
        b = probes[j]
        b.kind == Int32(6) || continue
        node = Int(b.index)
        ordinal = Int(shunt_pointers[node])+ordinals[node]
        ordinals[node] += 1
        probes[j] = BranchProbe(b.kind, b.positive, b.negative, Int32(ordinal), b.value)
    end
    rates = zeros(Float64, length(free)+length(inductors))
    for j in eachindex(free)
        rates[j] = sum(Float64(law.current[2]/law.current_scale/c0[j]) for law in shunts[j]; init=0.0)
        for term in term_lists[j]
            if term.kind == Int32(1)
                rates[j] += 2Float64(term.value/c0[j])
            elseif term.kind == Int32(2)
                law = inductors[term.index].law
                rate = inv(sqrt(Float64(c0[j])*Float64(law.geometric+law.kinetic)))
                rates[j] += rate
                rates[length(free)+term.index] += rate
            end
        end
    end
    rate = maximum(rates; init=0.0)
    step = rate == 0 ? Inf : 0.25/rate
    topology = order === nothing ? :graph : :chain
    graph = GraphAdapter(names, branch_names, code.(names), sources, signs, c,
        pointers, terms, inductors, shunt_pointers, shunt_laws, probes, step, topology)
    return (; adapter=topology == :chain ? ChainAdapter(graph) : graph, reason="")
end

@inline function graph_voltage(code, x, sources, signs)
    return code == 0 ? zero(eltype(x)) : code > 0 ? x[code] : signs[-code]*sources[-code]
end

@kernel function graph_rhs!(dx, x, sources, signs, c, pointers, terms,
        inductors, shunt_pointers, shunts, nn)
    j = @index(Global, Linear)
    if j <= nn
        v, outgoing, capacitance = x[j], zero(eltype(x)), c[j]
        for k in pointers[j]:pointers[j+1]-1
            term = terms[k]
            if term.kind == Int32(1)
                outgoing += term.value*(v-graph_voltage(term.other, x, sources, signs))
            elseif term.kind == Int32(2)
                outgoing += term.sign*flux_current(inductors[term.index].law, x[nn+term.index])
            else
                outgoing += term.sign*sources[term.index]
            end
        end
        for k in shunt_pointers[j]:shunt_pointers[j+1]-1
            values = law_values(shunts[k], v, zero(eltype(x)))
            outgoing += values.f
            capacitance += values.dqv
        end
        dx[j] = -outgoing/capacitance
    else
        inductor = inductors[j-nn]
        dx[j] = graph_voltage(inductor.positive, x, sources, signs)-
            graph_voltage(inductor.negative, x, sources, signs)
    end
end

@kernel function graph_energy!(energy, x, c, inductors, shunt_pointers, shunts, nn)
    j = @index(Global, Linear)
    T = eltype(x)
    value = zero(T)
    if j <= nn
        value = c[j]*x[j]*x[j]/T(2)
        for k in shunt_pointers[j]:shunt_pointers[j+1]-1
            value += law_energy(shunts[k], x[j], zero(T))
        end
    else
        law = inductors[j-nn].law
        value = law_energy(law, zero(T), flux_current(law, x[j]))
    end
    energy[j] = value
end

@kernel function graph_probes!(voltages, currents, x, dx, sources, signs,
        codes, probes, node_indices, branch_indices, inductors, shunt_pointers, shunts, nn)
    j = @index(Global, Linear)
    T = eltype(x)
    if j <= length(node_indices)
        voltages[j] = graph_voltage(codes[node_indices[j]], x, sources, signs)
    end
    if j <= length(branch_indices)
        b = probes[branch_indices[j]]
        v = graph_voltage(b.positive, x, sources, signs)-graph_voltage(b.negative, x, sources, signs)
        dp = b.positive > 0 ? dx[b.positive] : zero(T)
        dn = b.negative > 0 ? dx[b.negative] : zero(T)
        value = zero(T)
        if b.kind == Int32(1)
            value = b.value*v
        elseif b.kind == Int32(2)
            value = flux_current(inductors[b.index].law, x[nn+b.index])
        elseif b.kind == Int32(3)
            value = b.value*(dp-dn)
        elseif b.kind == Int32(4)
            value = sources[b.index]
        elseif b.kind == Int32(6)
            law = shunts[b.index]
            values = law_values(law, v, zero(T))
            value = values.f+values.dqv*(dp-dn)
        else
            fixed_code, outgoing = -b.index, zero(T)
            for other in probes
                other.kind == Int32(5) && continue
                sign = other.positive == fixed_code ? one(T) : other.negative == fixed_code ? -one(T) : zero(T)
                if !iszero(sign)
                    current = other.kind == Int32(1) ?
                        other.value*(graph_voltage(other.positive, x, sources, signs)-graph_voltage(other.negative, x, sources, signs)) :
                        other.kind == Int32(2) ? flux_current(inductors[other.index].law, x[nn+other.index]) :
                        other.kind == Int32(4) ? sources[other.index] : zero(T)
                    outgoing += sign*current
                end
            end
            value = -signs[b.index]*outgoing
        end
        currents[j] = value
    end
end

function solve_adapter(adapter::Union{GraphAdapter{T},ChainAdapter{T}}, backend::AbstractBackend, times;
        waveforms=Dict(), initial=:zero, maxstep=nothing, method=:rk4, breakpoints=Float64[],
        maxsteps=1_000_000, save_state=false, probes=nothing) where T
    method == :rk4 || throw(ArgumentError("local-storage graph adapters currently support method=:rk4 only"))
    initial === :zero || throw(ArgumentError("graph initialization currently requires initial=:zero"))
    save_state isa Bool || throw(ArgumentError("save_state must be boolean"))
    t, graph = checked_times(times), graph_data(adapter)
    budget = positive_integer(maxsteps, "maxsteps")
    step = maxstep === nothing ? min(minimum(diff(t)), graph.suggested_step) :
        real_number(maxstep, "maxstep"; positive=true)
    isfinite(step) && step > 0 || throw(ArgumentError("integration step must be finite and positive"))
    laws = source_laws(graph.sources, waveforms)
    source_samples(laws, first(t))
    events = simulation_events(t, laws, breakpoints)
    selected = probe_indices(graph, probes)
    nn, n = length(graph.capacitance), length(graph.capacitance)+length(graph.inductors)
    device(x) = backend_array(backend, x)
    c, signs = device(graph.capacitance), device(graph.source_signs)
    pointers, terms, inductors = device(graph.pointers), device(graph.terms), device(graph.inductors)
    sp, shunts, codes = device(graph.shunt_pointers), device(graph.shunt_laws), device(graph.node_codes)
    bp = device(graph.probes)
    ni, bi = device(Int32.(selected.nodes)), device(Int32.(selected.branches))
    x, tmp = device(zeros(T, n)), device(zeros(T, n))
    k1, k2, k3, k4 = (device(zeros(T, n)) for _ in 1:4)
    energies = device(zeros(T, n))
    vp, ip = device(zeros(T, length(selected.nodes))), device(zeros(T, length(selected.branches)))
    rhs_kernel = graph_rhs!(execution_backend(backend), 256)
    energy_kernel = graph_energy!(execution_backend(backend), 256)
    probe_kernel = graph_probes!(execution_backend(backend), 256)
    samples(time) = device([checked_cast(T, value, "source value") for value in source_samples(laws, time)])
    function rhs!(dest, state, source)
        rhs_kernel(dest, state, source, signs, c, pointers, terms, inductors, sp, shunts, nn; ndrange=n)
    end
    voltage, current = zeros(length(selected.nodes), length(t)), zeros(length(selected.branches), length(t))
    states = zeros(n, save_state ? length(t) : 0)
    energy = zeros(length(t))
    function record!(j)
        source = samples(t[j])
        rhs!(k1, x, source)
        energy_kernel(energies, x, c, inductors, sp, shunts, nn; ndrange=n)
        energy[j] = Float64(sum(energies))
        isfinite(energy[j]) ||
            throw(GPUSimulationError(:nonfinite, "nonfinite state/energy at $(t[j]); refine maxstep or use the implicit adapter"))
        count = max(length(selected.nodes), length(selected.branches))
        if count > 0
            probe_kernel(vp, ip, x, k1, source, signs, codes, bp, ni, bi, inductors, sp, shunts, nn; ndrange=count)
            voltage[:, j] .= Array(vp); current[:, j] .= Array(ip)
        end
        save_state && (states[:, j] .= Array(x))
        all(isfinite, view(voltage, :, j)) && all(isfinite, view(current, :, j)) ||
            throw(GPUSimulationError(:nonfinite, "nonfinite probe at $(t[j])"))
    end
    record!(1)
    steps, output, left = 0, 2, first(t)
    for stop in events[2:end]
        ratio = (stop-left)/step
        isfinite(ratio) && ratio <= budget-steps ||
            throw(GPUSimulationError(:maxsteps, "step budget exhausted before $stop"))
        pieces = max(1, ceil(Int, ratio))
        pieces <= budget-steps || throw(GPUSimulationError(:maxsteps, "step budget exhausted before $stop"))
        start = left
        for piece in 1:pieces
            right = piece == pieces ? stop : start+(stop-start)*piece/pieces
            h = checked_cast(T, right-left, "integration step"; positive=true)
            middle = left+(right-left)/2
            rhs!(k1, x, samples(left))
            tmp .= x .+ (h/T(2)).*k1
            rhs!(k2, tmp, samples(middle))
            tmp .= x .+ (h/T(2)).*k2
            rhs!(k3, tmp, samples(middle))
            tmp .= x .+ h.*k3
            rhs!(k4, tmp, samples(right == stop ? prevfloat(right) : right))
            x .+= (h/T(6)).*(k1 .+ T(2).*k2 .+ T(2).*k3 .+ k4)
            left = right; steps += 1
        end
        if output <= length(t) && stop == t[output]
            record!(output); output += 1
        end
    end
    synchronize_backend(backend)
    metadata = (; precision=T, topology=graph.topology, suggested_step=graph.suggested_step,
        error_control=:fixed_step_refine_independently, state_coordinates=:voltage_and_branch_flux,
        source_evaluation=:host, device_state=true)
    return SimulationResult(adapter, backend_name(backend), t, graph.node_names[selected.nodes],
        voltage, graph.branch_names[selected.branches], current, states, energy, steps, method, metadata)
end
