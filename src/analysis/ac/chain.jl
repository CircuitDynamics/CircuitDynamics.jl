# Direct AC solve for ladder-like circuits.
#
# When every element is a two-terminal R, L, C, grounded V or I element and the
# graph of the free nodes is a set of paths (series elements between consecutive
# nodes, shunt elements to ground or to a driven node), the nodal system is
# tridiagonal. It is solved per frequency in O(nodes) by a Thomas sweep, which
# is the same recursion as cascading ABCD matrices along the chain. Anything
# else, or any failed pivot, returns to the general sparse solver.

"""Set to `false` to force the general sparse solver for chain circuits."""
const _CHAIN_AC = Ref(true)

# Admittance coefficients: y(s) = g + s*c + l/s.
const _Adm{T} = NTuple{3,T}

_adm_add(a::_Adm, b::_Adm) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
@inline _adm(a::_Adm, s, is) = a[1] + s * a[2] + a[3] * is

struct _ChainPlan{T}
    order::Vector{Int}                              # state index of each path position
    starts::Vector{Bool}                            # position begins a path
    diag::Vector{_Adm{T}}                              # shunt + incident series admittances
    edge::Vector{_Adm{T}}                              # series admittance to the next position
    drives::Vector{Tuple{Int,_Adm{T},String,Float64}}  # (position, admittance, source, sign): y*sign*V
    injects::Vector{Tuple{Int,String,Float64}}      # (position, source, sign): sign*I
    fixed::Vector{Tuple{Int,String,Float64}}        # (node, source, sign): v = sign*V
    inductors::Vector{Tuple{Int,Int,T}}       # (p, q, 1/L) in branch order
    sourcebranch::Vector{Int}                       # per branch: 0 for L, else index into `fixedinfo`
    fixedinfo::Vector{Tuple{Int,Float64,Vector{Tuple{Int,_Adm{T}}},Vector{Tuple{String,Float64}}}}
    branch_inductor::Vector{Int}                    # per branch: index into `inductors`, else 0
end

_chain_plan(circuit) = nothing   # model circuits and other descriptors use the general solver

function _chain_plan(circuit::LinearCircuit{T}) where T
    z = zero(T)
    elements = circuit.netlist.elements
    all(e -> e.kind in (:R, :L, :C, :V, :I), elements) || return nothing
    lookup = Dict(name => i for (i, name) in enumerate(circuit.nodes))
    idx(node) = node == "0" ? 0 : lookup[node]

    fixed = Dict{Int,Tuple{String,Float64}}()
    for e in elements
        e.kind == :V || continue
        p, q = idx(e.positive), idx(e.negative)
        (p == 0) == (q == 0) && return nothing
        node = p == 0 ? q : p
        haskey(fixed, node) && return nothing
        fixed[node] = (e.name, p == 0 ? -1.0 : 1.0)
    end
    isfree(i) = i != 0 && !haskey(fixed, i)

    series = Dict{Tuple{Int,Int},_Adm{T}}()
    shunt = Dict{Int,_Adm{T}}()
    drive_edges = Tuple{Int,_Adm{T},Int}[]      # (free node, admittance, fixed node)
    touching = Dict{Int,Vector{Tuple{Int,_Adm{T}}}}()
    for e in elements
        e.kind in (:R, :L, :C) || continue
        a, b = idx(e.positive), idx(e.negative)
        a == b && return nothing
        (e.kind == :C ? e.value >= 0 : e.value > 0) || return nothing
        y = e.kind == :R ? (1 / e.value, z, z) : e.kind == :C ? (z, e.value, z) : (z, z, 1 / e.value)
        for (u, w) in ((a, b), (b, a))
            haskey(fixed, u) && push!(get!(touching, u, Tuple{Int,_Adm{T}}[]), (w, y))
        end
        if isfree(a) && isfree(b)
            key = a < b ? (a, b) : (b, a)
            series[key] = _adm_add(get(series, key, (z, z, z)), y)
        elseif isfree(a) || isfree(b)
            u, w = isfree(a) ? (a, b) : (b, a)
            shunt[u] = _adm_add(get(shunt, u, (z, z, z)), y)
            w != 0 && push!(drive_edges, (u, y, w))
        end
    end

    neighbors = Dict{Int,Vector{Int}}()
    for (a, b) in keys(series)
        push!(get!(neighbors, a, Int[]), b)
        push!(get!(neighbors, b, Int[]), a)
    end
    any(length(v) > 2 for v in values(neighbors)) && return nothing

    free = [i for i in 1:length(circuit.nodes) if isfree(i)]
    position = Dict{Int,Int}()
    order = Int[]
    starts = Bool[]
    for seed in free
        haskey(position, seed) && continue
        length(get(neighbors, seed, Int[])) == 2 && continue   # begin only at path ends
        previous, node = 0, seed
        push!(starts, true)
        while true
            push!(order, node)
            position[node] = length(order)
            next = [n for n in get(neighbors, node, Int[]) if n != previous]
            isempty(next) && break
            previous, node = node, only(next)
            push!(starts, false)
        end
    end
    length(order) == length(free) || return nothing              # a cycle remains

    diag = [get(shunt, node, (z, z, z)) for node in order]
    edge = fill((z, z, z), length(order))
    for (t, node) in enumerate(order)
        t < length(order) && !starts[t + 1] || continue
        y = series[node < order[t + 1] ? (node, order[t + 1]) : (order[t + 1], node)]
        edge[t] = y
        diag[t] = _adm_add(diag[t], y)
        diag[t + 1] = _adm_add(diag[t + 1], y)
    end

    drives = [(position[u], y, fixed[w][1], fixed[w][2]) for (u, y, w) in drive_edges]
    injects = Tuple{Int,String,Float64}[]
    for e in elements
        e.kind == :I || continue
        for (node, sign) in ((idx(e.positive), -1.0), (idx(e.negative), 1.0))
            isfree(node) && push!(injects, (position[node], e.name, sign))
        end
    end
    fixedlist = [(node, name, sign) for (node, (name, sign)) in fixed]

    inductors = Tuple{Int,Int,T}[]
    sourcebranch = Int[]
    branch_inductor = Int[]
    fixedinfo = Tuple{Int,Float64,Vector{Tuple{Int,_Adm{T}}},Vector{Tuple{String,Float64}}}[]
    byname = Dict(e.name => e for e in elements)
    for name in circuit.branches
        e = byname[name]
        if e.kind == :L
            push!(inductors, (idx(e.positive), idx(e.negative), 1 / e.value))
            push!(branch_inductor, length(inductors)); push!(sourcebranch, 0)
        else
            node, sign = idx(e.positive) == 0 ? (idx(e.negative), -1.0) : (idx(e.positive), 1.0)
            currents = Tuple{String,Float64}[]
            for s in elements
                s.kind == :I || continue
                idx(s.positive) == node && push!(currents, (s.name, 1.0))
                idx(s.negative) == node && push!(currents, (s.name, -1.0))
            end
            push!(fixedinfo, (node, sign, get(touching, node, Tuple{Int,_Adm{T}}[]), currents))
            push!(branch_inductor, 0); push!(sourcebranch, length(fixedinfo))
        end
    end
    return _ChainPlan(order, starts, diag, edge, drives, injects, fixedlist, inductors,
                      sourcebranch, fixedinfo, branch_inductor)
end

function _chain_frequency_solve!(state::AbstractMatrix{T}, plan::_ChainPlan, circuit, hz, sources) where T
    n = length(circuit.nodes)
    P = length(plan.order)
    ok = Threads.Atomic{Bool}(true)
    _foreach_chunk(_frequency_chunks(length(hz))) do range
        w = Vector{T}(undef, P)
        z = Vector{T}(undef, P)
        y = Vector{T}(undef, P)
        iw = Vector{T}(undef, P)
        for k in range
            f = hz[k]
            if !(f > 0)
                ok[] = false
                return
            end
            s = complex(0.0, 2pi * f)
            is = inv(s)
            fill!(z, 0)
            for (t, name, sign) in plan.injects
                z[t] += sign * sources[name][k]
            end
            for (t, a, name, sign) in plan.drives
                z[t] += _adm(a, s, is) * (sign * sources[name][k])
            end
            good = true
            for t in 1:P
                y[t] = _adm(plan.edge[t], s, is)
                d = _adm(plan.diag[t], s, is)
                if plan.starts[t]
                    w[t] = d
                else
                    r = y[t - 1] * iw[t - 1]
                    w[t] = d - y[t - 1] * r
                    z[t] += z[t - 1] * r
                end
                if !isfinite(w[t]) || iszero(_circuit_primal(w[t]))
                    good = false
                    break
                end
                iw[t] = inv(w[t])
            end
            if !good
                ok[] = false
                return
            end
            col = view(state, :, k)
            for t in P:-1:1
                last = t == P || plan.starts[t + 1]
                col[plan.order[t]] = (last ? z[t] : z[t] + y[t] * col[plan.order[t + 1]]) * iw[t]
            end
            for (node, name, sign) in plan.fixed
                col[node] = sign * sources[name][k]
            end
            volt(i) = i == 0 ? zero(T) : col[i]
            for (b, _) in enumerate(circuit.branches)
                if plan.branch_inductor[b] != 0
                    p, q, g = plan.inductors[plan.branch_inductor[b]]
                    col[n + b] = (volt(p) - volt(q)) * (g * is)
                else
                    node, sign, edges, currents = plan.fixedinfo[plan.sourcebranch[b]]
                    leaving = zero(T)
                    for (other, a) in edges
                        leaving += _adm(a, s, is) * (col[node] - volt(other))
                    end
                    for (name, csign) in currents
                        leaving += csign * sources[name][k]
                    end
                    col[n + b] = -sign * leaving
                end
            end
            _circuit_allfinite(col) || (ok[] = false; return)
        end
    end
    return ok[]
end
