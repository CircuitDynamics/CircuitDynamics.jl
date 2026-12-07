export compile_netlist

function _incidence(nodes, positive, negative, dimension)
    a = zeros(Float64, dimension)
    for (node, sign) in ((positive, 1), (negative, -1))
        node == "0" && continue
        i = findfirst(==(node), nodes)
        i === nothing && throw(ArgumentError("unknown circuit node '$node'"))
        a[i] += sign
    end
    return a
end

"""O(1) node lookup variant of `_incidence`: `lookup` maps node names to unknown indices."""
function _incidence(lookup::AbstractDict{String,Int}, positive, negative, dimension)
    a = zeros(Float64, dimension)
    for (node, sign) in ((positive, 1), (negative, -1))
        node == "0" && continue
        i = get(lookup, node, 0)
        i == 0 && throw(ArgumentError("unknown circuit node '$node'"))
        a[i] += sign
    end
    return a
end

_node_lookup(nodes) = Dict{String,Int}(node => k for (k, node) in enumerate(nodes))

"""Sparse incidence vector of a two-terminal branch using a node lookup `Dict`."""
function _sparse_incidence(lookup::AbstractDict{String,Int}, positive, negative, dimension)
    indices, values = Int[], Float64[]
    for (node, sign) in ((positive, 1.0), (negative, -1.0))
        node == "0" && continue
        i = get(lookup, node, 0)
        i == 0 && throw(ArgumentError("unknown circuit node '$node'"))
        push!(indices, i)
        push!(values, sign)
    end
    return sparsevec(indices, values, dimension)
end

_all_finite(A::SparseMatrixCSC) = _circuit_allfinite(nonzeros(A))
_all_finite(A) = _circuit_allfinite(A)

"""
Compile a netlist to the sparse MNA descriptor `E*dx/dt + K*x = source`.
Stamps are collected as COO triplets (duplicates summed in element order, so
values equal the dense outer-product reference bit for bit) with O(1) node
lookups; compile time and memory are linear in the element count.

Nodes are numbered in first-reference order (terminals, then E/G control
nodes); branch unknowns belong to L, V, E and H elements in element order.
Controlled sources: E `v⁺-v⁻-gain*(vc⁺-vc⁻) = 0`, H `v⁺-v⁻-r*i_ctrl = 0` (own
branch rows), G `gm*(vc⁺-vc⁻)` and F `gain*i_ctrl` (currents positive-to-negative
through the element). K adds `-M = -k*sqrt(L1*L2)` to the coupled inductor rows of
`E`; every coupled group's inductance matrix must be positive semidefinite.
"""
function compile_netlist(netlist::Netlist{T}) where T
    # Revalidate public mutable containers before stamping.
    netlist = Netlist(netlist.elements; ports=netlist.ports, title=netlist.title)
    nodes = String[]
    lookup = Dict{String,Int}()
    for element in netlist.elements, node in _element_nodes(element)
        if node != "0" && !haskey(lookup, node)
            push!(nodes, node)
            lookup[node] = length(nodes)
        end
    end
    branches = String[]
    for element in netlist.elements
        _has_branch(element) || continue
        push!(branches, element.name)
        element.kind == :T && push!(branches, _tline_port2(element.name))
    end
    n, m = length(nodes), length(nodes) + length(branches)
    branch_row = Dict{String,Int}(name => n + k for (k, name) in enumerate(branches))
    KI, KJ, KV = Int[], Int[], T[]
    EI, EJ, EV = Int[], Int[], T[]
    sources = Dict{String,Vector{Float64}}()
    index(node) = node == "0" ? 0 : lookup[node]
    branch = n
    couplings = NetlistElement{T}[]
    for element in netlist.elements
        p = index(element.positive)
        q = index(element.negative)
        if element.kind in (:R, :C)
            I, J, V = element.kind == :R ? (KI, KJ, KV) : (EI, EJ, EV)
            # Same arithmetic as the dense reference `(a*a') ./ R` and `C .* (a*a')`.
            for (i, si) in ((p, 1.0), (q, -1.0)), (j, sj) in ((p, 1.0), (q, -1.0))
                (i == 0 || j == 0) && continue
                push!(I, i); push!(J, j)
                push!(V, element.kind == :R ? (si * sj) / element.value : element.value * (si * sj))
            end
        elseif element.kind == :T
            _stamp_tline!(KI, KJ, KV, element, p, q, index(element.control_positive),
                index(element.control_negative), branch + 1, branch + 2)
            branch += 2
        elseif _has_branch(element)
            branch += 1
            for (i, s) in ((p, 1.0), (q, -1.0))
                i == 0 && continue
                push!(KI, i); push!(KJ, branch); push!(KV, s)
                push!(KI, branch); push!(KJ, i); push!(KV, s)
            end
            if element.kind == :L
                push!(EI, branch); push!(EJ, branch); push!(EV, -element.value)
            elseif element.kind == :V
                stamp = zeros(m)
                stamp[branch] = 1
                sources[element.name] = stamp
            elseif element.kind == :E
                for (j, s) in ((index(element.control_positive), -1.0), (index(element.control_negative), 1.0))
                    j == 0 && continue
                    push!(KI, branch); push!(KJ, j); push!(KV, s * element.value)
                end
            else # :H
                push!(KI, branch); push!(KJ, branch_row[element.control_source]); push!(KV, -element.value)
            end
        elseif element.kind == :G
            for (i, si) in ((p, 1.0), (q, -1.0)), (j, sj) in
                    ((index(element.control_positive), 1.0), (index(element.control_negative), -1.0))
                (i == 0 || j == 0) && continue
                push!(KI, i); push!(KJ, j); push!(KV, si * sj * element.value)
            end
        elseif element.kind == :F
            column = branch_row[element.control_source]
            for (i, s) in ((p, 1.0), (q, -1.0))
                i == 0 && continue
                push!(KI, i); push!(KJ, column); push!(KV, s * element.value)
            end
        elseif element.kind == :K
            push!(couplings, element)
        else
            stamp = zeros(m)
            p == 0 || (stamp[p] -= 1)
            q == 0 || (stamp[q] += 1)
            sources[element.name] = stamp
        end
    end
    if !isempty(couplings)
        inductance = Dict(e.name => e.value for e in netlist.elements if e.kind == :L)
        for element in couplings
            a, b = element.coupled
            mutual = element.value * sqrt(inductance[a] * inductance[b])
            for (i, j) in ((a, b), (b, a))
                push!(EI, branch_row[i]); push!(EJ, branch_row[j]); push!(EV, -mutual)
            end
        end
        _check_inductance_matrix(couplings, inductance)
    end
    k = sparse(KI, KJ, KV, m, m)
    e = sparse(EI, EJ, EV, m, m)
    _all_finite(k) && _all_finite(e) || throw(ArgumentError("circuit stamps contain nonfinite coefficients"))
    return LinearCircuit(netlist, nodes, branches, k, e, sources)
end

"""
DC/static stamps of an ideal line `T` in characteristic form.
Branch unknowns `i1` (row `b1`) and `i2` (row `b2`) are the port currents into
the line at `p1`/`p2` (out of `n1`/`n2`); with port voltages `v_k` and incident
waves `w_k = v_k + Z0*i_k` the exact time-domain equations are

    v1(t) - Z0*i1(t) = w2(t - TD)        (row b1)
    v2(t) - Z0*i2(t) = w1(t - TD)        (row b2)

`K` holds them with the delayed waves taken at the current time
(`v1 - Z0 i1 - v2 - Z0 i2 = 0`, `v2 - Z0 i2 - v1 - Z0 i1 = 0`, i.e. `v1 = v2`,
`i1 = -i2`: the DC solution of a lossless line). Transient analysis moves the
delayed terms to the right-hand side (method of characteristics, `delays.jl`)
and linear AC multiplies them by `exp(-jωTD)`; every analysis keeps this
sparsity pattern.
"""
function _stamp_tline!(KI, KJ, KV, element, p1, n1, p2, n2, b1, b2)
    z0 = element.value
    for (i, s) in ((p1, 1.0), (n1, -1.0))
        i == 0 && continue
        push!(KI, i); push!(KJ, b1); push!(KV, s)
        push!(KI, b1); push!(KJ, i); push!(KV, s)
        push!(KI, b2); push!(KJ, i); push!(KV, -s)
    end
    for (i, s) in ((p2, 1.0), (n2, -1.0))
        i == 0 && continue
        push!(KI, i); push!(KJ, b2); push!(KV, s)
        push!(KI, b2); push!(KJ, i); push!(KV, s)
        push!(KI, b1); push!(KJ, i); push!(KV, -s)
    end
    for (row, own, other) in ((b1, b1, b2), (b2, b2, b1))
        push!(KI, row); push!(KJ, own); push!(KV, -z0)
        push!(KI, row); push!(KJ, other); push!(KV, -z0)
    end
    return nothing
end

"""
Positive-semidefinite check of the inductance matrix of every group of
magnetically coupled inductors (connected through K elements). Pairwise
`|k| <= 1` is necessary but not sufficient for three or more coupled coils.
"""
function _check_inductance_matrix(couplings, inductance)
    names = unique!(collect(Iterators.flatten(e.coupled for e in couplings)))
    position = Dict(name => k for (k, name) in enumerate(names))
    parent = collect(eachindex(names))
    root(i) = parent[i] == i ? i : (parent[i] = root(parent[i]))
    for e in couplings
        a, b = root(position[e.coupled[1]]), root(position[e.coupled[2]])
        a == b || (parent[max(a, b)] = min(a, b))
    end
    groups = Dict{Int,Vector{Int}}()
    for i in eachindex(names)
        push!(get!(groups, root(i), Int[]), i)
    end
    for members in values(groups)
        local_index = Dict(g => k for (k, g) in enumerate(members))
        L = zeros(length(members), length(members))
        for (k, g) in enumerate(members)
            L[k, k] = _circuit_primal(inductance[names[g]])
        end
        for e in couplings
            i = get(local_index, position[e.coupled[1]], 0)
            i == 0 && continue
            j = local_index[position[e.coupled[2]]]
            mutual = _circuit_primal(e.value) * sqrt(L[i, i] * L[j, j])
            L[i, j] += mutual
            L[j, i] += mutual
        end
        scale = Diagonal(1 ./ sqrt.(diag(L)))
        lambda = eigmin(Symmetric(scale * L * scale))
        lambda >= -64eps(Float64) * length(members) || throw(ArgumentError(
            "inductance matrix of coupled inductors $(join(names[members], ", ")) is not positive semidefinite " *
            "(minimum normalized eigenvalue $lambda); check the K coupling coefficients"))
    end
    return nothing
end

compile_netlist(path::AbstractString; kwargs...) = compile_netlist(read_netlist(path; kwargs...))
