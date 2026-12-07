export SubcircuitReductionOptions, SubcircuitReduction, ReducedNonlinearCircuit
export ReducedNonlinearTransientResult, train_subcircuit_reduction, reduce_subcircuits
export validate_subcircuit_reduction, subcircuit_snapshots, full_state

# Nonlinear model-order reduction of repeated subcircuits (TODO/15 §2): POD of
# the interior state of every instance of one subcircuit definition plus
# energy-conserving sampling and weighting (ECSW, nonnegative cubature) of its
# nonlinear devices, trained offline on full-order trajectories and applied to
# any compiled circuit that contains instances of the same definition.

"""
    SubcircuitReductionOptions(; pod_rtol=1e-4, max_order=24, sampling_rtol=1e-3,
                                 max_samples=typemax(Int), hyperreduce=true,
                                 snapshot_stride=1)

`pod_rtol`: relative energy truncation of the interior POD basis (the order is
the smallest `r` with `sqrt(Σ_{k>r} σ_k² / Σ σ_k²) <= pod_rtol`), at most
`max_order`. `sampling_rtol`: relative residual target of the nonnegative
least-squares (ECSW) fit of the projected device contributions; at most
`max_samples` devices are sampled per instance. `hyperreduce=false` keeps every
device (POD only). `snapshot_stride` keeps every k-th training sample.
"""
struct SubcircuitReductionOptions
    pod_rtol::Float64
    max_order::Int
    sampling_rtol::Float64
    max_samples::Int
    hyperreduce::Bool
    snapshot_stride::Int
    function SubcircuitReductionOptions(; pod_rtol=1e-4, max_order=24, sampling_rtol=1e-3,
                                        max_samples=typemax(Int), hyperreduce::Bool=true,
                                        snapshot_stride=1)
        p = _transient_real(pod_rtol, "pod_rtol"; minimum=0, strict=true)
        s = _transient_real(sampling_rtol, "sampling_rtol"; minimum=0, strict=true)
        p < 1 && s < 1 || throw(ArgumentError("pod_rtol and sampling_rtol must be below 1"))
        new(p, _hb_integer(max_order, "max_order"; minimum=1), s,
            _hb_integer(max_samples, "max_samples"; minimum=1), hyperreduce,
            _hb_integer(snapshot_stride, "snapshot_stride"; minimum=1))
    end
end

"""
Trained reduced model of one subcircuit definition: interior local coordinate
keys (unknown names with the instance name replaced by `•`), the POD basis
`basis` (raw units, `x_interior ≈ basis*z`), the ECSW sample (`sampled`
device keys and nonnegative `weights`) and training metadata (`pod_error`,
`sampling_error`, singular values, snapshot counts). Apply it with
`reduce_subcircuits`.
"""
struct SubcircuitReduction
    keys::Vector{String}
    device_keys::Vector{String}
    basis::Matrix{Float64}
    projector::Matrix{Float64}
    sampled::Vector{String}
    weights::Vector{Float64}
    metadata::NamedTuple
end

function Base.show(io::IO, m::SubcircuitReduction)
    print(io, "SubcircuitReduction(", length(m.keys), " interior unknowns → order ", size(m.basis, 2),
        ", devices ", length(m.sampled), "/", length(m.device_keys), " sampled, pod_error ",
        m.metadata.pod_error, ", sampling_error ", m.metadata.sampling_error, ")")
end

# ---------------------------------------------------------------------------
# Instance discovery on a compiled circuit

_mor_token(name) = Regex("(?<![A-Za-z0-9_])" * replace(lowercase(string(name)), r"([\\^$.|?*+()\[\]{}])" => s"\\\1") *
    "(?![A-Za-z0-9_])")
_mor_key(label, token) = replace(lowercase(label), token => "•")

# Nonlinear elements of a compiled circuit: (kind, index, name, rows, cols).
function _mor_elements(c::CompiledNonlinearCircuit)
    elements = NamedTuple{(:kind, :index, :name, :rows, :cols),Tuple{Symbol,Int,String,Vector{Int},Vector{Int}}}[]
    for (k, b) in enumerate(c.blocks)
        cols = sort!(unique(findnz(sparse(parent(b.map)))[1]))
        push!(elements, (kind=:branch, index=k, name=b.instance.name, rows=copy(b.rows), cols))
    end
    for (k, d) in enumerate(c.devices)
        push!(elements, (kind=:terminal, index=k, name=d.instance.name,
            rows=filter(!=(0), d.rows), cols=filter(!=(0), d.cols)))
    end
    return elements
end

function _mor_instance(c::CompiledNonlinearCircuit, elements, name)
    token = _mor_token(name)
    prefix = lowercase(string(name)) * ":"
    n = length(c.unknown_names)
    interior = falses(n)
    for (i, u) in enumerate(c.unknown_names)
        parts = split(u, ':'; limit=2)
        length(parts) == 2 && startswith(lowercase(parts[2]), prefix) && (interior[i] = true)
    end
    any(interior) || throw(ArgumentError("instance $name has no interior unknowns in this circuit"))
    lookup = Dict(e.name => j for (j, e) in enumerate(c.netlist.elements))
    for (k, branch) in enumerate(c.branches)
        j = get(lookup, branch, 0)
        j == 0 && continue
        e = c.netlist.elements[j]
        any(node -> startswith(lowercase(node), prefix), (e.positive, e.negative)) || continue
        idx = findfirst(==("i:" * branch), c.unknown_names)
        idx === nothing || (interior[idx] = true)
    end
    owned = Int[]
    for (j, e) in enumerate(elements)
        any(i -> interior[i], e.cols) || continue
        push!(owned, j)
        # Internal device states/currents follow their device.
        for col in e.cols
            startswith(c.unknown_names[col], "v:") || (interior[col] = true)
        end
    end
    indices = findall(interior)
    # Devices named inside the instance (SPICE subcircuits) are keyed by name;
    # others (e.g. model instances attached to MetaComponent nodes) by the local
    # keys of the named interior unknowns they touch and their model type.
    named(i) = occursin(token, lowercase(c.unknown_names[i]))
    dkeys = String[]
    for j in owned
        e = elements[j]
        label = lowercase(e.name)
        if occursin(token, label)
            push!(dkeys, _mor_key(label, token))
        else
            touched = sort!([_mor_key(c.unknown_names[col], token) for col in e.cols if interior[col] && named(col)])
            model = e.kind == :branch ? c.blocks[e.index].instance.implementation :
                c.devices[e.index].instance.implementation
            base = "@" * join(touched, ",") * "#" * string(nameof(typeof(model)))
            k = count(d -> d == base || startswith(d, base * "~"), dkeys)
            push!(dkeys, k == 0 ? base : base * "~$k")
        end
    end
    # Interior unknowns without the instance name (device currents/states) are
    # keyed by their device and position.
    keys = map(indices) do i
        named(i) && return _mor_key(c.unknown_names[i], token)
        for (j, key) in zip(owned, dkeys)
            p = findfirst(==(i), elements[j].cols)
            p === nothing || return key * "/" * string(p)
        end
        return _mor_key(c.unknown_names[i], token)
    end
    allunique(keys) || throw(ArgumentError("instance $name: interior unknown names are not unique after removing the instance name"))
    order = sortperm(keys)
    allunique(dkeys) || throw(ArgumentError("instance $name: device names are not unique after removing the instance name"))
    dorder = sortperm(dkeys)
    for i in indices
        occursin(token, lowercase(c.unknown_names[i])) || continue
        occursin(token, lowercase(c.row_names[i])) ||
            throw(ArgumentError("instance $name: equation row $(c.row_names[i]) is not aligned with interior unknown $(c.unknown_names[i])"))
    end
    return (; name=String(name), interior=indices[order], keys=keys[order],
        devices=owned[dorder], device_keys=dkeys[dorder])
end

function _mor_instances(c, elements, names)
    names isa AbstractString && (names = [names])
    isempty(names) && return NamedTuple[]
    found = [_mor_instance(c, elements, n) for n in names]
    allunique(lowercase.(getfield.(found, :name))) || throw(ArgumentError("duplicate instance names"))
    seen = falses(length(c.unknown_names))
    owned = falses(length(elements))
    for f in found
        any(seen[f.interior]) && throw(ArgumentError("instances overlap (nested or shared interior unknowns)"))
        seen[f.interior] .= true
        any(owned[f.devices]) && throw(ArgumentError("a device touches the interiors of several instances"))
        owned[f.devices] .= true
    end
    for (j, e) in enumerate(elements)
        owned[j] && continue
        any(i -> seen[i], e.cols) &&
            throw(ArgumentError("device $(e.name) couples interiors of reduced instances"))
    end
    return found
end

# Passive-form row signs (as in PRIMA): netlist branch-current rows are negated
# so that the Galerkin test basis `W = D*T` preserves the passive structure
# (`G + Gᵀ ⪰ 0`, `C ⪰ 0` for R/L/C) of the projected linear part.
_mor_row_signs(c::CompiledNonlinearCircuit) =
    [startswith(u, "i:") ? -1.0 : 1.0 for u in c.unknown_names]

# ---------------------------------------------------------------------------
# Generic (training) evaluation of one element at a full state

function _mor_element_values(c::CompiledNonlinearCircuit, e, x::AbstractVector{Float64})
    if e.kind == :branch
        b = c.blocks[e.index]
        y = Vector(b.map * x)
        q, f, dq, df = b.instance.implementation.kernel(y)
        return b.rows, Vector{Float64}(vec(q)), Vector{Float64}(vec(f))
    end
    d = c.devices[e.index]
    m = d.instance.implementation
    L = length(d.cols)
    y = SVector{L,Float64}(ntuple(j -> d.cols[j] == 0 ? 0.0 : x[d.cols[j]], L))
    q, f = _terminal_values(m, y)
    keep = findall(!=(0), d.rows)
    return d.rows[keep], Vector(q)[keep], Vector(f)[keep]
end

# ---------------------------------------------------------------------------
# Snapshots and training

"""
    subcircuit_snapshots(c, results, instances; stride=1) -> NamedTuple

Interior states of `instances` (instance names, e.g. `"x1"`) in the full-order
nonlinear TD `results` of the compiled circuit `c`, in the template order of
the first instance: `(; keys, device_keys, snapshots, states, instances)` with
`snapshots` an interior-by-sample matrix and `states` the matching full states.
"""
function subcircuit_snapshots(c::CompiledNonlinearCircuit, results, instances; stride::Integer=1)
    elements = _mor_elements(c)
    found = _mor_instances(c, elements, instances)
    isempty(found) && throw(ArgumentError("name at least one training instance"))
    keys, dkeys = found[1].keys, found[1].device_keys
    for f in found
        f.keys == keys && f.device_keys == dkeys ||
            throw(ArgumentError("instance $(f.name) is not a repetition of $(found[1].name) (different interior/device layout)"))
    end
    results isa AbstractVector || (results = [results])
    cols = Vector{Float64}[]
    states = Vector{Float64}[]
    owner = Int[]
    for r in results
        r.circuit === c || size(r.state, 1) == length(c.unknown_names) ||
            throw(ArgumentError("training result does not belong to the compiled circuit"))
        for s in 1:stride:size(r.state, 2)
            x = r.state[:, s]
            for (k, f) in enumerate(found)
                push!(cols, x[f.interior]); push!(states, x); push!(owner, k)
            end
        end
    end
    return (; keys, device_keys=dkeys, snapshots=reduce(hcat, cols), states, owner,
        instances=found, elements)
end

# Lawson–Hanson NNLS with greedy early termination (ECSW): sparse w ≥ 0 with
# ‖G w - b‖ <= tol*‖b‖ or at most `limit` positive entries.
function _mor_nnls(G::Matrix{Float64}, b::Vector{Float64}, tol, limit)
    m, n = size(G)
    w = zeros(n)
    P = Int[]
    target = tol * norm(b)
    r = copy(b)
    for _ in 1:3n
        norm(r) <= target && break
        length(P) >= limit && break
        grad = transpose(G) * r
        grad[P] .= -Inf
        j = argmax(grad)
        grad[j] <= 1e-14 * norm(b) * maximum(norm, eachcol(G); init=1.0) && break
        push!(P, j)
        for _ in 1:3n
            s = zeros(n)
            s[P] = G[:, P] \ b
            if all(>(0), s[P])
                w = s
                break
            end
            alpha = minimum(w[k] / (w[k] - s[k]) for k in P if s[k] <= 0)
            w .+= alpha .* (s .- w)
            filter!(k -> w[k] > 1e-14 * maximum(w; init=0.0), P)
            for k in 1:n
                k in P || (w[k] = 0.0)
            end
            isempty(P) && break
        end
        r = b - G * w
    end
    return w, norm(b - G * w) / max(norm(b), floatmin())
end

"""
    train_subcircuit_reduction(c, training_results; instances,
                               options=SubcircuitReductionOptions()) -> SubcircuitReduction

Offline training of a reduced model for repeated instances of one nonlinear
subcircuit definition (MetaComponent / SPICE `.subckt`; instances are named by
their hierarchical instance name, e.g. `"x1"`). `training_results` are
full-order nonlinear TD results (`solve_transient(c, ...)`) of the compiled
training circuit `c`; every listed instance contributes interior snapshots.

1. POD: SVD of the interior snapshots scaled by `c.state_scales`; basis of
   order `r` (`options.pod_rtol`, `options.max_order`).
2. ECSW: for every snapshot projected onto the basis, the Galerkin-projected
   charges and currents of each device of the instance (interior rows projected
   by the basis, port rows exact) form one column of a training matrix;
   nonnegative least squares picks a sparse set of devices and weights that
   reproduces the sum of all devices to `options.sampling_rtol` (charge and
   current blocks normalized separately).

The reduced model is a property of the definition, not of the training
circuit: `reduce_subcircuits` applies it to any circuit containing instances
with the same interior layout. Metadata reports training-domain errors
(`pod_error`, `sampling_error`, `projection_error` of the snapshots), not a
global bound; validate held-out trajectories with
`validate_subcircuit_reduction`.
"""
function train_subcircuit_reduction(c::CompiledNonlinearCircuit, training; instances,
                                    options::SubcircuitReductionOptions=SubcircuitReductionOptions())
    data = subcircuit_snapshots(c, training, instances; stride=options.snapshot_stride)
    X = data.snapshots
    first_instance = data.instances[1]
    scales = c.state_scales[first_instance.interior]
    Xs = X ./ scales
    F = svd(Xs)
    total = sum(abs2, F.S)
    total > 0 || throw(ArgumentError("training snapshots are identically zero; excite the subcircuit"))
    tail = reverse(cumsum(reverse(abs2.(F.S))))
    r = findfirst(k -> (k == length(F.S) ? 0.0 : tail[k+1]) <= options.pod_rtol^2 * total, 1:length(F.S))
    r = min(r === nothing ? length(F.S) : r, options.max_order, size(X, 1))
    U = F.U[:, 1:r]
    basis = scales .* U                       # raw units: x ≈ basis*z
    projector = Matrix(transpose(U) ./ transpose(scales))   # z = projector*x
    pod_error = r == length(F.S) ? 0.0 : sqrt(tail[r+1] / total)
    projected = basis * (projector * X)
    projection_error = norm((projected - X) ./ scales) / norm(Xs)
    # ECSW training matrix.
    elements = data.elements
    signs = _mor_row_signs(c)
    ndev = length(data.device_keys)
    rowsf, rowsq = Vector{Vector{Float64}}(), Vector{Vector{Float64}}()
    cf = [Float64[] for _ in 1:ndev]
    cq = [Float64[] for _ in 1:ndev]
    bf, bq = Float64[], Float64[]
    for (s, x) in enumerate(data.states)
        inst = data.instances[data.owner[s]]
        xt = copy(x)
        xt[inst.interior] .= basis * (projector * x[inst.interior])
        local_row = Dict(i => k for (k, i) in enumerate(inst.interior))
        exterior_rows = Int[]
        for j in inst.devices, row in elements[j].rows
            haskey(local_row, row) || push!(exterior_rows, row)
        end
        sort!(unique!(exterior_rows))
        ext_index = Dict(row => r + k for (k, row) in enumerate(exterior_rows))
        m = r + length(exterior_rows)
        sumf, sumq = zeros(m), zeros(m)
        for (k, j) in enumerate(inst.devices)
            rows, q, f = _mor_element_values(c, elements[j], xt)
            pf, pq = zeros(m), zeros(m)
            for (i, row) in enumerate(rows)
                li = get(local_row, row, 0)
                if li != 0
                    @views pf[1:r] .+= (signs[row] * f[i]) .* basis[li, :]
                    @views pq[1:r] .+= (signs[row] * q[i]) .* basis[li, :]
                else
                    pf[ext_index[row]] += f[i]
                    pq[ext_index[row]] += q[i]
                end
            end
            append!(cf[k], pf); append!(cq[k], pq)
            sumf .+= pf; sumq .+= pq
        end
        append!(bf, sumf); append!(bq, sumq)
    end
    nf, nq = max(norm(bf), floatmin()), max(norm(bq), floatmin())
    useq = norm(bq) > 0
    G = zeros(length(bf) + (useq ? length(bq) : 0), ndev)
    for k in 1:ndev
        G[1:length(bf), k] .= cf[k] ./ nf
        useq && (G[length(bf)+1:end, k] .= cq[k] ./ nq)
    end
    btarget = useq ? vcat(bf ./ nf, bq ./ nq) : bf ./ nf
    if options.hyperreduce && ndev > 0
        w, sampling_error = _mor_nnls(G, btarget, options.sampling_rtol, options.max_samples)
        keep = findall(>(0), w)
        sampling_error <= options.sampling_rtol || length(keep) >= options.max_samples ||
            @warn "ECSW stopped at relative residual $sampling_error above sampling_rtol"
    else
        w, keep = ones(ndev), collect(1:ndev)
        sampling_error = 0.0
    end
    metadata = (; order=r, interior_unknowns=size(X, 1), devices=ndev, sampled_devices=length(keep),
        snapshots=size(X, 2), training_instances=getfield.(data.instances, :name),
        singular_values=copy(F.S), pod_error, projection_error, sampling_error,
        pod_rtol=options.pod_rtol, sampling_rtol=options.sampling_rtol, hyperreduce=options.hyperreduce,
        criterion="training-domain POD energy and ECSW fit residuals; not a trajectory bound",
        limitations="valid for the training excitation domain; validate held-out trajectories and time step convergence")
    return SubcircuitReduction(copy(data.keys), copy(data.device_keys), basis, projector,
        data.device_keys[keep], w[keep], metadata)
end

# ---------------------------------------------------------------------------
# Reduced (projected) circuit

"""
Galerkin projection of a compiled nonlinear circuit in which the interior
unknowns of the listed instances are replaced by the reduced coordinates of a
`SubcircuitReduction` (`x = T*ξ`: exterior unknowns, including every port node,
are kept exactly) and their devices by the ECSW sample. Integrate with
`solve_transient`; observables via `node_voltage` reconstruct `x = T*ξ`.
`reduce_subcircuits(c, nothing)` is the identity projection with all devices
(the full-order reference on the same integrator).
"""
struct ReducedNonlinearCircuit
    circuit::CompiledNonlinearCircuit
    model::Union{Nothing,SubcircuitReduction}
    T::SparseMatrixCSC{Float64,Int}
    exterior::Vector{Int}
    instances::Vector{String}
    E::SparseMatrixCSC{Float64,Int}
    K::SparseMatrixCSC{Float64,Int}
    stamps::Dict{String,Vector{Float64}}
    elements::Vector{Int}
    weights::Vector{Float64}
    row_scales::Vector{Float64}
    metadata::NamedTuple
end

function Base.show(io::IO, r::ReducedNonlinearCircuit)
    m = r.metadata
    print(io, "ReducedNonlinearCircuit(", m.full_dimension, " → ", m.dimension, " unknowns, ",
        length(r.instances), " reduced instances, devices ", m.devices_evaluated, "/", m.devices, ")")
end

"""
    reduce_subcircuits(c::CompiledNonlinearCircuit, model::SubcircuitReduction; instances)
    reduce_subcircuits(c, nothing)

Apply a trained subcircuit model to the named instances of `c` (any circuit
whose instances have the training layout; unlisted instances and all other
devices stay exact). Linear `E`/`K` parts and source stamps are projected
exactly (`Tᵀ E T`, `Tᵀ K T`, `Tᵀ b`); reduced instances evaluate only their
sampled devices with ECSW weights, Galerkin-projected (port rows exact).
"""
function reduce_subcircuits(c::CompiledNonlinearCircuit, model::Union{Nothing,SubcircuitReduction};
                            instances=String[])
    elements = _mor_elements(c)
    n = length(c.unknown_names)
    names = model === nothing ? String[] : (instances isa AbstractString ? [instances] : collect(instances))
    model === nothing && !isempty(instances) &&
        throw(ArgumentError("the identity reduction takes no instances"))
    found = _mor_instances(c, elements, names)
    interior = falses(n)
    for f in found
        f.keys == model.keys && f.device_keys == model.device_keys ||
            throw(ArgumentError("instance $(f.name) does not match the trained subcircuit layout"))
        interior[f.interior] .= true
    end
    exterior = findall(!, interior)
    ne = length(exterior)
    r = model === nothing ? 0 : size(model.basis, 2)
    TI, TJ, TV = collect(exterior), collect(1:ne), ones(ne)
    for (k, f) in enumerate(found)
        base = ne + (k - 1) * r
        for a in 1:r, (li, i) in enumerate(f.interior)
            v = model.basis[li, a]
            iszero(v) && continue
            push!(TI, i); push!(TJ, base + a); push!(TV, v)
        end
    end
    nr = ne + length(found) * r
    T = sparse(TI, TJ, TV, n, nr)
    Wt = sparse(transpose(Diagonal(_mor_row_signs(c)) * T))
    Er = dropzeros!(sparse(Wt * c.E * T))
    Kr = dropzeros!(sparse(Wt * c.K * T))
    stamps = Dict(name => Vector(Wt * stamp) for (name, stamp) in c.source_stamps)
    # Devices: exact (weight 1) outside reduced instances, sampled inside.
    chosen, weights = Int[], Float64[]
    owned = falses(length(elements))
    for f in found
        owned[f.devices] .= true
        lookup = Dict(k => j for (k, j) in zip(f.device_keys, f.devices))
        for (key, w) in zip(model.sampled, model.weights)
            push!(chosen, lookup[key]); push!(weights, w)
        end
    end
    for j in eachindex(elements)
        owned[j] || (push!(chosen, j); push!(weights, 1.0))
    end
    scales = Vector{Float64}(undef, nr)
    scales[1:ne] .= c.row_scales[exterior]
    for (k, f) in enumerate(found), a in 1:r
        scales[ne+(k-1)*r+a] = sum(abs.(model.basis[:, a]) .* c.row_scales[f.interior])
    end
    metadata = (; full_dimension=n, dimension=nr, exterior=ne, order=r,
        reduced_instances=length(found), devices=length(elements), devices_evaluated=length(chosen),
        model=model === nothing ? nothing : model.metadata)
    return ReducedNonlinearCircuit(c, model, T, exterior, getfield.(found, :name), Er, Kr, stamps,
        chosen, weights, scales, metadata)
end

# Typed online device groups: per device the reduced support `S`, the local
# coordinate map `M` (N×|S|, y = M*ξ[S]) and the weighted projection
# `P` (|S|×R, contributions to the reduced rows S).
struct _MORGroup{K,M,N,R}
    models::Vector{M}
    support::Vector{Vector{Int}}
    map::Vector{Matrix{Float64}}
    proj::Vector{Matrix{Float64}}
    stamp::Vector{Matrix{Int}}
end

mutable struct _MOREvaluator{G<:Tuple}
    E::SparseMatrixCSC{Float64,Int}
    K::SparseMatrixCSC{Float64,Int}
    q::Vector{Float64}
    f::Vector{Float64}
    dq::SparseMatrixCSC{Float64,Int}
    df::SparseMatrixCSC{Float64,Int}
    dq0::Vector{Float64}
    df0::Vector{Float64}
    groups::G
    evaluations::Int
    device_evaluations::Int
end

function _mor_device_data(c, rc::ReducedNonlinearCircuit, j, weight, Tt)
    e = _mor_elements(c)[j]
    return _mor_device_data(c, rc, e, weight, Tt)
end

function _mor_device_data(c, rc::ReducedNonlinearCircuit, e::NamedTuple, weight, Tt)
    T = rc.T
    if e.kind == :branch
        b = c.blocks[e.index]
        model = b.instance.implementation
        map = sparse(b.map * T)                     # N × nr
        rows = b.rows
        N, R = size(b.map, 1), length(rows)
    else
        d = c.devices[e.index]
        model = d.instance.implementation
        L = length(d.cols)
        I, J = Int[], Int[]
        for (k, col) in enumerate(d.cols)
            col == 0 && continue
            push!(I, k); push!(J, col)
        end
        A = sparse(I, J, ones(length(I)), L, size(T, 1))
        map = sparse(A * T)
        rows = d.rows
        N, R = L, L
    end
    # Projection rows: reduced coordinates touched by the device rows.
    support = Int[]
    for row in rows
        row == 0 && continue
        append!(support, findnz(T[row, :])[1])
    end
    append!(support, findnz(sparse(sum(abs.(map); dims=1)))[2])
    sort!(unique!(support))
    Mloc = Matrix(map[:, support])
    P = zeros(length(support), R)
    signs = _mor_row_signs(c)
    for (i, row) in enumerate(rows)
        row == 0 && continue
        for (a, s) in enumerate(support)
            P[a, i] = weight * signs[row] * T[row, s]
        end
    end
    return (; kind=e.kind, model, N, R, support, map=Mloc, proj=P)
end

function _mor_evaluator(rc::ReducedNonlinearCircuit)
    c = rc.circuit
    elements = _mor_elements(c)
    Tt = sparse(transpose(rc.T))
    data = [_mor_device_data(c, rc, elements[j], w, Tt) for (j, w) in zip(rc.elements, rc.weights)]
    nr = size(rc.T, 2)
    PI, PJ = Int[], Int[]
    for A in (rc.E, rc.K)
        i, j, _ = findnz(A)
        append!(PI, i); append!(PJ, j)
    end
    append!(PI, 1:nr); append!(PJ, 1:nr)
    for d in data, a in d.support, b in d.support
        push!(PI, a); push!(PJ, b)
    end
    pattern = sparse(PI, PJ, zeros(length(PI)), nr, nr)
    nzindex(i, j) = (r = nzrange(pattern, j); r[searchsortedfirst(view(rowvals(pattern), r), i)])
    keyof(d) = (d.kind, typeof(d.model), d.N, d.R)
    buckets = Dict{Any,Vector{Int}}()
    order = Any[]
    for (k, d) in enumerate(data)
        key = keyof(d)
        haskey(buckets, key) || (buckets[key] = Int[]; push!(order, key))
        push!(buckets[key], k)
    end
    groups = Tuple(begin
        kind, M, N, R = key
        members = data[buckets[key]]
        _MORGroup{kind,M,N,R}([d.model for d in members], [d.support for d in members],
            [d.map for d in members], [d.proj for d in members],
            [[nzindex(a, b) for a in d.support, b in d.support] for d in members])
    end for key in order)
    dq0 = _td_scatter(pattern, rc.E)
    df0 = _td_scatter(pattern, rc.K)
    dq = SparseMatrixCSC(nr, nr, copy(pattern.colptr), copy(rowvals(pattern)), copy(dq0))
    df = SparseMatrixCSC(nr, nr, copy(pattern.colptr), copy(rowvals(pattern)), copy(df0))
    return _MOREvaluator(rc.E, rc.K, zeros(nr), zeros(nr), dq, df, dq0, df0, groups, 0, 0)
end

@inline function _mor_kernel(::_MORGroup{:branch,M,N,R}, m, y, jacobian) where {M,N,R}
    q, f, dq, df = m.kernel(y)
    all(isfinite, q) && all(isfinite, f) && all(isfinite, dq) && all(isfinite, df) ||
        throw(DomainError(y, "constitutive q/f or analytic derivatives are nonfinite"))
    return q, f, dq, df
end
@inline function _mor_kernel(::_MORGroup{:terminal,M,N,R}, m, y, jacobian) where {M,N,R}
    if !jacobian
        q, f = _terminal_values(m, y)
        all(isfinite, q) && all(isfinite, f) || throw(DomainError(y, "device returned nonfinite values"))
        return q, f, zero(SMatrix{N,N,Float64}), zero(SMatrix{N,N,Float64})
    end
    out = _terminal_jacobian(m, y)
    all(a -> all(isfinite, a), out) || throw(DomainError(y, "device returned nonfinite values"))
    return out
end

function _mor_evaluate_group!(ev::_MOREvaluator, g::_MORGroup{K,M,N,R}, x, jacobian) where {K,M,N,R}
    q, f = ev.q, ev.f
    dqv, dfv = nonzeros(ev.dq), nonzeros(ev.df)
    @inbounds for d in eachindex(g.models)
        S, Mm, P = g.support[d], g.map[d], g.proj[d]
        y = SVector{N,Float64}(ntuple(Val(N)) do j
            s = 0.0
            for a in eachindex(S)
                s += Mm[j, a] * x[S[a]]
            end
            s
        end)
        lq, lf, ldq, ldf = _mor_kernel(g, g.models[d], y, jacobian)
        for a in eachindex(S)
            sq, sf = 0.0, 0.0
            for i in 1:R
                sq += P[a, i] * lq[i]
                sf += P[a, i] * lf[i]
            end
            q[S[a]] += sq
            f[S[a]] += sf
        end
        jacobian || continue
        stamp = g.stamp[d]
        for b in eachindex(S)
            tq = SVector{R,Float64}(ntuple(i -> (s = 0.0; for j in 1:N; s += ldq[i, j] * Mm[j, b]; end; s), Val(R)))
            tf = SVector{R,Float64}(ntuple(i -> (s = 0.0; for j in 1:N; s += ldf[i, j] * Mm[j, b]; end; s), Val(R)))
            for a in eachindex(S)
                sq, sf = 0.0, 0.0
                for i in 1:R
                    sq += P[a, i] * tq[i]
                    sf += P[a, i] * tf[i]
                end
                k = stamp[a, b]
                dqv[k] += sq
                dfv[k] += sf
            end
        end
    end
    ev.device_evaluations += length(g.models)
    return nothing
end

@inline _mor_evaluate_groups!(ev, ::Tuple{}, x, jacobian) = nothing
@inline function _mor_evaluate_groups!(ev, groups::Tuple, x, jacobian)
    _mor_evaluate_group!(ev, first(groups), x, jacobian)
    _mor_evaluate_groups!(ev, Base.tail(groups), x, jacobian)
end

function _mor_evaluate!(ev::_MOREvaluator, x::AbstractVector; jacobian::Bool=true)
    mul!(ev.q, ev.E, x)
    mul!(ev.f, ev.K, x)
    if jacobian
        copyto!(nonzeros(ev.dq), ev.dq0)
        copyto!(nonzeros(ev.df), ev.df0)
    end
    _mor_evaluate_groups!(ev, ev.groups, x, jacobian)
    all(isfinite, ev.q) && all(isfinite, ev.f) || throw(DomainError(x, "reduced constitutive overflow"))
    ev.evaluations += 1
    return ev
end

function _mor_combine!(J::SparseMatrixCSC, ev::_MOREvaluator, alpha, beta)
    Jv, dqv, dfv = nonzeros(J), nonzeros(ev.dq), nonzeros(ev.df)
    @inbounds @simd for k in eachindex(Jv)
        Jv[k] = alpha * dqv[k] + beta * dfv[k]
    end
    return J
end

# ---------------------------------------------------------------------------
# Transient solve of the projected DAE  d/dt q(ξ) + f(ξ) = Tᵀ b(t)

"""Probe-free transient result of a `ReducedNonlinearCircuit`; `reduced_state`
holds `ξ` at the samples, `node_voltage`/`full_state` reconstruct `x = T*ξ`."""
struct ReducedNonlinearTransientResult
    circuit::ReducedNonlinearCircuit
    time::Vector{Float64}
    reduced_state::Matrix{Float64}
    method::Symbol
    steps::Int
    refinements::Int
    metadata::NamedTuple
end

"""`full_state(r)`: full-order states `T*ξ` (unknown-by-sample) of a reduced run."""
full_state(r::ReducedNonlinearTransientResult) = r.circuit.T * r.reduced_state

function node_voltage(r::ReducedNonlinearTransientResult, positive, negative="0")
    c = r.circuit.circuit
    function row(node)
        node = _node_name(node)
        node == "0" && return spzeros(size(r.circuit.T, 2))
        i = findfirst(==("v:" * node), c.unknown_names)
        i === nothing && throw(ArgumentError("unknown node '$node'"))
        return r.circuit.T[i, :]
    end
    w = Vector(row(positive) - row(negative))
    return vec(transpose(w) * r.reduced_state)
end

function _mor_laws(c::CompiledNonlinearCircuit, waveforms)
    sources = filter(e -> e.kind in (:V, :I), c.netlist.elements)
    overrides = _transient_overrides(waveforms, getfield.(sources, :name), "waveform")
    laws = Any[get(overrides, e.name, e.waveform === nothing ? e.dc : e.waveform) for e in sources]
    for law in laws
        law isa Real && !(law isa Bool) || applicable(law, 0.0) ||
            throw(ArgumentError("source law must be real or callable"))
    end
    return getfield.(sources, :name), laws
end

function _mor_rhs!(rhs, rc, names, laws, t)
    fill!(rhs, 0.0)
    for (name, law) in zip(names, laws)
        v = _transient_real(law isa Real ? law : law(t), "source $name at $t s")
        iszero(v) && continue
        rhs .+= v .* rc.stamps[name]
    end
    return rhs
end

# Chord (modified) Newton for one implicit step with a Jacobian factorization
# kept across steps of equal size: residual-only iterations while the
# contraction is at most 1/2, a fresh Jacobian otherwise, residual-decreasing
# backtracking, convergence on the scaled residual.
mutable struct _MORChord
    J::SparseMatrixCSC{Float64,Int}
    cache::LinearSolveCache
    h::Float64
    r::Vector{Float64}
    rt::Vector{Float64}
    d::Vector{Float64}
    trial::Vector{Float64}
    norm::Float64
    iterations::Int
end
_MORChord(J, cache, n) = _MORChord(J, cache, NaN, zeros(n), zeros(n), zeros(n), zeros(n), Inf, 0)

function _mor_step_residual!(r, ev, z, qold, fold, rhs, nrhs, h, theta, scales, jacobian)
    try
        _mor_evaluate!(ev, z; jacobian)
    catch e
        e isa DomainError || rethrow()
        return Inf
    end
    m = 0.0
    q, f = ev.q, ev.f
    @inbounds for i in eachindex(r)
        r[i] = (q[i] - qold[i]) / h + theta * (f[i] - nrhs[i]) + (1 - theta) * (fold[i] - rhs[i])
        m = max(m, abs(r[i]) / scales[i])
    end
    return isfinite(m) ? m : Inf
end

function _mor_refresh!(w::_MORChord, ev, z, qold, fold, rhs, nrhs, h, theta, scales)
    w.norm = _mor_step_residual!(w.r, ev, z, qold, fold, rhs, nrhs, h, theta, scales, true)
    isfinite(w.norm) || return false
    try
        factorize!(w.cache, _mor_combine!(w.J, ev, 1 / h, theta))
    catch e
        e isa CircuitSolveError || rethrow()
        w.h = NaN
        return false
    end
    w.h = h
    return true
end

function _mor_chord!(w::_MORChord, ev, z, qold, fold, rhs, nrhs, h, theta, scales, tol, maxiter)
    fresh = false
    if w.h == h
        w.norm = _mor_step_residual!(w.r, ev, z, qold, fold, rhs, nrhs, h, theta, scales, false)
    else
        _mor_refresh!(w, ev, z, qold, fold, rhs, nrhs, h, theta, scales) || return false
        fresh = true
    end
    for _ in 1:maxiter
        isfinite(w.norm) || return false
        w.norm <= tol && return true
        w.iterations += 1
        solve!(w.d, w.cache, w.r)
        alpha, accepted, ratio = 1.0, false, Inf
        for _ in 0:6
            @. w.trial = z - alpha * w.d
            nt = _mor_step_residual!(w.rt, ev, w.trial, qold, fold, rhs, nrhs, h, theta, scales, false)
            if nt <= tol || nt < (1 - 1e-4 * alpha) * w.norm
                copyto!(z, w.trial)
                w.r, w.rt = w.rt, w.r
                ratio = nt / w.norm
                w.norm = nt
                accepted = true
                break
            end
            alpha /= 2
        end
        if !accepted || (ratio > 0.5 && w.norm > tol)
            fresh && !accepted && return false
            if !fresh || !accepted
                _mor_refresh!(w, ev, z, qold, fold, rhs, nrhs, h, theta, scales) || return false
                fresh = true
            end
        end
    end
    return w.norm <= tol
end

"""
    solve_transient(rc::ReducedNonlinearCircuit, times; waveforms=Dict(),
                    method=:trapezoidal, maxstep=nothing, minstep=nothing,
                    breakpoints=Float64[], initial=nothing, atol=1e-10, rtol=1e-8,
                    maxiter=50, maxsteps=10^7, partition=nothing)

Implicit trapezoidal (or backward Euler) integration of the projected DAE on
the nominal grid (output samples, breakpoints and source corners, at most
`maxstep` apart; a step whose damped Newton fails is halved down to
`minstep`). `initial=nothing` solves the reduced DC operating point at the
first sample (from zero, falling back to the projected full-order DC point);
a full-order state vector is projected (`ξ` = exterior values and `projector*x`
per reduced instance). One KLU `LinearSolveCache` (optionally partitioned) is
reused for the whole run; each step is solved by chord (modified) Newton from a
linear predictor, keeping the Jacobian factorization across steps of equal
size while the iteration contracts by at least 1/2 (residual backtracking, a
fresh Jacobian otherwise); convergence is `‖r ./ row_scales‖∞ <= atol + rtol`.
`metadata` reports `device_evaluations` (device kernel calls), `evaluations`,
`jacobian_factorizations` and `newton_iterations`.
"""
function solve_transient(rc::ReducedNonlinearCircuit, times; waveforms=Dict(), method=:trapezoidal,
                         maxstep=nothing, minstep=nothing, breakpoints=Float64[], initial=nothing,
                         atol=1e-10, rtol=1e-8, maxiter=50, maxsteps=10_000_000, partition=nothing)
    method in (:trapezoidal, :backward_euler) || throw(ArgumentError("method must be :trapezoidal or :backward_euler"))
    t = [_transient_real(v, "sample time"; minimum=0) for v in times]
    length(t) >= 2 && all(>(0), diff(t)) || throw(ArgumentError("sample times must increase strictly"))
    limit = maxstep === nothing ? minimum(diff(t)) : _transient_real(maxstep, "maxstep"; minimum=0, strict=true)
    floorstep = minstep === nothing ? limit / 2^20 : _transient_real(minstep, "minstep"; minimum=0, strict=true)
    budget = _hb_integer(maxsteps, "maxsteps"; minimum=1)
    names, laws = _mor_laws(rc.circuit, waveforms)
    breaks = [_transient_real(v, "breakpoint"; minimum=first(t)) for v in breakpoints]
    for law in laws
        append!(breaks, source_breakpoints(law, first(t), last(t)))
    end
    filter!(b -> first(t) < b < last(t), breaks)
    events = sort!(unique(vcat(t, breaks)))
    breakset = Set(breaks)
    ev = _mor_evaluator(rc)
    nr = size(rc.T, 2)
    J = SparseMatrixCSC(nr, nr, copy(ev.dq.colptr), copy(rowvals(ev.dq)), zeros(nnz(ev.dq)))
    cache = partition === nothing ? LinearSolveCache(; context="reduced subcircuit TD Jacobian") :
        LinearSolveCache(; context="reduced subcircuit TD Jacobian", partition)
    rhs, next_rhs = zeros(nr), zeros(nr)
    residual, trial = zeros(nr), zeros(nr)
    _mor_rhs!(rhs, rc, names, laws, first(t))
    scales = rc.row_scales
    x = zeros(nr)
    if initial === nothing
        dc = z -> (_mor_evaluate!(ev, z); residual .= ev.f .- rhs; (residual, _mor_combine!(J, ev, 0.0, 1.0)))
        dcr = z -> (_mor_evaluate!(ev, z; jacobian=false); trial .= ev.f .- rhs; trial)
        x = try
            _nl_newton(dc, x, scales; analysis=:dc, atol, rtol, maxiter=200, linear_cache=cache,
                residual_evaluate=dcr).x
        catch e
            e isa Union{NonlinearConvergenceError,CircuitSolveError} || rethrow()
            full = initialize_nonlinear(rc.circuit; t=first(t), waveforms).state
            _nl_newton(dc, _mor_project(rc, full), scales; analysis=:dc, atol, rtol, maxiter=200,
                linear_cache=cache, residual_evaluate=dcr).x
        end
    else
        length(initial) == size(rc.T, 1) || throw(DimensionMismatch("initial state must be a full-order state vector"))
        x = _mor_project(rc, collect(Float64, initial))
    end
    states = zeros(nr, length(t))
    states[:, 1] .= x
    theta = method == :trapezoidal ? 0.5 : 1.0
    _mor_evaluate!(ev, x; jacobian=false)
    qold, fold = copy(ev.q), copy(ev.f)
    steps, refinements, output = 0, 0, 2
    current = first(t)
    chord = _MORChord(J, cache, nr)
    z, xprev, hprev = zeros(nr), zeros(nr), 0.0
    for stop in events[2:end]
        pieces = max(1, ceil(Int, (stop - current) / limit))
        nominal = (stop - current) / pieces
        while current < stop
            steps < budget || throw(CircuitSolveError("reduced TD maxsteps exhausted"))
            h = min(nominal, stop - current)
            while true
                right = current + h
                gap = stop - right
                if gap <= 1e-9 * h
                    right = stop; h = stop - current
                end
                _mor_rhs!(next_rhs, rc, names, laws, right == stop && stop in breakset ? prevfloat(stop) : right)
                # Linear predictor from the previous accepted step (not across breakpoints).
                if hprev > 0
                    @. z = x + (x - xprev) * (h / hprev)
                else
                    copyto!(z, x)
                end
                converged = _mor_chord!(chord, ev, z, qold, fold, rhs, next_rhs, h, theta, scales,
                    atol + rtol, maxiter)
                if !converged
                    h /= 2; refinements += 1
                    h >= floorstep || throw(NonlinearConvergenceError(:td, :minstep, steps, chord.norm,
                        "reduced Newton failed at t=$current after refinement"))
                    continue
                end
                all(isfinite, z) || throw(CircuitSolveError("reduced TD step produced nonfinite state"))
                copyto!(xprev, x); copyto!(x, z); hprev = h
                _mor_evaluate!(ev, x; jacobian=false)
                qold .= ev.q; fold .= ev.f
                rhs .= next_rhs
                current = right
                steps += 1
                break
            end
        end
        _mor_rhs!(rhs, rc, names, laws, stop)
        stop in breakset && (hprev = 0.0)
        if output <= length(t) && stop == t[output]
            states[:, output] .= x
            output += 1
        end
    end
    metadata = merge(rc.metadata, (; device_evaluations=ev.device_evaluations, evaluations=ev.evaluations,
        jacobian_factorizations=cache.factorizations, newton_iterations=chord.iterations,
        partition=partition_statistics(cache)))
    return ReducedNonlinearTransientResult(rc, t, states, method, steps, refinements, metadata)
end

# ξ from a full-order state: exterior values, projector*x per reduced instance.
function _mor_project(rc::ReducedNonlinearCircuit, x::Vector{Float64})
    ne = length(rc.exterior)
    xi = zeros(size(rc.T, 2))
    xi[1:ne] .= x[rc.exterior]
    rc.model === nothing && return xi
    r = size(rc.model.basis, 2)
    c = rc.circuit
    found = _mor_instances(c, _mor_elements(c), rc.instances)
    for (k, f) in enumerate(found)
        xi[ne+(k-1)*r+1:ne+k*r] .= rc.model.projector * x[f.interior]
    end
    return xi
end

# ---------------------------------------------------------------------------
# Validation

"""
    validate_subcircuit_reduction(reference, candidate; nodes, rtol=0.005, atol=1e-6,
                                  throw_on_failure=false) -> NamedTuple

Compare node voltages (`nodes`, ground-referenced) of a reduced run with a
full-order reference (`NonlinearTransientResult` or the identity
`ReducedNonlinearCircuit` run) at identical sample times. Per node the
tolerance is `atol + rtol*maximum(abs, reference)`. Returns `(; nodes,
max_error, relative_error, ratios, passed)`; with `throw_on_failure=true` a
failing check raises `ReductionToleranceError`. A measured trajectory check,
not a global certificate.
"""
function validate_subcircuit_reduction(reference, candidate; nodes, rtol=0.005, atol=1e-6,
                                       throw_on_failure::Bool=false)
    reference.time == candidate.time || throw(ArgumentError("reference and candidate need identical sample times"))
    nodes = [String(n) for n in (nodes isa AbstractString ? [nodes] : nodes)]
    isempty(nodes) && throw(ArgumentError("name at least one node"))
    max_error, relative, ratios = Float64[], Float64[], Float64[]
    for node in nodes
        a, b = node_voltage(reference, node), node_voltage(candidate, node)
        err = maximum(abs.(a .- b))
        peak = maximum(abs, a)
        push!(max_error, err)
        push!(relative, err / max(peak, floatmin()))
        push!(ratios, err / (atol + rtol * peak))
    end
    passed = all(<=(1), ratios)
    if throw_on_failure && !passed
        k = argmax(ratios)
        throw(ReductionToleranceError(0, 0, ratios[k],
            "held-out subcircuit reduction check failed at node $(nodes[k]) (max error $(max_error[k]))"))
    end
    return (; nodes, max_error, relative_error=relative, ratios, passed)
end
