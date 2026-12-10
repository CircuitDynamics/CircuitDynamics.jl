export cascade, cascade!, connect, innerconnect, terminate

function _check_connection_reference(a::Network, ports)
    all(i -> all(isreal, @view(a.z0[i, :])), ports) ||
        throw(ArgumentError("connections require real reference impedances; renormalize first"))
end

"""Allocation-free two-port Redheffer cascade kernel (port x port x frequency)."""
function cascade!(out::AbstractArray{<:Complex,3}, a::AbstractArray{<:Number,3},
                  b::AbstractArray{<:Number,3})
    size(a) == size(b) == size(out) || throw(DimensionMismatch("cascade shapes must match"))
    _parameter_shape(a)
    size(a, 1) == 2 || throw(ArgumentError("cascade requires two-ports"))
    (Base.mightalias(out, a) || Base.mightalias(out, b)) &&
        throw(ArgumentError("cascade output must not alias either input"))
    for k in axes(a, 3)
        a11, a12, a21, a22 = a[1, 1, k], a[1, 2, k], a[2, 1, k], a[2, 2, k]
        b11, b12, b21, b22 = b[1, 1, k], b[1, 2, k], b[2, 1, k], b[2, 2, k]
        d = 1 - a22 * b11
        isfinite(d) && !iszero(d) || throw(SingularException(k))
        r = inv(d)
        out[1, 1, k] = a11 + a12 * b11 * a21 * r
        out[1, 2, k] = a12 * b12 * r
        out[2, 1, k] = b21 * a21 * r
        out[2, 2, k] = b22 + b21 * a22 * b12 * r
    end
    all(isfinite, out) || throw(ArgumentError("cascade produced nonfinite parameters"))
    return out
end

function cascade(a::Network, b::Network)
    _check_frequencies(a, b)
    nports(a) == nports(b) == 2 || throw(ArgumentError("cascade requires two-ports"))
    _check_connection_reference(a, [2])
    _check_connection_reference(b, [1])
    a.s_def == b.s_def || throw(ArgumentError("wave definitions must match"))
    z = copy(b.z0)
    z[1, :] .= @view a.z0[2, :]
    bn = z == b.z0 ? b : renormalize(b, z)
    out = similar(a.s)
    cascade!(out, a.s, bn.s)
    return Network(a.frequency, out; z0=vcat(a.z0[1:1, :], bn.z0[2:2, :]),
                   name=string(a.name, " + ", b.name), s_def=a.s_def)
end

function cascade(networks::AbstractVector{<:Network})
    isempty(networks) && throw(ArgumentError("cascade list must not be empty"))
    return foldl(cascade, networks)
end

function _connection_response(s::AbstractMatrix, pairs::AbstractVector{<:Tuple{Int,Int}})
    p = size(s, 1)
    size(s, 2) == p || throw(DimensionMismatch("S must be square"))
    internal = Int[]
    for (a, b) in pairs
        1 <= a <= p && 1 <= b <= p || throw(BoundsError(s, (a, b)))
        a != b || throw(ArgumentError("cannot connect a port to itself"))
        a in internal || b in internal ?
            throw(ArgumentError("each internal port may appear only once")) : nothing
        append!(internal, (a, b))
    end
    external = setdiff(1:p, internal)
    isempty(external) && throw(ArgumentError("connection must leave at least one external port"))
    l = zeros(ComplexF64, length(external), p)
    for (i, j) in enumerate(external)
        l[i, j] = 1
    end
    isempty(internal) && return Matrix{ComplexF64}(s), l, external
    perm = zeros(ComplexF64, length(internal), length(internal))
    for j in 1:2:length(internal)
        perm[j, j + 1] = perm[j + 1, j] = 1
    end
    feedback = Matrix{ComplexF64}(I, length(internal), length(internal)) -
               perm * s[internal, internal]
    w = (s[external, internal] / feedback) * perm
    l[:, internal] .= w
    return s[external, external] + w * s[internal, external], l, external
end

"""Connect disjoint port pairs. Remaining ports retain their original ordering."""
function innerconnect(n::Network, pairs::AbstractVector{<:Tuple{Int,Int}})
    ports = reduce(vcat, ([a, b] for (a, b) in pairs); init=Int[])
    all(i -> 1 <= i <= nports(n), ports) || throw(BoundsError(n.s))
    _check_connection_reference(n, ports)
    z = copy(n.z0)
    for (a, b) in pairs
        z[b, :] .= @view z[a, :]
    end
    nn = z == n.z0 ? n : renormalize(n, z)
    first_s, _, external = _connection_response(@view(nn.s[:, :, 1]), pairs)
    out = Array{ComplexF64,3}(undef, length(external), length(external), length(n))
    out[:, :, 1] .= first_s
    for k in 2:length(n)
        out[:, :, k] .= first(_connection_response(@view(nn.s[:, :, k]), pairs))
    end
    return Network(n.frequency, out; z0=nn.z0[external, :], name=n.name, s_def=n.s_def)
end

innerconnect(n::Network, a::Integer, b::Integer) = innerconnect(n, [(Int(a), Int(b))])

"""Connect one port of each network; order is remaining A ports then remaining B ports."""
function connect(a::Network, k::Integer, b::Network, l::Integer)
    _check_frequencies(a, b)
    a.s_def == b.s_def || throw(ArgumentError("wave definitions must match"))
    1 <= k <= nports(a) && 1 <= l <= nports(b) || throw(BoundsError())
    p, q = nports(a), nports(b)
    s = zeros(ComplexF64, p + q, p + q, length(a))
    s[1:p, 1:p, :] .= a.s
    s[p+1:end, p+1:end, :] .= b.s
    composite = Network(a.frequency, s; z0=vcat(a.z0, b.z0), s_def=a.s_def)
    return innerconnect(composite, k, p + l)
end

"""Terminate a port in a scalar or frequency-dependent reflection coefficient."""
function terminate(n::Network, port::Integer, reflection=0)
    gamma = reflection isa Number ? fill(reflection, length(n)) : reflection
    length(gamma) == length(n) || throw(DimensionMismatch("termination frequency count must match"))
    1 <= port <= nports(n) || throw(BoundsError(n.s))
    load = Network(n.frequency, reshape(gamma, 1, 1, :); z0=n.z0[port:port, :], s_def=n.s_def)
    return connect(n, port, load, 1)
end
