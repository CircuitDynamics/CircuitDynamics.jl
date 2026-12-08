# Lazily computed result vectors, shared by `run_netlist`'s vector sets (AC,
# TD) and the TD results' `currents` (both engines).

"""
Saved vectors whose values are computed on first access. `pending` maps a key to
a zero-argument function; the result is cached in `values`. Behaves as an
`AbstractDict`, so `keys`, `haskey` and `length` never trigger computation;
iterating the pairs computes every pending vector. Not synchronized: one task
at a time per dictionary.
"""
struct _LazyVectors{T} <: AbstractDict{String,Vector{T}}
    values::Dict{String,Vector{T}}
    pending::Dict{String,Function}
end
_LazyVectors{T}() where {T} = _LazyVectors{T}(Dict{String,Vector{T}}(), Dict{String,Function}())

Base.length(d::_LazyVectors) = length(d.values) + length(d.pending)
Base.haskey(d::_LazyVectors, key::AbstractString) = haskey(d.values, key) || haskey(d.pending, key)
Base.keys(d::_LazyVectors) = Iterators.flatten((keys(d.values), keys(d.pending)))
function Base.getindex(d::_LazyVectors{T}, key::AbstractString) where {T}
    haskey(d.values, key) && return d.values[key]
    compute = pop!(d.pending, key)   # KeyError for unknown keys
    Threads.atomic_add!(_LAZY_VECTOR_COMPUTATIONS, 1)
    return d.values[key] = convert(Vector{T}, compute())
end
Base.get(d::_LazyVectors, key::AbstractString, default) = haskey(d, key) ? d[key] : default
function Base.setindex!(d::_LazyVectors, value, key::AbstractString)
    delete!(d.pending, key)
    d.values[key] = value
end
function Base.delete!(d::_LazyVectors, key::AbstractString)
    delete!(d.values, key); delete!(d.pending, key)
    return d
end
function Base.iterate(d::_LazyVectors, state...)
    for key in collect(keys(d.pending))
        d[key]
    end
    return iterate(d.values, state...)
end

# Number of pending vectors computed so far (all `_LazyVectors`; instrumentation
# for tests and benchmarks).
const _LAZY_VECTOR_COMPUTATIONS = Threads.Atomic{Int}(0)
