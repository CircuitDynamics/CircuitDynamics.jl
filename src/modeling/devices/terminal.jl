export TerminalDevice, device_terminals, device_states, device_storage, device_values

const _TERMINAL_ENERGY = (:passive, :lossless, :unverified, :external)

"""
Newton step limiter of a `TerminalDevice`: `f(y_new, y_old, parameters)` returns
an `SVector{K,Float64}` of limited values of `K` controlling differences
`pairs[k] = (a, b)`, i.e. `y[a] - y[b]` in local coordinates (`b = 0` limits the
single coordinate `y[a]`). See `limit_step!` for the mapping onto the MNA state.
"""
struct _TerminalLimiter{K,F}
    pairs::NTuple{K,Tuple{Int,Int}}
    f::F
end

"""
    TerminalDevice(name, terminals, kernel; states=(), parameters=(;),
                   jacobian=nothing, limiter=nothing, limit_pairs=(),
                   energy=:unverified)

N-terminal device with `S` internal states. Local coordinates
are `y = [v_1, …, v_N, z_1, …, z_S]`: the absolute node voltages of the bound
terminals (a terminal bound to ground reads `0`) followed by the internal
states. The kernel `kernel(y::SVector{L}, parameters) -> (q::SVector{L},
f::SVector{L})` returns, per terminal, the charge and current *leaving that
terminal's node into the device* (a KCL contribution) and, per internal state,
the storage and static terms of its own equation `d q/dt + f = 0`
(current/charge for `:voltage` states, voltage/flux for `:current` states).

Jacobians are computed with `ForwardDiff` dual `SVector`s (static, allocation
free), so the kernel must be generic in the element type of `y`. A hand-written
`jacobian(y, parameters) -> (q, f, dq, df)` may be supplied instead.

Storage coordinates (the linear combinations of `y` on which the charges depend)
are detected by sampling the charge Jacobian at deterministic states; its row
space and range must have equal dimension (index-1 storage). See
`device_storage`; labels read `v(a,b)` for terminal voltage differences.

`limiter`/`limit_pairs` declare SPICE-style junction limiting (`pnjlim`,
`fetlim`, `limvds`; see `limit_step!`). `energy` is metadata (`:passive`,
`:lossless`, `:unverified` or `:external`); terminal devices do not take part in
the nonlinear TD stored-energy bookkeeping.
"""
struct TerminalDevice{N,S,L,P,F,J,LM} <: AbstractConstitutiveModel
    name::String
    terminals::NTuple{N,String}
    states::NTuple{S,ConstitutiveQuantity}
    parameters::P
    kernel::F
    jacobian::J
    limiter::LM
    storage::Matrix{Float64}
    storage_labels::Vector{String}
    storage_units::Vector{Symbol}
    charge_range::Matrix{Float64}
    energy::Symbol
end

"""
    device_terminals(device::TerminalDevice) -> Vector{String}

Terminal names of an N-terminal device in declared order (the order of the
local node-voltage coordinates and of `terminals=[...]` bindings in
`instantiate_model`/`device_instance`). For behavioral devices these are the
circuit node names; reserved names (`time`, `#i:<element>`) mark exact-time and
branch-current inputs.
"""
device_terminals(m::TerminalDevice) = collect(m.terminals)

"""
    device_states(device::TerminalDevice) -> Vector{ConstitutiveQuantity}

Internal states of the device in declared order (local coordinates after the
terminals), each with its name, quantity (`:voltage` or `:current`) and unit.
In a compiled circuit they are the unknowns `"<instance>.<state>"`.
"""
device_states(m::TerminalDevice) = collect(m.states)

"""
    device_storage(device::TerminalDevice) -> (; rows, labels, units)

Storage coordinates detected from the charge Jacobian (see `TerminalDevice`):
`rows` (`k × L`) maps the local coordinates `[terminal voltages; states]` to the
`k` independent storage coordinates (reduced row echelon form, e.g. `v(a,b)` for
a capacitance between terminals `a` and `b`), with display `labels` and
`units`. A device without charges has `k = 0`. In a compiled circuit they appear
as storage names `"<instance>.<label>"` (usable in `initial` dictionaries).
Returns copies.
"""
device_storage(m::TerminalDevice) = (; rows=copy(m.storage), labels=copy(m.storage_labels),
    units=copy(m.storage_units))

_terminal_state(q::ConstitutiveQuantity) = q
function _terminal_state(spec)
    if spec isa Tuple || spec isa Pair
        name, quantity = first(spec), last(spec)
    else
        name, quantity = spec, :voltage
    end
    quantity = Symbol(quantity)
    quantity in (:voltage, :current) ||
        throw(ArgumentError("internal device states must be :voltage or :current"))
    return ConstitutiveQuantity(string(name), quantity, quantity == :voltage ? :volt : :ampere)
end

function TerminalDevice(name, terminals, kernel; states=(), parameters=NamedTuple(),
                        jacobian=nothing, limiter=nothing, limit_pairs=(),
                        energy::Symbol=:unverified)
    label = string(name)
    isempty(strip(label)) && throw(ArgumentError("device name must be nonempty"))
    terms = Tuple(_netlist_name(t, "device terminal") for t in terminals)
    N = length(terms)
    N >= 1 || throw(ArgumentError("a terminal device needs at least one terminal"))
    st = Tuple(_terminal_state(s) for s in states)
    S = length(st)
    allunique(vcat(collect(terms), [s.name for s in st])) ||
        throw(ArgumentError("device terminal/state names must be unique"))
    energy in _TERMINAL_ENERGY ||
        throw(ArgumentError("terminal device energy must be one of $(_TERMINAL_ENERGY)"))
    L = N+S
    pairs = Tuple((Int(first(p)), Int(last(p))) for p in limit_pairs)
    if limiter === nothing
        isempty(pairs) || throw(ArgumentError("limit_pairs given without a limiter"))
        lim = nothing
    else
        !isempty(pairs) || throw(ArgumentError("a limiter needs at least one limited coordinate pair"))
        all(p -> 1 <= p[1] <= L && 0 <= p[2] <= L && p[1] != p[2], pairs) ||
            throw(ArgumentError("limit pairs must name distinct local coordinates"))
        lim = _TerminalLimiter{length(pairs),typeof(limiter)}(pairs, limiter)
    end
    T = TerminalDevice{N,S,L,typeof(parameters),typeof(kernel),typeof(jacobian),typeof(lim)}
    proto = T(label, terms, st, parameters, kernel, jacobian, lim, zeros(0, L), String[],
        Symbol[], zeros(L, 0), energy)
    # Devices sharing kernel, parameters and layout (one `.model`, many
    # instances) share the validated storage analysis.
    key = (T, kernel, jacobian, lim, parameters, terms, st)
    cached = lock(() -> get(_TERMINAL_STORAGE_CACHE, key, nothing), _TERMINAL_STORAGE_LOCK)
    if cached !== nothing
        rows, labels, units, range = cached
        return T(label, terms, st, parameters, kernel, jacobian, lim, copy(rows), copy(labels),
            copy(units), copy(range), energy)
    end
    # Validate the kernel protocol (shapes; values may be singular at some states,
    # e.g. sqrt at 0, which the evaluator reports as DomainError when reached).
    y0 = zero(SVector{L,Float64})
    probed = false
    for y in _terminal_samples(proto; count=8)
        try
            _terminal_jacobian(proto, y); _terminal_values(proto, y)
        catch e
            e isa DomainError || rethrow()
            continue
        end
        probed = true
        break
    end
    probed || throw(DomainError(y0, "device $label could not be evaluated at any probe state"))
    if lim !== nothing
        r = lim.f(y0, y0, parameters)
        length(r) == length(pairs) ||
            throw(DimensionMismatch("device limiter returned $(length(r)) values, expected $(length(pairs))"))
    end
    rows, labels, units, range = _terminal_storage(proto)
    lock(_TERMINAL_STORAGE_LOCK) do
        length(_TERMINAL_STORAGE_CACHE) >= 10_000 && empty!(_TERMINAL_STORAGE_CACHE)
        _TERMINAL_STORAGE_CACHE[key] = (copy(rows), copy(labels), copy(units), copy(range))
    end
    return T(label, terms, st, parameters, kernel, jacobian, lim, rows, labels, units, range, energy)
end

const _TERMINAL_STORAGE_CACHE = Dict{Any,Any}()
const _TERMINAL_STORAGE_LOCK = ReentrantLock()

function _terminal_check(out, y, label)
    all(a -> all(isfinite, a), out) ||
        throw(DomainError(y, "device $label returned nonfinite charges/currents or derivatives"))
    return nothing
end

# ---------------------------------------------------------------------------
# Static evaluation (values, ForwardDiff Jacobians)

struct _TerminalTagF end
const _TerminalTag = typeof(ForwardDiff.Tag(_TerminalTagF(), Float64))

@inline _dvalue(x::ForwardDiff.Dual) = Float64(ForwardDiff.value(x))
@inline _dvalue(x::Real) = Float64(x)
@inline _dpartial(x::ForwardDiff.Dual, j::Int) = Float64(ForwardDiff.partials(x, j))
@inline _dpartial(x::Real, j::Int) = 0.0

@inline function _terminal_duals(y::SVector{L,Float64}) where L
    return SVector{L}(ntuple(Val(L)) do j
        ForwardDiff.Dual{_TerminalTag}(y[j], ForwardDiff.Partials(ntuple(k -> k == j ? 1.0 : 0.0, Val(L))))
    end)
end

@inline function _terminal_static(v, ::Val{L}) where L
    length(v) == L || throw(DimensionMismatch("device kernel returned $(length(v)) entries, expected $L"))
    return SVector{L,Float64}(ntuple(i -> _dvalue(v[i]), Val(L)))
end

@inline function _terminal_static_matrix(v, ::Val{L}) where L
    size(v) == (L, L) || throw(DimensionMismatch("device Jacobian must be $L×$L"))
    return SMatrix{L,L,Float64}(ntuple(k -> Float64(v[k]), Val(L*L)))
end

"""Values `(q, f)` of a terminal device at local coordinates `y` (no Jacobian)."""
@inline function _terminal_values(m::TerminalDevice{N,S,L}, y::SVector{L,Float64}) where {N,S,L}
    q, f = m.kernel(y, m.parameters)
    return _terminal_static(q, Val(L)), _terminal_static(f, Val(L))
end

"""`(q, f, dq, df)` with static `L×L` Jacobians (ForwardDiff duals unless a
hand-written Jacobian was supplied)."""
@inline function _terminal_jacobian(m::TerminalDevice{N,S,L,P,F,Nothing},
                                    y::SVector{L,Float64}) where {N,S,L,P,F}
    yd = _terminal_duals(y)
    qd, fd = m.kernel(yd, m.parameters)
    length(qd) == L && length(fd) == L ||
        throw(DimensionMismatch("device kernel must return $L charges and $L currents"))
    q = SVector{L,Float64}(ntuple(i -> _dvalue(qd[i]), Val(L)))
    f = SVector{L,Float64}(ntuple(i -> _dvalue(fd[i]), Val(L)))
    dq = SMatrix{L,L,Float64}(ntuple(k -> _dpartial(qd[(k-1)%L+1], (k-1)÷L+1), Val(L*L)))
    df = SMatrix{L,L,Float64}(ntuple(k -> _dpartial(fd[(k-1)%L+1], (k-1)÷L+1), Val(L*L)))
    return q, f, dq, df
end

@inline function _terminal_jacobian(m::TerminalDevice{N,S,L}, y::SVector{L,Float64}) where {N,S,L}
    q, f, dq, df = m.jacobian(y, m.parameters)
    return _terminal_static(q, Val(L)), _terminal_static(f, Val(L)),
        _terminal_static_matrix(dq, Val(L)), _terminal_static_matrix(df, Val(L))
end

"""
    device_values(device::TerminalDevice, y) -> (; q, f, dq, df)

Validated evaluation of one device at local coordinates `y` (terminal node
voltages followed by internal states) with its ForwardDiff (or hand-written)
Jacobians. Intended for tests and model development.
"""
function device_values(m::TerminalDevice{N,S,L}, y) where {N,S,L}
    length(y) == L || throw(DimensionMismatch("device $(m.name) has $L local coordinates"))
    ys = SVector{L,Float64}(ntuple(i -> _transient_real(y[i], "device coordinate"), Val(L)))
    out = _terminal_jacobian(m, ys)
    _terminal_check(out, ys, m.name)
    q, f, dq, df = out
    return (; q=Vector(q), f=Vector(f), dq=Matrix(dq), df=Matrix(df))
end

# ---------------------------------------------------------------------------
# Automatic storage detection

# Deterministic quasi-random sample states (additive recurrence with irrational
# increments): node voltages in [-3, 3] V, current states in [-3, 3] mA.
function _terminal_samples(m::TerminalDevice{N,S,L}; count::Int=64) where {N,S,L}
    alphas = [mod(sqrt(Float64(p)), 1) for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
        41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)]
    L <= length(alphas) ||
        throw(ArgumentError("terminal devices support at most $(length(alphas)) local coordinates"))
    scale = [j <= N || m.states[j-N].quantity == :voltage ? 3.0 : 3e-3 for j in 1:L]
    samples = [zero(SVector{L,Float64})]
    for k in 1:count
        push!(samples, SVector{L,Float64}(ntuple(j -> scale[j]*(2*mod(0.5+k*alphas[j], 1)-1), Val(L))))
    end
    return samples
end

function _terminal_basis(A::Matrix{Float64})
    isempty(A) && return zeros(size(A, 2), 0)
    F = svd(A)
    tol = 1e-8*max(1.0, maximum(F.S; init=0.0))
    r = count(>(tol), F.S)
    return F.V[:, 1:r]
end

# Reduced row echelon form of the rows of V' (r × L), with entries snapped to
# exact small integers when within round-off of them.
function _terminal_rref(V::Matrix{Float64})
    A = Matrix(transpose(V))
    r, L = size(A)
    row = 1
    for col in 1:L
        row > r && break
        p = argmax(abs.(A[row:r, col]))+row-1
        abs(A[p, col]) > 1e-9 || continue
        A[[row, p], :] = A[[p, row], :]
        A[row, :] ./= A[row, col]
        for i in 1:r
            i == row && continue
            A[i, :] .-= A[i, col].*A[row, :]
        end
        row += 1
    end
    for k in eachindex(A)
        v = A[k]
        abs(v-round(v)) <= 1e-9 && (A[k] = round(v))
        A[k] == 0 && (A[k] = 0.0)
    end
    return A
end

function _terminal_storage(m::TerminalDevice{N,S,L}) where {N,S,L}
    rows = Vector{Float64}[]
    cols = Vector{Float64}[]
    for y in _terminal_samples(m)
        out = try
            _terminal_jacobian(m, y)
        catch e
            e isa DomainError || rethrow()
            continue
        end
        dq = out[3]
        all(isfinite, dq) || continue
        for i in 1:L
            r = Vector(dq[i, :]); nr = norm(r)
            nr > 0 && push!(rows, r./nr)
        end
        for j in 1:L
            c = Vector(dq[:, j]); nc = norm(c)
            nc > 0 && push!(cols, c./nc)
        end
    end
    isempty(rows) && return zeros(0, L), String[], Symbol[], zeros(L, 0)
    rowspace = _terminal_basis(reduce(vcat, permutedims.(rows)))
    range = _terminal_basis(reduce(vcat, permutedims.(cols)))
    # Round-off entries of the orthonormal range basis would couple unrelated
    # rows in the global dynamic/algebraic split.
    range[abs.(range) .< 1e-10] .= 0.0
    size(rowspace, 2) == size(range, 2) ||
        throw(ArgumentError("device $(m.name): the charge Jacobian has a $(size(range, 2))-dimensional " *
            "range but depends on $(size(rowspace, 2)) coordinate directions over sampled states; " *
            "nonlinear storage coordinates are not representable in this index-1 IR"))
    storage = _terminal_rref(rowspace)
    names = vcat(collect(m.terminals), [s.name for s in m.states])
    labels, units = String[], Symbol[]
    for k in axes(storage, 1)
        nz = findall(!iszero, storage[k, :])
        label = if length(nz) == 1 && storage[k, nz[1]] == 1
            nz[1] <= N ? "v($(names[nz[1]]))" : names[nz[1]]
        elseif length(nz) == 2 && all(j -> j <= N || m.states[j-N].quantity == :voltage, nz) &&
                storage[k, nz[1]] == -storage[k, nz[2]] && abs(storage[k, nz[1]]) == 1
            hi, lo = storage[k, nz[1]] == 1 ? (nz[1], nz[2]) : (nz[2], nz[1])
            "v($(names[hi]),$(names[lo]))"
        else
            "storage$k"
        end
        label in labels && (label = "$(label)_$k")
        push!(labels, label)
        pivot = first(nz)
        push!(units, pivot <= N ? :volt : m.states[pivot-N].unit)
    end
    return storage, labels, units, range
end

# ---------------------------------------------------------------------------
# SPICE limiting functions (scalar, Float64)

"""
    _fetlim(vnew, vold, vto) -> v

SPICE3 `DEVfetlim`: limits gate-source steps of FETs around the threshold `vto`
so that Newton does not jump between cutoff and strong inversion.
"""
function _fetlim(vnew::Float64, vold::Float64, vto::Float64)
    vtsthi = abs(2*(vold-vto))+2
    vtstlo = abs(vold-vto)+1
    vtox = vto+3.5
    delv = vnew-vold
    if vold >= vto
        if vold >= vtox
            if delv <= 0
                if vnew >= vtox
                    -delv > vtstlo && (vnew = vold-vtstlo)
                else
                    vnew = max(vnew, vto+2)
                end
            else
                delv >= vtsthi && (vnew = vold+vtsthi)
            end
        else
            vnew = delv <= 0 ? max(vnew, vto-0.5) : min(vnew, vto+4)
        end
    else
        if delv <= 0
            -delv > vtsthi && (vnew = vold-vtsthi)
        else
            vtemp = vto+0.5
            if vnew <= vtemp
                delv > vtstlo && (vnew = vold+vtstlo)
            else
                vnew = vtemp
            end
        end
    end
    return vnew
end

"""SPICE3 `DEVlimvds`: drain-source voltage step limiting."""
function _limvds(vnew::Float64, vold::Float64)
    if vold >= 3.5
        if vnew > vold
            vnew = min(vnew, 3vold+2)
        elseif vnew < 3.5
            vnew = max(vnew, 2.0)
        end
    else
        vnew = vnew > vold ? min(vnew, 4.0) : max(vnew, -0.5)
    end
    return vnew
end

"""Critical junction voltage `vt*log(vt/(√2*is))` used by `pnjlim`."""
_spice_vcrit(vt::Real, is::Real) = Float64(vt)*log(Float64(vt)/(sqrt(2)*Float64(is)))

# ---------------------------------------------------------------------------
# Reserved bindings: exact simulation time and branch-current sensing

"""
Reserved circuit node carrying the exact simulation time `t` (seconds, as a
node voltage). Device terminals bound to it read `t`; `compile_nonlinear`
inserts the driving source `v#time` (DC value 0, waveform `t -> t`) whenever a
device binds it. Behavioral `time` binds here by default.
"""
const _TIME_NODE = "#time"
const _TIME_SOURCE = "v#time"

"""Waveform `t -> t` of the reserved time source (rate 1, no breakpoints)."""
struct _TimeWaveform <: AbstractSpiceWaveform end
(::_TimeWaveform)(t) = float(t)
_model_source_rate(::_TimeWaveform, time) = 1.0

"""
Prefix of a device terminal binding that senses the branch-current unknown of
a circuit element (`"#i:v1"` reads the MNA unknown `i:v1`, the current from
the positive terminal through `v1` to its negative terminal). Such a terminal
is a read-only coordinate: its KCL contribution is dropped.
"""
const _BRANCH_SENSE = "#i:"
_is_branch_sense(node::AbstractString) = startswith(node, _BRANCH_SENSE)

# Hooks specialized by linear state-space blocks (`src/modeling/blocks`):
# linear devices are stamped into the constant `K`/`E` of the assembled MNA
# instead of being evaluated as kernels.
_is_linear_device(m) = false
_linear_device_stamps(m) = nothing

# Default terminal bindings and capabilities of a concrete device (behavioral
# `time` binds the reserved time node and is not periodic, so no HB).
_kernel_default_bindings(kernel, names) = names
_device_default_bindings(m::TerminalDevice) = _kernel_default_bindings(m.kernel, device_terminals(m))
_kernel_reads_time(kernel) = false
_device_reads_time(m::TerminalDevice) = _kernel_reads_time(m.kernel)
_device_default_capabilities(m::TerminalDevice) = _device_reads_time(m) ? [:dc, :ac, :td] : [:dc, :ac, :td, :hb]
