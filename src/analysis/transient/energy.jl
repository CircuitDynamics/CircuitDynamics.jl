# Energy bookkeeping of N-terminal devices, state-space blocks and ideal
# transmission lines in the nonlinear TD engine (see the Transient analysis
# page, "Energy bookkeeping").
#
# Power into a device: `y⋅(f(y) + dq/dt)` summed over its local coordinates
# (terminal voltages and internal states; internal rows vanish, so this is the
# terminal power `Σ v⋅i`). The static part `y⋅f` is dissipated (supplied for
# `:external` devices), the storage part `y⋅dq/dt` is the rate of a stored
# energy `W(y)` when the charges are conservative, or non-conservative storage
# work integrated along the trajectory otherwise. Everything here is evaluated
# on demand (lazy result properties, `energy=true` tracking): default runs do
# not touch it.

export energy_terms, EnergyTerms

# ---------------------------------------------------------------------------
# Device classification

"""
    device_energy_class(device::TerminalDevice) -> Symbol

How TD energy bookkeeping treats a device's storage:

- `:none`: no charges/fluxes (static device);
- `:declared`: closed-form stored energy `stored_energy(y, parameters)`;
- `:quadratic`: constant (folded) charge Jacobian `C` that is symmetric:
  `W = yᵀCy/2`;
- `:conservative`: symmetric charge Jacobian at every deterministic sample
  state (`∂q/∂y = (∂q/∂y)ᵀ`, so `q` is the gradient of a co-energy and
  `y⋅dq` is exact): `W(y) = y⋅q(y) - ∫₀¹ y⋅q(s y) ds` by adaptive
  Gauss–Kronrod quadrature;
- `:nonconservative`: otherwise (e.g. Meyer gate charges, charges depending on
  the simulation time, or event devices with storage, whose modes may change
  their charges): `∫ y⋅dq` along the trajectory is reported as
  non-conservative storage work;
- `:storage` / `:port`: state-space blocks with / without a storage function
  (see `LinearStateSpaceBlock`): stored `xᵀPx/2` and dissipated port power
  minus storage rate, or only the energy absorbed at the ports.

The symmetry test (relative `1e-9`) runs once per distinct device model.
"""
function device_energy_class(m::TerminalDevice)
    m.stored_energy === nothing || return :declared
    size(m.storage, 1) == 0 && return :none
    event_device(m) && return :nonconservative
    _terminal_conservative(m) || return :nonconservative
    return m.linear === nothing ? :conservative : :quadratic
end
device_energy_class(m::_StateSpaceDevice) = m.kernel.energy === nothing ? :port : :storage

const _TERMINAL_CONSERVATIVE_CACHE = Dict{Any,Bool}()
const _TERMINAL_CONSERVATIVE_LOCK = ReentrantLock()

function _terminal_conservative(m::TerminalDevice)
    key = (typeof(m), m.kernel, m.jacobian, m.parameters, m.terminals, m.states)
    hit = lock(() -> get(_TERMINAL_CONSERVATIVE_CACHE, key, nothing), _TERMINAL_CONSERVATIVE_LOCK)
    hit === nothing || return hit
    result = _terminal_symmetric_charges(m)
    lock(_TERMINAL_CONSERVATIVE_LOCK) do
        length(_TERMINAL_CONSERVATIVE_CACHE) >= 10_000 && empty!(_TERMINAL_CONSERVATIVE_CACHE)
        _TERMINAL_CONSERVATIVE_CACHE[key] = result
    end
    return result
end

_energy_float(v) = Float64(_dvalue(v))

function _terminal_symmetric_charges(m::TerminalDevice{N,S,L}) where {N,S,L}
    T = _terminal_scalar_type(m, Float64)
    for y in _terminal_samples(m)
        out = try
            _terminal_jacobian(m, SVector{L,T}(y))
        catch e
            e isa DomainError || rethrow()
            continue
        end
        dq = SMatrix{L,L,Float64}(map(_energy_float, out[3]))
        all(isfinite, dq) || continue
        scale = maximum(abs, dq)
        scale > 0 || continue
        maximum(abs, dq - transpose(dq)) <= 1e-9*scale || return false
    end
    return true
end

# Declared stored energy: `∇W = (∂q/∂y)ᵀ y` at the deterministic sample states.
function _terminal_check_energy(m::TerminalDevice{N,S,L}, W) where {N,S,L}
    applicable(W, zero(SVector{L,Float64}), m.parameters) ||
        throw(ArgumentError("device $(m.name): stored_energy must be callable as W(y::SVector{$L}, parameters)"))
    _forward_scalar(_terminal_scalar_type(m, Float64)) && return nothing
    checked = false
    for y in _terminal_samples(m; count=8)
        ys = SVector{L,Float64}(y)
        out, g = try
            _terminal_jacobian(m, ys), ForwardDiff.gradient(z -> W(z, m.parameters), ys)
        catch e
            e isa DomainError || rethrow()
            continue
        end
        dq = SMatrix{L,L,Float64}(map(_energy_float, out[3]))
        expected = transpose(dq)*ys
        all(isfinite, expected) && all(isfinite, g) || continue
        scale = max(maximum(abs, expected), maximum(abs, g), floatmin())
        maximum(abs, g - expected) <= 1e-6*scale ||
            throw(ArgumentError("device $(m.name): stored_energy is not a potential of the charges " *
                "(∇W ≠ (∂q/∂y)ᵀ y at y = $(Vector(ys)))"))
        checked = true
    end
    checked || throw(ArgumentError("device $(m.name): stored_energy could not be checked at any sample state"))
    return nothing
end

# ---------------------------------------------------------------------------
# Device values (local coordinates `y`)

@inline _energy_local(::Val{L}, cols, x) where {L} =
    SVector{L,Float64}(ntuple(i -> (j = cols[i]; j == 0 ? 0.0 : Float64(x[j])), Val(L)))

@inline function _energy_values(m::TerminalDevice{N,S,L}, y::SVector{L,Float64}) where {N,S,L}
    q, f = _terminal_values(m, y)
    return SVector{L,Float64}(map(_energy_float, q)), SVector{L,Float64}(map(_energy_float, f))
end

# Gauss–Kronrod 7/15 (QUADPACK constants), adaptive bisection of the worst panel.
const _GK15_X = (0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245)
const _GK15_WK = (0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714)
const _GK7_WG = (0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327)

function _gk15(g, a, b)
    c, h = (a+b)/2, (b-a)/2
    fc = g(c)
    rk, rg = fc*_GK15_WK[8], fc*_GK7_WG[4]
    for j in 1:7
        x = h*_GK15_X[j]
        s = g(c-x) + g(c+x)
        rk += _GK15_WK[j]*s
        iseven(j) && (rg += _GK7_WG[j ÷ 2]*s)
    end
    return rk*h, abs(rk-rg)*h
end

function _adaptive_gk(g, a, b; rtol=1e-11, atol=0.0, maxpanels=400)
    I, E = _gk15(g, a, b)
    panels = [(a, b, I, E)]
    while E > max(atol, rtol*abs(I)) && length(panels) < maxpanels
        k = argmax([p[4] for p in panels])
        l, r, Ik, Ek = panels[k]
        mid = (l+r)/2
        I1, E1 = _gk15(g, l, mid)
        I2, E2 = _gk15(g, mid, r)
        panels[k] = (l, mid, I1, E1)
        push!(panels, (mid, r, I2, E2))
        I += I1+I2-Ik
        E += E1+E2-Ek
    end
    return sum(p[3] for p in panels)
end

# `W(y) = y⋅q(y) - ∫₀¹ y⋅q(s y) ds` (integration by parts of `∫ y⋅dq` along `s ↦ s y`).
function _device_quadrature_energy(m::TerminalDevice{N,S,L}, y::SVector{L,Float64}, q::SVector{L,Float64}) where {N,S,L}
    total = dot(y, q)
    iszero(y) && return 0.0
    co = _adaptive_gk(s -> dot(y, _energy_values(m, s*y)[1]), 0.0, 1.0;
        atol=1e-13*max(abs(total), floatmin()))
    return total - co
end

@inline function _device_stored(m::TerminalDevice{N,S,L}, class::Symbol, y::SVector{L,Float64},
                                q::SVector{L,Float64}) where {N,S,L}
    class === :declared && return _energy_float(m.stored_energy(y, m.parameters))
    class === :quadratic && return dot(y, q)/2
    class === :conservative && return _device_quadrature_energy(m, y, q)
    return 0.0
end

# State-space blocks (original coordinates `x = transform*x̂`, port voltages
# `v`): port power from the terminal rows of the constant current stamp, stored
# `xᵀPx/2`, dissipated `port - xᵀG(Ax + Bv)`.
function _ss_energy_terms(k::_StateSpaceKernel, y::AbstractVector{Float64})
    p, n = k.ports, k.states
    df = k.df
    rv, nz = rowvals(df), nonzeros(df)
    port = 0.0
    for j in axes(df, 2), r in nzrange(df, j)
        i = rv[r]
        i <= 2p && (port += y[i]*nz[r]*y[j])
    end
    e = k.energy
    e === nothing && return (; stored=0.0, dissipated=0.0, port)
    x = k.transform*y[2p+1:2p+n]
    v = [y[2j-1]-y[2j] for j in 1:p]
    stored = dot(x, e.P*x)/2
    return (; stored, dissipated=port-dot(x, e.G*(e.A*x+e.B*v)), port)
end

"""
    device_energy(device::TerminalDevice, y) -> Float64

Stored energy (J) of a device at local coordinates `y` (terminal node
voltages, then internal states) as used by TD energy bookkeeping: the
declared `stored_energy`, `yᵀCy/2` for folded symmetric charges, the
quadrature `∫₀ʸ y⋅dq` for conservative charges, `xᵀPx/2` for state-space
blocks with a storage function, `0` for static devices. Devices whose class
(`device_energy_class`) is `:nonconservative` or `:port` have no stored-energy
function (`ArgumentError`).
"""
function device_energy(m::TerminalDevice{N,S,L}, y) where {N,S,L}
    length(y) == L || throw(DimensionMismatch("device $(m.name) has $L local coordinates"))
    class = device_energy_class(m)
    class in (:nonconservative, :port) &&
        throw(ArgumentError("device $(m.name) has no stored-energy function ($class charges)"))
    ys = SVector{L,Float64}(Float64[_check_real(v, "device coordinate") for v in y])
    q, _ = _energy_values(m, ys)
    return _device_stored(m, class, ys, q)
end
function device_energy(m::_StateSpaceDevice, y)
    L = length(m.terminals)+length(m.states)
    length(y) == L || throw(DimensionMismatch("device $(m.name) has $L local coordinates"))
    m.kernel.energy === nothing &&
        throw(ArgumentError("state-space block $(m.name) has no storage function"))
    return _ss_energy_terms(m.kernel, Float64[_check_real(v, "device coordinate") for v in y]).stored
end

# One device at global state `x`: stored energy, static power (absorbed by the
# device; dissipated, or supplied with the opposite sign for `:external`
# devices), port power of storage-less blocks, and the local `(y, q)` of
# non-conservative charges.
function _device_sample(m::TerminalDevice{N,S,L}, class, cols, x) where {N,S,L}
    y = _energy_local(Val(L), cols, x)
    q, f = _energy_values(m, y)
    stored = _device_stored(m, class, y, q)
    return (; stored, static=dot(y, f), port=0.0, y, q)
end
function _device_sample(m::_StateSpaceDevice, class, cols, x)
    y = Float64[j == 0 ? 0.0 : x[j] for j in cols]
    t = _ss_energy_terms(m.kernel, y)
    return class === :port ? (; stored=0.0, static=0.0, port=t.port, y=nothing, q=nothing) :
        (; stored=t.stored, static=t.dissipated, port=0.0, y=nothing, q=nothing)
end

# Non-conservative charge work over a chord `a → b` (trapezoidal/chord rule).
@inline _nc_chord(ya, qa, yb, qb) = (dot(ya, qb)-dot(ya, qa)+dot(yb, qb)-dot(yb, qa))/2

# ---------------------------------------------------------------------------
# Circuit device workspace (grouped by concrete device type: typed loops)

struct _DeviceEnergyGroup{M}
    models::Vector{M}
    cols::Vector{Vector{Int}}
    names::Vector{String}
    classes::Vector{Symbol}
    sources::Vector{Bool}
    yprev::Vector{Vector{Float64}}   # non-conservative devices: last accepted point
    qprev::Vector{Vector{Float64}}
end

struct _NLDeviceEnergy
    groups::Vector{Any}
    nonconservative::Bool
end

function _NLDeviceEnergy(c)
    index = Dict{DataType,Int}()
    groups = Any[]
    nc = false
    hasproperty(c, :devices) || return _NLDeviceEnergy(groups, false)
    for b in c.devices
        m = b.instance.implementation
        M = typeof(m)
        k = get!(index, M) do
            push!(groups, _DeviceEnergyGroup{M}(M[], Vector{Int}[], String[], Symbol[], Bool[],
                Vector{Float64}[], Vector{Float64}[]))
            length(groups)
        end
        g = groups[k]
        class = device_energy_class(m)
        push!(g.models, m); push!(g.cols, copy(b.cols)); push!(g.names, b.instance.name)
        push!(g.classes, class); push!(g.sources, m.energy === :external)
        L = length(b.cols)
        push!(g.yprev, class === :nonconservative ? zeros(L) : Float64[])
        push!(g.qprev, class === :nonconservative ? zeros(L) : Float64[])
        nc |= class === :nonconservative
    end
    return _NLDeviceEnergy(groups, nc)
end

function _dev_group_stored(g::_DeviceEnergyGroup, x)
    e = 0.0
    for i in eachindex(g.models)
        g.classes[i] in (:none, :nonconservative, :port) && continue
        e += _device_sample(g.models[i], g.classes[i], g.cols[i], x).stored
    end
    return e
end

# Total power absorbed by the devices that is not stored (static + port power).
function _dev_group_static(g::_DeviceEnergyGroup, x)
    p = 0.0
    for i in eachindex(g.models)
        s = _device_sample(g.models[i], g.classes[i], g.cols[i], x)
        p += s.static+s.port
    end
    return p
end

# Non-conservative work from the last accepted point to `x` (`commit`: `x`
# becomes the last accepted point).
function _dev_group_nc!(g::_DeviceEnergyGroup, x, commit::Bool)
    w = 0.0
    for i in eachindex(g.models)
        g.classes[i] === :nonconservative || continue
        m = g.models[i]
        y = _nc_local(m, g.cols[i], x)
        q, _ = _energy_values(m, y)
        ya, qa = g.yprev[i], g.qprev[i]
        w += _nc_chord(ya, qa, y, q)
        commit && (copyto!(ya, y); copyto!(qa, q))
    end
    return w
end
_dev_group_nc!(g::_DeviceEnergyGroup{<:_StateSpaceDevice}, x, commit::Bool) = 0.0
@inline _nc_local(m::TerminalDevice{N,S,L}, cols, x) where {N,S,L} = _energy_local(Val(L), cols, x)

function _nl_device_workspace(w)
    d = w.devices[]
    d === nothing || return d::_NLDeviceEnergy
    d = _NLDeviceEnergy(w.circuit)
    w.devices[] = d
    return d
end

# Conservative stored energy of every N-terminal device at `x`.
function _nl_device_energy(w::_NLEnergyWorkspace, x)
    _nl_has_terminal_devices(w.circuit) || return 0.0
    e = 0.0
    for g in _nl_device_workspace(w).groups
        e += _dev_group_stored(g, x)
    end
    return e
end
# Power absorbed by every N-terminal device and not stored (static currents,
# block dissipation, port power of storage-less blocks).
function _nl_device_dissipation(w::_NLEnergyWorkspace, x)
    _nl_has_terminal_devices(w.circuit) || return 0.0
    p = 0.0
    for g in _nl_device_workspace(w).groups
        p += _dev_group_static(g, x)
    end
    return p
end
_nl_device_energy(c, x) = _nl_device_energy(_NLEnergyWorkspace(c), x)
_nl_device_dissipation(c, x) = _nl_device_dissipation(_NLEnergyWorkspace(c), x)

# `energy=true` tracking of non-conservative charges: start, and the work from
# the last accepted point to `x`.
function _nl_nc_start!(w::_NLEnergyWorkspace, x)
    _nl_nc_work!(w, x, true)
    return nothing
end
function _nl_nc_work!(w::_NLEnergyWorkspace, x, commit::Bool)
    _nl_has_terminal_devices(w.circuit) || return 0.0
    d = _nl_device_workspace(w)
    d.nonconservative || return 0.0
    work = 0.0
    for g in d.groups
        work += _dev_group_nc!(g, x, commit)
    end
    return work
end

# Cumulative non-conservative work over the samples (chord rule), or `nothing`.
function _nl_nc_series(w::_NLEnergyWorkspace, X, events, T)
    _nl_has_terminal_devices(w.circuit) || return nothing
    _nl_device_workspace(w).nonconservative || return nothing
    nt = size(X, 2)
    work = zeros(nt)
    _td_events_at!(events, T[1])
    _nl_nc_start!(w, view(X, :, 1))
    for k in 2:nt
        _td_events_at!(events, T[k])
        work[k] = work[k-1] + _nl_nc_work!(w, view(X, :, k), true)
    end
    return work
end

# Event-device modes valid at sample time `τ` (left-sided at events).
_td_events_at!(::Nothing, τ) = nothing
function _td_events_at!(E, τ)
    for d in eachindex(E.devices)
        event_state!(E.devices[d], E.states[d][searchsortedfirst(E.state_times[d], τ)])
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Ideal lines: energy in flight

# ∫ₐᵇ w_k² of the history interpolant (3-point Gauss–Legendre: exact for the
# piecewise quadratic history within one accepted interval).
function _td_wave_square(D::_TDDelays, k, a, b)
    b > a || return 0.0
    c, h = (a+b)/2, (b-a)/2
    r = sqrt(3/5)*h
    w0, w1, w2 = _td_delay_wave(D, k, c), _td_delay_wave(D, k, c-r), _td_delay_wave(D, k, c+r)
    return h*(8w0^2 + 5(w1^2 + w2^2))/9
end

"""
Energy in flight on every ideal line (rows) at the times `T` (columns): the
waves `w_k = v_k + Z0 i_k` launched into the line at both ports during the last
delay, `E(t) = Σ_k ∫_{t-TD}^{t} w_k(s)² ds / (4 Z0)` (`dE/dt = v₁i₁ + v₂i₂`
since the wave arriving at one port is the wave launched at the other one
delay earlier). Before the first time the line is in its initial DC state.
"""
function _td_line_energies(D::_TDDelays, T)
    lines = D.lines
    E = zeros(length(lines), length(T))
    t = D.t
    np = length(t)
    for (m, l) in enumerate(lines), side in 1:2
        k = 2m-2+side
        C = zeros(np)
        for j in 1:np-1
            C[j+1] = C[j] + _td_wave_square(D, k, t[j], t[j+1])
        end
        F(τ) = if τ <= t[1]
            (τ-t[1])*_tl_w(D, 1, k)^2
        elseif τ >= t[np]
            C[np] + (τ-t[np])*_tl_w(D, np, k)^2
        else
            j = searchsortedlast(t, τ)
            C[j] + _td_wave_square(D, k, t[j], τ)
        end
        for i in eachindex(T)
            E[m, i] += (F(T[i])-F(T[i]-l.delay))/(4*l.z0)
        end
    end
    return E
end
_td_line_energies(::Nothing, T) = nothing

# ---------------------------------------------------------------------------
# Result energies (lazy): stored energy and balance

# Stored energy and balance at the samples. `track`: balance against the work
# integrated over every accepted step (`W`, which includes the non-conservative
# charge work); otherwise source power minus losses by the trapezoidal rule
# and non-conservative work by the chord rule over the samples.
function _td_output_energy(ew,T,X,S,x0,track,W,events=nothing,delays=nothing)
    nt = size(X,2)
    lines = _td_line_energies(delays,T)
    inflight(k) = lines === nothing ? 0.0 : sum(view(lines,:,k))
    stored,balance = zeros(nt),zeros(nt)
    _td_events_at!(events,T[1])
    startenergy = _nl_energy(ew,x0)+inflight(1)
    nc = track ? nothing : _nl_nc_series(ew,X,events,T)
    previous_power,grid_work = 0.0,0.0
    for k in 1:nt
        x = view(X,:,k)
        _td_events_at!(events,T[k])
        stored[k] = _nl_energy(ew,x)+inflight(k)
        if track
            balance[k] = stored[k]-startenergy-W[k]
        else
            p = _nl_power(ew,x,view(S,:,k))
            k > 1 && (grid_work += (T[k]-T[k-1])*(previous_power+p)/2)
            previous_power = p
            balance[k] = stored[k]-startenergy-grid_work+(nc === nothing ? 0.0 : nc[k])
        end
    end
    return stored,balance
end

# ---------------------------------------------------------------------------
# Itemized terms

const _ComponentEnergy = NamedTuple{(:stored,:supplied,:dissipated,:nonconservative,:absorbed),
    NTuple{5,Vector{Float64}}}

"""
    EnergyTerms

Itemized energy bookkeeping of a transient result ([`energy_terms`](@ref)), in
joules at the result's sample times `time`:

- `stored`: stored energy of conservative storage (state function: C, L, K,
  constitutive branch models, conservative/declared device charges, block
  storage functions, energy in flight on ideal lines);
- `supplied`: energy delivered by sources since the first sample, `∫ -v⋅i dt`
  of independent and controlled sources (V, I, E, G, F, H) plus the static
  power delivered by devices with an `:external` energy contract (behavioral
  sources);
- `dissipated`: `∫` static power absorbed by everything else: resistors,
  constitutive losses, device static currents `y⋅f(y)`, block dissipation;
- `nonconservative`: `∫ y⋅dq` of non-conservative device charges (energy put
  into charge storage that has no stored-energy function, e.g. Meyer gate
  charges; it can be partly returned later);
- `absorbed`: energy absorbed at the ports of state-space blocks without a
  storage function (stored and dissipated together);
- `balance = stored - stored[1] + dissipated + nonconservative + absorbed -
  supplied` (zero up to integration error).

Powers are integrated by the trapezoidal rule and non-conservative charge work
by the chord rule `(y_a + y_b)⋅(q_b - q_a)/2` over the reported samples (pass
`save_steps=true` or `force_output_steps=true` to integrate over the
accepted steps). `components` maps component names (netlist elements,
constitutive and device instances, lines) to the same five series of that
component when requested (`energy_terms(result; components=true)`).
"""
struct EnergyTerms
    time::Vector{Float64}
    stored::Vector{Float64}
    supplied::Vector{Float64}
    dissipated::Vector{Float64}
    nonconservative::Vector{Float64}
    absorbed::Vector{Float64}
    balance::Vector{Float64}
    components::Dict{String,_ComponentEnergy}
end

function Base.show(io::IO, e::EnergyTerms)
    print(io, "EnergyTerms(", length(e.time), " samples, max |balance| = ", maximum(abs, e.balance; init=0.0),
        " J", isempty(e.components) ? "" : ", $(length(e.components)) components", ")")
end

"""Cached itemized terms of a lazy result (`f(components)` computes them)."""
mutable struct _TDEnergyTerms
    f::Function
    cached::Union{Nothing,EnergyTerms}
end

"""
    energy_terms(result; components=false) -> EnergyTerms

Itemized energy bookkeeping of a transient result of the nonlinear engine
(also linear results computed by it, e.g. with ideal lines, and the fixed-step
linear engine): stored, supplied, dissipated, non-conservative and absorbed
energy and their balance (see [`EnergyTerms`](@ref)). Computed from the
stored states on first call (totals are cached); `components=true` adds the
per-component series (not cached).
"""
function energy_terms(r; components::Bool=false)
    l = getfield(r, :lazy)
    l === nothing && throw(ArgumentError("energy terms are not available for this result"))
    t = l.terms
    t isa _TDEnergyTerms || throw(ArgumentError("energy terms are not available for this result"))
    # Under the result's lock: evaluation sets event-device modes per sample.
    return lock(l.lock) do
        components && return t.f(true)
        t.cached === nothing && (t.cached = t.f(false))
        t.cached
    end
end
energy_terms(r::SelectedResult; components::Bool=false) = energy_terms(getfield(r, :result); components)

# Per-component accumulation: index of each component and its five series
# (stored value, supplied/dissipated/absorbed powers, cumulative
# non-conservative work), filled sample by sample.
struct _EnergyItems
    names::Vector{String}
    index::Dict{String,Int}
    data::Vector{NTuple{5,Vector{Float64}}}
end
_EnergyItems() = _EnergyItems(String[], Dict{String,Int}(), NTuple{5,Vector{Float64}}[])
function _energy_item!(items::Union{Nothing,_EnergyItems}, name, nt, k, stored, supplied, dissipated, nc, absorbed)
    items === nothing && return nothing
    i = get!(items.index, name) do
        push!(items.names, name)
        push!(items.data, ntuple(_ -> zeros(nt), 5))
        length(items.names)
    end
    d = items.data[i]
    d[1][k] += stored; d[2][k] += supplied; d[3][k] += dissipated; d[4][k] += nc; d[5][k] += absorbed
    return nothing
end

_trapezoid_cumulative(T, p) =
    accumulate(+, [k == 1 ? 0.0 : (T[k]-T[k-1])*(p[k-1]+p[k])/2 for k in eachindex(T)])

"""
Itemized energy terms over the samples `T`/`X` with source values `S`
(`laws` order): branch elements of `terms` (named `names`), constitutive
`blocks`, the devices of `dev` (`_NLDeviceEnergy` or `nothing`), ideal lines
(`lines`: energies × samples, `line_names`) and event modes `events`.
"""
function _energy_terms_series(T, X, S, terms::_BranchTerms, names, blocks, dev, lines, line_names,
                              events, components::Bool)
    nt = length(T)
    stored, psup, pdis, pabs, nc = zeros(nt), zeros(nt), zeros(nt), zeros(nt), zeros(nt)
    items = components ? _EnergyItems() : nothing
    prev = Dict{Tuple{Int,Int},Tuple{Vector{Float64},Vector{Float64}}}()
    for k in 1:nt
        _td_events_at!(events, T[k])
        x, s = view(X, :, k), view(S, :, k)
        for j in eachindex(terms.kind)
            kind = terms.kind[j]
            st, sup, dis = 0.0, 0.0, 0.0
            if kind === :C
                st = terms.value[j]*abs2(_term_voltage(terms, j, x))/2
            elseif kind === :L
                st = terms.value[j]*abs2(x[terms.row[j]])/2
            elseif kind === :K
                st = terms.value[j]*x[terms.row[j]]*x[terms.crow[j]]
            elseif kind === :R
                dis = abs2(_term_voltage(terms, j, x))/terms.value[j]
            elseif kind === :V
                sup = -_term_voltage(terms, j, x)*x[terms.row[j]]
            elseif kind === :I
                sup = -_term_voltage(terms, j, x)*s[terms.source[j]]
            elseif kind === :E || kind === :G || kind === :F || kind === :H
                sup = -_term_voltage(terms, j, x)*_term_current(terms, j, x)
            else
                continue
            end
            stored[k] += st; psup[k] += sup; pdis[k] += dis
            _energy_item!(items, names[j], nt, k, st, sup, dis, 0.0, 0.0)
        end
        for b in blocks
            m = b.instance.implementation
            m.energy == :unverified &&
                throw(ArgumentError("TD energy bookkeeping needs a declared constitutive energy/loss contract"))
            y = b.map*x
            st, dis = Float64(constitutive_energy(m, y)), Float64(constitutive_dissipation(m, y))
            stored[k] += st; pdis[k] += dis
            _energy_item!(items, b.instance.name, nt, k, st, 0.0, dis, 0.0, 0.0)
        end
        if dev !== nothing
            for (gi, g) in enumerate(dev.groups)
                _energy_group_terms!(g, gi, x, k, nt, stored, psup, pdis, pabs, nc, prev, items)
            end
        end
        if lines !== nothing
            for m in axes(lines, 1)
                stored[k] += lines[m, k]
                _energy_item!(items, line_names[m], nt, k, lines[m, k], 0.0, 0.0, 0.0, 0.0)
            end
        end
    end
    all(isfinite, stored) && all(isfinite, psup) && all(isfinite, pdis) && all(isfinite, pabs) &&
        all(isfinite, nc) || throw(CircuitSolveError("energy terms overflowed"))
    supplied, dissipated, absorbed = _trapezoid_cumulative(T, psup), _trapezoid_cumulative(T, pdis),
        _trapezoid_cumulative(T, pabs)
    nonconservative = accumulate(+, nc)
    balance = stored .- stored[1] .+ dissipated .+ nonconservative .+ absorbed .- supplied
    out = Dict{String,_ComponentEnergy}()
    if items !== nothing
        for (i, name) in enumerate(items.names)
            st, sp, ds, w, ab = items.data[i]
            out[name] = (; stored=st, supplied=_trapezoid_cumulative(T, sp),
                dissipated=_trapezoid_cumulative(T, ds), nonconservative=accumulate(+, w),
                absorbed=_trapezoid_cumulative(T, ab))
        end
    end
    return EnergyTerms(collect(Float64, T), stored, supplied, dissipated, nonconservative, absorbed, balance, out)
end

function _energy_group_terms!(g::_DeviceEnergyGroup, gi, x, k, nt, stored, psup, pdis, pabs, nc, prev, items)
    for i in eachindex(g.models)
        class = g.classes[i]
        s = _device_sample(g.models[i], class, g.cols[i], x)
        sup, dis = g.sources[i] ? (-s.static, 0.0) : (0.0, s.static)
        w = 0.0
        if class === :nonconservative
            y, q = Vector{Float64}(s.y), Vector{Float64}(s.q)
            p = get(prev, (gi, i), nothing)
            p === nothing || (w = _nc_chord(p[1], p[2], y, q))
            prev[(gi, i)] = (y, q)
        end
        stored[k] += s.stored; psup[k] += sup; pdis[k] += dis; pabs[k] += s.port; nc[k] += w
        _energy_item!(items, g.names[i], nt, k, s.stored, sup, dis, w, s.port)
    end
    return nothing
end

# Itemized terms of a nonlinear TD run (`ew` on the run's circuit).
function _td_energy_terms(ew, T, X, S, laws, events, delays, components::Bool)
    c = ew.circuit
    branches = _transient_branches(c)
    names = [b.element.name for b in branches]
    dev = _nl_has_terminal_devices(c) ? _nl_device_workspace(ew) : nothing
    lines = _td_line_energies(delays, T)
    line_names = delays === nothing ? String[] : [l.name for l in delays.lines]
    return _energy_terms_series(T, X, S, ew.terms, names, c.blocks, dev, lines, line_names, events, components)
end
