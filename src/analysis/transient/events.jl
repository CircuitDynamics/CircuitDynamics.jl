# Event location in the adaptive TD engine.
#
# Event devices are `TerminalDevice`s whose kernel type implements the generic
# functions below (defaults: no events). Modes live in a mutable object inside
# the device parameters; the TD engine runs on a private `deepcopy` of the
# circuit, so the caller's circuit (and DC/AC/HB on it) never sees TD modes.
# See the Transient analysis page of the manual ("Events and event devices").

export event_times
export event_count, event_device, event_guards!, event_apply!, event_initialize!, event_freeze!,
    event_state, event_state!, event_guard_scale

"""
    event_count(kernel, parameters) -> Int

Number of event guards of a `TerminalDevice` with this kernel (extension point,
default `0`: not an event device). Event devices also implement
`event_guards!`, `event_apply!`, `event_initialize!`, `event_freeze!`,
`event_state`, `event_state!` and optionally `event_guard_scale`.
"""
event_count(kernel, parameters) = 0
event_count(m::TerminalDevice) = event_count(m.kernel, m.parameters)
event_count(m) = 0

"""
    event_device(kernel, parameters) -> Bool

Whether the device takes part in the event machinery (private circuit copy,
`event_freeze!`, `event_initialize!`, per-sample `event_state`). Default: it
has guards. Devices without guards whose transient behaviour differs from
their static (DC/AC/HB) characteristic return `true` (e.g. the nanowire
device's work integrals).
"""
event_device(kernel, parameters) = event_count(kernel, parameters) > 0
event_device(m::TerminalDevice) = event_device(m.kernel, m.parameters)
event_device(m) = false

"""
    event_guards!(g, kernel, parameters, y, t) -> g

Guard values of the device's *current* mode at local coordinates `y`
(terminal voltages, then internal states) and time `t`. An event occurs when a
guard becomes positive; guards must be `≤ 0` while the mode is consistent.
"""
function event_guards! end
event_guards!(g, kernel, parameters, y, t) = g   # devices without guards

"""
    event_apply!(kernel, parameters, k, y, t) -> Symbol

Apply the transition of guard `k` at the located event (mode change in the
device's mutable mode object). Internal states (`y[N+1:end]`) may be reset in
place (reset map); terminal voltages must not be changed. Returns a label for
the event log.
"""
function event_apply! end

"""
    event_initialize!(kernel, parameters, y, t) -> Bool

Choose the mode consistent with the initial point `y` (TD start, after the DC
or initial-condition solve with the current mode); return `true` if the mode
changed (the engine re-solves the initial point until no mode changes).
"""
function event_initialize! end

"""
    event_freeze!(kernel, parameters, frozen::Bool)

`frozen=true` (set by the TD engine on its private circuit copy): the kernel
uses only the stored mode, which changes at located events. `frozen=false`
(default; DC/AC/HB): the kernel's static characteristic.
"""
function event_freeze! end

"""`event_state(kernel, parameters)`: copy of the mutable mode state (for per-sample currents)."""
function event_state end
"""`event_state!(kernel, parameters, state)`: restore a copy returned by `event_state`."""
function event_state! end

"""
    event_guard_scale(kernel, parameters, k) -> Float64

Magnitude of guard `k` (its units); events are located to `reltol*scale`.
"""
event_guard_scale(kernel, parameters, k) = 1.0

for f in (:event_guards!,)
    @eval $f(g, m::TerminalDevice, y, t) = $f(g, m.kernel, m.parameters, y, t)
end
event_apply!(m::TerminalDevice, k, y, t) = event_apply!(m.kernel, m.parameters, k, y, t)
event_initialize!(m::TerminalDevice, y, t) = event_initialize!(m.kernel, m.parameters, y, t)
event_freeze!(m::TerminalDevice, frozen::Bool) = event_freeze!(m.kernel, m.parameters, frozen)
event_state(m::TerminalDevice) = event_state(m.kernel, m.parameters)
event_state!(m::TerminalDevice, s) = event_state!(m.kernel, m.parameters, s)
event_guard_scale(m::TerminalDevice, k) = event_guard_scale(m.kernel, m.parameters, k)

"""Event times of a TD result (`result.events`)."""
event_times(r) = [e.time for e in r.events]

_nl_has_event_devices(c) = hasproperty(c, :devices) &&
    any(b -> event_device(b.instance.implementation), c.devices)

"""Event machinery of one TD run (private circuit copy)."""
mutable struct _TDEvents
    devices::Vector{Any}
    names::Vector{String}
    cols::Vector{Vector{Int}}
    nterminals::Vector{Int}
    offsets::Vector{Int}          # guards of device d: offsets[d]+1:offsets[d+1]
    owner::Vector{Int}            # device of each guard
    g::Vector{Float64}            # guards at the newest accepted point
    gnew::Vector{Float64}         # scratch guards (dense output, cascades)
    gtrial::Vector{Float64}       # guards at the trial step end
    y::Vector{Float64}
    scale::Vector{Float64}
    log::Vector{TransientEvent}
    target::Int                   # guard aimed at by a redone (shortened) step
    redos::Int
    states::Vector{Vector{Any}}   # mode history per device (initial, then after each event)
    state_times::Vector{Vector{Float64}}
end

function _TDEvents(c)
    devices, names, cols, nterm, offsets, owner, scale = Any[], String[], Vector{Int}[], Int[], [0], Int[], Float64[]
    for b in c.devices
        m = b.instance.implementation
        event_device(m) || continue
        k = event_count(m)
        push!(devices, m); push!(names, b.instance.name); push!(cols, copy(b.cols))
        push!(nterm, length(m.terminals))
        push!(offsets, offsets[end] + k)
        for j in 1:k
            push!(owner, length(devices))
            s = Float64(event_guard_scale(m, j))
            isfinite(s) && s > 0 || throw(ArgumentError("event guard scale of $(b.instance.name) must be positive"))
            push!(scale, s)
        end
    end
    ng = offsets[end]
    L = maximum(length, cols; init=0)
    return _TDEvents(devices, names, cols, nterm, offsets, owner, zeros(ng), zeros(ng), zeros(ng), zeros(L), scale,
        TransientEvent[], 0, 0, [Any[event_state(m)] for m in devices], [Float64[] for _ in devices])
end

function _td_event_local!(E::_TDEvents, d, x)
    y = view(E.y, 1:length(E.cols[d]))
    @inbounds for (i, j) in enumerate(E.cols[d])
        y[i] = j == 0 ? 0.0 : x[j]
    end
    return y
end

function _td_event_guards!(g, E::_TDEvents, x, t)
    for d in eachindex(E.devices)
        y = _td_event_local!(E, d, x)
        event_guards!(view(g, E.offsets[d]+1:E.offsets[d+1]), E.devices[d], y, t)
    end
    all(isfinite, g) || throw(CircuitSolveError("event guard is not finite at t=$t s"))
    return g
end

# Dense-output state restricted to the columns of guard k's device.
function _td_event_dense_guard(E::_TDEvents, S, method, order, k, τ, tnew)
    t = S.ts[1]
    d = E.owner[k]
    cols = E.cols[d]
    y = view(E.y, 1:length(cols))
    if method == :trbdf2 && order == 2
        w = _td_lagrange(τ, (t, S.tg, tnew)); xs = (S.X[1], S.xg, S.x)
    elseif order >= 2 && S.npts >= 2
        w = _td_lagrange(τ, (S.ts[2], t, tnew)); xs = (S.X[2], S.X[1], S.x)
    else
        w = _td_lagrange(τ, (t, tnew)); xs = (S.X[1], S.x)
    end
    @inbounds for (i, j) in enumerate(cols)
        if j == 0
            y[i] = 0.0
        else
            v = 0.0
            for m in eachindex(w)
                v += w[m] * xs[m][j]
            end
            y[i] = v
        end
    end
    g = view(E.gnew, E.offsets[d]+1:E.offsets[d+1])
    event_guards!(g, E.devices[d], y, τ)
    return g[k - E.offsets[d]]
end

# Illinois (modified regula falsi) on the dense output: returns the right end
# of the final bracket (guard ≥ 0 there, within `gtol` of zero or `ttol` of
# the root in time).
function _td_event_root(E, S, method, order, k, a, fa, b, fb, gtol, ttol)
    side = 0
    for _ in 1:80
        (b - a <= ttol || fb <= gtol) && break
        c = (a * fb - b * fa) / (fb - fa)
        (a < c < b) || (c = (a + b) / 2)
        fc = _td_event_dense_guard(E, S, method, order, k, c, b)
        if fc > 0
            b, fb = c, fc
            side == -1 && (fa /= 2)
            side = -1
        else
            a, fa = c, fc
            side == 1 && (fb /= 2)
            side = 1
        end
    end
    return b
end

"""
Check the trial step `(current, tnew]` (solution in `S.x`) for guard crossings.
Returns `(:none, tnew)`, `(:fire, tnew)` or `(:redo, τ)` (shorten the step to
end just past the earliest located crossing).
"""
function _td_event_check!(E::_TDEvents, S, method, order, current, tnew, rel, floorstep, xfinal)
    gnew = _td_event_guards!(E.gtrial, E, xfinal, tnew)
    ttol = max(floorstep, 16eps(abs(tnew)))
    earliest, first_guard = Inf, 0
    for k in eachindex(gnew)
        gnew[k] > 0 || continue
        tol = rel * E.scale[k]
        # Root search on the dense output from the accepted point (g ≤ 0 there).
        root = gnew[k] <= tol ? tnew :
            _td_event_root(E, S, method, order, k, current, min(E.g[k], 0.0), tnew, gnew[k], tol, ttol)
        root < earliest && ((earliest, first_guard) = (root, k))
    end
    if first_guard == 0
        target = E.target
        target != 0 && gnew[target] >= -rel * E.scale[target] && return (:fire, tnew)
        return (:none, tnew)
    end
    (tnew - earliest <= ttol || E.redos >= 16 || earliest - current <= ttol) && return (:fire, tnew)
    E.target = first_guard
    E.redos += 1
    return (:redo, earliest)
end

"""
Apply every fired guard (positive, or the redo target within tolerance) at the
accepted point `x` (modified in place for internal-state resets), then cascade
guards that the new modes violate immediately. Zero-time chatter (a guard
firing twice at one time) raises `CircuitSolveError`. Returns whether internal
states were reset.
"""
function _td_events_fire!(E::_TDEvents, x, t, rel)
    gnew = E.gtrial
    fired = Set{Int}()
    reset = false
    pending = [k for k in eachindex(gnew) if gnew[k] > 0 || (k == E.target && gnew[k] >= -rel * E.scale[k])]
    for _ in 1:(8 * length(gnew) + 8)
        isempty(pending) && break
        for k in pending
            k in fired && throw(CircuitSolveError(
                "event device $(E.names[E.owner[k]]) chatters at t=$t s: guard $k fires again at the same time " *
                "(incompatible thresholds; zero-time event chatter)"))
            push!(fired, k)
            d = E.owner[k]
            y = _td_event_local!(E, d, x)
            before = copy(y)
            kind = event_apply!(E.devices[d], k - E.offsets[d], y, t)
            nt = E.nterminals[d]
            y[1:nt] == before[1:nt] ||
                throw(ArgumentError("event_apply! of $(E.names[d]) must not change terminal voltages"))
            for i in nt+1:length(y)
                j = E.cols[d][i]
                if y[i] != before[i]
                    isfinite(y[i]) || throw(CircuitSolveError("event reset of $(E.names[d]) is not finite"))
                    x[j] = y[i]
                    reset = true
                end
            end
            push!(E.log, TransientEvent(t, E.names[d], k - E.offsets[d], Symbol(kind), before, copy(y)))
            push!(E.states[d], event_state(E.devices[d]))
            push!(E.state_times[d], t)
        end
        g = _td_event_guards!(E.gnew, E, x, t)
        pending = [k for k in eachindex(g) if g[k] > 0]
    end
    isempty(pending) || throw(CircuitSolveError("event cascade did not settle at t=$t s"))
    copyto!(E.g, E.gnew)
    E.target = 0
    E.redos = 0
    return reset
end

"""Fixed point of initial modes: returns true if any device changed its mode."""
function _td_events_initialize!(E::_TDEvents, x, t)
    changed = false
    for d in eachindex(E.devices)
        y = _td_event_local!(E, d, x)
        changed |= event_initialize!(E.devices[d], copy(y), t)
    end
    return changed
end

# Guards violated at the initial point (modes kept by `event_initialize!`, e.g.
# a hotspot biased above its switching current) fire there as logged events;
# returns whether any fired (the engine then re-solves with a micro-step).
function _td_events_start!(E::_TDEvents, x, t, rel)
    for d in eachindex(E.devices)
        E.states[d] = Any[event_state(E.devices[d])]
        E.state_times[d] = Float64[]
    end
    _td_event_guards!(E.gtrial, E, x, t)
    if any(>(0), E.gtrial)
        _td_events_fire!(E, x, t, rel)
        return true
    end
    copyto!(E.g, E.gtrial)
    return false
end

# Mode of each event device valid at sample time τ (left-sided at an event).
function _td_events_set_modes!(E::_TDEvents, τ)
    for d in eachindex(E.devices)
        k = searchsortedfirst(E.state_times[d], τ)   # events strictly before τ: k-1
        event_state!(E.devices[d], E.states[d][k])
    end
    return nothing
end

# ---------------------------------------------------------------------------
# HystereticSwitch (`spice.vswitch`, vh ≥ 0): one guard for the current mode.

event_count(::_HystSwitchKernel, p) = 1
function event_guards!(g, ::_HystSwitchKernel, p, y, t)
    vc = y[3] - y[4]
    g[1] = p.mode.on ? (p.vt - p.vh) - vc : vc - (p.vt + p.vh)
    return g
end
function event_apply!(::_HystSwitchKernel, p, k, y, t)
    p.mode.on = !p.mode.on
    return p.mode.on ? :on : :off
end
function event_initialize!(::_HystSwitchKernel, p, y, t)
    vc = y[3] - y[4]
    on = vc > p.vt + p.vh ? true : vc < p.vt - p.vh ? false : p.mode.on
    changed = on != p.mode.on
    p.mode.on = on
    return changed
end
event_freeze!(::_HystSwitchKernel, p, frozen::Bool) = (p.mode.frozen = frozen; nothing)
event_state(::_HystSwitchKernel, p) = p.mode.on
event_state!(::_HystSwitchKernel, p, s) = (p.mode.on = s; nothing)
event_guard_scale(::_HystSwitchKernel, p, k) = 0.1 * (abs(p.vt) + p.vh) + 1e-3
