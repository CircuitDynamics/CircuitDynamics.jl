# Superconducting models as event devices on the adaptive TD engine: the
# hybrid hotspot (moving normal domain) attached to a netlist inductor, behind
# `solve_transient(::LinearCircuit; nanowires=...)` (the
# `CircuitDynamics.solve_inductor_attachments` extension point), and the
# lumped electrothermal nanowire device. See the Superconducting nanowires
# page of the manual.

# Mode of one hotspot: superconducting or normal; in the normal mode the
# resistance may be pinned at a bound (`pin = 1` at Rnormal, `-1` at 0).
mutable struct _HotspotMode
    normal::Bool
    pin::Int
end

struct _HotspotKernel end

# Local coordinates (a, b, i, s): terminal voltages, the branch current (into
# a, out of b) and the scaled resistance `s = kappa*R` (kappa a power of two,
# so `R = s/kappa` is exact; it maps the voltage tolerance onto the resistance
# tolerance). Equations: KCL `±i`, `R*i - (va - vb) = 0` and `ds/dt =
# kappa*rate(i)` in the free normal mode, `ds/dt = 0` otherwise.
@inline function (::_HotspotKernel)(y::SVector{4}, p)
    va, vb, i, s = y[1], y[2], y[3], y[4]
    R = s/p.kappa
    m = p.mode
    rate = m.normal && m.pin == 0 ? _mb_rate_law(p, i) : zero(i)
    z = zero(R*i)
    return SVector(z, z, z, s+z), SVector(i+z, -i+z, R*i-(va-vb), -p.kappa*rate+z)
end

function _hotspot_device(attachment::HotspotAttachment, kappa, trigger)
    model = attachment.model
    hp = hotspot_parameters(model)
    parameters = (; _mb_rate_constants(_hotspot_reference(model))...,
        retrap=hp.retrapping_current, rnormal=hp.normal_resistance, gain=model.trigger_gain,
        kappa, trigger, mode=_HotspotMode(attachment.initial_normal, 0))
    return TerminalDevice("Hotspot", ("a", "b"), _HotspotKernel(); states=(("i", :current), ("s", :voltage)),
        parameters, energy=:passive)
end

_hs_trigger(p, t) = p.trigger === nothing ? 0.0 : _law_value(p.trigger, t)

# Guards: 1 switching (superconducting) / retrapping (normal); 2 upper bound
# (free) or release from it (pinned); 3 lower bound or release from it.
event_count(::_HotspotKernel, p) = 3
function event_guards!(g, ::_HotspotKernel, p, y, t)
    i, R = y[3], y[4]/p.kappa
    m = p.mode
    if !m.normal
        g[1] = _mb_switch_guard(i, _hs_trigger(p, t), p.isw, p.gain)
        g[2] = g[3] = -1.0
    else
        g[1] = _mb_retrap_guard(i, p.retrap)
        # Release guards in ohms (rate scaled by Rnormal/prefactor).
        scaled = _mb_rate_law(p, i)*p.rnormal/p.prefactor
        g[2] = m.pin == 0 ? R - p.rnormal : m.pin == 1 ? -scaled : -1.0
        g[3] = m.pin == 0 ? -R : m.pin == -1 ? scaled : -1.0
    end
    return g
end
function event_apply!(::_HotspotKernel, p, k, y, t)
    m = p.mode
    if k == 1
        if m.normal
            m.normal, m.pin = false, 0
            y[4] = 0.0
            return :retrapping
        end
        m.normal, m.pin = true, 0
        return :switching
    elseif k == 2
        m.pin == 1 && (m.pin = 0; return :release)
        m.pin = 1
        y[4] = p.kappa*p.rnormal
        return :upper_bound
    end
    m.pin == -1 && (m.pin = 0; return :release)
    m.pin = -1
    y[4] = 0.0
    return :lower_bound
end
# The initial mode is the attachment's; guards violated at the start are
# applied there as logged events (legacy semantics).
event_initialize!(::_HotspotKernel, p, y, t) = false
event_freeze!(::_HotspotKernel, p, frozen::Bool) = nothing
event_state(::_HotspotKernel, p) = (p.mode.normal, p.mode.pin)
event_state!(::_HotspotKernel, p, s) = ((p.mode.normal, p.mode.pin) = s; nothing)
event_guard_scale(::_HotspotKernel, p, k) = k == 1 ? 0.01*p.retrap : 0.01*p.rnormal

# Validated hotspot inputs shared by the legacy integrator and the unified
# event-device engine (same checks and error messages).
function _hotspot_setup(circuit, times; waveforms, method, maxstep, breakpoints, maxsteps,
        initial_atol, initial_rtol, nanowires, rtol, atol, resistance_atol, minstep, maxiters)
    samples = collect(times)
    samples isa AbstractVector || throw(ArgumentError("times must be one-dimensional"))
    time = [check_real(t, "output time"; minimum=0) for t in samples]
    length(time) >= 2 && all(>(0), diff(time)) ||
        throw(ArgumentError("times must contain at least two strictly increasing samples"))
    method in (:trapezoidal, :backward_euler) ||
        throw(ArgumentError("method must be :trapezoidal or :backward_euler"))
    rtol = check_real(rtol, "rtol"; minimum=0, strict=true)
    rtol < 1 || throw(ArgumentError("rtol must be below one"))
    atol = check_real(atol, "atol"; minimum=0, strict=true)
    resistance_atol = check_real(resistance_atol, "resistance_atol"; minimum=0, strict=true)
    initial_atol = check_real(initial_atol, "initial_atol"; minimum=0)
    initial_rtol = check_real(initial_rtol, "initial_rtol"; minimum=0)
    floor_step = check_real(minstep, "minstep"; minimum=0, strict=true)
    limit = maxstep === nothing ? (last(time)-first(time))/1000 :
            check_real(maxstep, "maxstep"; minimum=0, strict=true)
    floor_step <= limit || throw(ArgumentError("minstep must not exceed maxstep"))
    count_limit = check_integer(maxsteps, "maxsteps"; minimum=1)
    iteration_limit = check_integer(maxiters, "maxiters"; minimum=1)
    hosts = filter(e -> e.kind == :L, circuit.netlist.elements)
    attachments = _name_overrides(nanowires, [e.name for e in hosts], "nanowire")
    source_elements = filter(e -> e.kind in (:I, :V), circuit.netlist.elements)
    overrides = _name_overrides(waveforms, [e.name for e in source_elements], "waveform")
    laws = [(name=e.name, stamp=circuit.source_stamps[e.name],
             law=get(overrides, e.name, e.waveform === nothing ? e.dc : e.waveform))
             for e in source_elements]
    for law in laws
        law.law isa Real || applicable(law.law, first(time)) ||
            throw(ArgumentError("waveform $(law.name) must be a real constant or callable"))
    end
    devices = map(sort!(collect(keys(attachments)))) do name
        entry = attachments[name]
        attachment = entry isa HotspotModel ? HotspotAttachment(entry) : entry
        attachment isa HotspotAttachment ||
            throw(ArgumentError("nanowires must contain HotspotModel or HotspotAttachment values"))
        host = only(filter(e -> e.name == name, hosts))
        isapprox(host.value, attachment.model.kinetic_inductance; rtol=1e-12, atol=0) ||
            throw(ArgumentError("host $name inductance must match hotspot kinetic_inductance"))
        trigger = 0
        if attachment.trigger_source !== nothing
            trigger = findfirst(e -> e.name == attachment.trigger_source, source_elements)
            trigger === nothing && throw(ArgumentError("unknown hotspot trigger source $(attachment.trigger_source)"))
            source_elements[trigger].kind == :I ||
                throw(ArgumentError("hotspot trigger_source must name a current source"))
        end
        row = length(circuit.nodes) + findfirst(==(name), circuit.branches)
        (; name, row, trigger, attachment, parameters=hotspot_parameters(attachment.model))
    end
    points = collect(breakpoints)
    points isa AbstractVector || throw(ArgumentError("breakpoints must be one-dimensional"))
    breaks = [check_real(t, "breakpoint"; minimum=first(time)) for t in points]
    all(<=(last(time)), breaks) || throw(ArgumentError("breakpoints must lie within the output interval"))
    for law in laws
        append!(breaks, source_breakpoints(law.law, first(time), last(time)))
    end
    stops = sort!(unique(vcat(time, breaks)))
    return (; time, method, rtol, atol, resistance_atol, initial_atol, initial_rtol, floor_step,
        limit, count_limit, iteration_limit, laws, devices, breaks, stops, user_breaks=points)
end

"""
Hotspot attachments (`solve_transient(::LinearCircuit; nanowires)`) on the adaptive TD engine:
each host inductor `L` gets an in-series hotspot event device (internal node
`<host>#hs`), integrated by the nonlinear adaptive engine with located
switching/retrapping/bound events. Tolerances map as: `rtol` → `reltol`
(`trtol=1`), `atol` → `abstol`/`vntol` (storage coordinates), and the scaled
resistance state carries `resistance_atol`. Results are adapted to the legacy
`TransientResult` (original unknowns, currents, energies, resistances, modes,
`HotspotEvent`s; release-from-bound mode changes are not listed, as in the
legacy engine). Reported resistances are projected onto `[0, Rnormal]` (bound
events are located to the event tolerance).
"""
function solve_inductor_attachments(::Union{HotspotModel,HotspotAttachment},
        circuit::LinearCircuit, times; waveforms, initial, method, maxstep,
        breakpoints, maxsteps, initial_atol, initial_rtol, nanowires, rtol, atol,
        resistance_atol, minstep, maxiters)
    setup = _hotspot_setup(circuit, times; waveforms, method, maxstep, breakpoints, maxsteps,
        initial_atol, initial_rtol, nanowires, rtol, atol, resistance_atol, minstep, maxiters)
    (; time, laws, devices) = setup
    kappa = exp2(round(log2(setup.atol/setup.resistance_atol)))
    hosts = Dict(d.name => d for d in devices)
    elements = NetlistElement[]
    instances = ModelInstance[]
    names = Dict{String,String}()
    for e in circuit.netlist.elements
        if haskey(hosts, e.name)
            d = hosts[e.name]
            mid = "$(e.name)#hs"
            push!(elements, NetlistElement(e.name, :L, e.positive, mid; value=e.value, reducible=false))
            trigger = d.trigger == 0 ? nothing : laws[d.trigger].law
            label = "x_hs_$(e.name)"
            push!(instances, device_instance(_hotspot_device(d.attachment, kappa, trigger), label;
                terminals=[mid, e.negative]))
            names[e.name] = label
        else
            push!(elements, e)
        end
    end
    c = compile_nonlinear(ModelAssembly(ModelRegistry(),
        Netlist(elements; ports=circuit.netlist.ports, title=circuit.netlist.title); instances))
    unknown = Dict(u => k for (k, u) in enumerate(c.unknown_names))
    srow = Dict(h => unknown["$(names[h]).s"] for h in keys(names))
    # Initial point as the legacy engine, by the engine's own initialization:
    # every hotspot resistance held at its initial value (`s = kappa*R0`) and,
    # with an `initial` dictionary, every netlist storage value held (unlisted
    # ones at zero; exact storage initialization), otherwise the DC point.
    init = Dict{String,Float64}(srow_name => kappa*d.attachment.initial_resistance
        for (srow_name, d) in (("$(names[d.name]).s", d) for d in devices))
    if initial !== nothing
        storage = [e.name for e in circuit.netlist.elements if e.kind in (:L, :C)]
        given = _name_overrides(initial, storage, "initial storage")
        for name in storage
            init[name] = check_real(get(given, name, 0.0), "initial $name")
        end
    end
    # The resistances act as fixed resistors at the initial point: the domain
    # growth is suspended (mode pinned) only while initializing.
    modes = [b.instance.implementation.parameters.mode for b in c.devices
        if b.instance.implementation.kernel isa _HotspotKernel]
    saved = [(m.normal, m.pin) for m in modes]
    x0 = try
        foreach(m -> m.normal && (m.pin = 1), modes)
        initialize_nonlinear(c; initial=init, waveforms).state
    catch e
        e isa NonlinearConvergenceError || rethrow()
        throw(CircuitSolveError("hotspot transient: $(sprint(showerror, e))"))
    finally
        foreach(((m, st),) -> ((m.normal, m.pin) = st), zip(modes, saved))
    end
    r = try
        solve_transient(c, time; waveforms, initial=x0, method=setup.method, maxstep=setup.limit,
            minstep=setup.floor_step, maxsteps=setup.count_limit, maxiter=setup.iteration_limit,
            reltol=setup.rtol, trtol=1, abstol=setup.atol, vntol=setup.atol,
            breakpoints=setup.user_breaks, save_steps=true)
    catch e
        e isa NonlinearConvergenceError || rethrow()
        throw(CircuitSolveError("hotspot transient: $(sprint(showerror, e))"))
    end
    return _hotspot_result(circuit, c, r, setup, names, srow, unknown, kappa)
end

function _hotspot_result(circuit, c, r, setup, names, srow, unknown, kappa)
    (; time, laws, devices) = setup
    m = size(circuit.K, 1)
    rows = [unknown[k <= length(circuit.nodes) ? "v:$(circuit.nodes[k])" :
        "i:$(circuit.branches[k-length(circuit.nodes)])"] for k in 1:m]
    T = r.time
    N = length(T)
    X = r.state[rows, :]
    branches = CircuitDynamics._transient_branches(circuit)
    terms = CircuitDynamics._branch_terms(branches)
    # Device terminal voltage and current (compiled state) per hotspot.
    hs = [(name=d.name, s=srow[d.name], i=unknown["i:$(d.name)"],
           a=unknown["v:$(d.name)#hs"], b=get(unknown, "v:$(d.negative_node)", 0))
          for d in [(; name=h, negative_node=only(filter(e -> e.name == h, circuit.netlist.elements)).negative)
                    for h in sort!(collect(keys(names)))]]
    vdev(k, h) = r.state[h.a, k] - (h.b == 0 ? 0.0 : r.state[h.b, k])
    values(k) = [r.sources[l.name][k] for l in laws]
    # Work: midpoint rule over every accepted step (the trapezoidal corrector
    # conserves energy exactly in this form for linear storage).
    work = zeros(N)
    for k in 2:N
        xm = (view(X, :, k-1) .+ view(X, :, k)) ./ 2
        vm = (values(k-1) .+ values(k)) ./ 2
        p = CircuitDynamics._transient_power(terms, xm, vm)
        for h in hs
            p -= (vdev(k-1, h)+vdev(k, h))/2*(r.state[h.i, k-1]+r.state[h.i, k])/2
        end
        work[k] = work[k-1] + (T[k]-T[k-1])*p
    end
    keep = [findfirst(τ -> _td_close(τ, t), T) for t in time]
    any(isnothing, keep) && throw(CircuitSolveError("internal: hotspot output sample missing"))
    stored = [CircuitDynamics._transient_energy(terms, view(X, :, k)) for k in keep]
    balance = stored .- stored[1] .- work[keep] .+ work[keep[1]]
    state = X[:, keep]
    currents = Dict{String,Vector{Float64}}(b.element.name => r.currents[b.element.name][keep]
        for b in branches if CircuitDynamics._reports_current(b.element))
    sources = Dict{String,Vector{Float64}}(l.name => r.sources[l.name][keep] for l in laws)
    resistance = Dict{String,Vector{Float64}}()
    normal = Dict{String,Vector{Bool}}()
    events = HotspotEvent[]
    for d in devices
        rn = d.parameters.normal_resistance
        resistance[d.name] = [_mb_project(r.state[srow[d.name], k]/kappa, rn) for k in keep]
        mode = [d.attachment.initial_normal for _ in keep]
        log = [e for e in r.events if e.device == names[d.name]]
        for e in log
            e.kind in (:switching, :retrapping) || continue
            # Left-sided at events, except at the start (events there act
            # before the first sample, as in the legacy engine).
            for (j, k) in enumerate(keep)
                (T[k] > e.time || e.time == time[1]) && (mode[j] = e.kind == :switching)
            end
        end
        normal[d.name] = mode
        for e in log
            e.kind == :release && continue
            push!(events, HotspotEvent(e.time, d.name, e.kind, e.before[3], e.after[3],
                e.before[4]/kappa, e.after[4]/kappa))
        end
    end
    sort!(events; by=e -> e.time)
    return TransientResult(circuit, copy(time), state, currents, sources, stored, balance,
        r.method, r.steps, resistance, normal, events)
end

"""
    hotspot_resistance(result::TransientResult, name) -> Vector{Float64}

Hotspot resistance (Ω) of the attachment on host inductor `name` at the
result's sample times (`solve_transient(...; nanowires=...)`).
"""
function hotspot_resistance(result::TransientResult, name)
    key = lowercase(string(name))
    haskey(result.hotspot_resistances, key) || throw(ArgumentError("unknown hotspot '$name'"))
    return copy(result.hotspot_resistances[key])
end

# ---------------------------------------------------------------------------
# Lumped electrothermal nanowires (SNSPD, NTron, GalvanicNTron) as one
# `TerminalDevice` on the adaptive engine. Bias sources and loads are netlist
# elements; thermal nodes `t<j>` carry the excess temperature `θ = T - T_bath`
# as their voltage (heat flows are currents), so the local error is controlled
# relative to the temperature rise, not the bath. Photon heat enters as the
# deposited energy `E_j(t)` (a voltage source on node `e<j>`, exact for any
# step and for sub-step pulses) through the charge of the thermal terminal.
#
# Local coordinates: terminals `w<j>`, `t<j>`, `e<j>`, then states `i<j>`
# (wire currents) and the work integrals `w` (∫ Σ i·v, delivered to the
# wires), `el` (∫ load power), `eb` (∫ bath power), integrated with the same
# formula as the states. Thermal rows:
#   d/dt(C_j θ_j - E_j) = J_j - B_j ± link,   J_j Joule heat, B_j bath loss.
# Static analyses (`frozen = false`: the DC initial point) hold the integrals
# at zero.

mutable struct _NanowireMode
    frozen::Bool
end

struct _NanowireKernel end

@inline _nw_check_temperature(T) = primal_value(T) > 0 ? one(T) : one(T)*NaN
@inline function _nw_bath(w, T)
    B = _nw_loss(w, T)
    x = primal_value((T - w.bath_temperature)*B)
    isnan(x) || x >= 0 ||
        throw(ArgumentError("heat-loss law must transfer heat toward the bath"))
    return B
end

@inline function (::_NanowireKernel)(y::SVector{7}, p)
    d, fz = p.device, p.mode.frozen
    w, RL = d.wire, d.load_resistance
    v, θ, e, i, W, EL, EB = y[1], y[2], y[3], y[4], y[5], y[6], y[7]
    T = (θ + w.bath_temperature)*_nw_check_temperature(θ + w.bath_temperature)
    R = _nw_resistance(w, i, T)
    B = _nw_bath(w, T)
    z = zero(R*i*v*T*e)
    q = SVector(z, w.heat_capacity*θ-e+z, z, w.inductance*i+z, W+z, EL+z, EB+z)
    f = SVector(i+z, B-R*i^2+z, z, R*i-v+z,
        (fz ? -i*v : W)+z, (fz ? -v^2/RL : EL)+z, (fz ? -B : EB)+z)
    return q, f
end

@inline function (::_NanowireKernel)(y::SVector{11}, p)
    d, fz = p.device, p.mode.frozen
    v1, v2, θ1, θ2, e1, e2, i1, i2, W, EL, EB = y[1], y[2], y[3], y[4], y[5], y[6], y[7], y[8], y[9], y[10], y[11]
    g, c = d.gate, d.channel
    T1 = (θ1 + g.bath_temperature)*_nw_check_temperature(θ1 + g.bath_temperature)
    T2 = (θ2 + c.bath_temperature)*_nw_check_temperature(θ2 + c.bath_temperature)
    if d isa GalvanicNTron
        s = _nw_segments(d, (i1, i2), (T1, T2), _nw_resistance)
        drop1, drop2 = s.rg*i1+s.rs*s.source, s.rd*i2+s.rs*s.source
        J1, J2 = s.rg*i1^2, s.rd*i2^2+s.rs*s.source^2
        flux1, flux2 = s.lg*i1+s.ls*s.source, s.ld*i2+s.ls*s.source
    else
        r1, r2 = _nw_resistance(g, i1, T1), _nw_resistance(c, i2, T2)
        drop1, drop2 = r1*i1, r2*i2
        J1, J2 = r1*i1^2, r2*i2^2
        flux1, flux2 = g.inductance*i1, c.inductance*i2
    end
    B1, B2 = _nw_bath(g, T1), _nw_bath(c, T2)
    link = d.thermal_coupling*(T1-T2)
    P = i1*v1+i2*v2
    z = zero(drop1*drop2*P*link*e1*e2)
    RL1, RL2 = _nw_loads(d)
    q = SVector(z, z, g.heat_capacity*θ1-e1+z, c.heat_capacity*θ2-e2+z, z, z, flux1+z, flux2+z, W+z, EL+z, EB+z)
    f = SVector(i1+z, i2+z, B1-J1+link+z, B2-J2-link+z, z, z, drop1-v1+z, drop2-v2+z,
        (fz ? -P : W)+z, (fz ? -(v1^2/RL1+v2^2/RL2) : EL)+z, (fz ? -(B1+B2) : EB)+z)
    return q, f
end

# Transient-mode device without guards (engine: private copy, frozen mode).
event_count(::_NanowireKernel, p) = 0
event_device(::_NanowireKernel, p) = true
event_initialize!(::_NanowireKernel, p, y, t) = false
event_freeze!(::_NanowireKernel, p, frozen::Bool) = (p.mode.frozen = frozen; nothing)
event_state(::_NanowireKernel, p) = nothing
event_state!(::_NanowireKernel, p, s) = nothing

# Deposited photon energy since `t0` (piecewise linear; generic in `t` so the
# engine can differentiate it), equal to `sum(pulse_energy(p, t0, t))`.
_nw_deposited(pulses, t0, t) = sum((p.energy*max(zero(t), min(t, p.start+p.duration)-max(t0, p.start))/p.duration
    for p in pulses); init=zero(t))

"""Netlist + device circuit of a lumped nanowire model (static mode)."""
function _nw_circuit(d, photons, gate_pulses, t0)
    wires, loads = _nw_wires(d), _nw_loads(d)
    n = length(wires)
    elements = NetlistElement[]
    waveforms = Dict{String,Any}()
    for j in 1:n
        push!(elements, NetlistElement("ib$j", :I, "0", "w$j"),
            NetlistElement("rl$j", :R, "w$j", "0"; value=loads[j]),
            NetlistElement("ve$j", :V, "e$j", "0"))
        waveforms["ib$j"] = τ -> _nw_inputs(d, photons, gate_pulses, τ)[1][j]
        pulses = photons[j]
        waveforms["ve$j"] = τ -> _nw_deposited(pulses, t0, τ)
    end
    terminals = vcat(["w$j" for j in 1:n], ["t$j" for j in 1:n], ["e$j" for j in 1:n])
    states = vcat([("i$j", :current) for j in 1:n], [("w", :voltage), ("el", :voltage), ("eb", :voltage)])
    mode = _NanowireMode(false)
    # Custom laws must accept ForwardDiff numbers (Jacobians are automatic).
    device = try
        TerminalDevice("Nanowires", Tuple(terminals), _NanowireKernel(); states=Tuple(states),
            parameters=(; device=d, mode), energy=:passive)
    catch e
        e isa MethodError || e isa TypeError || e isa InexactError || rethrow()
        throw(ArgumentError("nanowire laws must be generic in the number type (ForwardDiff Jacobians): " *
            sprint(showerror, e)))
    end
    c = compile_nonlinear(ModelAssembly(ModelRegistry(), Netlist(elements);
        instances=[device_instance(device, "xnw"; terminals)]))
    unknown = Dict(u => k for (k, u) in enumerate(c.unknown_names))
    return (; c, waveforms, unknown, n, mode)
end

"""
Complete initial MNA state: user `[I..., T...]` (`y0`); by default the bath
temperature with the current-divider estimate (SNSPD, NTron) or the bath
electrical equilibrium (galvanic n-tron: DC with the thermal nodes held).
"""
function _nw_initial_state(d, circuit, y0, bias, t0)
    c, u, n = circuit.c, circuit.unknown, circuit.n
    wires, loads = _nw_wires(d), _nw_loads(d)
    temperatures = [w.bath_temperature for w in wires]
    if y0 === nothing && d isa GalvanicNTron
        # Bath electrical equilibrium: DC with the thermal nodes held at the bath.
        hold = Dict{String,Float64}("v(t$j)" => 0.0 for j in 1:n)
        guess = zeros(length(c.unknown_names))
        for j in 1:n
            guess[u["v:w$j"]] = loads[j]*bias[j]
        end
        x = try
            initialize_nonlinear(c; initial=hold, t=t0, waveforms=circuit.waveforms, guess).state
        catch e
            e isa Union{NonlinearConvergenceError,CircuitSolveError} || rethrow()
            throw(ArgumentError("galvanic n-tron bath electrical equilibrium did not converge; supply initial=[Ig,Id,Tg,Tch] " *
                "($(sprint(showerror, e)))"))
        end
        for j in 1:n
            x[u["v:t$j"]] = 0.0   # held exactly
        end
        return x
    end
    # Independent wires: bath temperature and the resistive current divider
    # `I = Ibias*RL/(RL + R(Ibias, Tbath))` (exactly `Ibias` when `R = 0`)
    # unless `initial` is given.
    currents = y0 === nothing ?
        [bias[j]*(loads[j]/(loads[j]+nanowire_resistance(wires[j], bias[j], temperatures[j]))) for j in 1:n] :
        y0[1:n]
    y0 === nothing || (temperatures = y0[n+1:2n])
    x = zeros(length(c.unknown_names))
    for j in 1:n
        x[u["v:w$j"]] = loads[j]*(bias[j]-currents[j])
        x[u["v:t$j"]] = temperatures[j]-wires[j].bath_temperature
        x[u["xnw.i$j"]] = currents[j]
    end
    return x
end

