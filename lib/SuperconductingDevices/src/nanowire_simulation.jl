export simulate_snspd, simulate_ntron

# Lumped electrothermal nanowire APIs (`SNSPD`, `NTron`, `GalvanicNTron`) as
# thin adapters: the device circuit (`_nw_circuit`, superconducting_events.jl)
# runs on the adaptive nonlinear TD engine and the samples are assembled into a
# `NanowireTrace`.

function _nw_initial(d, initial)
    n = length(_nw_wires(d))
    length(initial) == 2n || throw(DimensionMismatch("initial must contain $(2n) states"))
    y = Float64.(collect(initial))
    all(isfinite, y) && all(>(0), y[n+1:2n]) ||
        throw(ArgumentError("initial currents must be finite and temperatures positive"))
    return y
end

# The tolerances keep their former meaning (the accuracy of the fourth-order
# step-doubling RK4 integrator they controlled): the variable-order BDF engine
# (`method=:gear`, orders 1–5) integrates with `reltol`, `abstol` and `vntol`
# scaled by `_NW_TOL_SCALE` (calibrated so every existing accuracy and
# energy-balance test holds; at the default and tight tolerances it is
# faster than the former integrator, see the Superconducting nanowires page of the manual).
const _NW_TOL_SCALE = 5e-6
# Absolute current tolerance: tighter values reach the round-off of the
# thermal rows during sub-picosecond pulses.
const _NW_CURRENT_SCALE = 1e-4

function _nw_simulate(d, times, photons, gate_pulses; initial=nothing,
                      rtol=1e-5, atol_current=1e-11, atol_temperature=1e-6,
                      maxstep=nothing, minstep=0.0, maxsteps=1_000_000)
    t = Float64.(collect(times))
    length(t) >= 2 && all(isfinite, t) && first(t) >= 0 && all(>(0), diff(t)) ||
        throw(ArgumentError("times must contain at least two finite, increasing, nonnegative samples"))
    rtol = check_real(rtol, "rtol"; minimum=0, strict=true, bool=true)
    rtol < 1 || throw(ArgumentError("rtol must be below one"))
    ai = check_real(atol_current, "atol_current"; minimum=0, strict=true, bool=true)
    at = check_real(atol_temperature, "atol_temperature"; minimum=0, strict=true, bool=true)
    lo = check_real(minstep, "minstep"; minimum=0, bool=true)
    maxsteps isa Integer && maxsteps > 0 ||
        throw(ArgumentError("maxsteps must be a positive integer"))
    cap = maxstep === nothing ? (last(t)-first(t))/50 : check_real(maxstep, "maxstep"; minimum=0, strict=true, bool=true)
    lo <= cap || throw(ArgumentError("minstep must not exceed maxstep"))
    for pulses in photons
        all(p -> p isa EnergyPulse, pulses) || throw(ArgumentError("photons must contain EnergyPulse objects"))
    end
    all(p -> p isa CurrentPulse, gate_pulses) ||
        throw(ArgumentError("gate_pulses must contain CurrentPulse objects"))
    n = length(_nw_wires(d))
    y0 = initial === nothing ? nothing : _nw_initial(d, initial)
    bias0, photon0 = _nw_inputs(d, photons, gate_pulses, first(t))
    if y0 !== nothing
        try
            _nw_observe(d, y0, bias0, photon0)
        catch e
            e isa _NanowireStepError || rethrow()
            throw(NanowireIntegrationError(e.message, first(t), 0))
        end
    end
    circuit = _nw_circuit(d, photons, gate_pulses, first(t))
    x0 = _nw_initial_state(d, circuit, y0, bias0, first(t))
    breaks = sort!(unique!(vcat(
        [x for pulses in photons for p in pulses for x in (p.start, p.start+p.duration) if first(t) < x < last(t)],
        [x for p in gate_pulses for x in (p.start, p.start+p.duration) if first(t) < x < last(t)])))
    r = try
        solve_transient(circuit.c, t; waveforms=circuit.waveforms, initial=x0, method=:gear, reltol=max(_NW_TOL_SCALE*rtol, 1e-12),
            trtol=1, abstol=_NW_CURRENT_SCALE*ai, vntol=_NW_TOL_SCALE*at, maxstep=cap, minstep=lo > 0 ? lo : nothing, maxsteps,
            breakpoints=breaks, save_steps=true)
    catch e
        e isa Union{NonlinearConvergenceError,CircuitSolveError,DomainError} || rethrow()
        throw(NanowireIntegrationError(sprint(showerror, e), NaN, 0))
    end
    keep = [findfirst(τ -> _td_close(τ, x), r.time) for x in t]
    u = circuit.unknown
    Y = permutedims(r.state[vcat([u["xnw.i$j"] for j in 1:n], [u["v:t$j"] for j in 1:n]), keep])
    for (j, w) in enumerate(_nw_wires(d))
        Y[:, n+j] .+= w.bath_temperature      # thermal nodes carry T - T_bath
    end
    work, load, bath = (r.state[u["xnw.$s"], keep] for s in ("w", "el", "eb"))
    integrated = hcat(work .+ load, load, bath)
    steps = diff(r.step_times)
    metadata = (; method=:adaptive_td, converged=true, rtol, atol_current=ai, atol_temperature=at,
        accepted_steps=r.accepted_steps, rejected_steps=r.rejected_steps,
        attempted_steps=r.accepted_steps+r.rejected_steps,
        minimum_step=isempty(steps) ? NaN : minimum(steps), maximum_step=isempty(steps) ? NaN : maximum(steps),
        maximum_normalized_error=r.error_ratio,
        state_layout=n == 1 ? (:wire_current, :temperature) :
            (:gate_current, :channel_current, :gate_temperature, :channel_temperature),
        units=(time=:s, current=:A, temperature=:K, resistance=:ohm, voltage=:V, power=:W, energy=:J),
        photon_model=:deposited_heat_only, physical_model=:lumped_phenomenological,
        initial_condition=initial !== nothing ? :user_supplied :
            d isa GalvanicNTron ? :bath_electrical_equilibrium : :bath_current_divider_estimate)
    return _nw_trace(d, t, Y, integrated, photons, gate_pulses, r.accepted_steps, metadata)
end

# Observables, energies and the result record from `[I..., T...]` samples and
# integrated source/load/bath energies.
function _nw_trace(d, t, states, integrated, photons, gate_pulses, attempts, metadata)
    n, nt = length(_nw_wires(d)), length(t)
    matrices = [zeros(nt, n) for _ in 1:10]
    R, V, biasout, joule, bath, photonout, coupling, source, load, deposited = matrices
    energy = zeros(nt)
    for k in 1:nt
        bias, photon = _nw_inputs(d, photons, gate_pulses, t[k])
        o = try
            _nw_observe(d, states[k, :], bias, photon)
        catch e
            e isa _NanowireStepError || rethrow()
            throw(NanowireIntegrationError(e.message, t[k], attempts))
        end
        R[k, :], V[k, :], biasout[k, :] = o.R, o.V, bias
        joule[k, :], bath[k, :], photonout[k, :] = o.joule, o.bath, photon
        coupling[k, :], source[k, :], load[k, :] = o.coupling, o.source, o.load
        energy[k] = o.energy
        for j in 1:n
            deposited[k, j] = sum((pulse_energy(p, first(t), t[k]) for p in photons[j]); init=0.0)
        end
    end
    balance = energy .- energy[1] .- integrated[:, 1] .+ integrated[:, 2] .+
              integrated[:, 3] .- vec(sum(deposited; dims=2))
    return NanowireTrace(copy(t), n == 1 ? (:wire,) : (:gate, :channel), states,
        copy(states[:, 1:n]), copy(states[:, n+1:2n]), R, V, biasout, joule,
        bath, photonout, coupling, source, load, energy, deposited,
        integrated[:, 1], integrated[:, 2], integrated[:, 3], balance, metadata)
end


"""
    simulate_snspd(device, times; photons=EnergyPulse[], initial=nothing, kwargs...)

Integrate `[wire current (A), local temperature (K)]`. Photon pulses deposit
their specified energy only into the thermal node, without a forced-switch seed.
The default initial state uses bath temperature and a resistive current-divider
estimate; supply `initial=[I,T]` for a known operating point.

The wire is a `TerminalDevice` (internal current, magnetic energy and work
integrals) in a netlist with the bias source, load and thermal capacitance,
integrated by the adaptive TD engine (`solve_transient`, variable-order BDF
`method=:gear`, orders 1–5) with local-error tolerances `reltol =
max(5e-6*rtol, 1e-12)`, `1e-4*atol_current`, `5e-6*atol_temperature`
(`trtol = 1`; calibrated against tight fourth-order reference solutions;
temperatures as rises above the bath), `maxstep`
(default span/50), `minstep` (`0`: engine default), `maxsteps`. Photon
energy is deposited exactly (the thermal storage includes the deposited
energy), also for pulses shorter than a step. The work integrals are
device states, integrated with the same formula. Failures raise
`NanowireIntegrationError`. See [Superconducting nanowires](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/nanowires/).
"""
function simulate_snspd(d::SNSPD, times; photons=EnergyPulse[], kwargs...)
    return _nw_simulate(d, times, (collect(photons),), CurrentPulse[]; kwargs...)
end

"""
    simulate_ntron(device, times; gate_pulses=CurrentPulse[],
                   gate_photons=EnergyPulse[], channel_photons=EnergyPulse[],
                   initial=nothing, kwargs...)

Integrate `[Ig,Ic,Tg,Tc]`. Gate pulses increment the gate current source, not
channel current or resistance; gate Joule heating influences the channel through
the explicitly conserved thermal link. The `NTron` API here is an explicitly
reduced thermal-gate surrogate, not a galvanic n-tron circuit model.
"""
function simulate_ntron(d::NTron, times; gate_pulses=CurrentPulse[],
                        gate_photons=EnergyPulse[], channel_photons=EnergyPulse[],
                        kwargs...)
    return _nw_simulate(d, times, (collect(gate_photons), collect(channel_photons)),
                        collect(gate_pulses); kwargs...)
end

"""
Integrate a shared-junction n-tron with state `[Ig,Id,Tg,Tch]`. Source-segment
current is `Ig+Id`, not `Id`; its inductive energy and Joule heat are included.
The thermal link can be zero while electrical gate/channel coupling remains.
The default bath electrical equilibrium is not a thermal steady-state claim.
"""
function simulate_ntron(d::GalvanicNTron, times; gate_pulses=CurrentPulse[],
        gate_photons=EnergyPulse[], channel_photons=EnergyPulse[], kwargs...)
    trace = _nw_simulate(d, times, (collect(gate_photons), collect(channel_photons)),
                         collect(gate_pulses); kwargs...)
    nt = length(trace.time)
    source_current, junction_voltage = zeros(nt), zeros(nt)
    drain_resistance, source_resistance = zeros(nt), zeros(nt)
    for k in 1:nt
        y, bias = trace.state[k, :], trace.bias_current[k, :]
        s = _nw_segments(d, y[1:2], y[3:4])
        derivative = _nw_galvanic_rates(d, y, trace.output_voltage[k, :])
        source_current[k] = s.source
        junction_voltage[k] = s.ls*sum(derivative)+s.rs*s.source
        drain_resistance[k], source_resistance[k] = s.rd, s.rs
    end
    metadata = merge(trace.metadata, (;
        physical_model=:galvanic_three_terminal_lumped_phenomenological,
        state_layout=(:gate_current, :drain_current, :gate_temperature, :channel_temperature),
        initial_condition=get(kwargs, :initial, nothing) === nothing ?
                          :bath_electrical_equilibrium : :user_supplied,
        source_current, junction_voltage, drain_resistance, source_resistance))
    fields = ntuple(i -> getfield(trace, i), fieldcount(NanowireTrace)-1)
    return NanowireTrace(fields..., metadata)
end
