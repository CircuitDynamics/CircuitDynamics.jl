export ModelTransientResult

"""
Original unknown×time states/derivatives and primitive currents. Total stored
energy/balance is `nothing` if any realization lacks a verified energy contract.
"""
struct ModelTransientResult
    circuit::CompiledModelCircuit
    time::Vector{Float64}
    state::Matrix{Float64}
    derivative::Matrix{Float64}
    currents::Dict{String,Vector{Float64}}
    sources::Dict{String,Vector{Float64}}
    stored_energy::Union{Nothing,Vector{Float64}}
    energy_balance::Union{Nothing,Vector{Float64}}
    method::Symbol
    steps::Int
end

function _model_energy_terms(block, state)
    model = block.instance.implementation
    a, b, z = block.incoming * state, block.outgoing * state, state[block.states]
    rf = sum(abs2, a) - sum(abs2, b)
    model.dissipation === nothing && return (; rf, stored=nothing, supply=nothing, dissipated=nothing)
    coordinates = vcat(z, a)
    return (; rf, stored=dot(z, model.storage*z)/2,
        supply=dot(a, model.supply*a), dissipated=dot(coordinates, model.dissipation*coordinates))
end

function _circuit_energy(circuit::CompiledModelCircuit, branches, state)
    energy = _transient_energy(branches, state)
    for block in circuit.blocks
        terms = _model_energy_terms(block, state)
        terms.stored === nothing || (energy += terms.stored)
    end
    isfinite(energy) || throw(CircuitSolveError("model stored energy overflowed"))
    return energy
end

function _circuit_power(circuit::CompiledModelCircuit, branches, state, sources)
    power = _transient_power(branches, state, sources)
    for block in circuit.blocks
        terms = _model_energy_terms(block, state)
        terms.supply === nothing || (power += terms.supply - terms.dissipated)
    end
    isfinite(power) || throw(CircuitSolveError("model power overflowed"))
    return power
end

# Stored energy and its balance against the integrated source/supply power,
# with the trapezoidal rule's exact discrete identity (midpoint state, mean
# source values) between consecutive reported states.
function _model_energy_series(circuit::CompiledModelCircuit, time, state, sources)
    branches = _transient_branches(circuit)
    names = [e.name for e in circuit.netlist.elements if e.kind in (:V, :I)]
    values(k) = Float64[sources[name][k] for name in names]
    stored = [_circuit_energy(circuit, branches, view(state, :, k)) for k in axes(state, 2)]
    balance = zeros(length(time))
    work = 0.0
    for k in 2:length(time)
        midpoint = (state[:, k-1] .+ state[:, k]) ./ 2
        work += (time[k]-time[k-1]) * _circuit_power(circuit, branches, midpoint, (values(k-1) .+ values(k)) ./ 2)
        balance[k] = stored[k] - stored[1] - work
    end
    return stored, balance
end

"""
    solve_transient(circuit::CompiledModelCircuit, times; waveforms=Dict(), initial=nothing,
                    method=:trapezoidal, maxstep=nothing, maxsteps=1_000_000, breakpoints=Float64[])

Fixed-step transient of a linear model circuit on the unified transient engine
(`solve_transient(circuit.dae, …; adaptive=false)`: steps of the output spacing
unless `maxstep` is smaller). `waveforms` accepts every source law of the
nonlinear engine (constants, sinusoids, PULSE/PWL/EXP/SFFM, callables),
`initial` storage names (C, L, model states) or node voltages. Stored energy
and balance include the multiports' certified quadratic storage, supply and
dissipation (exact for the trapezoidal rule when reported states are steps).
"""
function solve_transient(circuit::CompiledModelCircuit, times; waveforms=Dict(), initial=nothing,
                         method=:trapezoidal, maxstep=nothing, maxsteps=1_000_000,
                         breakpoints=Float64[], kwargs...)
    isempty(kwargs) ||
        throw(ArgumentError("unsupported model TD keyword(s): $(join(keys(kwargs), ", "))"))
    all(m -> :td in m.definition.capabilities, circuit.instances) ||
        throw(ArgumentError("an assembled model does not support TD"))
    method in (:trapezoidal, :backward_euler) ||
        throw(ArgumentError("model TD method must be :trapezoidal or :backward_euler"))
    # A storage dictionary is an exact initial state (unlisted storage = 0).
    if initial isa AbstractDict
        values = _transient_overrides(initial, circuit.storage_names, "initial storage")
        initial = isempty(circuit.storage_names) ? nothing : Dict{String,Float64}(name =>
            _transient_real(get(values, name, 0.0), "initial $name") for name in circuit.storage_names)
    end
    # Default: one step per output interval (outputs are steps, so the energy
    # identity below is exact).
    samples = collect(times)
    maxstep === nothing && length(samples) >= 2 && (maxstep = maximum(diff(Float64.(samples))))
    r = solve_transient(circuit.dae, times; waveforms, initial, method, adaptive=false, maxstep,
        maxsteps, breakpoints, energy=false)
    stored, balance = circuit.energy_supported ?
        _model_energy_series(circuit, r.time, r.state, r.sources) : (nothing, nothing)
    return ModelTransientResult(circuit, r.time, r.state, r.derivative, r.currents, r.sources,
        stored, balance, r.method, r.steps)
end
