export ModelTransientResult

_transient_descriptor(circuit::CompiledModelCircuit, branches) = _descriptor_split(circuit, circuit.storage)
_transient_initial(circuit::CompiledModelCircuit, descriptor, branches, initial, rhs, atol, rtol) =
    _descriptor_initial(circuit, descriptor, circuit.storage_names, initial, rhs, atol, rtol)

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

function solve_transient(circuit::CompiledModelCircuit, times; waveforms=Dict(), initial=nothing,
                         method=:trapezoidal, maxstep=nothing, maxsteps=1_000_000,
                         initial_atol=0, initial_rtol=1e-10, kwargs...)
    isempty(kwargs) || throw(ArgumentError("model TD supports constants/sinusoids only; callbacks, PULSE and breakpoints are unsupported"))
    all(m -> :td in m.definition.capabilities, circuit.instances) ||
        throw(ArgumentError("an assembled model does not support TD"))
    elements = filter(e -> e.kind in (:V, :I), circuit.netlist.elements)
    any(e -> e.waveform !== nothing, elements) && throw(ArgumentError("PULSE model sources are unsupported"))
    overrides = _transient_overrides(waveforms, [e.name for e in elements], "waveform")
    for value in values(overrides)
        value isa SinusoidalSource || (value isa Real && !(value isa Bool)) ||
            throw(ArgumentError("model TD accepts explicit constants or SinusoidalSource, not opaque callables"))
    end
    result = _solve_linear_transient(circuit, times; waveforms, initial, method, maxstep,
        maxsteps, initial_atol, initial_rtol)
    branches = _transient_branches(circuit)
    descriptor = _transient_descriptor(circuit, branches)
    laws = [(name=e.name, stamp=circuit.source_stamps[e.name], law=get(overrides, e.name, e.dc)) for e in elements]
    derivative = zeros(size(result.state))
    for (column, time) in enumerate(result.time)
        rhs, rhs_rate = zeros(size(circuit.K, 1)), zeros(size(circuit.K, 1))
        for law in laws
            rhs .+= law.stamp .* result.sources[law.name][column]
            rhs_rate .+= law.stamp .* _model_source_rate(law.law, time)
        end
        rate = isempty(descriptor.dynamic) ? Float64[] :
            _transient_solve(descriptor.differential_factor,
                transpose(descriptor.dynamic) * (rhs - circuit.K*result.state[:, column]))
        derivative[:, column] .= _transient_state(circuit, descriptor, rate, rhs_rate)
    end
    return ModelTransientResult(circuit, result.time, result.state, derivative, result.currents,
        result.sources, circuit.energy_supported ? result.stored_energy : nothing,
        circuit.energy_supported ? result.energy_balance : nothing, result.method, result.steps)
end
