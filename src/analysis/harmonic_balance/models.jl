"""Exact linear harmonic balance for LTI models, in DC/half-peak Fourier convention."""
function solve_harmonics(circuit::CompiledModelCircuit, f0::Real, harmonics::Integer; source_spectra=Dict())
    circuit.stationarity == :unstable && throw(ArgumentError("unstable assembled circuit has no stationary harmonic balance"))
    all(m -> :linear_hb in m.definition.capabilities, circuit.instances) ||
        throw(ArgumentError("an assembled model does not support linear harmonic balance"))
    f, h = _circuit_harmonics(f0, harmonics)
    sources = _circuit_spectra(circuit, h, source_spectra)
    frequency = Frequency(collect(0:h) .* f)
    return ModelFrequencyResult(circuit, frequency, _linear_frequency_states(circuit, frequency, sources), sources, :fourier)
end
HBProblem(f0::Real, harmonics::Integer, circuit::CompiledModelCircuit; kwargs...) =
    throw(ArgumentError("nonlinear HB is not supported for model circuits; use exact LTI solve_harmonics"))
