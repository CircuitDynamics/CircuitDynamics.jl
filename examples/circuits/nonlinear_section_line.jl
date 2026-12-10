module NonlinearSectionLineCircuit

using CircuitDynamics
using SuperconductingDevices
using Printf

"""A source-free symmetric-pi LC section with one kinetic series branch per cell."""
function circuit(; cells=48, inductance=1e-9, capacitance=0.4e-12,
                 kinetic_fraction=0.8, current_scale=1e-3, name="kinetic_cellblock")
    cells isa Integer && !(cells isa Bool) && cells >= 2 ||
        throw(ArgumentError("a section needs at least two cells"))
    all(x -> x isa Real && isfinite(x) && x > 0,
        (inductance, capacitance, current_scale)) ||
        throw(ArgumentError("L, C and current scale must be finite and positive"))
    isfinite(kinetic_fraction) && 0 < kinetic_fraction <= 1 ||
        throw(ArgumentError("kinetic fraction must be in (0, 1]"))
    io = IOBuffer()
    println(io, "* Source-free symmetric-pi kinetic LC section: $cells cells")
    for k in 0:cells
        value = k in (0, cells) ? capacitance / 2 : capacitance
        @printf(io, "C%d n%d 0 %.17g\n", k, k, value)
    end
    for k in 1:cells
        @printf(io, "L%d n%d n%d %.17g\n", k, k - 1, k, inductance)
    end
    println(io, ".end")
    text = String(take!(io))
    netlist = parse_netlist(text)
    kinetic = Dict("l$k" => KineticInductor(
        geometric_inductance=(1 - kinetic_fraction) * inductance,
        kinetic_inductance=kinetic_fraction * inductance,
        current_scale=current_scale) for k in 1:cells)
    section = compile_lc_section(netlist; ports=["n0", "n$cells"],
        kinetic_inductors=kinetic, name, reducible=true)
    return (; section, netlist, text, cells, inductance, capacitance,
        kinetic_fraction, current_scale,
        characteristic_impedance=sqrt(inductance / capacitance),
        cell_delay=sqrt(inductance * capacitance),
        cutoff_frequency=inv(pi * sqrt(inductance * capacitance)))
end

raised_gate(t, start, width) =
    start < t < start + width ? sinpi((t - start) / width)^2 : 0.0

function pump(t, amplitude, frequency; ramp=2 / frequency, phase=0.0)
    t <= 0 && return 0.0
    envelope = t < ramp ? sinpi(t / (2ramp))^2 : 1.0
    return amplitude * envelope * sin(2pi * frequency * t + phase)
end

"""Independent left/right, higher-amplitude short-section training experiments."""
function training_excitations(; frequency=0.20e9, amplitude=0.045)
    left_frequency, right_frequency = 0.90frequency, 1.20frequency
    left(t) = pump(t, amplitude, left_frequency) +
        0.35amplitude * raised_gate(t, 2 / frequency, 1.3 / frequency)
    right(t) = pump(t, amplitude, right_frequency; phase=0.4) -
        0.30amplitude * raised_gate(t, 3 / frequency, 1.8 / frequency)
    zero_drive(t) = 0.0
    return [
        (; label="left pump + positive pulse", waveforms=Dict("left" => left, "right" => zero_drive),
            resistances=(35.0, 90.0)),
        (; label="right pump + negative pulse", waveforms=Dict("left" => zero_drive, "right" => right),
            resistances=(90.0, 35.0))]
end

"""Held-out pump plus a gated, distinct-frequency signal; no training trace uses it."""
function heldout_excitation(; frequency=0.20e9, amplitude=0.03)
    signal_frequency = 1.55frequency
    delay, width = 4 / frequency, 2.5 / frequency
    pump_only(t) = pump(t, amplitude, frequency; ramp=2.4 / frequency)
    left(t) = pump_only(t) +
        0.18amplitude * raised_gate(t, delay, width) * sin(2pi * signal_frequency * t + 0.7)
    right(t) = 0.0
    return (; label="held-out pump + gated signal", waveforms=Dict("left" => left, "right" => right),
        pump_waveforms=Dict("left" => pump_only, "right" => right),
        resistances=(35.0, 90.0), frequency, signal_frequency, amplitude, delay, width)
end

end
