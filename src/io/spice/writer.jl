# SPICE text export of flat netlists (round-trips through `parse_spice`).

export spice_card

_spice_text_number(x::Real) = @sprintf("%.17g", x)

_spice_waveform_text(w::PulseSource) = "PULSE(" * join(_spice_text_number.((w.low, w.high, w.delay, w.rise,
    w.fall, w.width, w.period)), " ") * ")"
_spice_waveform_text(w::SpicePulseSource) = "PULSE(" * join(_spice_text_number.((w.v1, w.v2, w.delay, w.rise,
    w.fall, w.width, isfinite(w.period) ? w.period : 0.0)), " ") * ")"
# o + a*cos(2πft + p) == o + a*sin(2πft + p + π/2)
_spice_waveform_text(w::SinusoidalSource) = "SIN(" * join(_spice_text_number.((w.offset, w.amplitude,
    w.frequency, 0, 0, rad2deg(w.phase + pi / 2))), " ") * ")"
_spice_waveform_text(w::SpiceSineSource) = "SIN(" * join(_spice_text_number.((w.offset, w.amplitude,
    w.frequency, w.delay, w.damping, w.phase, isfinite(w.cycles) ? w.cycles : 0.0)), " ") * ")"
_spice_waveform_text(w::ExpSource) = "EXP(" * join(_spice_text_number.((w.v1, w.v2, w.td1, w.tau1,
    w.td2, w.tau2)), " ") * ")"
_spice_waveform_text(w::SFFMSource) = "SFFM(" * join(_spice_text_number.((w.offset, w.amplitude,
    w.carrier, w.index, w.signal)), " ") * ")"
function _spice_waveform_text(w::PWLSource)
    pairs = join([_spice_text_number(x) for k in eachindex(w.times) for x in (w.times[k], w.values[k])], " ")
    return "PWL($pairs)" * (w.repeat ? " r=$(_spice_text_number(w.times[1]))" : "")
end
function _spice_waveform_text(w::SpicePWLSource)
    times = vcat(w.head.times, w.tail.times[2:end])
    values = vcat(w.head.values, w.tail.values[2:end])
    pairs = join([_spice_text_number(x) for k in eachindex(times) for x in (times[k], values[k])], " ")
    return "PWL($pairs) r=$(_spice_text_number(w.start))"
end
_spice_waveform_text(w) = throw(ArgumentError("waveform $(typeof(w)) has no SPICE representation"))

"""One SPICE card for a netlist element (inverse of the SPICE frontend's element parser)."""
function spice_card(e::NetlistElement)
    n = _spice_text_number
    head = "$(e.name) $(e.positive) $(e.negative)"
    e.kind in (:R, :L, :C) && return "$head $(n(e.value))"
    e.kind in (:E, :G) && return "$head $(e.control_positive) $(e.control_negative) $(n(e.value))"
    e.kind in (:F, :H) && return "$head $(e.control_source) $(n(e.value))"
    e.kind == :K && return "$(e.name) $(e.coupled[1]) $(e.coupled[2]) $(n(e.value))"
    card = "$head DC $(n(e.dc))"
    e.ac == 0 || (card *= " AC $(n(abs(e.ac))) $(n(rad2deg(angle(e.ac))))")
    e.waveform === nothing || (card *= " " * _spice_waveform_text(e.waveform))
    return card
end

"""
    netlist_text(netlist::Netlist; title=netlist.title) -> String

SPICE deck text of a flat netlist (title line, one card per element and `.port`
annotations, no `.end`); `parse_spice`/`spice_circuit` read it back to the same
elements. Append analysis directives to run it with `run_netlist`.
"""
function netlist_text(netlist::Netlist; title=netlist.title)
    occursin(r"[\r\n]", title) && throw(ArgumentError("title must be a single line"))
    lines = [isempty(title) ? "* CircuitDynamics netlist" : String(title)]
    append!(lines, spice_card.(netlist.elements))
    for p in netlist.ports
        push!(lines, ".port $(p.name) $(p.positive) $(p.negative) $(_spice_text_number(p.z0))")
    end
    return join(lines, "\n") * "\n"
end
