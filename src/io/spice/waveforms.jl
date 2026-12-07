# SPICE source waveforms that the strict primitive laws in
# `models/primitives/sources.jl` cannot represent (zero rise/fall, single pulses,
# delayed/damped/limited sines, PWL repeating from an interior knot). Whenever a
# card fits an existing law exactly, that law is used instead.

"""
    SpicePulseSource(v1, v2, delay, rise, fall, width, period)

SPICE PULSE with zero rise/fall times (ideal steps at breakpoints) and/or
`period = Inf` (a single pulse). Value `v1` before `delay`.
"""
struct SpicePulseSource <: AbstractSpiceWaveform
    v1::Float64
    v2::Float64
    delay::Float64
    rise::Float64
    fall::Float64
    width::Float64
    period::Float64
    function SpicePulseSource(v1, v2, delay, rise, fall, width, period)
        values = Float64.((v1, v2, delay, rise, fall, width, period))
        all(isfinite, values[1:6]) || throw(ArgumentError("PULSE arguments must be finite"))
        values[3] >= 0 && values[4] >= 0 && values[5] >= 0 && values[6] >= 0 ||
            throw(ArgumentError("PULSE delay, rise, fall and width must be nonnegative"))
        period = values[7]
        period > 0 || throw(ArgumentError("PULSE period must be positive"))
        values[4] + values[6] + values[5] <= period ||
            throw(ArgumentError("PULSE rise + width + fall must not exceed the period"))
        new(values...)
    end
end
function (s::SpicePulseSource)(time::Real)
    t = _source_time(time)
    t < s.delay && return s.v1
    phase = isfinite(s.period) ? mod(t - s.delay, s.period) : t - s.delay
    phase < s.rise && return s.v1 + (s.v2 - s.v1) * phase / s.rise
    phase < s.rise + s.width && return s.v2
    phase < s.rise + s.width + s.fall && return s.v2 + (s.v1 - s.v2) * (phase - s.rise - s.width) / s.fall
    return s.v1
end
source_value(s::SpicePulseSource, t::Real) = s(t)
function _model_source_rate(s::SpicePulseSource, time)
    t = _source_time(time)
    t < s.delay && return 0.0
    phase = isfinite(s.period) ? mod(t - s.delay, s.period) : t - s.delay
    phase < s.rise && return (s.v2 - s.v1) / s.rise
    phase < s.rise + s.width && return 0.0
    phase < s.rise + s.width + s.fall && return (s.v1 - s.v2) / s.fall
    return 0.0
end
function source_breakpoints(s::SpicePulseSource, start::Real, stop::Real)
    a, b = _source_interval(start, stop)
    points = Float64[]
    b < s.delay && return points
    first_cycle = isfinite(s.period) ? max(0, floor(Int, (a - s.delay) / s.period)) : 0
    last_cycle = isfinite(s.period) ? floor(Int, (b - s.delay) / s.period) : 0
    last_cycle - first_cycle <= 1_000_000 || throw(ArgumentError("PULSE interval has too many cycles"))
    for cycle in first_cycle:last_cycle
        base = s.delay + (isfinite(s.period) ? cycle * s.period : 0.0)
        for corner in (base, base + s.rise, base + s.rise + s.width, base + s.rise + s.width + s.fall)
            a <= corner <= b && push!(points, corner)
        end
    end
    return sort!(unique(points))
end

"""
    SpiceSineSource(offset, amplitude, frequency, delay, damping, phase_degrees, cycles)

SPICE `SIN(VO VA FREQ TD THETA PHASE NCYCLES)`: `VO + VA*sin(phase)` before `TD`,
then `VO + VA*exp(-THETA*(t-TD))*sin(2π*FREQ*(t-TD) + phase)` for `cycles`
periods (`Inf` = unlimited), holding the end value afterwards.
"""
struct SpiceSineSource <: AbstractSpiceWaveform
    offset::Float64
    amplitude::Float64
    frequency::Float64
    delay::Float64
    damping::Float64
    phase::Float64
    cycles::Float64
    function SpiceSineSource(offset, amplitude, frequency, delay, damping, phase, cycles)
        values = Float64.((offset, amplitude, frequency, delay, damping, phase, cycles))
        all(isfinite, values[1:6]) || throw(ArgumentError("SIN arguments must be finite"))
        values[3] >= 0 || throw(ArgumentError("SIN frequency must be nonnegative"))
        values[4] >= 0 || throw(ArgumentError("SIN delay must be nonnegative"))
        values[7] > 0 || throw(ArgumentError("SIN cycle count must be positive"))
        isfinite(values[7]) && values[3] == 0 && throw(ArgumentError("SIN with a cycle count needs a positive frequency"))
        new(values...)
    end
end
_sine_end(s::SpiceSineSource) = isfinite(s.cycles) ? s.delay + s.cycles / s.frequency : Inf
function (s::SpiceSineSource)(time::Real)
    t = _source_time(time)
    phi = deg2rad(s.phase)
    t < s.delay && return s.offset + s.amplitude * sin(phi)
    tau = min(t, _sine_end(s)) - s.delay
    return s.offset + s.amplitude * exp(-s.damping * tau) * sin(2pi * s.frequency * tau + phi)
end
source_value(s::SpiceSineSource, t::Real) = s(t)
function source_breakpoints(s::SpiceSineSource, start::Real, stop::Real)
    a, b = _source_interval(start, stop)
    return sort!(unique([t for t in (s.delay, _sine_end(s)) if t > 0 && isfinite(t) && a <= t <= b]))
end
function _model_source_rate(s::SpiceSineSource, time)
    t = _source_time(time)
    (t < s.delay || t >= _sine_end(s)) && return 0.0
    tau, w, phi = t - s.delay, 2pi * s.frequency, deg2rad(s.phase)
    return s.amplitude * exp(-s.damping * tau) * (w * cos(w * tau + phi) - s.damping * sin(w * tau + phi))
end

"""
    SpicePWLSource(head, tail, start)

PWL law that follows `head` before `start` and the repeating `tail` (a
`PWLSource` with `repeat=true` beginning at `start`) afterwards: SPICE `r=` with
an interior repeat time.
"""
struct SpicePWLSource <: AbstractSpiceWaveform
    head::PWLSource
    tail::PWLSource
    start::Float64
end
(s::SpicePWLSource)(time::Real) = _source_time(time) < s.start ? s.head(time) : s.tail(time)
source_value(s::SpicePWLSource, t::Real) = s(t)
source_breakpoints(s::SpicePWLSource, start::Real, stop::Real) =
    sort!(unique(vcat(source_breakpoints(s.head, start, min(stop, s.start)),
        stop >= s.start ? source_breakpoints(s.tail, max(start, s.start), stop) : Float64[])))
_model_source_rate(s::SpicePWLSource, time) =
    _source_time(time) < s.start ? _model_source_rate(s.head, time) : _model_source_rate(s.tail, time)

_waveform_nonzero(w::SpicePulseSource) = w.v1 != 0 || w.v2 != 0
_waveform_nonzero(w::SpiceSineSource) = w.offset != 0 || w.amplitude != 0
_waveform_nonzero(w::SpicePWLSource) = _waveform_nonzero(w.head) || _waveform_nonzero(w.tail)

"""PULSE card values (2 to 7 arguments) → `PulseSource` when representable, else `SpicePulseSource`."""
function _spice_pulse(args::Vector{Float64}, timing)
    2 <= length(args) <= 7 || throw(ArgumentError("PULSE takes 2 to 7 arguments"))
    v1, v2 = args[1], args[2]
    delay = length(args) >= 3 ? args[3] : 0.0
    rise = length(args) >= 4 ? args[4] : 0.0
    fall = length(args) >= 5 ? args[5] : 0.0
    width = length(args) >= 6 ? args[6] : Inf
    period = length(args) >= 7 ? args[7] : Inf
    period == 0 && (period = Inf)
    if !isfinite(width)
        # SPICE: a missing width holds the second level for the rest of the run.
        width = timing.tstop === nothing ? 1e300 : max(timing.tstop, 0.0) + delay + 1.0
    end
    if rise > 0 && fall > 0 && width > 0 && isfinite(period) && rise + width + fall <= period
        try
            return PulseSource(v1, v2, delay, rise, fall, width, period)
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    return SpicePulseSource(v1, v2, delay, rise, fall, width, period)
end

"""SIN card values (VO VA [FREQ [TD [THETA [PHASE [NCYCLES]]]]])."""
function _spice_sine(args::Vector{Float64}, timing)
    2 <= length(args) <= 7 || throw(ArgumentError("SIN takes 2 to 7 arguments"))
    vo, va = args[1], args[2]
    frequency = if length(args) >= 3
        args[3]
    else
        timing.tstop === nothing && throw(ArgumentError("SIN without a frequency needs a .tran stop time (default 1/TSTOP)"))
        1 / timing.tstop
    end
    delay = length(args) >= 4 ? args[4] : 0.0
    damping = length(args) >= 5 ? args[5] : 0.0
    phase = length(args) >= 6 ? args[6] : 0.0
    cycles = length(args) >= 7 && args[7] > 0 ? args[7] : Inf
    if delay == 0 && damping == 0 && !isfinite(cycles)
        return SinusoidalSource(va, frequency; phase=deg2rad(phase) - pi / 2, offset=vo)
    end
    return SpiceSineSource(vo, va, frequency, delay, damping, phase, cycles)
end

"""EXP card values (V1 V2 [TD1 [TAU1 [TD2 [TAU2]]]]) with SPICE defaults from `.tran`."""
function _spice_exp(args::Vector{Float64}, timing)
    2 <= length(args) <= 6 || throw(ArgumentError("EXP takes 2 to 6 arguments"))
    need(what) = timing.tstep === nothing ?
        throw(ArgumentError("EXP default $what needs a .tran step (SPICE default TSTEP)")) : timing.tstep
    td1 = length(args) >= 3 ? args[3] : 0.0
    tau1 = length(args) >= 4 ? args[4] : need("TAU1")
    td2 = length(args) >= 5 ? args[5] : td1 + need("TD2")
    tau2 = length(args) >= 6 ? args[6] : need("TAU2")
    return ExpSource(args[1], args[2], td1, tau1, td2, tau2)
end

"""SFFM card values (VO VA [FC [MDI [FS]]]); missing frequencies default to 1/TSTOP."""
function _spice_sffm(args::Vector{Float64}, timing)
    2 <= length(args) <= 5 || throw(ArgumentError("SFFM takes 2 to 5 arguments"))
    default() = timing.tstop === nothing ?
        throw(ArgumentError("SFFM default frequency needs a .tran stop time")) : 1 / timing.tstop
    fc = length(args) >= 3 ? args[3] : default()
    mdi = length(args) >= 4 ? args[4] : 0.0
    fs = length(args) >= 5 ? args[5] : default()
    return SFFMSource(args[1], args[2], fc, mdi, fs)
end

"""PWL pairs with optional `td=` delay and `r=` repeat time (seconds, before the delay)."""
function _spice_pwl(pairs::Vector{Float64}, delay, repeat)
    iseven(length(pairs)) && length(pairs) >= 2 ||
        throw(ArgumentError("PWL needs (time, value) pairs"))
    times = pairs[1:2:end] .+ delay
    values = pairs[2:2:end]
    length(times) == 1 && return PWLSource([times[1], times[1] + 1], [values[1], values[1]])
    repeat === nothing && return PWLSource(times, values)
    start = repeat + delay
    k = findfirst(t -> abs(t - start) <= 64eps(max(abs(t), 1e-300)), times)
    k === nothing && throw(ArgumentError("PWL r=$(repeat) must equal one of the PWL time points"))
    k < length(times) || throw(ArgumentError("PWL r= must precede the last time point"))
    k == 1 && return PWLSource(times, values; repeat=true)
    values[k] == values[end] || throw(ArgumentError(
        "PWL repeating from r=$(repeat) must be continuous: value at r must equal the last value"))
    return SpicePWLSource(PWLSource(times[1:k], values[1:k]), PWLSource(times[k:end], values[k:end]; repeat=true), times[k])
end
