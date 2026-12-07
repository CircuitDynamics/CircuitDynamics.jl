export PulseSource, source_value, source_breakpoints, SinusoidalSource, PWLSource, ExpSource, SFFMSource

"""Strict seven-argument SPICE PULSE waveform, with times in seconds."""
struct PulseSource
    low::Float64
    high::Float64
    delay::Float64
    rise::Float64
    fall::Float64
    width::Float64
    period::Float64
    function PulseSource(low::Real, high::Real, delay::Real, rise::Real,
                         fall::Real, width::Real, period::Real)
        values = Float64.((low, high, delay, rise, fall, width, period))
        all(isfinite, values) || throw(ArgumentError("PULSE arguments must be finite"))
        values[3] >= 0 && all(>(0), values[4:7]) ||
            throw(ArgumentError("PULSE delay must be nonnegative and rise/fall/width/period positive"))
        values[4] + values[5] + values[6] <= values[7] ||
            throw(ArgumentError("PULSE rise + width + fall must not exceed period"))
        edges = cumsum([values[3], values[4], values[6], values[5]])
        all(isfinite, edges) && all(>(0), diff(edges)) &&
            isfinite(values[3]+values[7]) ||
            throw(ArgumentError("PULSE corners must be finite and representably distinct"))
        new(values...)
    end
end

function (pulse::PulseSource)(time::Real)
    t = Float64(time)
    isfinite(t) && t >= 0 || throw(ArgumentError("source time must be finite and nonnegative"))
    t < pulse.delay && return pulse.low
    phase = mod(t - pulse.delay, pulse.period)
    if phase < pulse.rise
        return pulse.low + (pulse.high - pulse.low) * phase / pulse.rise
    elseif phase < pulse.rise + pulse.width
        return pulse.high
    elseif phase < pulse.rise + pulse.width + pulse.fall
        return pulse.high + (pulse.low - pulse.high) * (phase - pulse.rise - pulse.width) / pulse.fall
    end
    return pulse.low
end

function source_breakpoints(pulse::PulseSource, start::Real, stop::Real)
    a, b = Float64(start), Float64(stop)
    isfinite(a) && isfinite(b) && 0 <= a <= b ||
        throw(ArgumentError("source breakpoint interval must be finite, ordered and nonnegative"))
    points = Float64[]
    b < pulse.delay && return points
    first_ratio = max(0.0, (a-pulse.delay)/pulse.period)
    last_ratio = (b-pulse.delay)/pulse.period
    isfinite(first_ratio) && isfinite(last_ratio) && last_ratio < typemax(Int) ||
        throw(ArgumentError("PULSE cycle indices exceed the supported integer range"))
    first_cycle = floor(Int, first_ratio)
    last_cycle = floor(Int, last_ratio)
    last_cycle - first_cycle <= 1_000_000 ||
        throw(ArgumentError("PULSE interval has too many cycles"))
    for cycle in first_cycle:last_cycle
        base = pulse.delay + cycle * pulse.period
        corners = base .+ (0.0, pulse.rise, pulse.rise + pulse.width,
                           pulse.rise + pulse.width + pulse.fall)
        all(isfinite, corners) && all(>(0), diff(collect(corners))) ||
            throw(ArgumentError("PULSE corners at cycle $cycle are not representably distinct"))
        for point in corners
            a <= point <= b && push!(points, point)
        end
    end
    return sort!(unique(points))
end
source_breakpoints(::Any, start::Real, stop::Real) = Float64[]
source_value(pulse::PulseSource, time::Real) = pulse(time)
function _model_source_rate(pulse::PulseSource, time)
    t = Float64(time)
    t < pulse.delay && return 0.0
    phase = mod(t - pulse.delay, pulse.period)
    phase < pulse.rise && return (pulse.high - pulse.low) / pulse.rise
    phase < pulse.rise + pulse.width && return 0.0
    phase < pulse.rise + pulse.width + pulse.fall && return (pulse.low - pulse.high) / pulse.fall
    return 0.0
end

"""Deterministic smooth TD law: offset + amplitude*cos(2pi*frequency*t + phase)."""
struct SinusoidalSource
    amplitude::Float64
    frequency::Float64
    phase::Float64
    offset::Float64
    function SinusoidalSource(amplitude, frequency; phase=0, offset=0)
        a = _transient_real(amplitude, "source amplitude")
        f = _transient_real(frequency, "source frequency"; minimum=0)
        p = _transient_real(phase, "source phase")
        o = _transient_real(offset, "source offset")
        isfinite(2pi*f) && isfinite(a*(2pi*f)) || throw(ArgumentError("sinusoidal source rate overflowed"))
        new(a, f, p, o)
    end
end
function _model_source_phase(source, time)
    phase = 2pi*source.frequency*time + source.phase
    isfinite(phase) || throw(ArgumentError("sinusoidal source phase overflowed"))
    return phase
end
(source::SinusoidalSource)(time::Real) =
    source.offset + source.amplitude*cos(_model_source_phase(source, time))
"""
    source_value(source, t)

Value of a source law (`SinusoidalSource`, `PulseSource`, `PWLSource`,
`ExpSource`, `SFFMSource`, ...) at time `t`; equivalent to `source(t)`.
"""
source_value(source::SinusoidalSource, time::Real) = source(time)
"""
    source_breakpoints(source, start, stop) -> Vector{Float64}

Times in `[start, stop]` where the source law has slope discontinuities
(PULSE corners, PWL knots, ...); transient solvers step onto them.
"""
source_breakpoints(source::SinusoidalSource, start::Real, stop::Real) = Float64[]
_model_source_rate(source::Real, time) = 0.0
_model_source_rate(source::SinusoidalSource, time) =
    -source.amplitude*(2pi*source.frequency)*sin(_model_source_phase(source, time))

function _source_interval(start, stop)
    a, b = Float64(start), Float64(stop)
    isfinite(a) && isfinite(b) && 0 <= a <= b ||
        throw(ArgumentError("source breakpoint interval must be finite, ordered and nonnegative"))
    return a, b
end
function _source_time(time)
    t = Float64(time)
    isfinite(t) && t >= 0 || throw(ArgumentError("source time must be finite and nonnegative"))
    return t
end

"""
    PWLSource(times, values; repeat=false)

Piecewise-linear law through `(times[k], values[k])` (seconds, SI value).
Before `times[1]` the value is `values[1]`; after `times[end]` it holds
`values[end]`, or with `repeat=true` the segment `[times[1], times[end]]`
repeats with period `times[end]-times[1]`. Repeating laws must be continuous
(`values[1] == values[end]`). Every knot is a TD breakpoint; the rate is the
right-sided segment slope.
"""
struct PWLSource
    times::Vector{Float64}
    values::Vector{Float64}
    repeat::Bool
    function PWLSource(times::AbstractVector, values::AbstractVector; repeat::Bool=false)
        length(times) == length(values) >= 2 ||
            throw(ArgumentError("PWL needs at least two (time, value) pairs of equal length"))
        t = [_transient_real(v, "PWL time"; minimum=0) for v in times]
        v = [_transient_real(x, "PWL value") for x in values]
        all(>(0), diff(t)) || throw(ArgumentError("PWL times must increase strictly"))
        all(isfinite, diff(v) ./ diff(t)) || throw(ArgumentError("PWL slopes overflowed"))
        repeat && v[1] != v[end] &&
            throw(ArgumentError("repeating PWL laws must be continuous: values[1] must equal values[end]"))
        new(t, v, repeat)
    end
end
function _pwl_phase(source::PWLSource, t)
    source.repeat && t > source.times[end] || return t
    period = source.times[end] - source.times[1]
    return source.times[1] + mod(t - source.times[1], period)
end
function (source::PWLSource)(time::Real)
    t = _pwl_phase(source, _source_time(time))
    ts, vs = source.times, source.values
    t <= ts[1] && return vs[1]
    t >= ts[end] && return vs[end]
    k = searchsortedlast(ts, t)
    return vs[k] + (vs[k+1] - vs[k]) * (t - ts[k]) / (ts[k+1] - ts[k])
end
source_value(source::PWLSource, time::Real) = source(time)
function _model_source_rate(source::PWLSource, time)
    t = _pwl_phase(source, _source_time(time))
    ts, vs = source.times, source.values
    (t < ts[1] || t >= ts[end]) && return 0.0
    k = searchsortedlast(ts, t)
    return (vs[k+1] - vs[k]) / (ts[k+1] - ts[k])
end
function source_breakpoints(source::PWLSource, start::Real, stop::Real)
    a, b = _source_interval(start, stop)
    ts = source.times
    points = [t for t in ts if a <= t <= b]
    if source.repeat && b > ts[end]
        period = ts[end] - ts[1]
        first_cycle = max(1, floor(Int, (a - ts[1]) / period))
        ratio = (b - ts[1]) / period
        isfinite(ratio) && ratio < 1_000_000 + first_cycle ||
            throw(ArgumentError("PWL interval has too many repetitions"))
        for cycle in first_cycle:floor(Int, ratio), t in ts
            p = t + cycle * period
            a <= p <= b && push!(points, p)
        end
    end
    return sort!(unique(points))
end

"""
    ExpSource(v1, v2, td1, tau1, td2, tau2)

SPICE EXP law: `v1` before `td1`, rising toward `v2` with time constant `tau1`
from `td1`, and decaying back toward `v1` with `tau2` from `td2 >= td1`.
`td1` and `td2` are TD breakpoints.
"""
struct ExpSource
    v1::Float64
    v2::Float64
    td1::Float64
    tau1::Float64
    td2::Float64
    tau2::Float64
    function ExpSource(v1::Real, v2::Real, td1::Real, tau1::Real, td2::Real, tau2::Real)
        a, b = _transient_real(v1, "EXP v1"), _transient_real(v2, "EXP v2")
        d1 = _transient_real(td1, "EXP td1"; minimum=0)
        d2 = _transient_real(td2, "EXP td2"; minimum=d1)
        t1 = _transient_real(tau1, "EXP tau1"; minimum=0, strict=true)
        t2 = _transient_real(tau2, "EXP tau2"; minimum=0, strict=true)
        new(a, b, d1, t1, d2, t2)
    end
end
function (source::ExpSource)(time::Real)
    t = _source_time(time)
    value = source.v1
    t >= source.td1 && (value += (source.v2 - source.v1) * -expm1(-(t - source.td1) / source.tau1))
    t >= source.td2 && (value += (source.v1 - source.v2) * -expm1(-(t - source.td2) / source.tau2))
    return value
end
source_value(source::ExpSource, time::Real) = source(time)
function _model_source_rate(source::ExpSource, time)
    t = _source_time(time)
    rate = 0.0
    t >= source.td1 && (rate += (source.v2 - source.v1) * exp(-(t - source.td1) / source.tau1) / source.tau1)
    t >= source.td2 && (rate += (source.v1 - source.v2) * exp(-(t - source.td2) / source.tau2) / source.tau2)
    return rate
end
function source_breakpoints(source::ExpSource, start::Real, stop::Real)
    a, b = _source_interval(start, stop)
    return sort!(unique([t for t in (source.td1, source.td2) if a <= t <= b]))
end

"""
    SFFMSource(offset, amplitude, carrier, index, signal)

SPICE single-frequency FM law
`offset + amplitude*sin(2π*carrier*t + index*sin(2π*signal*t))` (Hz, radians).
Smooth: no breakpoints.
"""
struct SFFMSource
    offset::Float64
    amplitude::Float64
    carrier::Float64
    index::Float64
    signal::Float64
    function SFFMSource(offset::Real, amplitude::Real, carrier::Real, index::Real, signal::Real)
        values = (_transient_real(offset, "SFFM offset"), _transient_real(amplitude, "SFFM amplitude"),
            _transient_real(carrier, "SFFM carrier frequency"; minimum=0),
            _transient_real(index, "SFFM modulation index"),
            _transient_real(signal, "SFFM signal frequency"; minimum=0))
        isfinite(values[2] * 2pi * (values[3] + abs(values[4]) * values[5])) ||
            throw(ArgumentError("SFFM rate overflowed"))
        new(values...)
    end
end
_sffm_phase(s::SFFMSource, t) = 2pi * s.carrier * t + s.index * sin(2pi * s.signal * t)
(source::SFFMSource)(time::Real) = source.offset + source.amplitude * sin(_sffm_phase(source, _source_time(time)))
source_value(source::SFFMSource, time::Real) = source(time)
function _model_source_rate(s::SFFMSource, time)
    t = _source_time(time)
    return s.amplitude * cos(_sffm_phase(s, t)) *
        (2pi * s.carrier + s.index * 2pi * s.signal * cos(2pi * s.signal * t))
end
source_breakpoints(::SFFMSource, start::Real, stop::Real) = Float64[]

"""
Rate of an arbitrary callable law `t -> value`, by forward-mode automatic
differentiation. Callables that cannot accept dual numbers fall back to a
documented central (one-sided at `t=0`) finite difference.
"""
function _model_source_rate(source, time)
    t = Float64(time)
    rate = try
        ForwardDiff.derivative(s -> source(s), t)
    catch e
        e isa MethodError || e isa TypeError || e isa InexactError || rethrow()
        δ = cbrt(eps(Float64)) * max(abs(t), 1e-9)
        t >= δ ? (source(t + δ) - source(t - δ)) / (2δ) : (source(t + δ) - source(t)) / δ
    end
    rate isa Real && isfinite(rate) ||
        throw(ArgumentError("source law rate at t=$t s is not a finite real value"))
    return Float64(rate)
end
