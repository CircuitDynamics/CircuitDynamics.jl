# Accuracy metrics on `.raw` waveforms (LTspice's and ours, read with CircuitDynamics's
# `read_raw`). Every candidate is compared at its own output points against a
# reference interpolated there; the reference interpolation error is estimated
# as |quadratic - linear| and reported as uncertainty.
module ParityMetrics

using CircuitDynamics: read_raw, RawPlot

export Waveforms, load_waveforms, waveform_error, mean_period, point_error, timing_error

struct Waveforms
    scale::Vector{Float64}
    values::Dict{String,Vector{ComplexF64}}
    complex::Bool
end

"""First plot of a `.raw` file (ours or LTspice's); probe names are case-insensitive."""
function load_waveforms(path::AbstractString)
    plot = first(read_raw(path))
    scale = abs.(real.(plot.data[:, 1]))     # LTspice may flag points by sign
    values = Dict{String,Vector{ComplexF64}}()
    for (k, name) in enumerate(plot.variables)
        values[lowercase(replace(name, r"\s+" => ""))] = ComplexF64.(plot.data[:, k])
    end
    return Waveforms(scale, values, eltype(plot.data) <: Complex)
end

function probe(w::Waveforms, name)
    key = lowercase(replace(name, r"\s+" => ""))
    haskey(w.values, key) || throw(ArgumentError("probe $name missing; have $(join(keys(w.values), ", "))"))
    return w.values[key]
end

# Linear and quadratic interpolation on a nondecreasing abscissa (repeated
# abscissae at breakpoints: the right-hand sample wins).
function interpolate(t::Vector{Float64}, x::AbstractVector, tq::Float64)
    n = length(t)
    tq <= t[1] && return x[1], zero(x[1])
    tq >= t[n] && return x[n], zero(x[n])
    i = searchsortedlast(t, tq)
    i = min(i, n - 1)
    t[i] == tq && return x[i], zero(x[i])
    h = t[i+1] - t[i]
    h <= 0 && return x[i+1], zero(x[i+1])
    s = (tq - t[i]) / h
    lin = x[i] + s * (x[i+1] - x[i])
    # Three-point Lagrange through a neighbour whose spacing is comparable to h
    # (nearly coincident points at breakpoints make it ill-conditioned); with
    # none available the whole step change is the (conservative) uncertainty.
    for j in (i - 1, i + 2)
        1 <= j <= n || continue
        hj = j < i ? t[i] - t[j] : t[j] - t[i+1]
        h / 16 <= hj <= 16h || continue
        a, b, c = j < i ? (j, i, i + 1) : (i, i + 1, j)
        ta, tb, tc = t[a], t[b], t[c]
        quad = x[a] * (tq - tb) * (tq - tc) / ((ta - tb) * (ta - tc)) +
               x[b] * (tq - ta) * (tq - tc) / ((tb - ta) * (tb - tc)) +
               x[c] * (tq - ta) * (tq - tb) / ((tc - ta) * (tc - tb))
        return lin, quad - lin
    end
    return lin, x[i+1] - x[i]
end

"""
Max |candidate - reference| over `probes` at the candidate's own points in
`[t0, t1]`, the reference interpolation uncertainty there, and the reference
swing (max - min over the probes).
"""
function waveform_error(candidate::Waveforms, reference::Waveforms, probes; t0=-Inf, t1=Inf)
    err, unc, lo, hi = 0.0, 0.0, Inf, -Inf
    for p in probes
        x, r = probe(candidate, p), probe(reference, p)
        rr = real.(r)
        lo, hi = min(lo, minimum(rr)), max(hi, maximum(rr))
        for (k, t) in enumerate(candidate.scale)
            t0 <= t <= t1 || continue
            v, u = interpolate(reference.scale, r, t)
            err = max(err, abs(x[k] - v))
            unc = max(unc, abs(u))
        end
    end
    return (; error=err, uncertainty=unc, swing=hi - lo)
end

"""
Mean oscillation period from rising crossings of `threshold` on `probe` (linear
crossing interpolation), skipping the first `skip` crossings (start-up).
"""
function mean_period(w::Waveforms, name; threshold, skip=2)
    x = real.(probe(w, name))
    t = w.scale
    crossings = Float64[]
    for k in 1:length(x)-1
        if x[k] < threshold <= x[k+1] && t[k+1] > t[k]
            push!(crossings, t[k] + (threshold - x[k]) / (x[k+1] - x[k]) * (t[k+1] - t[k]))
        end
    end
    length(crossings) >= skip + 2 || return (; period=NaN, cycles=max(0, length(crossings) - skip - 1))
    c = crossings[skip+1:end]
    return (; period=(c[end] - c[1]) / (length(c) - 1), cycles=length(c) - 1)
end

function crossings(w::Waveforms, name, threshold)
    x, t = real.(probe(w, name)), w.scale
    c = Float64[]
    for k in 1:length(x)-1
        (x[k] - threshold) * (x[k+1] - threshold) < 0 || (x[k+1] == threshold && x[k] != threshold) || continue
        t[k+1] > t[k] || continue
        push!(c, t[k] + (threshold - x[k]) / (x[k+1] - x[k]) * (t[k+1] - t[k]))
    end
    return c
end

"""
Digital timing error: the reference's `threshold` crossings before 95 % of
the run (an edge just reaching the end of the window is not compared) are
matched in order with the candidate's; the error is the largest |Δt| (s). A
missing crossing gives `Inf`.
"""
function timing_error(candidate::Waveforms, reference::Waveforms, probes; threshold)
    err = 0.0
    window = reference.scale[1] + 0.95 * (reference.scale[end] - reference.scale[1])
    for p in probes
        a, b = crossings(candidate, p, threshold), crossings(reference, p, threshold)
        n = count(<=(window), b)
        length(a) >= n || return Inf
        n == 0 || (err = max(err, maximum(abs.(a[1:n] .- b[1:n]))))
    end
    return err
end

"""DC/AC point comparison: max |x - ref| (op) or max |x - ref| / max |ref| per probe (ac)."""
function point_error(candidate::Waveforms, reference::Waveforms, probes; relative::Bool)
    err = 0.0
    for p in probes
        x, r = probe(candidate, p), probe(reference, p)
        length(x) == length(r) || throw(DimensionMismatch("point count differs for $p: $(length(x)) vs $(length(r))"))
        scale = relative ? maximum(abs, r) : 1.0
        err = max(err, maximum(abs.(x .- r)) / scale)
    end
    return err
end

end # module
