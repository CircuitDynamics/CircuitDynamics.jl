# Vector fitting a Touchstone file into a causal, passive rational model.
#
#   julia --project=. examples/vector_fit_touchstone.jl [file.s2p] [poles]
#
# Reads S-parameters (default: the 5th-order lossy L–C low-pass fixture used by
# the test suite), fits common poles with relaxed vector fitting, enforces
# passivity, and evaluates the model off the data grid and at DC. The rational
# model gives a real state-space realization (`state_space`) and can be used as
# a `LinearBlock` in nonlinear HB/AC (see examples/diode_mixer_hb.jl).
using CircuitDynamics
using LinearAlgebra

const DEFAULT_TOUCHSTONE = joinpath(@__DIR__, "..", "test", "fixtures", "lowpass_filter.s2p")

function vector_fit_touchstone(; path=DEFAULT_TOUCHSTONE, poles=8)
    data = read_touchstone(path)
    unconstrained = vector_fit(data; poles, passivity=false)
    model = vector_fit(data; poles)
    # Hold-out check: fit every other sample, compare with the samples left out.
    f = data.frequency.hz
    training = interpolate(data, Frequency(f[1:2:end]))
    heldout = vector_fit(training; poles)
    holdout_error = maximum(abs(heldout(f[k])[i, j] - data.s[i, j, k])
        for i in 1:nports(data), j in 1:nports(data), k in 2:2:length(f))
    sigma_max = maximum(opnorm(model(x)) for x in range(0, 2last(f); length=2001))
    ss = state_space(model)
    return (; data, model, unconstrained, holdout_error, sigma_max, states=size(ss.A, 1),
        dc=model(0.0), violations=passivity_violations(unconstrained))
end

if abspath(PROGRAM_FILE) == @__FILE__
    path = length(ARGS) >= 1 ? ARGS[1] : DEFAULT_TOUCHSTONE
    poles = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 8
    r = vector_fit_touchstone(; path, poles)
    println("$(basename(path)): $(nports(r.data)) ports, $(length(r.data.frequency.hz)) frequencies, $poles poles")
    println("RMS error: unconstrained $(round(r.unconstrained.rms_error; sigdigits=2)), passive ",
        "$(round(r.model.rms_error; sigdigits=2)) (perturbation $(round(r.model.perturbation; sigdigits=2)))")
    println("passive: $(r.model.passive); max σ(S) on 0…2 f_max = $(round(r.sigma_max; digits=9))")
    println("fit on every other sample, max |ΔS| at the held-out samples: $(round(r.holdout_error; sigdigits=2))")
    println("state-space realization: $(r.states) states; S21(0) = $(round(r.dc[2, 1]; digits=6))")
end
