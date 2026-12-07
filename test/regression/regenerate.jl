"""
Independent references: closed-form circuit equations and explicit scalar RK4.
This program intentionally does not import CircuitDynamics or call a circuit simulator.
Run with the worktree project to get the standard-library TOML writer.
"""
module RegenerateGolden

using TOML
using Printf

const DESTINATION = joinpath(@__DIR__, "..", "fixtures", "golden")
const FREQUENCIES = [10.0, 100.0, 400.0, 1000.0, 4000.0, 10000.0]

function voltage_probe(label, positive, negative="0"; nonlinear=false)
    Dict("label" => label, "kind" => "voltage",
        "positive" => positive, "negative" => negative, "unit" => "V",
        "static_atol" => 1e-9, "static_rtol" => 1e-7,
        "td_atol" => 4e-4, "td_rtol" => 2e-3,
        "hb_atol" => nonlinear ? 2e-6 : 1e-9,
        "hb_rtol" => nonlinear ? 2e-4 : 1e-7)
end

function current_probe(label, branch; nonlinear=false)
    Dict("label" => label, "kind" => "current", "branch" => branch, "unit" => "A",
        "static_atol" => 1e-11, "static_rtol" => 1e-7,
        "td_atol" => 2e-6, "td_rtol" => 2e-3,
        "hb_atol" => nonlinear ? 2e-8 : 1e-11,
        "hb_rtol" => nonlinear ? 2e-4 : 1e-7)
end

function put_complex!(table, label, values)
    table[label * "_real"] = real.(values)
    table[label * "_imag"] = imag.(values)
end

function linear_reference(name, netlist, source, bias, ac_amplitude, probes,
                          dc, transfer, transient, initial, stop, maxstep;
                          f0=400.0)
    frequencies = FREQUENCIES
    times = collect(range(0, stop; length=121))
    spectrum = ComplexF64[bias, ac_amplitude / 2 * cis(0.3),
                          -0.08im * ac_amplitude, 0.03 * ac_amplitude * cis(-0.4)]
    reference = Dict{String,Any}(
        "schema_version" => 1, "name" => name, "netlist" => netlist, "source" => source,
        "provenance" => "Independent closed-form circuit equations; see README.md and regenerate.jl",
        "probes" => probes, "dc" => dc,
        "ac" => Dict{String,Any}("frequency" => frequencies),
        "td" => Dict{String,Any}("time" => times, "initial" => initial, "maxstep" => maxstep),
        "hb" => Dict{String,Any}("f0" => f0))
    put_complex!(reference["hb"], "source", spectrum)
    for probe in probes
        label = probe["label"]
        put_complex!(reference["ac"], label,
            [ac_amplitude * transfer(label, 2pi * im * f) for f in frequencies])
        coefficients = [k == 0 ? dc[label] : spectrum[k + 1] *
                        transfer(label, 2pi * im * k * f0) for k in 0:3]
        put_complex!(reference["hb"], label, coefficients)
        reference["td"][label] = [transient(label, t) for t in times]
    end
    return reference
end

function linear_cases()
    references = Dict{String,Any}()
    # Two KCL equations: aa*Va-g*Vb=g1*Vs; -g*Va+bb*Vb=g3*Vs.
    g1, g2, g3, g4, g = 1 / 100, 1 / 200, 1 / 300, 1 / 400, 1 / 500
    aa, bb = g1 + g2 + g, g3 + g4 + g
    determinant = aa * bb - g^2
    va, vb = (g1 * bb + g * g3) / determinant, (aa * g3 + g * g1) / determinant
    bridge_gain(label) = label == "imbalance" ? va - vb :
                         label == "bridge_current" ? g * (va - vb) :
                         -(g1 * (1 - va) + g3 * (1 - vb))
    labels = ["imbalance", "bridge_current", "source_current"]
    references["01_bridge"] = linear_reference("Loaded Wheatstone bridge",
        "V1 supply 0 DC 3 AC 0.7\nR1 supply a 100\nR2 a 0 200\n" *
        "R3 supply b 300\nR4 b 0 400\nR5 a b 500", "v1", 3.0, 0.7,
        [voltage_probe("imbalance", "a", "b"), current_probe("bridge_current", "r5"),
         current_probe("source_current", "v1")],
        Dict(label => 3bridge_gain(label) for label in labels),
        (label, s) -> bridge_gain(label), (label, t) -> 3bridge_gain(label),
        Dict{String,Float64}(), 1e-3, 1e-4)

    r, c, bias = 1000.0, 1e-6, 1.25
    lowpass(label, s) = label == "output" ? 1 / (1 + s * r * c) :
                       -s * c / (1 + s * r * c)
    references["02_rc"] = linear_reference("RC low-pass",
        "V1 in 0 DC 1.25 AC 1\nR1 in out 1k\nC1 out 0 1u", "v1", bias, 1.0,
        [voltage_probe("output", "out"), current_probe("source_current", "v1")],
        Dict("output" => bias, "source_current" => 0.0), lowpass,
        (label, t) -> label == "output" ? bias * (1 - exp(-t / (r * c))) :
            -bias / r * exp(-t / (r * c)),
        Dict("c1" => 0.0), 5e-3, 2e-6)

    r, l, bias = 10.0, 1e-3, 1.0
    rl_gain(label, s) = label == "inductor_voltage" ? s * l / (r + s * l) :
                       1 / (r + s * l)
    references["03_rl"] = linear_reference("RL current turn-on",
        "V1 in 0 DC 1 AC 1\nR1 in out 10\nL1 out 0 1m", "v1", bias, 1.0,
        [voltage_probe("inductor_voltage", "out"), current_probe("inductor_current", "l1")],
        Dict("inductor_voltage" => 0.0, "inductor_current" => bias / r), rl_gain,
        (label, t) -> label == "inductor_voltage" ? bias * exp(-t * r / l) :
            bias / r * (1 - exp(-t * r / l)),
        Dict("l1" => 0.0), 5e-4, 2e-7)

    r, l, c = 20.0, 1e-3, 1e-6
    alpha, wd = r / (2l), sqrt(1 / (l * c) - (r / (2l))^2)
    series_gain(label, s) = (label == "capacitor_voltage" ? 1.0 : s * c) /
                           (1 + s * r * c + s^2 * l * c)
    references["04_series_rlc"] = linear_reference("Series RLC free ringdown",
        "V1 in 0 DC 0 AC 1\nR1 in mid 20\nL1 mid out 1m\nC1 out 0 1u", "v1", 0.0, 1.0,
        [voltage_probe("capacitor_voltage", "out"), current_probe("inductor_current", "l1")],
        Dict("capacitor_voltage" => 0.0, "inductor_current" => 0.0), series_gain,
        (label, t) -> label == "capacitor_voltage" ?
            exp(-alpha * t) * (cos(wd * t) + alpha / wd * sin(wd * t)) :
            -exp(-alpha * t) * sin(wd * t) / (l * wd),
        Dict("l1" => 0.0, "c1" => 1.0), 3e-4, 2e-7)
    # Interpolation of the rapidly ringing ~33 mA current needs a 10 uA
    # near-zero floor; the relative allowance remains 0.2% away from zeros.
    references["04_series_rlc"]["probes"][2]["td_atol"] = 1e-5

    r1, r2, c1, c2, bias = 1000.0, 2000.0, 1e-6, 0.5e-6, 0.8
    g1, g2 = 1 / r1, 1 / r2
    a, b, d = c1 * c2, c1 * g2 + c2 * (g1 + g2), g1 * g2
    p1, p2 = (-b + sqrt(b^2 - 4a * d)) / (2a), (-b - sqrt(b^2 - 4a * d)) / (2a)
    ladder_gain(label, s) = g1 * (label == "near" ? g2 + s * c2 : g2) /
                             (a * s^2 + b * s + d)
    function ladder_time(label, t)
        far = bias * (1 + (p2 * exp(p1 * t) - p1 * exp(p2 * t)) / (p1 - p2))
        rate = bias * p1 * p2 * (exp(p1 * t) - exp(p2 * t)) / (p1 - p2)
        label == "near" ? far + r2 * c2 * rate : far
    end
    references["05_rc_ladder"] = linear_reference("Two-section loaded RC ladder",
        "V1 in 0 DC 0.8 AC 1\nR1 in a 1k\nC1 a 0 1u\nR2 a out 2k\nC2 out 0 0.5u",
        "v1", bias, 1.0, [voltage_probe("near", "a"), voltage_probe("far", "out")],
        Dict("near" => bias, "far" => bias), ladder_gain, ladder_time,
        Dict("c1" => 0.0, "c2" => 0.0), 8e-3, 2e-6)

    r, l, c, bias = 100.0, 0.01, 1e-6, 0.002
    alpha, wd = 1 / (2r * c), sqrt(1 / (l * c) - (1 / (2r * c))^2)
    function parallel_gain(label, s)
        z = s * l / (1 + s * l / r + s^2 * l * c)
        label == "tank_voltage" ? z : 1 / (1 + s * l / r + s^2 * l * c)
    end
    function parallel_time(label, t)
        v = bias / (c * wd) * exp(-alpha * t) * sin(wd * t)
        dv = bias / (c * wd) * exp(-alpha * t) *
             (wd * cos(wd * t) - alpha * sin(wd * t))
        label == "tank_voltage" ? v : bias - v / r - c * dv
    end
    references["06_parallel_rlc"] = linear_reference("Current-driven parallel RLC",
        "I1 0 out DC 2m AC 1m\nR1 out 0 100\nL1 out 0 10m\nC1 out 0 1u",
        "i1", bias, 0.001,
        [voltage_probe("tank_voltage", "out"), current_probe("inductor_current", "l1")],
        Dict("tank_voltage" => 0.0, "inductor_current" => bias), parallel_gain, parallel_time,
        Dict("l1" => 0.0, "c1" => 0.0), 1e-3, 4e-7)
    return references
end

# Each call is a scalar physical-voltage ODE, not implicit MNA or HB collocation.
function rk4_step(f, v, t, h)
    k1 = f(v, t)
    k2 = f(v + h * k1 / 2, t + h / 2)
    k3 = f(v + h * k2 / 2, t + h / 2)
    k4 = f(v + h * k3, t + h)
    return v + h * (k1 + 2k2 + 2k3 + k4) / 6
end

function scalar_trace(f, start, times, maxstep)
    v, t = start, first(times)
    result = Float64[v]
    for stop in times[2:end]
        steps = max(1, ceil(Int, (stop - t) / maxstep))
        h = (stop - t) / steps
        for j in 1:steps
            v = rk4_step(f, v, t, h)
            t += h
        end
        t = stop
        push!(result, v)
    end
    return result
end

function periodic_trace(f, start, frequency, samples; periods=60)
    period, h = 1 / frequency, 1 / (frequency * samples)
    v = start
    for j in 0:(periods * samples - 1)
        v = rk4_step(f, v, j * h, h)
    end
    values = Float64[]
    for j in 0:(samples - 1)
        push!(values, v)
        v = rk4_step(f, v, (periods * samples + j) * h, h)
    end
    return values, abs(v - first(values))
end

# Direct rectangle quadrature of a full periodic cycle, omitting its duplicate
# endpoint. Positive coefficients use exp(-i*k*theta) and are half-peak.
coefficients(values, harmonics) = [
    k == 0 ? complex(sum(values) / length(values), 0.0) :
    sum(values[j + 1] * cis(-2pi * k * j / length(values))
        for j in 0:(length(values) - 1)) / length(values)
    for k in 0:harmonics]

function bracket_root(f, low, high)
    f(low) <= 0 <= f(high) || error("root not bracketed")
    for iteration in 1:80
        middle = (low + high) / 2
        if f(middle) > 0
            high = middle
        else
            low = middle
        end
    end
    return (low + high) / 2
end

function nonlinear_reference(; name, netlist, model, resistance, bias, amplitude,
                             frequency, harmonics, dc, current, conductance, capacitance)
    drive(t) = bias + amplitude * cos(2pi * frequency * t)
    rhs(v, t) = ((drive(t) - v) / resistance - current(v)) / capacitance(v)
    times = collect(range(0, 2 / frequency; length=121))
    coarse = scalar_trace(rhs, dc, times, 1 / (frequency * 2048))
    fine = scalar_trace(rhs, dc, times, 1 / (frequency * 4096))
    periodic_coarse, closure_coarse = periodic_trace(rhs, dc, frequency, 2048)
    periodic_fine, closure = periodic_trace(rhs, dc, frequency, 4096)
    voltage_coarse, voltage_fine = coefficients(periodic_coarse, harmonics), coefficients(periodic_fine, harmonics)
    current_coarse = [(drive(j / (frequency * 2048)) - periodic_coarse[j + 1]) / resistance
                      for j in 0:2047]
    current_fine = [(drive(j / (frequency * 4096)) - periodic_fine[j + 1]) / resistance
                    for j in 0:4095]
    source_coarse, source_fine = coefficients(-current_coarse, harmonics), coefficients(-current_fine, harmonics)
    voltage_error = max(maximum(abs, coarse - fine), maximum(abs, voltage_coarse - voltage_fine))
    current_error = maximum(abs, source_coarse - source_fine)
    tail_harmonics = max(32, 2harmonics)
    voltage_tail = 2sum(abs, coefficients(periodic_fine, tail_harmonics)[harmonics + 2:end])
    current_tail = 2sum(abs, coefficients(-current_fine, tail_harmonics)[harmonics + 2:end])
    voltage_error < 2e-10 && current_error < 2e-12 && closure < 2e-12 ||
        error("independent scalar reference did not converge")
    reference = Dict{String,Any}(
        "schema_version" => 1, "name" => name, "netlist" => netlist, "source" => "v1",
        "model" => model,
        "provenance" => "Independent scalar RK4 voltage ODE, 2048/4096 samples per period; see README.md",
        "probes" => [voltage_probe("output", "out"; nonlinear=true),
                     current_probe("source_current", "v1"; nonlinear=true)],
        "dc" => Dict("output" => dc, "source_current" => -(bias - dc) / resistance),
        "ac" => Dict{String,Any}("frequency" => FREQUENCIES),
        "td" => Dict{String,Any}("time" => times, "initial" => Dict("xgold.voltage" => dc),
            "maxstep" => 1 / (frequency * 256), "drive_offset" => bias,
            "drive_amplitude" => amplitude, "drive_phase" => 0.0,
            "output" => fine, "source_current" => [-(drive(t) - v) / resistance for (t, v) in zip(times, fine)]),
        "hb" => Dict{String,Any}("f0" => frequency),
        "reference_convergence" => Dict(
            "method" => "explicit classical RK4 in scalar voltage; direct Fourier quadrature",
            "coarse_samples_per_period" => 2048, "fine_samples_per_period" => 4096,
            "settling_periods" => 60, "voltage_difference_V" => voltage_error,
            "current_coefficient_difference_A" => current_error,
            "cycle_closure_V" => closure, "tail_checked_through_harmonic" => tail_harmonics,
            "discarded_voltage_amplitude_estimate_V" => voltage_tail,
            "discarded_current_amplitude_estimate_A" => current_tail))
    for (label, gain) in (("output", s -> 1 / (1 + resistance * conductance(dc) + s * resistance * capacitance(dc))),
                          ("source_current", s -> -(conductance(dc) + s * capacitance(dc)) /
                              (1 + resistance * conductance(dc) + s * resistance * capacitance(dc))))
        put_complex!(reference["ac"], label, [amplitude * gain(2pi * im * f) for f in FREQUENCIES])
    end
    spectrum = vcat(ComplexF64[bias, amplitude / 2], zeros(ComplexF64, harmonics - 1))
    put_complex!(reference["hb"], "source", spectrum)
    put_complex!(reference["hb"], "output", voltage_fine)
    put_complex!(reference["hb"], "source_current", source_fine)
    @printf("%s: RK4 refinement %.3e V; coefficients %.3e A; periodic closure %.3e V\n",
            name, voltage_error, current_error, closure)
    return reference
end

function regenerate()
    references = linear_cases()
    is, vt, c, tau, r, bias = 1e-8, 0.05, 0.5e-6, 20e-6, 1000.0, 0.4
    current(v) = is * expm1(v / vt)
    conductance(v) = is / vt * exp(v / vt)
    dc = bracket_root(v -> v + r * current(v) - bias, 0.0, bias)
    references["07_diode"] = nonlinear_reference(
        name="Shockley diode with junction/diffusion charge",
        netlist="V1 in 0 DC 0.4 AC 0.12\nR1 in out 1k",
        model=Dict("id" => "nonlinear.diode", "parameters" => Dict(
            "saturation_current" => is, "thermal_voltage" => vt,
            "ideality" => 1.0, "capacitance" => c, "transit_time" => tau)),
        resistance=r, bias=bias, amplitude=0.12, frequency=400.0, harmonics=9,
        dc=dc, current=current, conductance=conductance,
        capacitance=v -> c + tau * conductance(v))
    references["08_nonlinear_charge"] = nonlinear_reference(
        name="Cubic-charge nonlinear capacitor",
        netlist="V1 in 0 DC 0.1 AC 0.3\nR1 in out 100",
        model=Dict("id" => "nonlinear.capacitor", "parameters" => Dict(
            "capacitance" => 1e-6, "cubic" => 2e-5)),
        resistance=100.0, bias=0.1, amplitude=0.3, frequency=1000.0, harmonics=11,
        dc=0.1, current=v -> 0.0, conductance=v -> 0.0,
        capacitance=v -> 1e-6 + 2e-5 * v^2)
    mkpath(DESTINATION)
    for (id, reference) in sort(collect(references); by=first)
        open(joinpath(DESTINATION, id * ".toml"), "w") do io
            TOML.print(io, reference; sorted=true)
        end
    end
    println("Wrote eight independently derived golden fixtures to ", DESTINATION)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    RegenerateGolden.regenerate()
end
