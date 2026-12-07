module ResonatorHybridizationExample

using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "coupled_resonators.jl"))
include(joinpath(@__DIR__, "netlist_resonator_plots.jl"))
using .CoupledResonatorsExample.CoupledResonatorCircuits: driven_circuit, coupled_resonator_circuits

const SVG = NetlistResonatorPlots
const LEFT_COLOR = "#2563eb"
const RIGHT_COLOR = "#d97706"
const CONTROL_COLOR = "#64748b"

function normal_modes(inductance, left_capacitance, right_capacitance, coupling)
    all(isfinite, (inductance, left_capacitance, right_capacitance, coupling)) &&
        all(>(0), (inductance, left_capacitance, right_capacitance)) && coupling >= 0 ||
        throw(ArgumentError("invalid modal circuit parameters"))
    capacitance = [left_capacitance+coupling -coupling; -coupling right_capacitance+coupling]
    inverse_inductance = Matrix{Float64}(I, 2, 2) / inductance
    modes = eigen(Symmetric(inverse_inductance), Symmetric(capacitance))
    frequencies = sqrt.(modes.values) ./ (2pi)
    weights = abs2.(modes.vectors[1, :]) ./ vec(sum(abs2.(modes.vectors); dims=1))
    return (; frequencies, left_weights=weights, vectors=modes.vectors, capacitance)
end

function tuning_sweep(parameters; points=101)
    r, l, c, cc = parameters
    f0 = CoupledResonatorsExample.modal_frequencies(l, c, cc).symmetric
    detuning = collect(range(-25e6, 25e6; length=points))
    frequency, weight = zeros(2, points), zeros(2, points)
    for (k, delta) in enumerate(detuning)
        right_capacitance = inv((2pi*(f0+delta))^2*l)
        modes = normal_modes(l, c, right_capacitance, cc)
        frequency[:, k] .= modes.frequencies
        weight[:, k] .= modes.left_weights
    end
    return (; detuning, frequency, weight, bare_left=fill(f0, points), bare_right=f0 .+ detuning)
end

"""Continuous Fourier integral of one zero-baseline, equal-rise/fall PULSE."""
function pulse_integral(pulse::PulseSource, frequencies)
    pulse.low == 0 && pulse.rise == pulse.fall ||
        throw(ArgumentError("pulse integral requires zero baseline and equal rise/fall"))
    all(isfinite, frequencies) || throw(ArgumentError("Fourier frequencies must be finite"))
    width = pulse.width + pulse.rise
    center = pulse.delay + (pulse.width + 2pulse.rise)/2
    return pulse.high * width .* sinc.(frequencies .* width) .*
           sinc.(frequencies .* pulse.rise) .* cis.(-2pi .* frequencies .* center)
end

"""Trapezoidal approximation to integral(signal(t)*exp(-j*2pi*f*t), dt)."""
function sampled_integrals(times, signals::AbstractMatrix, frequencies)
    length(times) >= 2 && size(signals, 2) == length(times) ||
        throw(DimensionMismatch("Fourier samples must be channel x time"))
    all(isfinite, times) && all(isfinite, signals) && all(isfinite, frequencies) ||
        throw(ArgumentError("Fourier samples/frequencies must be finite"))
    step = times[2] - times[1]
    spacing_tolerance = 64eps(Float64)*maximum(abs, times)
    step > 0 && all(d -> abs(d-step) <= spacing_tolerance, diff(times)) ||
        throw(ArgumentError("Fourier integration requires uniformly spaced increasing times"))
    spectrum = zeros(ComplexF64, size(signals, 1), length(frequencies))
    @inbounds for (k, frequency) in enumerate(frequencies)
        rotation = cis(-2pi*frequency*step)
        phase = cis(-2pi*frequency*first(times))
        for sample in eachindex(times)
            weight = sample == 1 || sample == length(times) ? 0.5step : step
            for channel in axes(signals, 1)
                spectrum[channel, k] += weight * signals[channel, sample] * phase
            end
            phase *= rotation
        end
    end
    return spectrum
end

function tank_energies(trace, parameters)
    r, l, c, cc = parameters
    left, right = node_voltage(trace, "left"), node_voltage(trace, "right")
    left_energy = (c .* left.^2 .+ l .* branch_current(trace, "lleft").^2) ./ 2
    right_energy = (c .* right.^2 .+ l .* branch_current(trace, "lright").^2) ./ 2
    coupling_energy = cc .* (left - right).^2 ./ 2
    return (; left=left_energy, right=right_energy, coupling=coupling_energy)
end

function pulse_response(circuit, pulse, duration, reference_frequency; samples=800)
    isfinite(duration) && isfinite(reference_frequency) && duration > 0 && reference_frequency > 0 ||
        throw(ArgumentError("duration and reference frequency must be finite and positive"))
    duration > pulse.delay + pulse.rise + pulse.width + pulse.fall &&
        duration < pulse.delay + pulse.period ||
        throw(ArgumentError("observation window must contain exactly one complete pulse"))
    samples isa Integer && !(samples isa Bool) && samples > 0 ||
        throw(ArgumentError("samples per reference period must be a positive integer"))
    step = inv(reference_frequency*samples)
    count = ceil(Int, duration/step)
    times = collect(0:count) .* step
    last(times) < pulse.delay+pulse.period ||
        throw(ArgumentError("rounded observation window includes another pulse"))
    trace = solve_transient(circuit, times;
        waveforms=Dict("idriveleft" => pulse, "idriveright" => 0.0), initial=Dict())
    voltage = vcat(permutedims(node_voltage(trace, "left")), permutedims(node_voltage(trace, "right")))
    return (; trace, voltage, step, samples)
end

function spectral_comparison(circuit, response, pulse, frequency)
    input = pulse_integral(pulse, frequency.hz)
    td = sampled_integrals(response.trace.time, response.voltage, frequency.hz)
    finite = zeros(ComplexF64, size(td))
    infinite = similar(finite)
    left, right = findfirst(==("left"), circuit.nodes), findfirst(==("right"), circuit.nodes)
    first_time, last_time = first(response.trace.time), last(response.trace.time)
    first_storage = circuit.E * response.trace.state[:, 1]
    last_storage = circuit.E * response.trace.state[:, end]
    for (k, hz) in enumerate(frequency.hz)
        matrix = circuit.K + (2pi*im*hz) * circuit.E
        forcing = circuit.source_stamps["idriveleft"] .* input[k]
        # Finite-window integration by parts retains the endpoint storage term.
        boundary = last_storage .* cis(-2pi*hz*last_time) - first_storage .* cis(-2pi*hz*first_time)
        states = matrix \ hcat(forcing - boundary, forcing)
        finite[:, k] .= states[[left, right], 1]
        infinite[:, k] .= states[[left, right], 2]
    end
    peak = maximum(abs.(finite); dims=2)
    error = abs.(td - finite) ./ peak
    tail = maximum(abs.(infinite - finite) ./ maximum(abs.(infinite); dims=2))
    return (; input, td, finite, infinite, error, maximum_error=maximum(error), tail)
end

function analyze(; duration=2e-6, spectral_points=161)
    isfinite(duration) && duration > 22e-9 || throw(ArgumentError("duration must exceed the pulse endpoint"))
    spectral_points isa Integer && spectral_points >= 3 ||
        throw(ArgumentError("spectral_points must be an integer at least three"))
    passive = coupled_resonator_circuits().passive
    parameters = CoupledResonatorsExample.parameters(passive)
    r, l, c, cc = parameters
    modes = CoupledResonatorsExample.modal_frequencies(l, c, cc)
    circuit, decoupled = driven_circuit(passive), driven_circuit(passive; coupling=0)
    frequency = Frequency(0.9modes.antisymmetric, 1.1modes.symmetric, 2001)
    ac = solve_ac(circuit, frequency)
    transfer = vcat(permutedims(node_voltage(ac, "left")), permutedims(node_voltage(ac, "right")))
    control = solve_ac(decoupled, frequency)
    control_left = node_voltage(control, "left")
    @assert all(iszero, node_voltage(control, "right"))
    oracle = hcat((CoupledResonatorsExample.analytic_admittance(hz, r, l, c, cc) \ [1, 0]
                   for hz in frequency.hz)...)
    @assert maximum(abs, transfer - oracle) / r < 1e-11
    tuning = tuning_sweep(parameters)
    pulse = PulseSource(0, 1e-3, 20e-9, 0.2e-9, 0.2e-9, 1e-9, 2duration)
    spectral_frequency = Frequency(sort!(unique(vcat(
        collect(range(0.95modes.antisymmetric, 1.05modes.symmetric; length=spectral_points)),
        [modes.antisymmetric, modes.symmetric]))))
    responses = [pulse_response(circuit, pulse, duration, modes.symmetric; samples)
                 for samples in (200, 400, 800)]
    spectra = [spectral_comparison(circuit, response, pulse, spectral_frequency)
               for response in responses]
    errors = [spectrum.maximum_error for spectrum in spectra]
    @assert all(errors[1:end-1] ./ errors[2:end] .> 3.6)
    @assert errors[end] < 2e-3
    fine = last(responses)
    energy = tank_energies(fine.trace, parameters)
    @assert maximum(abs, energy.left + energy.right + energy.coupling - fine.trace.stored_energy) < 1e-24
    @assert maximum(abs, fine.trace.energy_balance) < 1e-21
    control_response = pulse_response(decoupled, pulse, duration, modes.symmetric)
    @assert all(iszero, control_response.voltage[2, :])
    @printf("Hybridized undamped modes: %.6f and %.6f MHz; beat period %.3f ns.\n",
            modes.antisymmetric/1e6, modes.symmetric/1e6,
            1e9/(modes.symmetric-modes.antisymmetric))
    @printf("Left-only pulse: 1 mA peak, 1 ns plateau, 0.2 ns ramps; left/right peak %.6g / %.6g V.\n",
            maximum(abs, fine.voltage[1, :]), maximum(abs, fine.voltage[2, :]))
    for (response, spectrum) in zip(responses, spectra)
        @printf("%d samples/period: peak-normalized complex spectrum error %.6g; finite-window tail effect %.6g.\n",
                response.samples, spectrum.maximum_error, spectrum.tail)
    end
    return (; parameters, modes, circuit, decoupled, frequency, transfer, control_left,
            tuning, pulse, spectral_frequency, responses, spectra, errors, energy, control_response)
end

function frequency_plot(data)
    tuning, mhz = data.tuning, data.frequency.hz ./ 1e6
    ratio = abs.(data.transfer[2, :] ./ data.transfer[1, :])
    curve = SVG.series
    panels = [
        SVG.panel(21, "Hybridization: an avoided crossing", "Undamped modes; vary only the right tank capacitance",
            [curve(tuning.detuning./1e6, tuning.bare_left./1e6, "Bare left", CONTROL_COLOR; dashed=true),
             curve(tuning.detuning./1e6, tuning.bare_right./1e6, "Bare right", "#94a3b8"; dashed=true),
             curve(tuning.detuning./1e6, tuning.frequency[1, :]./1e6, "Low mode", LEFT_COLOR),
             curve(tuning.detuning./1e6, tuning.frequency[2, :]./1e6, "High mode", RIGHT_COLOR)];
            position=(90, 165, 450, 225), xlabel="Bare right minus left frequency (MHz)", ylabel="Mode frequency (MHz)",
            xlim=(-25, 25), ylim=(125, 190)),
        SVG.panel(22, "Modes exchange their resonator character", "Left voltage weight = |v_left|^2 / (|v_left|^2 + |v_right|^2)",
            [curve(tuning.detuning./1e6, tuning.weight[1, :], "Low mode", LEFT_COLOR),
             curve(tuning.detuning./1e6, tuning.weight[2, :], "High mode", RIGHT_COLOR)];
            position=(690, 165, 450, 225), xlabel="Bare right minus left frequency (MHz)", ylabel="Left voltage weight (not energy)",
            xlim=(-25, 25), ylim=(0, 1)),
        SVG.panel(23, "Left-only FD drive excites both modes", "Unit current injection gives self/cross transimpedance",
            [curve(mhz, abs.(data.transfer[1, :])./1e3, "Left", LEFT_COLOR),
             curve(mhz, abs.(data.transfer[2, :])./1e3, "Right", RIGHT_COLOR),
             curve(mhz, abs.(data.control_left)./1e3, "No coupling", CONTROL_COLOR; dashed=true)];
            position=(90, 640, 450, 225), xlabel="Drive frequency (MHz)", ylabel="Transimpedance magnitude (kOhm)",
            xlim=extrema(mhz), ylim=(0, 110)),
        SVG.panel(24, "Voltage cross-talk depends on frequency", "A driven-node cancellation can make this ratio exceed one",
            [curve(mhz, ratio, "|Vright/Vleft|", RIGHT_COLOR),
             curve(mhz, zeros(length(mhz)), "No coupling", CONTROL_COLOR; dashed=true)];
            position=(690, 640, 450, 225), xlabel="Drive frequency (MHz)", ylabel="Voltage ratio (not power fraction)",
            xlim=extrema(mhz), ylim=(0, 1.1maximum(ratio)))]
    return SVG.document("Coupled resonators: hybridization and cross-talk",
        "Two 100-kOhm, 1-uH, 1-pF tanks joined by 0.1 pF; no hidden port loads. Tuning changes only the right tank.",
        panels, "Natural mode frequencies are not identical to measured response peaks. Voltage weights and cross-talk ratios are not energy fractions.")
end

function pulse_plot(data)
    response, spectrum = last(data.responses), last(data.spectra)
    time = response.trace.time
    pulse_window = findall(t -> t <= 40e-9, time)
    ring_window = findall(t -> t <= 300e-9, time)
    energy_window = findall(t -> t <= 600e-9, time)
    voltage_limit = 1.1maximum(abs, response.voltage)
    energy_limit = 1.1maximum(response.trace.stored_energy) * 1e12
    spectral_limit = 1.1maximum(abs, spectrum.finite) * 1e9
    mhz = data.spectral_frequency.hz ./ 1e6
    curve = SVG.series
    panels = [
        SVG.panel(25, "Pulse only the left resonator", "Right current source is identically zero",
            [curve(time[pulse_window].*1e9, response.trace.sources["idriveleft"][pulse_window].*1e3, "Left input", LEFT_COLOR)];
            position=(90, 165, 450, 225), xlabel="Time (ns)", ylabel="Injected current (mA)",
            xlim=(0, 40), ylim=(0, 1.1)),
        SVG.panel(26, "The other resonator rings and beats", "The decoupled right tank remains exactly at zero",
            [curve(time[ring_window].*1e9, response.voltage[1, ring_window], "Left", LEFT_COLOR),
             curve(time[ring_window].*1e9, response.voltage[2, ring_window], "Right", RIGHT_COLOR),
             curve(time[ring_window].*1e9, data.control_response.voltage[2, ring_window], "Right uncoupled", CONTROL_COLOR; dashed=true)];
            position=(690, 165, 450, 225), xlabel="Time (ns)", ylabel="Tank voltage (V)",
            xlim=(0, 300), ylim=(-voltage_limit, voltage_limit)),
        SVG.panel(27, "Energy moves between resonators", "Coupling-capacitor energy is accounted for separately",
            [curve(time[energy_window].*1e9, data.energy.left[energy_window].*1e12, "Left tank", LEFT_COLOR),
             curve(time[energy_window].*1e9, data.energy.right[energy_window].*1e12, "Right tank", RIGHT_COLOR),
             curve(time[energy_window].*1e9, data.energy.coupling[energy_window].*1e12, "Coupler", CONTROL_COLOR)];
            position=(90, 640, 450, 225), xlabel="Time (ns)", ylabel="Stored energy (pJ)",
            xlim=(0, 600), ylim=(0, energy_limit)),
        SVG.panel(28, "The pulse spectrum matches the FD model", "FD lines include the finite-window endpoint storage correction",
            [curve(mhz, abs.(spectrum.finite[1, :]).*1e9, "FD left", LEFT_COLOR),
             curve(mhz, abs.(spectrum.finite[2, :]).*1e9, "FD right", RIGHT_COLOR),
             curve(mhz, abs.(spectrum.td[1, :]).*1e9, "TD left", LEFT_COLOR; style=:markers),
             curve(mhz, abs.(spectrum.td[2, :]).*1e9, "TD right", RIGHT_COLOR; style=:crosses)];
            position=(690, 640, 450, 225), xlabel="Fourier frequency (MHz)", ylabel="Voltage integral magnitude (V ns)",
            xlim=extrema(mhz), ylim=(0, spectral_limit))]
    footer = @sprintf("Beat period %.3f ns; max energy-balance defect %.3g J. Pulse spectra are continuous Fourier integrals, not AC/HB peak phasors.",
                      1e9/(data.modes.symmetric-data.modes.antisymmetric),
                      maximum(abs, response.trace.energy_balance))
    return SVG.document("A left-only pulse: where does the excitation go?",
        "Zero initial stored energy; 1-mA pulse with 1-ns plateau and 0.2-ns ramps. Colors consistently identify the two tanks.",
        panels, footer)
end

function validation_plot(data)
    spectrum = last(data.spectra)
    mhz = data.spectral_frequency.hz ./ 1e6
    steps = [r.step*1e12 for r in data.responses]
    reference = data.errors[1] .* (steps ./ steps[1]).^2
    curve = SVG.series
    panels = [
        SVG.panel(29, "Resolve the small spectral differences", "Complex error normalized by each tank's FD spectral peak",
            [curve(mhz, spectrum.error[1, :].*100, "Left error", LEFT_COLOR),
             curve(mhz, spectrum.error[2, :].*100, "Right error", RIGHT_COLOR)];
            position=(90, 165, 450, 225), xlabel="Fourier frequency (MHz)", ylabel="Peak-normalized complex error (%)",
            xlim=extrema(mhz), ylim=(0, 110maximum(spectrum.error))),
        SVG.panel(30, "Refining TD improves FD agreement", "Finite-window correction is applied at every step size",
            [curve(steps, reference, "O(dt^2)", CONTROL_COLOR; dashed=true),
             curve(steps, data.errors, "Measured error", LEFT_COLOR; style=:markers)];
            position=(690, 165, 450, 225), xlabel="Time step (ps), logarithmic", ylabel="Peak-normalized error, logarithmic",
            xlim=(0.85minimum(steps), 1.15maximum(steps)), ylim=(0.7minimum(data.errors), 1.3maximum(data.errors)),
            xscale=:log, yscale=:log, xticks=sort(steps),
            yticks=10.0 .^ collect(floor(Int, log10(minimum(data.errors))):ceil(Int, log10(maximum(data.errors)))))]
    footer = @sprintf("Finest spectrum error %.4g%%; omitted-tail effect %.4g%%. The tail correction is physical window accounting, not an accuracy fit.",
                      100data.errors[end], 100spectrum.tail)
    return SVG.document("Pulsed TD/FD consistency: error and window accounting",
        "Compare complex voltage integrals, including phase; no guessed DC behavior, FFT padding, fitted poles or extra damping.",
        panels, footer; height=570)
end

function calculation_notes()
    frequency = [
        "Hybridization: an avoided crossing" => """
        At each of 101 bare-frequency detunings, set
        <code>Cright = 1 / [L (2*pi*(fleft + detuning))^2]</code>, keeping the
        left tank and coupling capacitor fixed. Form
        <code>Cm = [Cleft+Cc, -Cc; -Cc, Cright+Cc]</code> and solve
        <code>diag(1/L) u = lambda Cm u</code>. The two solid curves are
        <code>f = sqrt(lambda)/(2*pi)</code>, sorted into low and high modes.
        The dashed curves are the bare, uncoupled frequencies. Resistance is
        omitted from this eigenproblem: these are undamped natural frequencies,
        not maxima measured from a lossy frequency sweep.""",
        "Modes exchange their resonator character" => """
        Use the same eigenvectors <code>u</code> as the frequency calculation.
        For each mode plot
        <code>|u_left|^2 / (|u_left|^2 + |u_right|^2)</code>. The arbitrary
        eigenvector amplitude cancels. A value near one means predominantly
        left-node voltage, near zero means predominantly right-node voltage,
        and one-half means equal voltage magnitudes. This is a voltage weight,
        not a fraction of stored energy.""",
        "Left-only FD drive excites both modes" => """
        At each of 2,001 frequencies solve the compiled AC equations
        <code>(K + j*omega*E) X = b</code>, with a 1-A left test phasor and zero
        right current, where <code>omega = 2*pi*f</code>. Equivalently, solve
        <code>Y V = [1, 0]</code> with
        <code>Y = (1/R) I + j*omega*Cm + I/(j*omega*L)</code>.
        Plot <code>|Z11| = |Vleft/Ileft|</code> and
        <code>|Z21| = |Vright/Ileft|</code>, divided by 1,000 for kOhm.
        The gray self-response repeats the solve after removing the coupling
        capacitor. Port annotations do not add hidden loads.""",
        "Voltage cross-talk depends on frequency" => """
        Divide the complex right response by the complex left response from
        that same AC solve, then plot <code>|Vright/Vleft| = |Z21/Z11|</code>.
        Both use the identical left-only excitation. The ratio can exceed one
        when the driven-node voltage nearly cancels; it is not a transferred
        power fraction. With the coupling removed, the right response and
        this ratio are zero."""
    ]
    pulse = [
        "Pulse only the left resonator" => """
        Plot the actual left current-source samples used by the transient
        solver, converting amperes to mA and seconds to ns. The source ramps
        from zero to 1 mA over 0.2 ns starting at 20 ns, holds for 1 ns, and
        ramps back to zero over 0.2 ns. The right source is always zero.
        The repetition period lies beyond the approximately 2-us observation
        window, so only one pulse is applied.""",
        "The other resonator rings and beats" => """
        Integrate the same descriptor <code>E dx/dt + K x = b(t)</code> from
        zero capacitor voltages and inductor currents. A trapezoidal step solves
        <code>(E/h + K/2) xnew = (E/h - K/2) xold + (bold + bnew)/2</code>.
        Read the left and right node voltages directly from the MNA state;
        the plotted run has <code>h = 1/(800*f_symmetric)</code>.
        The gray control repeats the simulation without the coupling capacitor.
        The reported beat period is estimated as
        <code>1/(f_symmetric - f_antisymmetric)</code> from the undamped mode
        splitting; damping slightly shifts the actual ringing frequencies.
        Reported voltage peaks are <code>max_time |v(t)|</code> over the full
        trajectory, not just the displayed first 300 ns.""",
        "Energy moves between resonators" => """
        At every saved state calculate
        <code>Wleft = Cleft*vleft^2/2 + L*ileft^2/2</code>,
        the analogous right-tank energy, and
        <code>Wcoupler = Cc*(vleft-vright)^2/2</code>.
        Convert joules to pJ by multiplying by <code>1e12</code>.
        Coupler energy is kept separate rather than assigned to either tank.
        The footer's energy-balance defect is
        <code>Wtotal(t)-Wtotal(0)-integral(Psource-Presistor_loss, dt)</code>,
        using midpoint voltage/current products for each trapezoidal step.
        It checks conservation, not waveform accuracy.""",
        "The pulse spectrum matches the FD model" => """
        TD markers approximate
        <code>X(f) = integral(v(t)*exp(-j*2*pi*f*t), dt)</code> with trapezoidal
        quadrature of all uniform samples; the two endpoint samples have half
        weight. FD lines use the exact single-pulse current integral
        <code>I(f) = Ipk*(w+r)*sinc(f*(w+r))*sinc(f*r)*exp(-j*2*pi*f*tc)</code>,
        where <code>w</code> is plateau width, <code>r</code> is each ramp time,
        <code>tc = delay+(w+2*r)/2</code>, and
        <code>sinc(x)=sin(pi*x)/(pi*x)</code>.
        Stamp that current integral into the FD equations and retain the
        observed endpoint storage term shown below. Plot the magnitude of each
        voltage integral multiplied by <code>1e9</code> for V ns.
        There is no division by window duration, factor of two, RMS conversion,
        or power-spectral-density interpretation."""
    ]
    validation = [
        "Resolve the small spectral differences" => """
        For each tank <code>p</code> calculate
        <code>error_p(f) = |XTD_p(f)-XFD_p(f)| /
        max_frequency |XFD_p(frequency)|</code>, then multiply by 100 for percent.
        Subtraction happens before taking the magnitude, so phase errors count.
        Each tank has its own FD-peak denominator over the sampled frequency
        grid; this avoids dividing by small local values near spectral notches.
        Both comparisons use the same finite observation window.""",
        "Refining TD improves FD agreement" => """
        Independently repeat the pulse simulation with 200, 400 and 800 samples
        per symmetric-mode period:
        <code>h = 1/(samples_per_period*f_symmetric)</code>.
        Recalculate the TD integral and the FD endpoint correction for each run.
        Each marker is <code>max_tank,max_frequency error_p(f)</code>.
        The dashed reference is
        <code>error_coarse*(h/h_coarse)^2</code>, anchored to the coarsest run,
        not fitted to all three results. Both axes are logarithmic.
        The table converts <code>h</code> to ps and the same errors to percent.
        The footer's omitted-tail effect compares FD solutions with and without
        the endpoint term, normalized by each tank's infinite-window FD peak."""
    ]
    function section(title, start, notes)
        entries = join(("""<li class="calculation-note" data-panel="$(20+start+k-1)">
            <strong>$(SVG.escape_xml(label))</strong><p>$body</p></li>"""
            for (k, (label, body)) in enumerate(notes)), "\n")
        return """<section class="calculation-notes"><h2>$(SVG.escape_xml(title))</h2>
            <ol start="$start">$entries</ol></section>"""
    end
    return (
        frequency=section("How the frequency-domain plots are calculated", 1, frequency),
        pulse=section("How the pulse plots are calculated", 5, pulse),
        validation=section("How the validation plots are calculated", 9, validation))
end

function main(output_directory=normpath(joinpath(@__DIR__, "..", "plots")))
    data = analyze()
    figures = (frequency_plot(data), pulse_plot(data), validation_plot(data))
    names = ("resonator_hybridization_frequency.svg", "resonator_hybridization_pulse.svg",
             "resonator_hybridization_validation.svg")
    mkpath(output_directory)
    paths = [joinpath(output_directory, name) for name in names]
    for (path, figure) in zip(paths, figures)
        write(path, figure)
    end
    rows = join((@sprintf("<tr><td>%d</td><td>%.6g</td><td>%.6g%%</td></tr>",
                         response.samples, response.step*1e12, 100spectrum.maximum_error)
                 for (response, spectrum) in zip(data.responses, data.spectra)), "\n")
    notes = calculation_notes()
    html_path = joinpath(output_directory, "resonator_hybridization.html")
    write(html_path, """<!doctype html><html lang="en"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>Resonator hybridization and pulsed cross-talk</title><style>
    body{margin:0;background:#e2e8f0;color:#0f172a;font:16px system-ui,sans-serif}
    main{max-width:1200px;margin:32px auto;padding:24px;background:white;border-radius:12px}
    p{line-height:1.6}svg{display:block;width:100%;height:auto;margin:24px 0}
    table{border-collapse:collapse}th,td{padding:10px 22px;border-bottom:1px solid #cbd5e1;text-align:right}
    .calculation-notes{padding:18px 24px;margin:24px 0;background:#f8fafc;border-radius:8px}
    .calculation-note{padding-left:6px;margin-bottom:22px}
    .calculation-note p{margin:8px 0}
    code{font-size:0.9em;background:#e2e8f0;padding:2px 5px;border-radius:3px;overflow-wrap:anywhere}
    pre{padding:16px;background:#f8fafc;overflow-x:auto}
    </style></head><body><main><h1>Pulse one resonator; watch the other</h1>
    <p>The same capacitively coupled RLC netlist supplies frequency sweeps, natural
    modes and transient integration. At equal bare resonator frequencies the modes
    are shared across both tanks. A left-only pulse excites both modes, producing
    beating and energy exchange. Removing the coupling capacitor makes the right
    response exactly zero in both domains. No hidden port terminations are added.</p>
    $(figures[1])$(notes.frequency)
    $(figures[2])$(notes.pulse)
    <h2>What the pulse spectrum means</h2>
    <p>A pulse is not a periodic HB tone. The plotted quantity is the continuous
    Fourier integral of tank voltage (V seconds, displayed as V ns). The FD model
    is driven by the exact spectrum of the same single trapezoidal current pulse.
    Because the observation window is finite, its endpoint stored state is retained:</p>
    <pre>(K + j*omega*E) X_window = B_window - E[x(T) exp(-j*omega*T) - x(0)]</pre>
    <p>This boundary term accounts for the unobserved ringdown tail; it is not a
    fitted correction. Error metrics compare complex spectra, so phase mismatches
    are included, and normalize by each tank's spectral peak rather than dividing
    by near-zero local spectral values. Each step size is checked independently.</p>
    $(figures[3])$(notes.validation)
    <table><caption>TD to finite-window FD spectrum convergence</caption>
    <thead><tr><th>Samples / reference period</th><th>Time step (ps)</th><th>Maximum normalized complex error</th></tr></thead>
    <tbody>$rows</tbody></table>
    <p>Displayed curves are downsampled only for rendering. Metrics use full-resolution
    trajectories. Natural modes here are undamped eigenfrequencies, not loaded
    response maxima. Voltage cross-talk ratios can exceed one at a driven-node
    cancellation and are not power-transfer efficiencies.</p></main></body></html>""")
    println("Hybridization plots written to ", abspath(output_directory))
    return (; data, paths, html_path)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("provide at most one output directory"))
    ResonatorHybridizationExample.main(isempty(ARGS) ? normpath(joinpath(@__DIR__, "..", "plots")) : only(ARGS))
end
