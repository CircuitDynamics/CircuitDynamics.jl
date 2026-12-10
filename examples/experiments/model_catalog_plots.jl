using CircuitDynamics
using Printf

if !isdefined(@__MODULE__, :ModelCatalogCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "model_catalog.jl"))
end
using .ModelCatalogCircuits: catalog_amplifier

function catalog_plot_panel(io, id, x, curves; left, top, width=470, height=220,
                            xlimits, ylimits, title, xlabel, ylabel,
                            xticks=nothing, ylabel_offset=55)
    xmin, xmax = xlimits
    ymin, ymax = ylimits
    px(value) = left + width * (value - xmin) / (xmax - xmin)
    py(value) = top + height * (ymax - value) / (ymax - ymin)
    println(io, """<g><text class="panel" x="$left" y="$(top - 24)">$title</text>
    <rect x="$left" y="$top" width="$width" height="$height" fill="white" stroke="#94a3b8"/>
    <defs><clipPath id="$id"><rect x="$left" y="$top" width="$width" height="$height"/></clipPath></defs>""")
    for tick in (xticks === nothing ? range(xmin, xmax; length=5) : xticks)
        label = @sprintf("%.3g", tick)
        println(io, """<path class="grid" d="M $(px(tick)) $top V $(top + height)"/>
        <text class="tick" x="$(px(tick))" y="$(top + height + 22)" text-anchor="middle">$label</text>""")
    end
    for tick in range(ymin, ymax; length=5)
        label = @sprintf("%.3g", tick)
        println(io, """<path class="grid" d="M $left $(py(tick)) H $(left + width)"/>
        <text class="tick" x="$(left - 10)" y="$(py(tick) + 4)" text-anchor="end">$label</text>""")
    end
    println(io, """<g clip-path="url(#$id)">""")
    for curve in curves
        length(curve.values) == length(x) || error("plot coordinate count mismatch")
        points = join((@sprintf("%.3f,%.3f", px(t), py(v))
                       for (t, v) in zip(x, curve.values)), " ")
        dash = curve.dashed ? "stroke-dasharray=\"5 4\"" : ""
        println(io, """<polyline points="$points" fill="none" stroke="$(curve.color)" stroke-width="2" $dash/>""")
    end
    println(io, """</g><text class="axis" x="$(left + width / 2)" y="$(top + height + 48)" text-anchor="middle">$xlabel</text>
    <text class="axis" text-anchor="middle" transform="translate($(left - ylabel_offset),$(top + height / 2)) rotate(-90)">$ylabel</text></g>""")
end

function model_catalog_plots(; directory=normpath(joinpath(@__DIR__, "..", "plots")))
    gain, pole, f0, amplitude, phase = 3.0, 2pi * 2e6, 1e6, 2.0, pi / 6
    registry, amplifier, base, circuit = catalog_amplifier(; gain, pole)
    frequency = Frequency(0, 10, 201; unit=:MHz)
    ac = solve_ac(circuit, frequency)
    response = node_voltage(ac, "output") ./ node_voltage(ac, "input")
    expected = gain .* pole ./ (pole .+ 2pi * im .* frequency.hz)
    frequency_error = maximum(abs, response - expected)
    @assert frequency_error < 1e-10

    harmonics = solve_harmonics(circuit, f0, 3)
    coefficient = node_voltage(harmonics, "output")[2]
    at_signal = solve_ac(circuit, Frequency([f0]))
    harmonic_error = abs(2coefficient - node_voltage(at_signal, "output")[1])
    @assert harmonic_error < 1e-10
    times = collect(range(0, 4e-6; length=1601))
    transient = solve_transient(circuit, times;
        waveforms=Dict("vdrive" => SinusoidalSource(amplitude, f0; phase=phase)),
        initial=Dict(), maxstep=1 / (8000 * f0))
    voltage = node_voltage(transient, "output")
    steady = 2real.(coefficient .* cis.(2pi * f0 .* times))
    h = pole / (pole + 2pi * im * f0)
    analytic = gain * amplitude / 2 .* (
        real.(h .* cis.(phase .+ 2pi * f0 .* times)) .-
        real(h * cis(phase)) .* exp.(-pole .* times))
    transient_error = maximum(abs, voltage - analytic)
    @assert transient_error < 1e-5 "startup error = $transient_error V"
    settled = times .>= 3e-6
    settled_error = maximum(abs, voltage[settled] - steady[settled])
    @assert settled_error < 1e-5 "settled TD/HB error = $settled_error V"

    mkpath(directory)
    svg_path = joinpath(directory, "model_catalog_amplifier.svg")
    html_path = joinpath(directory, "model_catalog_review.html")
    curve(values, color; dashed=false) = (; values, color, dashed)
    open(svg_path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="850" viewBox="0 0 1200 850" role="img" aria-labelledby="title desc">
        <title id="title">Shared-model causal amplifier: TD, AC and linear harmonic balance</title>
        <desc id="desc">One compiled catalog amplifier with gain 3, a 2 MHz pole and explicit 50-ohm source/load. Frequency and time responses are checked against analytic transfer and harmonic coefficients.</desc>
        <style>text{font-family:system-ui,Arial,sans-serif;fill:#0f172a}.panel{font-size:19px;font-weight:650}.tick{font-size:12px;fill:#475569}.axis{font-size:14px}.grid{stroke:#e2e8f0;stroke-width:1}.small{font-size:14px;fill:#475569}</style>
        <rect width="1200" height="850" fill="#f8fafc"/>
        <text x="85" y="38" font-size="26" font-weight="700">One catalog model, three analysis views</text>
        <text class="small" x="85" y="66">rf.amplifier.lowpass: gain = 3; pole = 2*pi*2 MHz; explicit 50-ohm source and load</text>
        <text class="small" x="85" y="92">Blue: compiled-model result. Orange dashed: analytic FD or steady harmonic-balance result.</text>""")
        catalog_plot_panel(io, "gain", frequency.hz .* 1e-6,
            [curve(20log10.(abs.(response)), "#167ac6"),
             curve(20log10.(abs.(expected)), "#d97706"; dashed=true)];
            left=85, top=150, xlimits=(0.0, 10.0), ylimits=(-6.0, 12.0),
            title="Port voltage gain (matched load)", xlabel="Frequency (MHz)", ylabel="Gain (dB)")
        catalog_plot_panel(io, "phase", frequency.hz .* 1e-6,
            [curve(angle.(response) .* 180 / pi, "#167ac6"),
             curve(angle.(expected) .* 180 / pi, "#d97706"; dashed=true)];
            left=680, top=150, xlimits=(0.0, 10.0), ylimits=(-90.0, 0.0),
            title="Causal pole phase response", xlabel="Frequency (MHz)", ylabel="Phase (degrees)")
        startup = times .<= 2e-6
        catalog_plot_panel(io, "startup", times[startup] .* 1e6,
            [curve(voltage[startup], "#167ac6"),
             curve(steady[startup], "#d97706"; dashed=true)];
            left=85, top=500, xlimits=(0.0, 2.0), ylimits=(-4.0, 4.0),
            title="TD startup versus periodic steady state", xlabel="Time (us)", ylabel="Output voltage (V)")
        catalog_plot_panel(io, "settled", times[settled] .* 1e6,
            [curve(voltage[settled], "#167ac6"),
             curve(steady[settled], "#d97706"; dashed=true)];
            left=680, top=500, xlimits=(3.0, 4.0), ylimits=(-4.0, 4.0),
            title="Settled TD and linear HB overlap", xlabel="Time (us)", ylabel="Output voltage (V)")
        println(io, """<text class="small" x="85" y="825">Illustrative linear active realization; explicit external energy reservoir; no compression, parametric mixing or noise model.</text></svg>""")
    end
    open(html_path, "w") do io
        @printf(io, """<!doctype html><html lang="en"><head><meta charset="utf-8">
        <meta name="viewport" content="width=device-width,initial-scale=1">
        <title>Shared model catalog review</title><style>
        body{margin:0;background:#e2e8f0;color:#0f172a;font:16px system-ui,sans-serif}main{max-width:1200px;margin:24px auto;padding:24px;background:white;border-radius:12px}h1{margin-top:0}p,li{line-height:1.6}img{width:100%%;height:auto}a{color:#0369a1}.note{padding:12px 16px;background:#fff7ed;border-left:4px solid #d97706}table{border-collapse:collapse;width:100%%}th,td{padding:10px;text-align:left;border-bottom:1px solid #cbd5e1}</style>
        </head><body><main><h1>Shared model catalog: causal amplifier</h1>
        <p>These plots use the actual V1 catalog definition and one compiled circuit.
        AC, linear harmonic solving and transient integration share its K/E/source descriptor.</p>
        <div class="note">This is an illustrative <strong>linear active low-pass model</strong>,
        not measured amplifier data or a JPA/KTWPA. Gain, bandwidth, matching and external
        supply are explicit; nonlinear compression and noise are unsupported.</div>
        <img src="model_catalog_amplifier.svg" alt="Four panels showing amplifier gain, phase, startup transient and settled TD/HB overlap">
        <table><tr><th>Validation</th><th>Maximum error</th></tr>
        <tr><td>AC port transfer versus analytic g*wp/(s+wp)</td><td>%.3g</td></tr>
        <tr><td>AC peak phasor versus twice the HB coefficient</td><td>%.3g V</td></tr>
        <tr><td>TD startup versus analytic zero-state response</td><td>%.3g V</td></tr>
        <tr><td>Settled TD versus harmonic steady state</td><td>%.3g V</td></tr></table>
        <h2>What to review</h2><ul>
        <li>The same catalog instance is used for all analyses, with explicit source/load resistors.</li>
        <li>The TD source is 2 V peak at 1 MHz with 30-degree phase, starting with zero internal state.</li>
        <li>The maximum integration step is 0.125 ns; the time-domain checks require errors below 10 uV.</li>
        <li>HB is a periodic steady-state solution: its startup difference from TD is intentional.</li>
        <li>The plotted port-voltage gain equals S21 under this matched-load setup; source-to-output voltage gain is half as large.</li>
        <li>The pole parameter is an inverse-second angular rate, not a scalar frequency in Hz.</li></ul>
        <p><a href="model_catalog_amplifier.svg">Vector plot</a> &middot;
        <a href="https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/">Model catalog documentation</a></p>
        </main></body></html>""", frequency_error, harmonic_error, transient_error, settled_error)
    end
    println("Saved: ", html_path)
    println("Saved: ", svg_path)
    @printf("AC error %.3g; harmonic error %.3g V; startup error %.3g V; settled error %.3g V\n",
        frequency_error, harmonic_error, transient_error, settled_error)
    return (; circuit, ac, harmonics, transient, html_path, svg_path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    model_catalog_plots()
end
