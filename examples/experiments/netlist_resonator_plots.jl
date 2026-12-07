module NetlistResonatorPlots

using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "netlist_resonator.jl"))

const TD_COLORS = ("#64748b", "#a855f7", "#2563eb")
const AC_COLOR = "#15803d"
const HB_COLOR = "#d97706"

escape_xml(text) = replace(string(text), "&" => "&amp;", "<" => "&lt;",
                          ">" => "&gt;", "\"" => "&quot;", "'" => "&apos;")
tick_label(value) = @sprintf("%.4g", value)

function series(x, y, label, color; style=:line, dashed=false)
    length(x) == length(y) && !isempty(x) || throw(DimensionMismatch("plot series lengths must agree and be nonempty"))
    all(isfinite, x) && all(isfinite, y) || throw(ArgumentError("plot coordinates must be finite"))
    style in (:line, :markers, :crosses) || throw(ArgumentError("unsupported plot style"))
    return (; x, y, label, color, style, dashed)
end

function marker(io, x, y, color, style)
    if style == :markers
        println(io, """<circle cx="$x" cy="$y" r="3.5" fill="white" stroke="$color" stroke-width="1.8"/>""")
    else
        println(io, """<path d="M $(x-4) $(y-4) L $(x+4) $(y+4) M $(x-4) $(y+4) L $(x+4) $(y-4)" stroke="$color" stroke-width="1.8"/>""")
    end
end

function panel(id, title, subtitle, curves; position, xlabel, ylabel, xlim, ylim,
               xscale=:linear, yscale=:linear, xticks=range(xlim...; length=5),
               yticks=range(ylim...; length=5))
    all(scale -> scale in (:linear, :log), (xscale, yscale)) ||
        throw(ArgumentError("plot scales must be linear or log"))
    for (limits, scale) in ((xlim, xscale), (ylim, yscale))
        all(isfinite, limits) && limits[1] < limits[2] ||
            throw(ArgumentError("plot limits must be finite and increasing"))
        scale == :log && limits[1] <= 0 && throw(ArgumentError("log limits must be positive"))
    end
    for curve in curves
        xscale == :log && !all(>(0), curve.x) && throw(ArgumentError("log x data must be positive"))
        yscale == :log && !all(>(0), curve.y) && throw(ArgumentError("log y data must be positive"))
    end
    transform(value, scale) = scale == :log ? log10(value) : value
    left, top, width, height = position
    xmin, xmax = transform.(xlim, xscale)
    ymin, ymax = transform.(ylim, yscale)
    px(value) = left + width * (transform(value, xscale) - xmin) / (xmax - xmin)
    py(value) = top + height * (ymax - transform(value, yscale)) / (ymax - ymin)
    io = IOBuffer()
    println(io, """<g role="group" aria-label="$(escape_xml(title))">
    <text class="panel-title" x="$left" y="$(top-45)">$(escape_xml(title))</text>
    <text class="subtitle" x="$left" y="$(top-22)">$(escape_xml(subtitle))</text>
    <rect x="$left" y="$top" width="$width" height="$height" fill="white" stroke="#cbd5e1"/>
    <defs><clipPath id="panel-$id"><rect x="$left" y="$top" width="$width" height="$height"/></clipPath></defs>""")
    for tick in xticks
        xlim[1] <= tick <= xlim[2] || continue
        x = px(tick)
        println(io, """<path class="grid" d="M $x $top V $(top+height)"/>
        <text class="tick" text-anchor="middle" x="$x" y="$(top+height+24)">$(tick_label(tick))</text>""")
    end
    for tick in yticks
        ylim[1] <= tick <= ylim[2] || continue
        y = py(tick)
        println(io, """<path class="grid" d="M $left $y H $(left+width)"/>
        <text class="tick" text-anchor="end" x="$(left-12)" y="$(y+4)">$(tick_label(tick))</text>""")
    end
    println(io, """<text class="axis" text-anchor="middle" x="$(left+width/2)" y="$(top+height+53)">$(escape_xml(xlabel))</text>
    <text class="axis" text-anchor="middle" transform="translate($(left-65),$(top+height/2)) rotate(-90)">$(escape_xml(ylabel))</text>
    <g clip-path="url(#panel-$id)">""")
    for curve in curves
        count = min(length(curve.x), curve.style == :line ? 2000 : 60)
        indices = unique(round.(Int, range(1, length(curve.x); length=count)))
        if curve.style == :line
            points = join((@sprintf("%.3f,%.3f", px(curve.x[k]), py(curve.y[k])) for k in indices), " ")
            dash = curve.dashed ? "stroke-dasharray=\"8 5\"" : ""
            println(io, """<polyline fill="none" stroke="$(curve.color)" stroke-width="2" $dash points="$points"/>""")
        else
            for k in indices
                marker(io, px(curve.x[k]), py(curve.y[k]), curve.color, curve.style)
            end
        end
    end
    println(io, "</g>")
    legend_x, legend_y = left, top + height + 85
    for curve in curves
        if curve.style == :line
            dash = curve.dashed ? "stroke-dasharray=\"8 5\"" : ""
            println(io, """<path d="M $legend_x $legend_y h 20" stroke="$(curve.color)" stroke-width="3" $dash/>""")
        else
            marker(io, legend_x + 10, legend_y, curve.color, curve.style)
        end
        println(io, """<text class="legend" x="$(legend_x+28)" y="$(legend_y+4)">$(escape_xml(curve.label))</text>""")
        legend_x += 36 + 7.5length(curve.label)
    end
    println(io, "</g>")
    return String(take!(io))
end

function document(title, subtitle, panels, footer; height=1030)
    return """<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="$height" viewBox="0 0 1200 $height" role="img" aria-label="$(escape_xml(title))">
    <title>$(escape_xml(title))</title><desc>$(escape_xml(subtitle))</desc>
    <style>
    text {font-family:system-ui,Arial,sans-serif;fill:#0f172a}
    .title {font-size:26px;font-weight:700}.panel-title {font-size:18px;font-weight:650}
    .subtitle,.legend {font-size:13px;fill:#475569}.tick {font-size:12px;fill:#475569}
    .axis {font-size:14px}.grid {stroke:#e2e8f0;stroke-width:1;stroke-dasharray:3 4}
    </style><rect width="1200" height="$height" fill="#f8fafc"/>
    <text class="title" x="35" y="46">$(escape_xml(title))</text>
    <text class="subtitle" x="35" y="76">$(escape_xml(subtitle))</text>
    $(join(panels, "\n"))
    <text class="subtitle" x="35" y="$(height-30)">$(escape_xml(footer))</text></svg>
    """
end

function waveform_plot(data)
    fine = last(data.comparisons)
    samples, f0 = fine.samples, data.f0
    startup = 1:(20samples+1)
    settled = (length(fine.trace.time)-3samples):length(fine.trace.time)
    ac_phasor = node_voltage(solve_ac(data.driven, Frequency([f0])), "cap", "output")[1]
    ac_wave(times) = real.(ac_phasor .* cis.(2pi*f0 .* times))
    hb = hb_waveform(data.hb, fine.trace.time[settled])
    hb_voltage = hb[1, :] - hb[2, :]
    local_time = (fine.trace.time[settled] .- fine.trace.time[first(settled)]) .* 1e9
    difference_curves = map(enumerate(data.comparisons)) do (k, comparison)
        window = (length(comparison.trace.time)-3comparison.samples):length(comparison.trace.time)
        time = comparison.trace.time[window]
        series((time .- first(time)) .* 1e9,
            (comparison.voltage[window] - ac_wave(time)) .* 1e3,
            "TD $(comparison.samples)", TD_COLORS[k])
    end
    error_limit = 1.15maximum(maximum(abs, curve.y) for curve in difference_curves)
    dt = [1e12 / (c.frequency*c.samples) for c in data.comparisons]
    reference = data.errors[1] .* (dt ./ dt[1]).^2
    panels = [
        panel(1, "Startup is not a steady-state solution", "Zero initial capacitor voltage and inductor current",
            [series(fine.trace.time[startup] .* 1e9, fine.voltage[startup], "TD 800", TD_COLORS[3]),
             series(fine.trace.time[startup] .* 1e9, ac_wave(fine.trace.time[startup]), "AC steady state", AC_COLOR; dashed=true)];
            position=(90, 165, 450, 225), xlabel="Time (ns)", ylabel="Capacitor voltage (V)",
            xlim=(0, 20e9/f0), ylim=(-11, 11)),
        panel(2, "Settled TD, AC and HB overlap", "Final three periods; TD symbols expose the overlapping curves",
            [series(local_time, ac_wave(fine.trace.time[settled]), "AC", AC_COLOR),
             series(local_time, hb_voltage, "HB", HB_COLOR; dashed=true),
             series(local_time, fine.voltage[settled], "TD 800", TD_COLORS[3]; style=:markers)];
            position=(690, 165, 450, 225), xlabel="Time within settled window (ns)", ylabel="Capacitor voltage (V)",
            xlim=(0, 3e9/f0), ylim=(-11, 11)),
        panel(3, "Small differences become visible", "TD minus AC steady-state waveform, not startup error", difference_curves;
            position=(90, 640, 450, 225), xlabel="Time within settled window (ns)", ylabel="Voltage difference (mV)",
            xlim=(0, 3e9/f0), ylim=(-error_limit, error_limit)),
        panel(4, "Step refinement gives second-order agreement", "Complex Fourier coefficient error, including phase",
            [series(dt, reference, "O(dt^2)", "#475569"; dashed=true),
             series(dt, data.errors, "TD vs HB", TD_COLORS[3]; style=:markers)];
            position=(690, 640, 450, 225), xlabel="Time step (ps), logarithmic", ylabel="Relative coefficient error, logarithmic",
            xlim=(7, 36), ylim=(7e-5, 2e-3), xscale=:log, yscale=:log,
            xticks=[8, 16, 32], yticks=[1e-4, 2e-4, 5e-4, 1e-3, 2e-3])]
    subtitle = @sprintf("Same RLC descriptor and 50-ohm source/load; 1 V peak cosine drive; f0 = %.6f MHz.", f0/1e6)
    footer = @sprintf("At 800 samples/period: relative coefficient error %.6g; max energy-balance defect %.3g J. Energy balance is not a waveform-error estimate.",
                      data.errors[end], maximum(abs, fine.trace.energy_balance))
    return document("Time and frequency domains: waveform comparison", subtitle, panels, footer)
end

function frequency_comparison(data)
    frequency = Frequency(0.6data.f0, 1.4data.f0, 2001)
    ac = node_voltage(solve_ac(data.driven, frequency), "cap", "output")
    sampled = Frequency(collect(0.6:0.1:1.4) .* data.f0)
    sampled_ac = node_voltage(solve_ac(data.driven, sampled), "cap", "output")
    hb = [let
        result = solve_hb(HBProblem(f, 1, data.driven; nodes=["cap", "output"]);
                          atol=1e-14, rtol=1e-12)
        result.voltage[1, 2] - result.voltage[2, 2]
    end for f in sampled.hz]
    td = [NetlistResonatorExample.transient_comparison(data.driven, f; samples=800).coefficient
          for f in sampled.hz]
    errors = abs.(td - hb) ./ abs.(hb)
    @assert maximum(abs, 2 .* hb - sampled_ac) < 1e-11
    @assert maximum(errors) < 1.5e-4
    return (; frequency, ac, sampled, sampled_ac, hb, td, errors)
end

function frequency_plot(sweep)
    mhz, samples = sweep.frequency.hz ./ 1e6, sweep.sampled.hz ./ 1e6
    phase(values) = angle.(values) .* (180/pi)
    panels = [
        panel(5, "Frequency response amplitude", "TD and HB are multiplied by two to match AC peak phasors",
            [series(mhz, abs.(sweep.ac), "AC", AC_COLOR),
             series(samples, 2abs.(sweep.hb), "HB", HB_COLOR; style=:markers),
             series(samples, 2abs.(sweep.td), "TD 800", TD_COLORS[3]; style=:crosses)];
            position=(90, 165, 450, 225), xlabel="Drive frequency (MHz)", ylabel="Capacitor voltage (V peak)",
            xlim=extrema(mhz), ylim=(0, 11)),
        panel(6, "Frequency response phase", "Phase is relative to the same 1 V peak cosine drive",
            [series(mhz, phase(sweep.ac), "AC", AC_COLOR),
             series(samples, phase(sweep.hb), "HB", HB_COLOR; style=:markers),
             series(samples, phase(sweep.td), "TD 800", TD_COLORS[3]; style=:crosses)];
            position=(690, 165, 450, 225), xlabel="Drive frequency (MHz)", ylabel="Capacitor phase (degrees)",
            xlim=extrema(mhz), ylim=(-180, 0), yticks=[-180, -135, -90, -45, 0]),
        panel(7, "Agreement away from resonance", "Relative complex TD/HB coefficient error at each sampled frequency",
            [series(samples, sweep.errors, "TD 800 vs HB", TD_COLORS[3]),
             series(samples, sweep.errors, "Sampled points", TD_COLORS[3]; style=:markers)];
            position=(90, 640, 1050, 225), xlabel="Drive frequency (MHz)", ylabel="Relative error, logarithmic",
            xlim=extrema(mhz), ylim=(1e-6, 2e-4), yscale=:log, yticks=[1e-6, 1e-5, 1e-4])]
    subtitle = "Nine independent transient runs: 100 periods each; final 10 periods projected into a half-peak Fourier coefficient."
    footer = @sprintf("Maximum TD/HB relative error: %.6g. Maximum AC/HB peak-phasor difference: %.3g V. Lines between error samples are guides.",
                      maximum(sweep.errors), maximum(abs, 2 .* sweep.hb - sweep.sampled_ac))
    return document("Time and frequency domains: swept response", subtitle, panels, footer)
end

function main(output_directory=normpath(joinpath(@__DIR__, "..", "plots")))
    data = NetlistResonatorExample.main()
    sweep = frequency_comparison(data)
    waveforms, frequencies = waveform_plot(data), frequency_plot(sweep)
    mkpath(output_directory)
    waveform_path = joinpath(output_directory, "netlist_resonator_waveforms.svg")
    frequency_path = joinpath(output_directory, "netlist_resonator_frequency.svg")
    html_path = joinpath(output_directory, "netlist_resonator_comparison.html")
    write(waveform_path, waveforms)
    write(frequency_path, frequencies)
    rows = join((@sprintf("<tr><td>%d</td><td>%.6g</td><td>%.6g</td></tr>",
                         c.samples, 1e12/(c.samples*c.frequency), error)
                 for (c, error) in zip(data.comparisons, data.errors)), "\n")
    write(html_path, """<!doctype html><html lang="en"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>RLC TD / AC / HB comparison</title><style>
    body{margin:0;background:#e2e8f0;color:#0f172a;font:16px system-ui,sans-serif}
    main{max-width:1200px;margin:32px auto;padding:24px;background:white;border-radius:12px}
    h1{margin-top:0}p{line-height:1.6}svg{display:block;width:100%;height:auto;margin:24px 0}
    table{border-collapse:collapse}th,td{padding:10px 22px;border-bottom:1px solid #cbd5e1;text-align:right}
    </style></head><body><main><h1>One circuit, three views</h1>
    <p>These plots compare the differential capacitor voltage from transient integration,
    AC and harmonic balance using the same compiled RLC model and identical source/load
    resistances. Startup is intentionally different from steady state. After settling,
    the waveforms overlap; the difference and convergence panels show the remaining
    numerical error. This page is self-contained and needs no network connection.</p>
    $waveforms
    <table><caption>Fundamental coefficient convergence at resonance</caption>
    <thead><tr><th>Samples / period</th><th>Time step (ps)</th><th>Relative TD / HB error</th></tr></thead>
    <tbody>$rows</tbody></table>
    $frequencies
    <p>AC uses peak phasors. Positive HB and extracted TD Fourier coefficients are
    half-peak; their amplitudes are multiplied by two in the frequency response plot.
    The original full-resolution data are used for errors and assertions. Dense display
    curves are downsampled only when rendering. This validates one linear RLC circuit,
    not general nonlinear or measured-network equivalence.</p>
    </main></body></html>""")
    println("Plots written to ", abspath(output_directory))
    return (; waveform_path, frequency_path, html_path, data, sweep)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("provide at most one output directory"))
    NetlistResonatorPlots.main(isempty(ARGS) ? normpath(joinpath(@__DIR__, "..", "plots")) : only(ARGS))
end
