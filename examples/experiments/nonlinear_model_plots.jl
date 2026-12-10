if !isdefined(@__MODULE__, :nonlinear_integration)
    include(joinpath(@__DIR__, "nonlinear_integration.jl"))
end
if !isdefined(@__MODULE__, :model_catalog_plots)
    include(joinpath(@__DIR__, "model_catalog_plots.jl"))
end

function nonlinear_ac_reference(entry, frequencies)
    parameters = only(entry.circuit.instances).parameters
    voltage = node_voltage(entry.op, "a")
    omega = 2pi .* frequencies
    if entry.spec.tag == "jj"
        phase = model_state(entry.op, "xmodel.phase")
        inductance = REDUCED_FLUX_QUANTUM /
            (parameters["critical_current"] * cos(phase))
        return inv.(inv(parameters["resistance"]) .+
            im .* omega .* parameters["capacitance"] .+ inv.(im .* omega .* inductance))
    end
    resistance = only(filter(e -> e.kind == :R, entry.circuit.netlist.elements)).value
    if entry.spec.tag == "kinetic"
        current = branch_current(entry.op, "xmodel")
        inductance = parameters["geometric_inductance"] +
            parameters["kinetic_inductance"] * (1 + (current / parameters["current_scale"])^2)
        impedance = im .* omega .* inductance
        return impedance ./ (resistance .+ impedance)
    elseif entry.spec.tag == "diode"
        scale = parameters["ideality"] * parameters["thermal_voltage"]
        conductance = parameters["saturation_current"] * exp(voltage / scale) / scale
        capacitance = parameters["capacitance"] + parameters["transit_time"] * conductance
        return inv.(1 .+ resistance .* (conductance .+ im .* omega .* capacitance))
    elseif entry.spec.tag == "charge"
        capacitance = parameters["capacitance"] + parameters["cubic"] * voltage^2
        return inv.(1 .+ resistance .* im .* omega .* capacitance)
    end
    throw(ArgumentError("no analytical reference for $(entry.spec.tag)"))
end

function nonlinear_plot_limits(values...)
    low, high = extrema(vcat(values...))
    all(isfinite, (low, high)) || throw(ArgumentError("nonfinite plot values"))
    span = high - low
    padding = span > 0 ? 0.12span : max(abs(high) * 0.12, 1e-12)
    return (low - padding, high + padding)
end

function nonlinear_plot_units(values, quantity)
    peak = maximum(abs, values)
    if quantity == :voltage
        return peak < 1e-3 ? (1e6, "uV") : peak < 1 ? (1e3, "mV") : (1.0, "V")
    end
    return peak < 1e-3 ? (1e6, "uA") : (1e3, "mA")
end

"""
Generate model-specific review plots from independently integrated TD, periodic
HB and explicitly biased AC. All numerical comparisons run before writing plots.
"""
function nonlinear_model_plots(; directory=normpath(joinpath(@__DIR__, "..", "plots")))
    results = nonlinear_integration()
    mkpath(directory)
    titles = Dict("diode" => "Diode with diffusion charge",
        "charge" => "Nonlinear charge storage",
        "jj" => "RCSJ Josephson junction",
        "kinetic" => "Nonlinear kinetic inductance")
    summaries = Dict(
        "diode" => "Is = 1 uA; VT = 0.1 V; C = 1 uF; tau = 0.1 ms; 100-ohm series R; 1 kHz drive",
        "charge" => "C = 1 uF; cubic = 20 uF/V^2; 100-ohm series R; 1 kHz drive",
        "jj" => "Ic = 1 uA; R = 1 kohm; C = 1 pF; 0.3 uA bias; 0.18 uA peak drive at 3 GHz",
        "kinetic" => "Lgeo = Lkin = 1 uH; Istar = 1 mA; 2-ohm series R; 100 kHz drive")
    metrics = Dict{String,NamedTuple}()
    curve(values, color; dashed=false) = (; values, color, dashed)
    for tag in ("diode", "charge", "jj", "kinetic")
        entry = results[tag]
        spec, td, hb = entry.spec, entry.td, entry.hb
        final = (length(td.time) - 160):length(td.time)
        time = td.time[final]
        cycle = (time .- first(time)) .* spec.f0
        periodic = hb_waveform(hb, time)
        voltage_td = node_voltage(td, "a")[final]
        voltage_row = findfirst(==("v:a"), entry.circuit.unknown_names)
        voltage_hb = periodic[voltage_row, :]
        waveform_error = maximum(abs, voltage_td - voltage_hb)
        waveform_relative = waveform_error / maximum(abs, voltage_hb)
        @assert waveform_relative < 1e-3 "TD/HB agreement failed for $tag"

        frequencies = collect(range(spec.f0 / 5, 2spec.f0; length=101))
        ac = solve_ac(entry.circuit, Frequency(frequencies);
            operating_point=entry.op, sources=Dict(spec.source => 1.0))
        transfer = node_voltage(ac, "a")
        reference = nonlinear_ac_reference(entry, frequencies)
        ac_error = maximum(abs, transfer - reference) / maximum(abs, reference)
        @assert ac_error < 1e-9 "biased AC analytical comparison failed for $tag"

        coefficients = node_voltage(hb, "a")[2:end]
        sample_time, sample_voltage = time[1:end-1], voltage_td[1:end-1]
        td_coefficients = [sum(sample_voltage .* exp.(-2pi * im * k * spec.f0 .* sample_time)) /
            length(sample_time) for k in 1:spec.harmonics]
        fundamental = abs(first(coefficients))
        spectral_error = maximum(abs, td_coefficients - coefficients) / fundamental
        @assert spectral_error < 1e-3 "settled TD/HB coefficients disagree for $tag"
        db_floor = -120.0
        display_db(values) = 20log10.(max.(abs.(values) ./ fundamental, 10^(db_floor / 20)))
        spectrum_hb, spectrum_td = display_db(coefficients), display_db(td_coefficients)
        metrics[tag] = (; waveform_error, waveform_relative, ac_error, spectral_error,
            residual=hb.residual_norm, energy_error=maximum(abs, td.energy_balance))

        scale, unit = nonlinear_plot_units(vcat(voltage_td, voltage_hb), :voltage)
        if tag == "jj"
            right_td = model_state(td, "xmodel.phase")[final]
            phase_row = findfirst(==("xmodel.phase"), entry.circuit.unknown_names)
            right_hb = periodic[phase_row, :]
            right_title, right_label = "Librating physical phase", "Phase (radians)"
            @assert maximum(abs, right_td - right_hb) < 3e-5
            @assert maximum(abs, right_hb) < pi
        else
            right_td = branch_current(td, "xmodel")[final]
            current_row = findfirst(==("i:xmodel"), entry.circuit.unknown_names)
            right_hb = periodic[current_row, :]
            current_scale, current_unit = nonlinear_plot_units(vcat(right_td, right_hb), :current)
            right_td, right_hb = right_td .* current_scale, right_hb .* current_scale
            right_title, right_label = "Oriented device branch current", "Current ($current_unit)"
        end
        svg_path = joinpath(directory, "nonlinear_$(tag).svg")
        open(svg_path, "w") do io
            println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="850" viewBox="0 0 1200 850" role="img" aria-labelledby="title desc">
            <title id="title">$(titles[tag]): shared TD, biased AC and nonlinear HB</title>
            <desc id="desc">Independent TD and periodic HB on the last settled cycle, nonlinear harmonics, and biased AC checked against an analytical differential law.</desc>
            <style>text{font-family:system-ui,Arial,sans-serif;fill:#0f172a}.panel{font-size:19px;font-weight:650}.tick{font-size:12px;fill:#475569}.axis{font-size:14px}.grid{stroke:#e2e8f0;stroke-width:1}.small{font-size:14px;fill:#475569}</style>
            <rect width="1200" height="850" fill="#f8fafc"/>
            <text x="85" y="38" font-size="26" font-weight="700">$(titles[tag])</text>
            <text class="small" x="85" y="66">$(summaries[tag])</text>
            <text class="small" x="85" y="92">Blue: TD / biased AC. Orange dashed: HB / analytical small-signal reference.</text>""")
            catalog_plot_panel(io, "voltage", cycle,
                [curve(voltage_td .* scale, "#167ac6"), curve(voltage_hb .* scale, "#d97706"; dashed=true)];
                left=85, top=150, xlimits=(0.0, 1.0),
                ylimits=nonlinear_plot_limits(voltage_td .* scale, voltage_hb .* scale),
                title="Settled TD versus periodic HB", xlabel="Time within final cycle (periods)",
                ylabel="Voltage ($unit)", ylabel_offset=75)
            catalog_plot_panel(io, "coordinate", cycle,
                [curve(right_td, "#167ac6"), curve(right_hb, "#d97706"; dashed=true)];
                left=680, top=150, xlimits=(0.0, 1.0), ylimits=nonlinear_plot_limits(right_td, right_hb),
                title=right_title, xlabel="Time within final cycle (periods)", ylabel=right_label,
                ylabel_offset=75)
            frequency_unit = tag == "jj" ? "GHz" : "kHz"
            frequency_scale = tag == "jj" ? 1e-9 : 1e-3
            catalog_plot_panel(io, "ac", frequencies .* frequency_scale,
                [curve(abs.(transfer), "#167ac6"), curve(abs.(reference), "#d97706"; dashed=true)];
                left=85, top=540, xlimits=(first(frequencies) * frequency_scale, last(frequencies) * frequency_scale),
                ylimits=nonlinear_plot_limits(abs.(transfer), abs.(reference)),
                title="Stationary AC at the explicit DC bias", xlabel="Frequency ($frequency_unit)",
                ylabel=tag == "jj" ? "Transimpedance (ohms)" : "Voltage transfer (V/V)",
                ylabel_offset=75)
            catalog_plot_panel(io, "harmonics", collect(1:spec.harmonics),
                [curve(spectrum_td, "#167ac6"), curve(spectrum_hb, "#d97706"; dashed=true)];
                left=680, top=540, xlimits=(1.0, Float64(spec.harmonics)), ylimits=(db_floor, 5.0),
                title="Voltage harmonics: TD Fourier versus HB", xlabel="Harmonic order",
                ylabel="Relative to fundamental (dBc)",
                xticks=unique(round.(Int, range(1, spec.harmonics; length=6))), ylabel_offset=75)
            println(io, """<text class="small" x="85" y="828">DC omitted from harmonics; display floor = -120 dBc. AC is small-signal, not a large-drive prediction.</text></svg>""")
        end
        @printf("%s review: TD/HB %.3e V; biased AC relative error %.3e; Fourier relative error %.3e\n",
            tag, waveform_error, ac_error, spectral_error)
    end

    html_path = joinpath(directory, "nonlinear_model_review.html")
    open(html_path, "w") do io
        println(io, """<!doctype html><html lang="en"><head><meta charset="utf-8">
        <meta name="viewport" content="width=device-width,initial-scale=1">
        <title>Nonlinear model catalog review</title>
        <style>body{margin:0;background:#e2e8f0;font:16px system-ui,sans-serif;color:#0f172a}main{max-width:1200px;margin:24px auto;padding:24px;background:white;border-radius:12px}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;margin:20px 0}th,td{padding:10px;text-align:left;border-bottom:1px solid #cbd5e1}.notice{padding:16px;background:#fff7ed;border-left:4px solid #d97706}nav a{display:inline-block;margin:8px}a{color:#075985}</style>
        </head><body><main><h1>Shared nonlinear models: TD, biased AC and HB</h1>
        <p>Four catalog primitives use the same charge/flux and static residual equations.
        TD is independently integrated; HB is a periodic steady-state solve; AC is linearized about an explicit DC operating point.</p>
        <div class="notice">These are illustrative model fixtures, not calibrated devices, a JPA or a KTWPA.
        Josephson HB is restricted to zero-well libration. Pumped sideband gain, running-phase HB and automatic noise are not implemented.</div>
        <nav><a href="#diode">Diode</a><a href="#charge">Nonlinear capacitor</a><a href="#jj">Josephson junction</a><a href="#kinetic">Kinetic inductor</a></nav>
        <table><thead><tr><th>Model</th><th>TD/HB voltage error</th><th>Biased AC analytical relative error</th><th>HB scaled residual</th></tr></thead><tbody>""")
        for tag in ("diode", "charge", "jj", "kinetic")
            m = metrics[tag]
            @printf(io, "<tr><td>%s</td><td>%.3e V</td><td>%.3e</td><td>%.3e</td></tr>\n",
                titles[tag], m.waveform_error, m.ac_error, m.residual)
        end
        println(io, """</tbody></table><p>The final period is shown after 10-100 simulated cycles, depending on the model.
        TD maximum step is one period / 1280; output spacing is one period / 160.
        Fourier panels omit DC and use an explicit -120 dBc display floor, not a solver cutoff.
        The AC panels use a unit source and are checked against independent differential-admittance/inductance formulas.</p>""")
        for tag in ("diode", "charge", "jj", "kinetic")
            println(io, """<section id="$tag"><h2>$(titles[tag])</h2>
            <img src="nonlinear_$(tag).svg" alt="$(titles[tag]): settled voltage, physical current or phase, biased AC and nonlinear harmonic spectrum">
            <p><a href="nonlinear_$(tag).svg">Standalone vector plot</a></p></section>""")
        end
        println(io, """<p><a href="https://circuitdynamics.github.io/CircuitDynamics.jl/dev/catalog/#Nonlinear-primitives">Nonlinear model guide</a> &middot;
        <a href="../../models/catalog.toml">Catalog metadata</a> &middot;
        <a href="../experiments/nonlinear_integration.jl">Reproducible simulation example</a></p></main></body></html>""")
    end
    println("Saved: ", html_path)
    return (; results, metrics, html_path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    nonlinear_model_plots()
end
