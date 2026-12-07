module NonlinearSectionLineExample

using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "circuits", "nonlinear_section_line.jl"))
include(joinpath(@__DIR__, "netlist_resonator_plots.jl"))
const Circuit = NonlinearSectionLineCircuit
const Plot = NetlistResonatorPlots
const COLORS = ("#2563eb", "#7c3aed", "#d97706")
const LABELS = ("Full sparse", "POD", "POD + ECSW")

function median_value(values)
    ordered = sort(values)
    n = length(ordered)
    return isodd(n) ? ordered[(n + 1) ÷ 2] : (ordered[n ÷ 2] + ordered[n ÷ 2 + 1]) / 2
end

function measure_run(action; repeats=3)
    repeats isa Integer && !(repeats isa Bool) && repeats >= 1 ||
        throw(ArgumentError("repeats must be a positive integer"))
    action()
    seconds, allocated = Float64[], Int[]
    result = nothing
    for _ in 1:repeats
        GC.gc()
        measured = @timed action()
        push!(seconds, measured.time)
        push!(allocated, measured.bytes)
        result = measured.value
    end
    return (; result, seconds=median_value(seconds), allocated_bytes=median_value(allocated))
end

"""Train one short section, then benchmark six explicitly reused sections.
Every compared solve has identical output times, sources, loads and integration
settings. Training never uses the assembled longer line or the held-out drive."""
function run_comparison(; cells=48, copies=6, repeats=3, frequency=0.20e9,
                        dt=ldexp(1.0, -36), maxstep=dt / 2,
                        training_amplitude=0.045, heldout_amplitude=0.03,
                        options=SectionReductionOptions(pod_rtol=1e-5,
                            sampling_rtol=1e-3, max_order=12, max_samples=24),
                        rtol=0.005, atol=1e-6, enforce=true, check_timestep=true,
                        check_incremental=true)
    copies isa Integer && !(copies isa Bool) && copies >= 2 ||
        throw(ArgumentError("use at least two explicit section copies"))
    all(x -> x isa Real && isfinite(x) && x > 0, (frequency, dt, maxstep)) ||
        throw(ArgumentError("frequency and time steps must be finite and positive"))
    previous_threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        Circuit.circuit(; cells)
        compilation = @timed Circuit.circuit(; cells)
        fixture = compilation.value
        training_drives = Circuit.training_excitations(; frequency, amplitude=training_amplitude)
        training_time = collect(0:ceil(Int, (8 / frequency) / dt)) .* dt
        training_integration = @timed [solve_transient(fixture.section, training_time;
            waveforms=drive.waveforms, resistances=drive.resistances,
            maxstep, save_state=true, atol=1e-12, rtol=1e-10) for drive in training_drives]
        training_results = training_integration.value
        pod_training = @timed train_reduced_section(fixture.section, training_results;
            options, hyperreduce=false)
        ecsw_training = @timed train_reduced_section(fixture.section, training_results;
            options, hyperreduce=true)
        pod, ecsw = pod_training.value, ecsw_training.value
        heldout = Circuit.heldout_excitation(; frequency, amplitude=heldout_amplitude)
        time = collect(0:ceil(Int, (14 / frequency) / dt)) .* dt
        assemblies = [
            @timed(assemble_section_chain(fill(fixture.section, copies))),
            @timed(assemble_section_chain(fill(pod, copies))),
            @timed(assemble_section_chain(fill(ecsw, copies)))]
        measurements = [measure_run(() -> solve_transient(assembly.value, time;
            waveforms=heldout.waveforms, resistances=heldout.resistances,
            maxstep, save_state=false, atol=1e-12, rtol=1e-10); repeats)
            for assembly in assemblies]
        reference = first(measurements).result
        reports = [validate_section_reduction(reference, candidate.result;
            rtol, atol, throw_on_failure=enforce) for candidate in measurements[2:end]]
        incremental_integration = check_incremental ? @timed([
            solve_transient(assembly.value, time; waveforms=heldout.pump_waveforms,
                resistances=heldout.resistances, maxstep, save_state=false,
                atol=1e-12, rtol=1e-10) for assembly in assemblies]) : nothing
        pump_controls = incremental_integration === nothing ? nothing : incremental_integration.value
        incremental_reports = pump_controls === nothing ? nothing : [
            validate_section_reduction(reference, measurements[k].result;
                reference_baseline=pump_controls[1], candidate_baseline=pump_controls[k],
                rtol, atol, throw_on_failure=false) for k in 2:3]
        coordinate_counts = [copies * cells + 1,
            copies * (pod.metadata.reduced_coordinates - 1) + 1,
            copies * (ecsw.metadata.reduced_coordinates - 1) + 1]
        branch_counts = [copies * cells,
            copies * pod.metadata.sampled_nonlinear_branches,
            copies * ecsw.metadata.sampled_nonlinear_branches]
        fine = check_timestep ? solve_transient(first(assemblies).value, time;
            waveforms=heldout.waveforms, resistances=heldout.resistances,
            maxstep=maxstep / 2, save_state=false, atol=1e-12, rtol=1e-10) : nothing
        timestep_report = fine === nothing ? nothing : validate_section_reduction(
            fine, reference; rtol, atol, throw_on_failure=false)
        return (; fixture, copies, time, training_time, training_drives, training_results,
            heldout, pod, ecsw, options, measurements, reports, coordinate_counts,
            branch_counts, compilation, training_integration, pod_training, ecsw_training,
            assemblies, timestep_report, incremental_integration, pump_controls, incremental_reports,
            rtol, atol, maxstep, repeats, training_amplitude, blas_threads=1)
    finally
        BLAS.set_num_threads(previous_threads)
    end
end

function limits(values...)
    low, high = extrema(vcat(values...))
    padding = high > low ? 0.12(high - low) : max(0.12abs(high), 1e-9)
    return (low - padding, high + padding)
end

function bar_panel(id, title, subtitle, values; position, ylabel, labels=LABELS)
    left, top, width, height = position
    upper = max(1e-12, 1.25maximum(values))
    background = Plot.panel(id, title, subtitle, [];
        position, xlabel="Model", ylabel, xlim=(0.5, 3.5), ylim=(0, upper), xticks=[])
    io = IOBuffer()
    print(io, background)
    for k in eachindex(values)
        x = left + width * (k - 0.5) / 3
        barheight = height * values[k] / upper
        println(io, """<rect x="$(x-35)" y="$(top+height-barheight)" width="70" height="$barheight" fill="$(COLORS[k])"/>
        <text class="tick" text-anchor="middle" x="$x" y="$(top+height-barheight-8)">$(Plot.tick_label(values[k]))</text>
        <text class="legend" text-anchor="middle" x="$x" y="$(top+height+25)">$(Plot.escape_xml(labels[k]))</text>""")
    end
    return String(take!(io))
end

function comparison_plot(data)
    time = data.time .* 1e9
    results = [entry.result for entry in data.measurements]
    reference = first(results).outputs
    middle = data.copies ÷ 2 + 1
    overlay(row) = [Plot.series(time, result.outputs[row, :] .* 1e3, LABELS[k], COLORS[k];
        dashed=k == 2, style=k == 3 ? :markers : :line) for (k, result) in enumerate(results)]
    errors = [(result.outputs - reference) .* 1e6 for result in results[2:end]]
    error_limit = max(1e-3, 1.15maximum(maximum(abs, e) for e in errors))
    energy_curves = [Plot.series(time, result.energy_balance ./
        max(maximum(abs, result.stored_energy), eps(Float64)), LABELS[k], COLORS[k])
        for (k, result) in enumerate(results)]
    panels = [
        Plot.panel(1, "Held-out load waveform", "Pump + gated signal, mismatched termination and reflections", overlay(data.copies + 1);
            position=(90, 165, 450, 200), xlabel="Time (ns)", ylabel="Voltage (mV)",
            xlim=(0, last(time)), ylim=limits([r.outputs[end, :] .* 1e3 for r in results]...)),
        Plot.panel(2, "Retained middle junction", "Only a short section was trained; all shared ports remain outputs", overlay(middle);
            position=(690, 165, 450, 200), xlabel="Time (ns)", ylabel="Voltage (mV)",
            xlim=(0, last(time)), ylim=limits([r.outputs[middle, :] .* 1e3 for r in results]...)),
        Plot.panel(3, "Signed candidate minus full error", "No offset removal or fitted phase alignment",
            [Plot.series(time, errors[k][row, :], label, color; dashed=row == middle)
                for (k, prefix, color) in ((1, "POD", COLORS[2]), (2, "ECSW", COLORS[3]))
                for (row, label) in ((data.copies + 1, "$prefix load"), (middle, "$prefix mid"))];
            position=(90, 590, 450, 200), xlabel="Time (ns)", ylabel="Voltage error (uV)",
            xlim=(0, last(time)), ylim=(-error_limit, error_limit)),
        bar_panel(4, "Actual warmed solve time", "Median, BLAS=1; full uses the same sparse section solver",
            [m.seconds * 1e3 for m in data.measurements];
            position=(690, 590, 450, 200), ylabel="Runtime (ms)"),
        bar_panel(5, "Actual nonlinear evaluation work", "Counts include every nonlinear solver evaluation",
            [Float64(m.result.nonlinear_evaluations) / 1e6 for m in data.measurements];
            position=(90, 1015, 450, 200), ylabel="Branch evaluations (millions)"),
        Plot.panel(6, "Driven/damped energy-balance residual", "Each model's own energy; timestep error is not a reduction guarantee", energy_curves;
            position=(690, 1015, 450, 200), xlabel="Time (ns)", ylabel="Residual / peak stored energy",
            xlim=(0, last(time)), ylim=limits([curve.y for curve in energy_curves]...))]
    error = maximum(report.relative_error for report in data.reports)
    sampled = data.ecsw.metadata.sampled_nonlinear_branches
    footer = @sprintf("%d cells = %d reused sections; coordinates %s; section sampling %d/%d; held-out max error %.4f%%.",
        data.copies * data.fixture.cells, data.copies, join(data.coordinate_counts, "/"),
        sampled, data.fixture.cells, 100error)
    return Plot.document("Reusable nonlinear LC sections: POD + ECSW",
        "Kinetic-inductance traveling-wave-line demonstration; not a certified amplifier or engineered gain/dispersion design",
        panels, footer; height=1390)
end

function write_dashboard(data, directory)
    mkpath(directory)
    svg_path = joinpath(directory, "nonlinear_section_line.svg")
    html_path = joinpath(directory, "nonlinear_section_line.html")
    svg = comparison_plot(data)
    write(svg_path, svg)
    rows = String[]
    for k in eachindex(data.measurements)
        measured = data.measurements[k]
        report = k == 1 ? nothing : data.reports[k - 1]
        error = report === nothing ? "reference" : @sprintf("%.4f%%", 100report.relative_error)
        passed = report === nothing ? "—" : string(report.passed)
        push!(rows, @sprintf("<tr><td>%s</td><td>%d</td><td>%d</td><td>%d</td><td>%d</td><td>%.3f</td><td>%.3f</td><td>%.2fx</td><td>%s</td><td>%s</td></tr>",
            LABELS[k], data.coordinate_counts[k], 2data.coordinate_counts[k],
            data.branch_counts[k], measured.result.nonlinear_evaluations,
            measured.seconds * 1e3, measured.allocated_bytes / 2.0^20,
            first(data.measurements).seconds / measured.seconds, error, passed))
    end
    stage_rows = join([@sprintf("<tr><td>%s</td><td>%.6f</td><td>%.3f</td></tr>",
        label, timing.time, timing.bytes / 2.0^20) for (label, timing) in
        (("Warm section compilation", data.compilation),
         ("Short-section training integrations", data.training_integration),
         ("POD training", data.pod_training), ("POD + ECSW training", data.ecsw_training),
         ("Full chain assembly", data.assemblies[1]), ("POD chain assembly", data.assemblies[2]),
         ("ECSW chain assembly", data.assemblies[3]))], "\n")
    md = data.ecsw.metadata
    convergence = data.timestep_report === nothing ? "Not checked in this run." :
        @sprintf("Halving the full-model maximum step gives %.4f%% peak-normalized output difference (tolerance check: %s).",
            100data.timestep_report.relative_error, string(data.timestep_report.passed))
    incremental = data.incremental_reports === nothing ?
        "<p>Pump-only controls were disabled; weak incremental response accuracy is not checked.</p>" :
        "<p>Matching real pump-only controls are subtracted from the full and reduced pump-plus-signal solves.</p>" *
        "<table><caption>Incremental voltage; acceptance uses each junction's own incremental peak</caption>" *
        "<tr><th>Model</th><th>Max error (uV)</th><th>Peak-normalized max error</th><th>Passed per-junction tolerance</th></tr>" *
        join([@sprintf("<tr><td>%s</td><td>%.4f</td><td>%.5f%%</td><td>%s</td></tr>",
            label, report.max_error * 1e6, report.relative_error * 100, string(report.passed))
            for (label, report) in zip(LABELS[2:end], data.incremental_reports)], "\n") *
        "</table><p>Control solves are separate validation work and excluded from benchmark timings and evaluation counts.</p>"
    write(html_path, """<!doctype html><html lang="en"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>Reusable nonlinear LC section reduction</title><style>
    body{font:16px system-ui,sans-serif;max-width:1240px;margin:32px auto;padding:0 20px;color:#0f172a}
    p{line-height:1.6}svg{display:block;width:100%;height:auto}table{border-collapse:collapse}
    td,th{padding:10px;border:1px solid #cbd5e1;text-align:right}.table{overflow-x:auto}code{background:#f1f5f9}
    </style></head><body><h1>Train a short section. Reuse it in a longer nonlinear line.</h1>
    <p>$(data.fixture.cells)-cell symmetric-pi section; $(data.copies) explicit copies;
    L = $(data.fixture.inductance) H, C = $(data.fixture.capacitance) F,
    $(100data.fixture.kinetic_fraction)% kinetic fraction, I* = $(data.fixture.current_scale) A.
    Small-signal Z = $(data.fixture.characteristic_impedance) ohm and discrete cutoff =
    $(@sprintf("%.3f", data.fixture.cutoff_frequency / 1e9)) GHz.
    Boundary half-capacitances add when sections are joined.</p>
    <p>Training: separate left/right pump-plus-pulse drives at $(data.training_amplitude) V with reversed 35/90-ohm loads.
    The $(data.heldout.amplitude) V, $(data.heldout.frequency / 1e9) GHz held-out pump plus
    $(data.heldout.signal_frequency / 1e9) GHz gated signal is absent from training.
    The longer line is never a training model. Every compared junction and sample time is identical.</p>
    $svg
    <div class="table"><table><caption>Median of $(data.repeats) warmed solves, BLAS = 1</caption>
    <tr><th>Model</th><th>Flux coordinates</th><th>Flux + momentum entries</th><th>Branches / evaluation</th>
    <th>Total branch evaluations</th><th>Time (ms)</th><th>Allocated (MiB)</th><th>Full / model time</th>
    <th>Peak-normalized max error</th><th>Passed</th></tr>$(join(rows, "\n"))</table></div>
    <p>Allocation is cumulative allocation traffic, <strong>not peak memory</strong>.
    Coordinate counts include the uniform-flux gauge; they are not minimal independent storage-state counts.
    Solves save junction outputs and energy diagnostics, not full internal state histories.
    Warmed timings exclude training, compilation, assembly and plots. No speedup is assumed.</p>
    <table><caption>Separate construction/training measurements (single runs; training may include JIT)</caption>
    <tr><th>Stage</th><th>Time (s)</th><th>Allocated (MiB)</th></tr>$stage_rows</table>
    <p>Section metadata: internal order $(md.internal_order); POD error $(md.pod_error);
    sampling error $(md.sampling_error); stiffness error $(md.stiffness_error).
    These are training diagnostics, not held-out trajectory certificates.
    Output validation uses each reference junction's own peak:
    |error| &lt;= $(data.atol) V + $(data.rtol) × peak. $convergence</p>
    <p><strong>The pump can dominate this peak-voltage tolerance.</strong> Agreement of the total
    waveform does not establish weak signal/idler accuracy or amplifier gain. The separate
    incremental control check below exposes small-response errors at the incremental scale.
    Resolved signal/idler Fourier comparisons and gain/dispersion design are still needed
    before making amplifier claims. This benchmark validates kinetic-line waveform acceleration only.</p>
    $incremental
    <p>ECSW learns nonnegative weights for the <em>full convex kinetic branch Hamiltonian</em>.
    Its force and Hessian come from that same sampled energy, unlike ordinary DEIM.
    Exact retained ports, capacitance, resistance and linear-inductor contributions do not make the
    nonlinear internal approximation globally exact. Implicit-midpoint energy residuals are
    timestep-dependent; this is not a blanket symplectic or zero-drift claim.</p>
    <p>This passive kinetic nonlinear line is KTWPA-style, not certified amplifier gain:
    dispersion, phase matching, bias and gain have not been designed or established.
    No Josephson/active devices or nonzero trapped-loop-flux sectors are included.
    This HTML embeds the SVG and works entirely offline.</p></body></html>""")
    return (; svg_path, html_path)
end

function main(directory=normpath(joinpath(@__DIR__, "..", "plots")); kwargs...)
    data = run_comparison(; kwargs...)
    paths = write_dashboard(data, directory)
    for (k, measured) in enumerate(data.measurements)
        @printf("%-12s %4d coordinates %4d sampled branches %9.3f ms %9.3f MiB %d evaluations\n",
            LABELS[k], data.coordinate_counts[k], data.branch_counts[k],
            measured.seconds * 1e3, measured.allocated_bytes / 2.0^20,
            measured.result.nonlinear_evaluations)
    end
    for (label, report) in zip(LABELS[2:end], data.reports)
        @printf("%s held-out relative error %.5f%%; passed=%s\n", label,
            100report.relative_error, string(report.passed))
    end
    if data.incremental_reports !== nothing
        for (label, report) in zip(LABELS[2:end], data.incremental_reports)
            @printf("%s pump-only-subtracted relative error %.5f%%; passed=%s\n", label,
                100report.relative_error, string(report.passed))
        end
    end
    println("Offline plots: ", abspath(paths.html_path))
    return (; data, paths...)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("provide at most one output directory"))
    NonlinearSectionLineExample.main(isempty(ARGS) ?
        normpath(joinpath(@__DIR__, "..", "plots")) : only(ARGS))
end
