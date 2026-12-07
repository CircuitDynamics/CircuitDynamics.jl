module ReducedTransmissionLineExample

using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__,"..","circuits","reduced_transmission_line.jl"))
const Circuit = ReducedTransmissionLineCircuit
const Telegraph = Circuit.Telegraph
const Plot = Telegraph.Plot

function median_value(values)
    ordered = sort(values)
    count = length(ordered)
    return isodd(count) ? ordered[(count+1)÷2] : (ordered[count÷2]+ordered[count÷2+1])/2
end

function measure_run(action; repeats=3)
    repeats isa Integer && !(repeats isa Bool) && repeats >= 1 ||
        throw(ArgumentError("benchmark repeats must be a positive integer"))
    action()
    elapsed,allocated = Float64[],Int[]
    result = nothing
    for _ in 1:repeats
        GC.gc()
        measured = @timed action()
        push!(elapsed,measured.time)
        push!(allocated,measured.bytes)
        result = measured.value
    end
    return (; result,seconds=median_value(elapsed),allocated_bytes=median_value(allocated))
end

function explicit_baseline(; sections=1000,dt=ldexp(1.0,-36),stop=70e-9,repeats=3)
    pulse = Telegraph.RaisedCosinePulse()
    line = Telegraph.LineParameters()
    dt = Telegraph.positive_real(dt,"benchmark time step")
    stop = Telegraph.positive_real(stop,"benchmark stop time")
    pulse.delay+pulse.width < stop || throw(ArgumentError("benchmark must contain the entire pulse"))
    sample_count = stop/dt
    isfinite(sample_count) && sample_count <= 100_000 ||
        throw(ArgumentError("benchmark requested too many saved samples"))
    count = ceil(Int,sample_count)
    time = collect(0:count) .* dt
    Circuit.circuit(; sections,line)
    compilation = @timed Circuit.circuit(; sections,line)
    fixture = compilation.value
    corners = [pulse.delay,pulse.delay+pulse.width]
    full = measure_run(() -> Circuit.solve_reference(fixture.reference,time,pulse;
        breakpoints=corners); repeats)
    continuum = [Telegraph.telegraph_state(line,pulse,position,t).voltage
        for position in (0,line.length/2,line.length),t in time]
    return (; sections,line,pulse,time,corners,fixture,continuum,full,
        full_compile_seconds=compilation.time,full_compile_allocated_bytes=compilation.bytes)
end

"""Measure a supplied generic reduced compiler and solver against the banded
full-order reference. Candidate solver returns three probe-voltage rows."""
function compare_reduction(baseline,compile_candidate,solve_candidate; label,repeats=3,
                           state_count,rtol=0.005,atol=1e-6,method="User-supplied candidate")
    method isa AbstractString && !isempty(strip(method)) ||
        throw(ArgumentError("comparison method must be a nonempty name"))
    rtol isa Real && isfinite(rtol) && rtol >= 0 ||
        throw(ArgumentError("comparison rtol must be finite and nonnegative"))
    atol isa Real && isfinite(atol) && atol >= 0 ||
        throw(ArgumentError("comparison atol must be finite and nonnegative"))
    rtol+atol > 0 || throw(ArgumentError("comparison needs a positive error tolerance"))
    compile_candidate()
    compilation = @timed compile_candidate()
    model = compilation.value
    reduced = measure_run(() -> solve_candidate(model); repeats)
    voltage = reduced.result
    voltage isa Matrix{Float64} && size(voltage) == size(baseline.full.result.voltage) ||
        throw(DimensionMismatch("reduced solver must return three probe rows at all baseline times"))
    all(isfinite,voltage) || error("reduced solver produced nonfinite probe samples")
    reference = baseline.full.result.voltage
    peak = maximum(abs,reference)
    peak > 0 || throw(ArgumentError("reference response must be nonzero"))
    errors = vec(maximum(abs.(voltage-reference); dims=2))
    tolerance = atol+rtol*peak
    maximum(errors) <= tolerance ||
        error("reduced TD failed measured pulse tolerance: $(maximum(errors)) V exceeds $tolerance V")
    states = state_count(model)
    states isa Integer && 0 < states <= baseline.full.result.state_count ||
        throw(ArgumentError("candidate state count must be positive and no larger than the original"))
    return (; label,method=String(method),model,voltage,states,errors,relative_error=maximum(errors)/peak,
        pde_error=maximum(abs,voltage-baseline.continuum)/maximum(abs,baseline.continuum),
        seconds=reduced.seconds,allocated_bytes=reduced.allocated_bytes,
        compile_seconds=compilation.time,compile_allocated_bytes=compilation.bytes,
        speedup=baseline.full.seconds/reduced.seconds,rtol,atol)
end

function comparison_plot(data)
    base = data.baseline
    candidate = last(data.candidates)
    time = base.time .* 1e9
    series,panel = Plot.series,Plot.panel
    function overlay(row)
        return [series(time,base.continuum[row,:],"Exact telegraph PDE","#15803d"),
            series(time,base.full.result.voltage[row,:],"Full $(base.sections)-cell TD","#2563eb"; dashed=true),
            series(time,candidate.voltage[row,:],"$(candidate.method): $(candidate.states) states","#d97706"; style=:markers)]
    end
    errors = [(candidate.voltage-base.full.result.voltage)[k,:] .* 1e3 for k in 1:3]
    error_limit = max(0.01,1.15maximum(maximum(abs,error) for error in errors))
    states = Float64[c.states for c in data.candidates]
    limits = length(states) == 1 ? (0.8first(states),1.2last(states)) :
        (0.8minimum(states),1.2maximum(states))
    panels = [
        panel(1,"Load pulse: full, reduced and continuum","Orange markers: $(candidate.method); full reference retains all LC states",
            overlay(3);position=(90,165,450,225),xlabel="Time (ns)",ylabel="Load voltage (V)",
            xlim=(0,last(time)),ylim=(-0.15,0.95)),
        panel(2,"Midpoint voltage is a requested probe","A probe output does not require reconstructing every internal state",
            overlay(2);position=(695,165,450,225),xlabel="Time (ns)",ylabel="Midpoint voltage (V)",
            xlim=(0,last(time)),ylim=(-0.15,0.95)),
        panel(3,"Check the requested waveform tolerance","$(candidate.method) minus full at input, midpoint and load",
            [series(time,errors[k],name,color) for (k,name,color) in
                ((1,"Input","#7c3aed"),(2,"Midpoint","#2563eb"),(3,"Load","#d97706"))];
            position=(90,645,450,225),xlabel="Time (ns)",ylabel="Reduction difference (mV)",
            xlim=(0,last(time)),ylim=(-error_limit,error_limit)),
        panel(4,"Measured per-run acceleration","Median of warmed runs; excludes compilation, plotting and reference PDE",
            [series(states,[c.speedup for c in data.candidates],"$(candidate.method) speedup","#2563eb";style=:markers)];
            position=(695,645,450,225),xlabel="$(candidate.method) dynamic states",ylabel="Speedup vs banded full TD",
            xlim=limits,ylim=(0,1.2maximum(c.speedup for c in data.candidates)))
    ]
    return Plot.document("$(candidate.method) TD: $(base.sections)-cell transmission-line benchmark",
        "Same circuit, source, sample times and probes; speed is compared against an O(N) banded full reference",
        panels,@sprintf("Full states %d; selected reduced states %d; measured pulse error %.4f%%; median per-run speedup %.2fx.",
            base.full.result.state_count,candidate.states,100candidate.relative_error,candidate.speedup);height=1030)
end

function write_dashboard(data,output)
    mkpath(output)
    write(joinpath(output,"reduced_transmission_line.svg"),comparison_plot(data))
    rows = join(["<tr><td>$(Plot.escape_xml(c.method))</td><td>$(Plot.escape_xml(c.label))</td><td>$(c.states)</td>" *
        @sprintf("<td>%.4f%%</td><td>%.3f ms</td><td>%.2fx</td><td>%.3f s</td><td>%.3f MiB</td></tr>",
            100c.relative_error,c.seconds*1e3,c.speedup,c.compile_seconds,c.allocated_bytes/2.0^20)
        for c in data.candidates],"\n")
    full = data.baseline.full
    method = Plot.escape_xml(last(data.candidates).method)
    html = """<!doctype html><html lang="en"><meta charset="utf-8">
    <title>$(data.baseline.sections)-cell $method TD benchmark</title>
    <style>body{font:16px system-ui;max-width:1250px;margin:30px auto;padding:0 20px;color:#0f172a}
    img{width:100%;height:auto}p{line-height:1.6}table{border-collapse:collapse}
    td,th{padding:10px;border:1px solid #cbd5e1;text-align:right}</style>
    <h1>$method versus full TD: $(data.baseline.sections)-cell line</h1>
    <img src="reduced_transmission_line.svg" alt="Full ladder TD, $method TD and exact telegraph PDE">
    <table><tr><th>Method</th><th>Candidate</th><th>States</th><th>Pulse error</th><th>Run time</th>
    <th>Speedup</th><th>Compile time</th><th>Run allocations</th></tr>$rows</table>
    <p>Full reference: $(full.result.state_count) independent energy coordinates,
    $(@sprintf("%.3f",full.seconds*1e3)) ms per warmed run and
    $(@sprintf("%.3f",full.allocated_bytes/2.0^20)) MiB allocated per run.
    Source, resistors, LC values and pulse are identical. The reference parses
    the same netlist and steps every LC state using a banded trapezoidal solve;
    it is not another reduced model and does not use dense cubic-time factorizations.</p>
    <p>Run times are medians after a warm-up, with garbage collection before each measured run.
    Compilation is timed separately after warm-up and is not included in speedup.
    Allocation counts are traffic during a run, not peak resident memory or retained model size.
    Every solver returns only the three requested probe voltages; the full reference
    still holds $(full.result.state_count) dynamic values during integration.</p>
    <p>For each candidate, measured pulse error is the worst absolute difference
    across the three probes and all saved times, divided by one shared full-response peak.
    Acceptance uses absolute tolerance plus relative tolerance times that peak.
    This checks this finite source, initial condition and observation window—not all possible
    nonlinear trajectories or frequencies. The exact PDE is an independent continuum control;
    reduction accuracy is measured against the finite $(data.baseline.sections)-cell circuit.</p>
    $(all(c->c.method=="Krylov",data.candidates) ? "<p><strong>Reduction method: sparse real rational Krylov projection.</strong> The compiler builds a reduced basis from shifted linear-system solves and uses passive congruence projection, checked over the selected frequency band. This is not snapshot POD or nonlinear POD + ECSW. Orange markers show Krylov TD; the dashed blue curve is full-order TD; green is the exact continuum telegraph reference.</p>" : "")
    </html>"""
    write(joinpath(output,"reduced_transmission_line.html"),html)
    return joinpath(output,"reduced_transmission_line.html")
end

function run_benchmark(;sections=1000,repeats=3,bandwidth=500e6,
                       transfer_tolerances=(0.001,1e-5),rtol=0.005,atol=1e-6)
    baseline = explicit_baseline(;sections,repeats)
    probes = [("voltage","n0","0"),("voltage","n$(sections÷2)","0"),
        ("voltage","n$sections","0")]
    candidates = [compare_reduction(baseline,
        ()->compile_reduced_td(baseline.fixture.netlist;probes,
            options=ReductionOptions(;rtol=tolerance,atol=1e-6,bandwidth,max_order=64)),
        model->solve_transient(model,baseline.time;
            waveforms=Dict("vdrive"=>baseline.pulse),breakpoints=baseline.corners,
            initial=:zero,maxstep=ldexp(1.0,-36),save_state=false).outputs;
        label="Transfer rtol $tolerance",method="Krylov",state_count=model->model.metadata.reduced_state_count,
        repeats,rtol,atol) for tolerance in transfer_tolerances]
    return (;baseline,candidates)
end

function main(;output=joinpath(@__DIR__,"..","plots"),kwargs...)
    BLAS.set_num_threads(1)
    data = run_benchmark(;kwargs...)
    path = write_dashboard(data,output)
    for c in data.candidates
        @printf("Krylov, %d cells: %d -> %d states, pulse error %.4f%%, warmed speedup %.2fx\n",
            data.baseline.sections,data.baseline.full.result.state_count,
            c.states,100c.relative_error,c.speedup)
    end
    println("Dashboard: ",path)
    return data
end

end

if abspath(PROGRAM_FILE)==@__FILE__
    ReducedTransmissionLineExample.main()
end
