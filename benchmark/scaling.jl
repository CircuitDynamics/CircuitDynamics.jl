# Circuit-scaling benchmark.
#
#   OPENBLAS_NUM_THREADS=1 julia --project benchmark/scaling.jl [options]
#
# Options: --circuits=rc_ladder,rlc_line,...  --analyses=compile,dc,ac,linear_td,nonlinear_td,hb
#          --sizes=100,1000,10000,100000 (linear target unknowns)
#          --nonlinear-sizes=100,300,1000,3000  --budget=30 (s per single run)
#          --repetitions=3  --output=benchmark/results/scaling.csv  --quick (sizes 100,1000)
#          --td-report [--stages=200,2000,20000]  (wave-2 nonlinear TD table; -t N adds threaded rows)
#          --sweep-report  (threaded `sweep` speedup; run with julia -t N)
#
# Times the public APIs on parameterized circuits: compile, DC, AC (100 points),
# linear TD (1000 steps), nonlinear TD and HB, reporting the median of warm runs,
# allocated bytes and a least-squares scaling exponent d log(t) / d log(unknowns)
# per circuit and analysis. Larger sizes are skipped once a single run exceeds the
# budget. Pure measurement: only finiteness / sanity checks are made.

using CircuitDynamics
using LinearAlgebra
using Printf

LinearAlgebra.BLAS.set_num_threads(1)

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "scaling_circuits.jl"))
end
using .ScalingCircuits

const LINEAR_ANALYSES = (:compile, :dc, :ac, :linear_td)
const NONLINEAR_ANALYSES = (:compile, :dc, :ac, :nonlinear_td, :hb)
const ALL_ANALYSES = (:compile, :dc, :ac, :linear_td, :nonlinear_td, :hb)

"""Size argument giving approximately `unknowns` MNA unknowns for each generator."""
function size_argument(name, unknowns)
    name == "rc_mesh" && return max(2, round(Int, sqrt(unknowns)))
    name == "diode_mesh" && return max(2, round(Int, sqrt(unknowns / 2)))
    name in ("rlc_line", "resonator_chain") && return max(1, unknowns ÷ 2)
    name == "diode_bridge" && return max(1, unknowns ÷ 7)
    name in ("diode_ladder", "nonlinear_capacitor_ladder") && return max(1, unknowns ÷ 2)
    return max(1, unknowns)
end

finite_state(x) = all(isfinite, x) || error("benchmark produced nonfinite values")

# Compiled circuits are reused across analyses of the same circuit family and size.
const COMPILED = Dict{Tuple{String,Int},Any}()
compiled(sc::ScalingCircuit) = get!(() -> ScalingCircuits.compile_scaling(sc), COMPILED, (sc.name, sc.size))

"""Operation closures for one analysis; `nothing` when not applicable."""
function operation(analysis, sc::ScalingCircuit; nonlinear_steps=100, harmonics=5)
    nl = !isempty(sc.devices)
    frequency = Frequency(collect(range(sc.fstart, sc.fstop; length=100)))
    sources = Dict(sc.source => sc.offset)
    if analysis == :compile
        return () -> ScalingCircuits.compile_scaling(sc), c -> nothing
    elseif analysis == :dc
        c = compiled(sc)
        return nl ? (() -> solve_dc(c; sources), r -> finite_state(r.state)) :
            (() -> solve_dc(c), r -> finite_state(r.state))
    elseif analysis == :ac
        c = compiled(sc)
        if nl
            op = solve_dc(c; sources)
            return () -> solve_ac(c, frequency; operating_point=op), r -> finite_state(r.state)
        end
        return () -> solve_ac(c, frequency), r -> finite_state(r.state)
    elseif analysis == :linear_td
        c = compile_netlist(sc.netlist)
        times = range(0, sc.tstop; length=1001)
        return () -> solve_transient(c, times; waveforms=stimulus(sc)), r -> finite_state(r.state)
    elseif analysis == :nonlinear_td
        nl || return nothing
        c = compiled(sc)
        times = range(0, sc.tstop; length=nonlinear_steps + 1)
        return () -> solve_transient(c, times; waveforms=stimulus(sc)), r -> finite_state(r.state)
    elseif analysis == :hb
        nl || return nothing
        c = compiled(sc)
        op = solve_dc(c; sources)
        spectra = Dict(sc.source => vcat(ComplexF64(sc.offset), ComplexF64(sc.amplitude / 2), zeros(ComplexF64, harmonics - 1)))
        problem = NonlinearHBProblem(c, sc.frequency, harmonics; source_spectra=spectra)
        return () -> solve_hb(problem; operating_point=op), r -> finite_state(r.state)
    end
    throw(ArgumentError("unknown analysis $analysis"))
end

const DEVICE_ROWS = Dict{String,Int}()

"""Extra MNA rows a catalog device adds beyond its terminal nodes (from a one-device circuit)."""
function device_rows(id)
    get!(DEVICE_ROWS, id) do
        netlist = Netlist([NetlistElement("R1", :R, "a", "0"; value=1.0)])
        device = ScalingCircuits.ScalingDevice(id, "x1", "a", "0", Dict{String,Float64}())
        sc = ScalingCircuit("probe", 1, netlist, [device], "r1", 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, "a")
        length(ScalingCircuits.compile_scaling(sc).unknown_names) - 1
    end
end

"""MNA unknown count without compiling large nonlinear circuits."""
function unknown_count(sc)
    linear = size(compile_netlist(sc.netlist).K, 1)
    nodes = Set(vcat([e.positive for e in sc.netlist.elements], [e.negative for e in sc.netlist.elements]))
    extra = Set(node for d in sc.devices for node in (d.positive, d.negative) if node != "0" && !(node in nodes))
    return linear + length(extra) + sum(device_rows(d.id) for d in sc.devices; init=0)
end

median(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

"""Warm-up once, then time up to `repetitions` runs (one if a run exceeds `budget`/3)."""
function measure(run, check; repetitions, budget)
    first = @timed run()
    check(first.value)
    # Code is already compiled by the small warm-up instance, so a long first
    # run is a valid (single) sample.
    first.time > budget / 3 && return (; median=first.time, minimum=first.time,
        bytes=first.bytes, repetitions=1, cold=first.time)
    times, bytes = Float64[], Int[]
    for _ in 1:repetitions
        GC.gc(false)
        sample = @timed run()
        check(sample.value)
        push!(times, sample.time)
        push!(bytes, sample.bytes)
        sum(times) > budget / 3 && break
    end
    return (; median=median(times), minimum=minimum(times), bytes=minimum(bytes),
        repetitions=length(times), cold=first.time)
end

"""Least-squares slope of log(time) against log(unknowns)."""
function scaling_exponent(unknowns, seconds)
    length(unknowns) >= 2 || return NaN
    x, y = log.(Float64.(unknowns)), log.(seconds)
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
end

function parse_options(args)
    options = Dict{String,String}()
    for arg in args
        startswith(arg, "--") || throw(ArgumentError("unexpected argument $arg"))
        key, value = occursin('=', arg) ? split(arg[3:end], '='; limit=2) : (arg[3:end], "true")
        options[key] = value
    end
    return options
end

function run_scaling(; circuits=sort!(collect(keys(scaling_generators()))),
                     analyses=collect(ALL_ANALYSES), sizes=[100, 1000, 10_000, 100_000],
                     nonlinear_sizes=[100, 300, 1000, 3000],
                     budget=30.0, repetitions=3, output=joinpath(@__DIR__, "results", "scaling.csv"),
                     io=stdout)
    generators = scaling_generators()
    rows = NamedTuple[]
    compiled_up_to = Dict{String,Int}()
    # Rows are also appended to `<output>.partial` as they are measured.
    mkpath(dirname(output))
    partial = output * ".partial"
    write(partial, "circuit,analysis,size,unknowns,median_s,min_s,bytes,repetitions,threads,exponent\n")
    for name in circuits, analysis in analyses
        any(key -> first(key) != name, keys(COMPILED)) && empty!(COMPILED)
        generator = generators[name]
        nl = !isempty(generator(2).devices)
        analysis in (nl ? NONLINEAR_ANALYSES : LINEAR_ANALYSES) || continue
        family_sizes = nl ? nonlinear_sizes : sizes
        # Compile and warm up on a small instance so the first measurement is warm.
        small = try
            operation(analysis, generator(size_argument(name, 20)))
        catch error
            @printf(io, "%-28s %-13s warm-up failed: %s\n", name, analysis, first(sprint(showerror, error), 200))
            continue
        end
        small === nothing && continue
        try
            small[2](small[1]())
        catch error
            @printf(io, "%-28s %-13s warm-up failed: %s\n", name, analysis, first(sprint(showerror, error), 200))
            continue
        end
        previous = Tuple{Int,Float64}[]
        for target in family_sizes
            sc = generator(size_argument(name, target))
            n = unknown_count(sc)
            if analysis != :compile && n > get(compiled_up_to, name, typemax(Int))
                @printf(io, "%-28s %-13s %8d  skipped (compile not measured at this size)\n", name, analysis, n)
                break
            end
            if !isempty(previous)
                # Skip sizes predicted (local exponent, at least 1) to exceed 4x the budget.
                (n1, t1) = last(previous)
                p = length(previous) >= 2 ? scaling_exponent(first.(previous[end-1:end]),
                    last.(previous[end-1:end])) : 3.0
                # +0.5 guards against fill-in growth beyond the fitted range.
                predicted = t1 * (n / n1)^(max(p, 1.0) + 0.5)
                if predicted > 4budget
                    @printf(io, "%-28s %-13s %8d  skipped (predicted %.3g s)\n", name, analysis, n, predicted)
                    break
                end
            end
            local op, setup
            try
                setup = @elapsed (op = operation(analysis, sc))
            catch error
                @printf(io, "%-28s %-13s %8d  setup failed: %s\n", name, analysis, n,
                    first(sprint(showerror, error), 200))
                break
            end
            result = try
                measure(op...; repetitions, budget)
            catch error
                @printf(io, "%-28s %-13s %8d  failed: %s\n", name, analysis, n,
                    first(sprint(showerror, error), 200))
                break
            end
            open(partial, "a") do file
                @printf(file, "%s,%s,%d,%d,%.6g,%.6g,%d,%d,%d,NaN\n", name, analysis, sc.size, n,
                    result.median, result.minimum, result.bytes, result.repetitions, Threads.nthreads())
            end
            push!(previous, (n, result.median))
            analysis == :compile && result.median <= budget && (compiled_up_to[name] = n)
            push!(rows, (; circuit=name, analysis=String(analysis), size=sc.size, unknowns=n,
                median_s=result.median, min_s=result.minimum, bytes=result.bytes,
                repetitions=result.repetitions, threads=Threads.nthreads()))
            @printf(io, "%-28s %-13s %8d  median %10.4g s  alloc %10.3g MB  (%d runs)\n",
                name, analysis, n, result.median, result.bytes / 2^20, result.repetitions)
            flush(io)
            (result.median > budget || setup > budget) && break
        end
    end
    exponents = Dict{Tuple{String,String},Float64}()
    for key in unique((r.circuit, r.analysis) for r in rows)
        group = filter(r -> (r.circuit, r.analysis) == key, rows)
        # Fit on sizes with measurable times (>= 1 ms) to exclude fixed overheads.
        fit = filter(r -> r.median_s >= 1e-3, group)
        length(fit) < 2 && (fit = group)
        exponents[key] = scaling_exponent([r.unknowns for r in fit], [r.median_s for r in fit])
    end
    mkpath(dirname(output))
    open(output, "w") do file
        println(file, "circuit,analysis,size,unknowns,median_s,min_s,bytes,repetitions,threads,exponent")
        for r in rows
            @printf(file, "%s,%s,%d,%d,%.6g,%.6g,%d,%d,%d,%.4f\n", r.circuit, r.analysis, r.size,
                r.unknowns, r.median_s, r.min_s, r.bytes, r.repetitions, r.threads,
                exponents[(r.circuit, r.analysis)])
        end
    end
    println(io, "\nFitted scaling exponents (time ∝ unknowns^p):")
    for key in sort!(collect(keys(exponents)))
        @printf(io, "  %-28s %-13s p = %.2f\n", key..., exponents[key])
    end
    println(io, "Wrote $output")
    return (; rows, exponents)
end

"""
Diode ladder, the transient baseline: `stages` 10 Ω /
1 nF sections with a default-parameter catalog `nonlinear.diode` at every node.
"""
function baseline_ladder(stages)
    lines = ["V1 n0 0 DC 0.5"]
    for k in 1:stages
        push!(lines, "R$k n$(k-1) n$k 10", "C$k n$k 0 1e-9")
    end
    registry = load_model_catalog()
    instances = [instantiate_model(registry, "nonlinear.diode", "xd$k"; ports=Dict("branch" => ("n$k", "0")))
                 for k in 1:stages]
    return compile_models(ModelAssembly(registry, parse_netlist(join(lines, "\n")); instances))
end

"""
    td_report(; stages=[200, 2000, 20000], io=stdout)

Wave-2 nonlinear TD benchmark on `baseline_ladder(stages)` (2*stages+2
unknowns): 100 ns of a 100 MHz sine, 51 outputs; best of three warm runs for
each `jacobian_reuse`/`threaded` setting, plus the error against a tight
(`reltol=1e-6`) full-Newton reference.
"""
function td_report(; stages=[200, 2000, 20000], io=stdout)
    @printf(io, "%-8s %-7s %-8s %10s %7s %7s %10s\n", "unknowns", "reuse", "threaded", "time_ms",
        "steps", "newton", "err_tight")
    for k in stages
        c = baseline_ladder(k)
        times = range(0, 1e-7; length=51)
        drive = Dict("v1" => SinusoidalSource(0.2, 1e8; offset=0.5))
        tight = solve_transient(c, times; waveforms=drive, reltol=1e-6, jacobian_reuse=:never, threaded=false)
        settings = [(:never, false), (:auto, false)]
        Threads.nthreads() > 1 && push!(settings, (:auto, true))
        for (reuse, threaded) in settings
            run() = solve_transient(c, times; waveforms=drive, jacobian_reuse=reuse, threaded)
            r = run()
            t = minimum(begin
                GC.gc()
                @elapsed run()
            end for _ in 1:3)
            @printf(io, "%-8d %-7s %-8s %10.2f %7d %7d %10.2e\n", length(c.unknown_names), reuse, threaded,
                1e3t, r.steps, r.newton_iterations, maximum(abs, r.state .- tight.state))
        end
    end
end

"""
    sweep_report(; points=32, stages=200, io=stdout)

Threaded `sweep` speedup: `points` diode-ladder TD runs (compile + DC + TD per
point) serial vs threaded; results are checked to be identical.
"""
function sweep_report(; points=32, stages=200, io=stdout)
    run_point(offset) = begin
        sc = ScalingCircuits.diode_ladder(stages)
        c = ScalingCircuits.compile_scaling(sc)
        solve_transient(c, range(0, 1e-7; length=51);
            waveforms=Dict(sc.source => SinusoidalSource(0.2, 1e8; offset)), threaded=false).state[:, end]
    end
    offsets = collect(range(0.4, 0.6; length=points))
    serial = sweep(run_point, offsets; threads=false)
    threaded = sweep(run_point, offsets)
    serial == threaded || error("threaded sweep differs from serial")
    ts = minimum(@elapsed(sweep(run_point, offsets; threads=false)) for _ in 1:2)
    tt = minimum(@elapsed(sweep(run_point, offsets)) for _ in 1:2)
    @printf(io, "sweep %d points (%d unknowns): serial %.3f s, %d threads %.3f s, speedup %.2fx\n",
        points, 2stages + 2, ts, Threads.nthreads(), tt, ts / tt)
end

if abspath(PROGRAM_FILE) == @__FILE__
    options = parse_options(ARGS)
    if haskey(options, "td-report") || haskey(options, "sweep-report")
        haskey(options, "td-report") && td_report(; stages=parse.(Int, split(get(options, "stages",
            "200,2000,20000"), ',')))
        haskey(options, "sweep-report") && sweep_report()
        exit(0)
    end
    sizes = haskey(options, "quick") ? [100, 1000] :
        parse.(Int, split(get(options, "sizes", "100,1000,10000,100000"), ','))
    nonlinear_sizes = haskey(options, "quick") ? [100, 300] :
        parse.(Int, split(get(options, "nonlinear-sizes", "100,300,1000,3000"), ','))
    circuits = haskey(options, "circuits") ? String.(split(options["circuits"], ',')) :
        sort!(collect(keys(scaling_generators())))
    analyses = Symbol.(split(get(options, "analyses", join(ALL_ANALYSES, ',')), ','))
    run_scaling(; circuits, analyses, sizes, nonlinear_sizes,
        budget=parse(Float64, get(options, "budget", "30")),
        repetitions=parse(Int, get(options, "repetitions", "3")),
        output=get(options, "output", joinpath(@__DIR__, "results", "scaling.csv")))
end
