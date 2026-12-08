# Performance guard: warm timings of a fixed set of workloads, used to check
# that a change does not slow down large-circuit solves.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/perf_guard.jl \
#       [--reps N] [--out results.json] [--compare baseline.json] [--tolerance 0.05] [--only large|small]
#
# Workloads ("large" gates, "small" reports):
#   large: diode-ladder DC and adaptive TD (4002 and 40002 unknowns), RC-ladder AC
#          (10^4 sections, 100 points), and warm `run_netlist` of the LTspice-parity
#          decks rc_ladder_10000, rlc_ladder_10000, rc_mesh_100x100, cmos_ring_101,
#          cmos_chain_100;
#   small: warm `run_netlist` of the small parity device decks.
# Each workload runs once to compile, then `--reps` times (default 5); the
# minimum and median wall times are recorded. With `--compare`, every "large"
# workload whose minimum is more than `--tolerance` (default 5 %) slower than the
# baseline's is reported as a regression and the script exits with status 1.
# Run the baseline (main) and the candidate back to back on the same machine.

using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "parity", "decks.jl"))
using .ParityDecks
include(joinpath(@__DIR__, "scaling_circuits.jl"))
using .ScalingCircuits

function parse_args(args)
    options = Dict{String,String}()
    i = 1
    while i <= length(args)
        key = replace(args[i], r"^--" => "")
        if i < length(args) && !startswith(args[i+1], "--")
            options[key] = args[i+1]; i += 2
        else
            options[key] = "true"; i += 1
        end
    end
    return options
end

median_of(x) = (s = sort(x); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

function measure(f, reps)
    f()                                   # compile
    times = Float64[]
    for _ in 1:reps
        GC.gc()
        push!(times, @elapsed f())
    end
    return (; min=minimum(times), median=median_of(times))
end

function workloads()
    list = Pair{String,Tuple{Symbol,Function}}[]
    for stages in (2000, 20000)
        sc = ScalingCircuits.diode_ladder(stages)
        c = ScalingCircuits.compile_scaling(sc)
        times = range(0, 1e-7; length=51)
        waveforms = ScalingCircuits.stimulus(sc)
        n = 2stages + 2
        push!(list, "diode_ladder_dc_$n" => (:large, () -> solve_dc(c)))
        push!(list, "diode_ladder_td_$n" => (:large, () -> solve_transient(c, times; waveforms)))
    end
    rc = compile_netlist(ScalingCircuits.rc_ladder(10_000).netlist)
    frequency = Frequency(collect(exp10.(range(3, 8; length=100))))
    push!(list, "rc_ladder_ac_10002" => (:large, () -> solve_ac(rc, frequency)))
    cases = Dict(c.name => c for c in ParityDecks.parity_cases())
    for name in ("rc_ladder_10000", "rlc_ladder_10000", "rc_mesh_100x100", "cmos_ring_101", "cmos_chain_100")
        deck = case_deck(cases[name])
        push!(list, "deck_" * name => (:large, () -> run_netlist(deck)))
    end
    for name in ("diode_bridge", "bjt_ce_tran", "opamp_filter", "transformer_rect",
                 "diode_clipper_b", "buck_hard", "cmos_ring_5", "cmos_chain_10")
        deck = case_deck(cases[name])
        push!(list, "deck_" * name => (:small, () -> run_netlist(deck)))
    end
    return list
end

function write_json(path, results)
    open(path, "w") do io
        println(io, "{")
        for (k, (name, r)) in enumerate(results)
            @printf(io, "  \"%s\": {\"group\": \"%s\", \"min\": %.9g, \"median\": %.9g}%s\n",
                name, r.group, r.min, r.median, k < length(results) ? "," : "")
        end
        println(io, "}")
    end
end

function read_json(path)
    results = Dict{String,NamedTuple}()
    for m in eachmatch(r"\"([^\"]+)\": \{\"group\": \"(\w+)\", \"min\": ([^,]+), \"median\": ([^}]+)\}", read(path, String))
        results[m[1]] = (; group=Symbol(m[2]), min=parse(Float64, m[3]), median=parse(Float64, m[4]))
    end
    return results
end

function main(args)
    options = parse_args(args)
    reps = parse(Int, get(options, "reps", "5"))
    only = get(options, "only", "")
    tolerance = parse(Float64, get(options, "tolerance", "0.05"))
    results = Pair{String,NamedTuple}[]
    for (name, (group, f)) in workloads()
        isempty(only) || String(group) == only || continue
        r = measure(f, reps)
        push!(results, name => (; group, r.min, r.median))
        @printf("%-28s %-5s min %9.4f s  median %9.4f s\n", name, group, r.min, r.median)
    end
    haskey(options, "out") && write_json(options["out"], results)
    haskey(options, "compare") || return 0
    baseline = read_json(options["compare"])
    regressions = 0
    println("\nworkload                     group   baseline       new   ratio")
    for (name, r) in results
        haskey(baseline, name) || continue
        ratio = r.min / baseline[name].min
        flag = r.group == :large && ratio > 1 + tolerance ? "  REGRESSION" : ""
        flag == "" || (regressions += 1)
        @printf("%-28s %-5s %9.4f %9.4f %7.3f%s\n", name, r.group, baseline[name].min, r.min, ratio, flag)
    end
    println(regressions == 0 ? "\nno large-circuit regression beyond $(round(100tolerance))%" :
        "\n$regressions large-circuit workload(s) slower than baseline by more than $(round(100tolerance))%")
    return regressions == 0 ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
