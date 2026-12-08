# LTspice parity runner: identical decks through LTspice (-b) and
# run_netlist, matched-accuracy timing, cold/warm Julia timings.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/run.jl [options]
#
# Options:
#   --cases a,b,c*   exact case names or prefixes ending in '*' (default: all non-large cases)
#   --large          include the large tier (10^5-unknown ladders/meshes, 10^4-stage chain)
#   --reps N         repeated LTspice batch runs after the first (default 3)
#   --budget S       Julia worker budget per case in seconds (default 900)
#   --lt-timeout S   LTspice timeout per run in seconds (default 600)
#   --threads N      extra timing-only pass with `julia -t N` for cases with ≥ 1000 unknowns
#   --methods a,b    also sweep the adaptive engine with these TD methods (e.g. trbdf2,bdf2;
#                    labels `<method>_rt…`); the default sweep uses the deck's method (trap)
#   --out DIR        results directory (default benchmark/results/parity, gitignored)
#   --report-only    rebuild summaries/tables from existing run directories
#   --cold-only      re-measure only the cold columns (fresh process: `using`, first run)
#                    of existing run directories, e.g. after a precompile-workload change
#   --docs           splice the generated tables into docs/benchmarks/ltspice-parity.md
#
# Every number in docs/benchmarks/ltspice-parity.md comes from <out>/tables.md written here.
using CircuitDynamics
using TOML
using Printf

include(joinpath(@__DIR__, "decks.jl"))
include(joinpath(@__DIR__, "ltspice.jl"))
include(joinpath(@__DIR__, "metrics.jl"))
using .ParityDecks, .ParityLTspice, .ParityMetrics

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())
const WORKER = joinpath(@__DIR__, "worker.jl")
const TIGHT = Dict("trtol" => 0.1)      # the tight deck's options besides reltol
const RELTOL_SWEEP = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]

function parse_options(args)
    o = Dict{String,Any}("cases" => String[], "large" => false, "reps" => 3, "budget" => 900.0,
        "lt-timeout" => 600.0, "threads" => 0, "out" => joinpath(ROOT, "benchmark", "results", "parity"),
        "report-only" => false, "cold-only" => false, "docs" => false, "methods" => String[])
    i = 1
    while i <= length(args)
        a = args[i]
        key = replace(a, r"^--" => "")
        if key in ("large", "report-only", "cold-only", "docs")
            o[key] = true
        elseif key in ("cases", "methods")
            o[key] = split(args[i+1], ','); i += 1
        elseif key in ("reps", "threads")
            o[key] = parse(Int, args[i+1]); i += 1
        elseif key in ("budget", "lt-timeout")
            o[key] = parse(Float64, args[i+1]); i += 1
        elseif key == "out"
            o[key] = abspath(args[i+1]); i += 1
        else
            error("unknown option $a")
        end
        i += 1
    end
    return o
end

median_of(v) = isempty(v) ? NaN : sort(v)[cld(length(v), 2)]

hw_threads() = Sys.isapple() ? (try parse(Int, strip(read(`sysctl -n hw.ncpu`, String))) catch; Sys.CPU_THREADS end) :
    Sys.CPU_THREADS

function tran_step(c::ParityCase)
    m = match(r"(?m)^\.tran\s+(\S+)\s+(\S+)", c.body)
    return spice_number(m[1]), spice_number(m[2])
end

linear_deck(c::ParityCase) = !occursin(r"(?mi)^\s*[dqmjswbx]", c.body)

"""
Worker plan. References run with every step capped at the output spacing and
(Julia) landing on every output time, so no interpolation enters them. Julia
reference profiles, tried in order: the tight deck (reltol 1e-7, trtol 0.1);
reltol 1e-7 with the default trtol; then reltol 1e-6 and 1e-5 (the engine can
stall at tighter settings). Each has a one-decade
looser twin ("semi") that estimates the reference's own error.
"""
# 2-D meshes from 10^4 nodes: the adaptive engine refactors the index-1 rate
# system at every output sample, with 2-D fill (≈ 0.1 s per output at 3600
# nodes, growing ≈ n^2.3; benchmark/parity/mesh_rate_cost.jl), so neither its
# tight reference nor its tolerance sweep fits a case budget. These cases use
# the exact linear engine for the reference (TMAX = TSTEP/32, uncertainty from
# TSTEP/16) and sweep only its step.
linear_only(c::ParityCase) = linear_deck(c) && c.family == "2-D RC mesh" && c.size >= 10_000

function plan_for(c::ParityCase, budget; methods=String[])
    references = Any[]
    if c.analysis == :tran && linear_only(c)
        tstep, _ = tran_step(c)
        push!(references, Dict{String,Any}("name" => "linear TSTEP/32", "engine" => "linear", "maxstep" => tstep / 32,
            "semi" => Dict{String,Any}("engine" => "linear", "maxstep" => tstep / 16)))
    elseif c.analysis == :tran
        tstep, _ = tran_step(c)
        cap = Dict{String,Any}("engine" => "nonlinear", "maxstep" => tstep, "force_output_steps" => true)
        semi1 = merge(cap, Dict{String,Any}("reltol" => 1e-6), TIGHT)
        push!(references, Dict{String,Any}("deck" => "tight", "engine" => "auto", "force_output_steps" => true,
            "semi" => semi1, "name" => "tight deck"))
        # Variable-order BDF at the tight tolerances when the trapezoidal tight
        # deck fails (fewer steps; no trapezoidal ringing at diode turn-off).
        gear = merge(cap, Dict{String,Any}("method" => "gear"))   # maxorder 5 (solve_transient default)
        push!(references, merge(gear, Dict{String,Any}("reltol" => 1e-7, "name" => "gear reltol 1e-7",
            "semi" => merge(gear, Dict{String,Any}("reltol" => 1e-6)))))
        p2 = cap
        for (r, r2) in ((1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4))
            push!(references, merge(p2, Dict("reltol" => r, "name" => @sprintf("reltol %.0e", r),
                "semi" => merge(p2, Dict("reltol" => r2)))))
        end
    else
        push!(references, Dict{String,Any}("deck" => "tight", "engine" => "auto",
            "semi" => Dict{String,Any}("engine" => "auto", "dc_reltol" => 1e-6)))
        push!(references, Dict{String,Any}("engine" => "auto", "dc_reltol" => 1e-7,
            "semi" => Dict{String,Any}("engine" => "auto", "dc_reltol" => 1e-6)))
    end
    candidates = Any[]
    if c.analysis == :tran
        if linear_deck(c)
            tstep, _ = tran_step(c)
            for d in (2, 4, 8)
                push!(candidates, Dict{String,Any}("label" => "lin_h$d", "engine" => "linear", "maxstep" => tstep / d))
            end
        end
        for r in RELTOL_SWEEP
            linear_only(c) && break
            (!linear_deck(c) && r == 1e-3) && continue        # = Julia default for device decks
            push!(candidates, Dict{String,Any}("label" => @sprintf("rt%.0e", r), "engine" => "nonlinear", "reltol" => r))
        end
        # Steps landing on every output time: no dense-output interpolation (cf. LTspice,
        # whose output points are its time steps).
        for r in RELTOL_SWEEP[1:5]
            linear_only(c) && break
            push!(candidates, Dict{String,Any}("label" => @sprintf("rt%.0e+fos", r), "engine" => "nonlinear", "reltol" => r,
                "force_output_steps" => true))
        end
        for m in methods, fos in (false, true), r in (fos ? RELTOL_SWEEP[1:5] : RELTOL_SWEEP)
            linear_only(c) && break
            push!(candidates, Dict{String,Any}("label" => @sprintf("%s_rt%.0e%s", m, r, fos ? "+fos" : ""),
                "engine" => "nonlinear", "reltol" => r, "method" => m, "force_output_steps" => fos))
        end
    end
    return Dict{String,Any}("analysis" => string(c.analysis), "budget_seconds" => budget,
        "linear_deck" => linear_deck(c), "references" => references, "candidates" => candidates)
end

function lt_runs(dir, opts)
    lt = Dict{String,Any}()
    default = joinpath(dir, "default.cir")
    first = run_ltspice(default; timeout=opts["lt-timeout"])
    lt["status"] = string(first.status)
    lt["failure"] = first.failure
    lt["first_wall"], lt["first_log"] = first.wall, first.seconds
    lt["counters"] = first.counters
    lt["method"] = first.method
    first.status == :ok || return lt
    cp(first.raw, joinpath(dir, "lt_default.raw"); force=true)
    walls, logs = Float64[], Float64[]
    for _ in 1:opts["reps"]
        r = run_ltspice(default; timeout=opts["lt-timeout"])
        r.status == :ok || break
        push!(walls, r.wall); push!(logs, r.seconds)
    end
    lt["walls"], lt["logs"] = walls, logs
    lt["wall"], lt["log"] = median_of(walls), median_of(logs)
    for profile in ("tight", "semi")
        r = run_ltspice(joinpath(dir, "$profile.cir"); timeout=opts["lt-timeout"])
        lt["$(profile)_status"] = string(r.status)
        lt["$(profile)_log"] = r.seconds
        lt["$(profile)_failure"] = r.failure
        r.status == :ok && cp(r.raw, joinpath(dir, "lt_$profile.raw"); force=true)
    end
    return lt
end

function julia_runs(c, dir, opts; threads=1, timing_only=false, cold_only=false)
    flags = timing_only ? ["--timing-only"] : cold_only ? ["--cold-only"] : String[]
    cmd = Cmd(`$(JULIA) --startup-file=no --threads=$(threads) --project=$(ROOT) $(WORKER) $(dir) $(flags)`)
    env = copy(ENV)
    env["OPENBLAS_NUM_THREADS"] = "1"
    log = joinpath(dir, timing_only ? "worker_t$(threads).log" : cold_only ? "worker_cold.log" : "worker.log")
    spawn = time()
    status, wall = run_with_timeout(setenv(cmd, env), opts["budget"] + 300; stdout=log, stderr=log)
    file = joinpath(dir, timing_only ? "julia_t$(threads).toml" : cold_only ? "julia_cold.toml" : "julia.toml")
    if !isfile(file)
        tail = isfile(log) ? join(last(readlines(log), 15), "\n") : ""
        return Dict{String,Any}("status" => status == :timeout ? "timeout" : "failed",
            "error" => status == :timeout ? "worker timeout after $(opts["budget"] + 300) s" : tail)
    end
    j = TOML.parsefile(file)
    if haskey(j, "cold_done")
        j["cold_process_seconds"] = j["cold_done"] - spawn
        j["process_start_seconds"] = j["worker_start"] - spawn
    end
    j["worker_wall"] = wall
    return j
end

loadw(dir, name) = (p = joinpath(dir, name); isfile(p) ? load_waveforms(p) : nothing)

"""Error of `w` against `ref` under the case metric: (error, interpolation uncertainty, swing)."""
function case_error(c::ParityCase, w, ref)
    (w === nothing || ref === nothing) && return (; error=NaN, uncertainty=NaN, swing=NaN)
    if c.metric == :waveform
        return waveform_error(w, ref, c.probes)
    elseif c.metric == :timing
        return (; error=timing_error(w, ref, c.probes; threshold=c.threshold), uncertainty=0.0, swing=NaN)
    elseif c.metric == :period
        p, pr = mean_period(w, c.probes[1]; threshold=c.threshold), mean_period(ref, c.probes[1]; threshold=c.threshold)
        return (; error=abs(p.period - pr.period) / pr.period, uncertainty=0.0, swing=pr.period)
    else
        return (; error=point_error(w, ref, c.probes; relative=c.analysis == :ac), uncertainty=0.0, swing=NaN)
    end
end

"""Metrics, matched-accuracy selection and status of one case directory."""
function summarize(c::ParityCase, dir)
    s = Dict{String,Any}("name" => c.name, "family" => c.family, "size" => c.size, "analysis" => string(c.analysis),
        "metric" => string(c.metric), "note" => c.note)
    ltfile, jfile = joinpath(dir, "lt.toml"), joinpath(dir, "julia.toml")
    lt = isfile(ltfile) ? TOML.parsefile(ltfile) : Dict{String,Any}("status" => "missing")
    j = isfile(jfile) ? TOML.parsefile(jfile) : Dict{String,Any}("status" => "missing")
    haskey(j, "cold_done") && isfile(joinpath(dir, "spawn.toml")) && let sp = TOML.parsefile(joinpath(dir, "spawn.toml"))
        j["cold_process_seconds"] = j["cold_done"] - sp["spawn"]
    end
    coldfile = joinpath(dir, "julia_cold.toml")
    if isfile(coldfile) && get(j, "status", "") == "ok"
        # A later cold-only pass (current package image) replaces the cold columns.
        cold = TOML.parsefile(coldfile)
        if get(cold, "status", "") == "ok"
            for key in ("using_seconds", "first_seconds", "cold_process_seconds")
                j[key] = cold[key]
            end
            j["cold_pass"] = true
        end
    end
    s["lt"], s["julia"] = lt, j
    loadfile = joinpath(dir, "load.toml")
    isfile(loadfile) && (s["load"] = TOML.parsefile(loadfile))
    if get(j, "status", "") != "ok"
        s["status"] = isempty(c.requires) ? "julia_failed" : "pending (" * join(string.(c.requires), ", ") * ")"
        s["detail"] = get(j, "error", "")
        return s
    end
    get(lt, "status", "") == "ok" || (s["status"] = "lt_failed"; s["detail"] = get(lt, "failure", ""); return s)

    lt_default, lt_tight, lt_semi = loadw(dir, "lt_default.raw"), loadw(dir, "lt_tight.raw"), loadw(dir, "lt_semi.raw")
    j_tight, j_semi = loadw(dir, "jl_ref_tight.raw"), loadw(dir, "jl_ref_semi.raw")
    lt_reference = "LTspice tight"
    if lt_tight === nothing && j_tight !== nothing
        # LTspice's tight run did not finish (timeout): measure its error against
        # CircuitDynamics's tight reference instead; never verified (model differences
        # and reference uncertainty are not separated).
        lt_tight, lt_semi = j_tight, nothing
        lt_reference = "CircuitDynamics tight (LTspice tight: $(get(lt, "tight_failure", "failed")))"
    end
    s["lt_reference"] = lt_reference
    e_lt = case_error(c, lt_default, lt_tight)
    u_lt = lt_semi === nothing ? (; error=NaN) : case_error(c, lt_semi, lt_tight)
    u_j = case_error(c, j_semi, j_tight)
    s["lt_error"], s["lt_interp_uncertainty"] = e_lt.error, e_lt.uncertainty
    s["swing"] = e_lt.swing
    s["lt_ref_uncertainty"] = u_lt.error
    s["julia_ref_uncertainty"] = u_j.error
    refs = filter(x -> x["label"] == "ref_tight" && get(x, "status", "") == "ok", get(j, "references", Any[]))
    s["julia_ref_profile"] = isempty(refs) ? 0 : refs[1]["profile"]
    plan = isfile(joinpath(dir, "plan.toml")) ? TOML.parsefile(joinpath(dir, "plan.toml")) : Dict{String,Any}()
    s["julia_ref_name"] = s["julia_ref_profile"] == 0 ? "none" :
        get(plan["references"][s["julia_ref_profile"]], "name",
            ("tight deck", "reltol 1e-7", "reltol 1e-6", "reltol 1e-5")[s["julia_ref_profile"]])
    s["model_discrepancy"] = lt_reference == "LTspice tight" ? case_error(c, j_tight, lt_tight).error : NaN
    s["lt_error_vs_julia_ref"] = case_error(c, lt_default, j_tight).error
    candidates = Any[]
    push!(candidates, merge(Dict{String,Any}("label" => "default"), j["default"]))
    append!(candidates, get(j, "candidates", Any[]))
    for cand in candidates
        get(cand, "status", "") == "ok" || continue
        w = loadw(dir, "jl_$(cand["label"]).raw")
        cand["err"] = case_error(c, w, j_tight).error
    end
    s["candidates"] = candidates
    s["julia_default_error"] = get(candidates[1], "err", NaN)
    target = e_lt.error
    # A reference is good enough when its own uncertainty is ≤ 10 % of the LTspice error being matched.
    s["verified"] = isfinite(target) && max(u_lt.error, e_lt.uncertainty, u_j.error) <= 0.1 * target
    if c.metric == :points
        s["status"] = "ok"
        return s
    end
    ok = isfinite(target) ? filter(x -> get(x, "status", "") == "ok" && isfinite(get(x, "err", NaN)) &&
        x["err"] <= target, candidates) : Any[]
    if isempty(ok)
        valid = filter(x -> isfinite(get(x, "err", NaN)), candidates)
        best = isempty(valid) ? nothing : valid[argmin([x["err"] for x in valid])]
        s["status"] = "no_match"
        best === nothing || (s["closest"] = best["label"]; s["closest_error"] = best["err"])
        if j_tight === nothing
            failed = filter(x -> x["label"] == "ref_tight", get(j, "references", Any[]))
            s["detail"] = "no CircuitDynamics reference: every reference profile failed" *
                (isempty(failed) ? "" : " (" * first(get(failed[end], "error", ""), 160) * ")")
        end
        return s
    end
    m = ok[argmin([x["warm_seconds"] for x in ok])]
    s["matched"] = m["label"]
    s["matched_error"] = m["err"]
    s["matched_warm"] = m["warm_seconds"]
    s["speedup_vs_lt_log"] = lt["log"] / m["warm_seconds"]
    s["speedup_vs_lt_wall"] = lt["wall"] / m["warm_seconds"]
    s["status"] = s["verified"] ? "ok" : "unverified_reference"
    lt_reference == "LTspice tight" || (s["detail"] = "LT error against " * lt_reference)
    return s
end

function run_case(c::ParityCase, opts)
    dir = joinpath(opts["out"], "runs", c.name)
    mkpath(dir)
    write(joinpath(dir, "default.cir"), case_deck(c))
    write(joinpath(dir, "tight.cir"), case_deck(c; options=LT_TIGHT_OPTIONS, step_cap=true))
    write(joinpath(dir, "semi.cir"), case_deck(c; options=LT_SEMI_OPTIONS, step_cap=true))
    for f in readdir(dir)
        (startswith(f, "jl_") || startswith(f, "lt_") || startswith(f, "julia")) && rm(joinpath(dir, f))
    end
    load_start = Sys.loadavg()[1]
    lt = lt_runs(dir, opts)
    open(io -> TOML.print(io, lt; sorted=true), joinpath(dir, "lt.toml"), "w")
    open(io -> TOML.print(io, plan_for(c, opts["budget"]; methods=opts["methods"])), joinpath(dir, "plan.toml"), "w")
    open(io -> TOML.print(io, Dict("spawn" => time())), joinpath(dir, "spawn.toml"), "w")
    j = julia_runs(c, dir, opts)
    isfile(joinpath(dir, "julia.toml")) || open(io -> TOML.print(io, j), joinpath(dir, "julia.toml"), "w")
    # Shared machine: the 1-minute load average around the measurements is reported with the timings.
    open(io -> TOML.print(io, Dict("start" => load_start, "end" => Sys.loadavg()[1], "cpus" => hw_threads())),
        joinpath(dir, "load.toml"), "w")
    s = summarize(c, dir)
    if opts["threads"] > 1 && get(j, "unknowns", 0) >= 1000 && haskey(s, "matched")
        # Timing-only pass with several Julia threads (threaded kernels/samples apply from ~1000 devices).
        plan = TOML.parsefile(joinpath(dir, "plan.toml"))
        chosen = filter(x -> x["label"] == s["matched"], plan["candidates"])
        plan["timing_candidates"] = chosen
        open(io -> TOML.print(io, plan), joinpath(dir, "plan.toml"), "w")
        julia_runs(c, dir, opts; threads=opts["threads"], timing_only=true)
    end
    return s
end

"""Fresh-process cold measurement only (worker `--cold-only`), stored in julia_cold.toml."""
function cold_pass(c, dir, opts)
    rm(joinpath(dir, "julia_cold.toml"); force=true)
    spawn = time()
    julia_runs(c, dir, opts; cold_only=true)
    file = joinpath(dir, "julia_cold.toml")
    isfile(file) || return
    cold = TOML.parsefile(file)
    if haskey(cold, "cold_done")
        cold["cold_process_seconds"] = cold["cold_done"] - spawn
        open(io -> TOML.print(io, cold; sorted=true), file, "w")
    end
end

# --- report -------------------------------------------------------------------

fmt(x; d=3) = x isa Number && isfinite(x) ? @sprintf("%.*g", d, x) : "—"
fmts(x) = x isa Number && isfinite(x) ? (x >= 1 ? @sprintf("%.2f", x) : x >= 0.01 ? @sprintf("%.3f", x) : @sprintf("%.2g", x)) : "—"
ratio(x) = x isa Number && isfinite(x) ? (x >= 1 ? @sprintf("**%.1f×**", x) : @sprintf("%.2f×", x)) : "—"

function thread_time(dir, label, threads)
    f = joinpath(dir, "julia_t$(threads).toml")
    isfile(f) || return NaN
    t = TOML.parsefile(f)
    for x in get(t, "timed", Any[])
        x["label"] == label && get(x, "status", "") == "ok" && return x["warm_seconds"]
    end
    return NaN
end

function tables(summaries, opts)
    io = IOBuffer()
    unit(s) = s["metric"] == "period" ? "rel. period" : s["metric"] == "timing" ? "edge time (s)" :
        s["analysis"] == "ac" ? "rel." : "V"
    tran = filter(s -> s["analysis"] == "tran", summaries)
    println(io, "### Matched accuracy (transient)\n")
    println(io, "Errors are each simulator's own error against its own tight reference (reltol 1e-7, trtol 0.1, steps ≤ output spacing), at ",
        "its own output points; *matched* is the fastest Julia configuration whose error is ≤ LTspice's default error. ",
        "Times: LTspice's logged \"Total elapsed time\" (median of repeated `-b` runs) and Julia's warm `run_netlist` ",
        "(median, same process, parse→results). Speed-up = LTspice log / Julia matched (> 1: Julia faster).\n")
    println(io, "| Case | Unknowns | Metric | LT error | LT log (s) | Julia default error | Julia default (s) | Matched config | Matched error | Matched (s) | Speed-up vs LT log | Status |")
    println(io, "|---|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---|")
    for s in tran
        j, lt = s["julia"], s["lt"]
        println(io, "| ", s["name"], " | ", get(j, "unknowns", "—"), " | ", unit(s), " | ", fmt(get(s, "lt_error", NaN)), " | ",
            fmts(get(lt, "log", NaN)), " | ", fmt(get(s, "julia_default_error", NaN)), " | ",
            fmts(get(get(j, "default", Dict()), "warm_seconds", NaN)), " | ", get(s, "matched", get(s, "closest", "—")),
            " | ", fmt(get(s, "matched_error", get(s, "closest_error", NaN))), " | ", fmts(get(s, "matched_warm", NaN)), " | ",
            ratio(get(s, "speedup_vs_lt_log", NaN)), " | ", s["status"], " |")
    end
    points = filter(s -> s["analysis"] != "tran", summaries)
    if !isempty(points)
        println(io, "\n### Operating point and AC\n")
        println(io, "No tolerance sweep (direct solves). Error: op max |ΔV| (V), ac max |ΔV|/max|V| against the same simulator's tight run.\n")
        println(io, "| Case | Unknowns | LT error | Julia error | Julia vs LT (tight) | LT log (s) | Julia warm (s) | Julia first (s) |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|")
        for s in points
            j, lt = s["julia"], s["lt"]
            println(io, "| ", s["name"], " | ", get(j, "unknowns", "—"), " | ", fmt(get(s, "lt_error", NaN)), " | ",
                fmt(get(s, "julia_default_error", NaN)), " | ", fmt(get(s, "model_discrepancy", NaN)), " | ",
                fmts(get(lt, "log", NaN)), " | ", fmts(get(get(j, "default", Dict()), "warm_seconds", NaN)), " | ",
                fmts(get(j, "first_seconds", NaN)), " |")
        end
    end
    println(io, "\n### Cold start and wall time\n")
    println(io, "Julia: fresh process per case — `using CircuitDynamics`, first `run_netlist` (compilation not covered by the ",
        "package image included) and spawn→first-result wall. LTspice: wall time of a `-b` process (first and median). ",
        "Load: 1-minute load average of the shared host at the start/end of the case (", hw_threads(), " hardware threads; ",
        "— = not recorded). The cold columns come from a separate cold-only pass with the final package image where marked †.\n")
    println(io, "| Case | Julia `using` (s) | Julia first run (s) | Julia cold process (s) | Julia warm (s) | LT first wall (s) | LT wall (s) | Load (start/end) |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|---|")
    for s in summaries
        j, lt = s["julia"], s["lt"]
        get(j, "status", "") == "ok" || continue
        d = get(j, "default", Dict())
        println(io, "| ", s["name"], get(j, "cold_pass", false) ? " †" : "", " | ", fmts(get(j, "using_seconds", NaN)), " | ", fmts(get(j, "first_seconds", NaN)),
            " | ", fmts(get(j, "cold_process_seconds", NaN)), " | ", fmts(get(d, "warm_seconds", NaN)), " | ",
            fmts(get(lt, "first_wall", NaN)), " | ", fmts(get(lt, "wall", NaN)), " | ",
            haskey(s, "load") ? @sprintf("%.1f/%.1f", s["load"]["start"], s["load"]["end"]) : "—", " |")
    end
    println(io, "\n### References and model agreement\n")
    println(io, "Reference uncertainty: |reltol 1e-6 run − reltol 1e-7 run| per simulator, and the LTspice-reference ",
        "interpolation estimate; *verified* needs all ≤ 10 % of the LTspice error. *Julia vs LT (tight)*: difference of ",
        "the two tight references (model differences, not discretization). Steps: LTspice accepted/rejected (log) vs ",
        "Julia default accepted/rejected.\n")
    println(io, "| Case | Swing | LT ref unc. | Julia ref unc. | Julia ref profile | Interp. unc. | Verified | Julia vs LT (tight) | LT error vs Julia ref | LT steps | Julia steps |")
    println(io, "|---|---:|---:|---:|---|---:|---|---:|---:|---:|---:|")
    for s in tran
        haskey(s, "lt_error") || continue
        lt, d = s["lt"], get(s["julia"], "default", Dict())
        lc = get(lt, "counters", Dict())
        lsteps = haskey(lc, "accept") ? "$(lc["accept"])/$(get(lc, "rejected", 0))" : "—"
        jsteps = haskey(d, "accepted_steps") ? "$(d["accepted_steps"])/$(d["rejected_steps"])" :
                 "$(get(d, "points", 0) - 1) (fixed)"
        println(io, "| ", s["name"], " | ", fmt(get(s, "swing", NaN)), " | ", fmt(s["lt_ref_uncertainty"]), " | ",
            fmt(s["julia_ref_uncertainty"]), " | ", get(s, "julia_ref_name", "—"),
            " | ", fmt(s["lt_interp_uncertainty"]), " | ", s["verified"] ? "yes" : "no",
            " | ", fmt(s["model_discrepancy"]), " | ", fmt(s["lt_error_vs_julia_ref"]), " | ", lsteps, " | ", jsteps, " |")
    end
    threads = opts["threads"]
    if threads > 1
        rows = [(s, thread_time(joinpath(opts["out"], "runs", s["name"]), s["matched"], threads))
                for s in tran if haskey(s, "matched")]
        filter!(r -> isfinite(r[2]), rows)
        if !isempty(rows)
            println(io, "\n### Threads\n")
            println(io, "Matched configuration re-timed in a fresh `julia -t $threads` process (cases with ≥ 1000 unknowns).\n")
            println(io, "| Case | Unknowns | Matched (1 thread, s) | Matched ($threads threads, s) | Speed-up vs LT log ($threads threads) |")
            println(io, "|---|---:|---:|---:|---:|")
            for (s, t) in rows
                println(io, "| ", s["name"], " | ", s["julia"]["unknowns"], " | ", fmts(s["matched_warm"]), " | ", fmts(t),
                    " | ", ratio(s["lt"]["log"] / t), " |")
            end
        end
    end
    pending = filter(s -> !(s["status"] in ("ok", "unverified_reference", "no_match")), summaries)
    if !isempty(pending)
        println(io, "\n### Not compared\n")
        println(io, "| Case | Status | Detail |")
        println(io, "|---|---|---|")
        for s in pending
            detail = replace(first(get(s, "detail", ""), 200), '\n' => ' ', '|' => '/')
            println(io, "| ", s["name"], " | ", s["status"], " | ", detail, " |")
        end
    end
    notes = filter(s -> s["status"] in ("ok", "unverified_reference", "no_match") && !isempty(get(s, "detail", "")), summaries)
    if !isempty(notes)
        println(io, "\n### Notes\n")
        for s in notes
            println(io, "- ", s["name"], ": ", replace(get(s, "detail", ""), '\n' => ' '))
        end
    end
    return String(take!(io))
end

function machine_line()
    cpu = try strip(read(`sysctl -n machdep.cpu.brand_string`, String)) catch; Sys.CPU_NAME end
    return "Host: $(cpu), $(Sys.KERNEL) $(Sys.ARCH), Julia $(VERSION), OPENBLAS_NUM_THREADS=1, Julia workers `--threads=1`."
end

function splice_docs(text)
    path = joinpath(ROOT, "docs", "benchmarks", "ltspice-parity.md")
    doc = read(path, String)
    b, e = "<!-- parity:begin -->", "<!-- parity:end -->"
    occursin(b, doc) && occursin(e, doc) || error("docs/benchmarks/ltspice-parity.md lacks the $b/$e markers")
    head = split(doc, b)[1]
    tail = split(doc, e)[2]
    write(path, head * b * "\n" * text * e * tail)
end

function main(args)
    opts = parse_options(args)
    cases = select_cases(opts["cases"]; large=opts["large"])
    mkpath(opts["out"])
    summaries = Any[]
    for c in cases
        dir = joinpath(opts["out"], "runs", c.name)
        t = @elapsed s = if opts["report-only"]
            isdir(dir) ? summarize(c, dir) : nothing
        elseif opts["cold-only"]
            isdir(dir) ? (cold_pass(c, dir, opts); summarize(c, dir)) : nothing
        else
            run_case(c, opts)
        end
        s === nothing && continue
        open(io -> TOML.print(io, s; sorted=true), joinpath(dir, "summary.toml"), "w")
        push!(summaries, s)
        @printf("%-22s %-22s %8.1f s  %s\n", c.name, s["status"], t, get(s, "matched", ""))
        flush(stdout)
    end
    # Summaries of every case run so far (a partial rerun keeps the others).
    collected = Any[]
    for c in parity_cases()
        f = joinpath(opts["out"], "runs", c.name, "summary.toml")
        isfile(f) && push!(collected, TOML.parsefile(f))
    end
    text = "_" * machine_line() * " Generated by `benchmark/parity/run.jl`._\n\n" * tables(collected, opts)
    write(joinpath(opts["out"], "tables.md"), text)
    opts["docs"] && splice_docs(text)
    println("\nwrote ", joinpath(opts["out"], "tables.md"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
