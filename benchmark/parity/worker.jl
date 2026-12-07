# One fresh Julia process per parity case (spawned by run.jl):
#   julia --startup-file=no --project=. benchmark/parity/worker.jl <run-dir> [--timing-only]
# Reads <run-dir>/plan.toml, default.cir and tight.cir. The process start is cold:
# `using CircuitDynamics` and the first `run_netlist` are timed before anything else.
# Writes jl_<label>.raw waveforms and julia.toml (timings, solver statistics).
const WORKER_START = time()
const USING_SECONDS = @elapsed using CircuitDynamics
using TOML

const DIR = ARGS[1]
const TIMING_ONLY = "--timing-only" in ARGS
const COLD_ONLY = "--cold-only" in ARGS
const DEFAULT_DECK = joinpath(DIR, "default.cir")

function stats(run, analysis)
    r = run[analysis]
    d = Dict{String,Any}("points" => length(r.scale))
    if r.solution isa CircuitDynamics.NonlinearTransientResult
        x = r.solution
        d["engine"] = "nonlinear"
        d["accepted_steps"] = x.accepted_steps
        d["rejected_steps"] = x.rejected_steps
        d["newton_iterations"] = x.newton_iterations
    elseif analysis == "tran"
        d["engine"] = "linear"
    end
    return d
end

first_run = try
    run_netlist(DEFAULT_DECK)
catch e
    # Unsupported feature or solver failure: report it instead of crashing.
    open(joinpath(DIR, COLD_ONLY ? "julia_cold.toml" : "julia.toml"), "w") do io
        TOML.print(io, Dict("status" => "failed", "using_seconds" => USING_SECONDS,
            "error" => first(sprint(showerror, e), 600)))
    end
    exit(0)
end
const FIRST_SECONDS = time() - WORKER_START - USING_SECONDS
const COLD_DONE = time()
if COLD_ONLY
    # Cold columns only (after a package-image change); nothing else is re-measured.
    open(joinpath(DIR, "julia_cold.toml"), "w") do io
        TOML.print(io, Dict("status" => "ok", "using_seconds" => USING_SECONDS, "first_seconds" => FIRST_SECONDS,
            "worker_start" => WORKER_START, "cold_done" => COLD_DONE); sorted=true)
    end
    exit(0)
end

plan = TOML.parsefile(joinpath(DIR, "plan.toml"))
const ANALYSIS = plan["analysis"]
const BUDGET = Float64(plan["budget_seconds"])
const PREFIX = TIMING_ONLY ? "t$(Threads.nthreads())_" : ""
elapsed() = time() - WORKER_START

result = Dict{String,Any}(
    "worker_start" => WORKER_START, "cold_done" => COLD_DONE, "using_seconds" => USING_SECONDS,
    "first_seconds" => FIRST_SECONDS, "threads" => Threads.nthreads(),
    "blas_threads" => CircuitDynamics.LinearAlgebra.BLAS.get_num_threads(), "julia" => string(VERSION),
    "status" => "ok", "unknowns" => let c = first_run.compiled
        c isa LinearCircuit ? length(c.nodes) + length(c.branches) : length(c.unknown_names)
    end)
TIMING_ONLY || write_raw(joinpath(DIR, "jl_first.raw"), first_run, ANALYSIS)

"""Median warm time over up to `reps` runs, bounded by `limit` seconds of total work."""
function timed(f; reps=5, limit=10.0)
    samples = Float64[]
    value = nothing
    while true
        t = @elapsed value = f()
        push!(samples, t)
        (length(samples) >= reps || sum(samples) + t > limit) && break
    end
    sorted = sort(samples)
    return value, sorted[cld(length(sorted), 2)], samples
end

function kwargs_of(c)
    tran = Dict{Symbol,Any}()
    for key in ("reltol", "abstol", "vntol", "chgtol", "trtol", "maxstep")
        haskey(c, key) && (tran[Symbol(key)] = Float64(c[key]))
    end
    dc = Dict{Symbol,Any}()
    for key in ("reltol", "abstol", "vntol")
        haskey(c, "dc_" * key) && (dc[Symbol(key)] = Float64(c["dc_"*key]))
    end
    haskey(c, "force_output_steps") && (tran[:force_output_steps] = Bool(c["force_output_steps"]))
    haskey(c, "method") && (tran[:method] = Symbol(c["method"]))
    engine = Symbol(get(c, "engine", "auto"))
    return (; engine, tran=(; tran...), dc=(; dc...))
end

const OUT = joinpath(DIR, TIMING_ONLY ? "julia_t$(Threads.nthreads()).toml" : "julia.toml")
# Written after every entry, so a worker killed at its time limit keeps its results.
save(result) = open(io -> TOML.print(io, result; sorted=true), OUT, "w")

# Seconds per attempted adaptive step (largest seen): bounds `maxsteps` so one
# runaway configuration cannot exhaust the case budget.
const STEP_COST = Ref(NaN)
const LINEAR_DECK = Bool(get(plan, "linear_deck", false))

function note_cost!(entry)
    haskey(entry, "accepted_steps") && haskey(entry, "warm_seconds") || return
    steps = entry["accepted_steps"] + entry["rejected_steps"]
    steps > 0 && (STEP_COST[] = max(isnan(STEP_COST[]) ? 0.0 : STEP_COST[], entry["warm_seconds"] / steps))
end

function capped(tran, nonlinear::Bool)
    (nonlinear && isfinite(STEP_COST[])) || return tran
    remaining = BUDGET - elapsed()
    return merge(tran, (; maxsteps=clamp(floor(Int, 0.6 * remaining / STEP_COST[]), 2_000, 50_000_000)))
end

function record(label, run_once; reps=5, limit=10.0, warmup=false)
    entry = Dict{String,Any}("label" => label)
    try
        warmup && run_once()
        run, median, samples = timed(run_once; reps, limit)
        entry["warm_seconds"] = median
        entry["samples"] = samples
        merge!(entry, stats(run, ANALYSIS))
        write_raw(joinpath(DIR, "jl_$(PREFIX)$(label).raw"), run, ANALYSIS)
        entry["status"] = "ok"
    catch e
        entry["status"] = "failed"
        entry["error"] = first(sprint(showerror, e), 600)
    end
    note_cost!(entry)
    return entry
end

function main(result)
# Warm default: the same deck again (compiled code now cached in this process).
let t = @elapsed(run_netlist(DEFAULT_DECK))
    # Setup-only cost (parse, elaborate, compile) of the warm deck, for the overhead analysis.
    text = read(DEFAULT_DECK, String)
    spice_compile(spice_circuit(parse_spice(text)))
    setup = @elapsed spice_compile(spice_circuit(parse_spice(text)))
    entry = record("default", () -> run_netlist(DEFAULT_DECK); limit=max(10.0, 3t))
    entry["setup_seconds"] = setup
    result["default"] = entry
    # Linear decks: a fixed linear step is cheaper than an adaptive one; start from 3x.
    if isnan(STEP_COST[]) && haskey(entry, "points") && haskey(entry, "warm_seconds")
        STEP_COST[] = 3 * entry["warm_seconds"] / entry["points"]
    end
    save(result)
end

if TIMING_ONLY
    # Re-time the selected configurations in a process with a different thread count.
    result["timed"] = Any[]
    for c in get(plan, "timing_candidates", Any[])
        kw = kwargs_of(c)
        push!(result["timed"], record(c["label"], () -> run_netlist(DEFAULT_DECK; engine=kw.engine, tran=kw.tran,
            dc=kw.dc); warmup=true))
        save(result)
    end
else
    nonlinear(kw, tight) = ANALYSIS == "tran" && (kw.engine == :nonlinear || !LINEAR_DECK || tight)
    # Tight references first (they define every error), then the tolerance sweep.
    # Profiles are tried in order until the tight run succeeds; its one-decade
    # looser twin ("semi") estimates the reference's own error.
    references = Any[]
    result["references"] = references
    for (k, profile) in enumerate(plan["references"])
        kw = kwargs_of(profile)
        tight = get(profile, "deck", "default") == "tight"
        deck = tight ? joinpath(DIR, "tight.cir") : DEFAULT_DECK
        tran = capped(kw.tran, nonlinear(kw, tight))
        entry = record("ref_tight", () -> run_netlist(deck; engine=kw.engine, tran, dc=kw.dc); reps=1, limit=0.0)
        entry["profile"] = k
        push!(references, entry)
        save(result)
        entry["status"] == "ok" || continue
        sk = kwargs_of(profile["semi"])
        stran = capped(sk.tran, nonlinear(sk, false))
        semi = record("ref_semi", () -> run_netlist(DEFAULT_DECK; engine=sk.engine, tran=stran, dc=sk.dc);
            reps=1, limit=0.0)
        semi["profile"] = k
        push!(references, semi)
        save(result)
        break
    end
    candidates = Any[]
    result["candidates"] = candidates
    seen_engines = Set{Symbol}()
    last_cost = result["default"]["warm_seconds"]
    for c in get(plan, "candidates", Any[])
        kw = kwargs_of(c)
        remaining = BUDGET - elapsed()
        if 3 * last_cost > remaining
            push!(candidates, Dict{String,Any}("label" => c["label"], "status" => "skipped",
                "error" => "time budget: last candidate $(round(last_cost; digits=2)) s, $(round(remaining; digits=1)) s left"))
            continue
        end
        tran = capped(kw.tran, nonlinear(kw, false))
        entry = record(c["label"], () -> run_netlist(DEFAULT_DECK; engine=kw.engine, tran, dc=kw.dc);
            warmup=!(kw.engine in seen_engines), limit=max(5.0, min(30.0, remaining / 10)))
        push!(seen_engines, kw.engine)
        haskey(entry, "warm_seconds") && (last_cost = entry["warm_seconds"])
        push!(candidates, entry)
        save(result)
    end
end
save(result)
end

main(result)
