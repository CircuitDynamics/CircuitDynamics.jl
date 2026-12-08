# Cold-start latency of a fresh process per deck: spawn → `using CircuitDynamics` →
# first `run_netlist` result, and the wall time of the command-line tool.
#
#   julia --startup-file=no app/latency_cold.jl [--project=DIR] [--sysimage=FILE] [--reps=N]
#         [--decks=rc_ladder_100,diode_bridge,...] [--toml=out.toml]
#
# Each repetition starts one `julia --startup-file=no` process per deck, which
# records `using CircuitDynamics`, the first `run_netlist` of the deck and the
# time from process spawn to the first result; a second process per deck runs
# `app/circuitdynamics-sim.jl deck.cir` and is timed from spawn to exit. The
# decks are the parity suite's small cases (benchmark/parity/decks.jl), written
# to benchmark/results/latency_cold/. `--project` selects the checkout to
# measure (default: this one); `--sysimage` adds `-J FILE` (see app/README.md).
# The table reports the minimum and median over the repetitions.
using TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
const DEFAULT_DECKS = ["rc_ladder_100", "diode_bridge", "bjt_ce_op", "bjt_ce_tran", "cmos_ring_5",
    "opamp_filter", "diode_clipper_b", "diode_clipper_btime", "buck_hard"]

function option(name, default)
    k = findfirst(a -> startswith(a, "--$name="), ARGS)
    return k === nothing ? default : split(ARGS[k], '='; limit=2)[2]
end

const PROJECT = abspath(option("project", ROOT))
const SYSIMAGE = option("sysimage", "")
const REPS = parse(Int, option("reps", "3"))
const DECKS = split(option("decks", join(DEFAULT_DECKS, ",")), ',')
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())

function julia_cmd(args...)
    flags = isempty(SYSIMAGE) ? String[] : ["-J", abspath(SYSIMAGE)]
    cmd = `$(JULIA) $(flags) --startup-file=no --project=$(PROJECT) $(collect(String, args))`
    return setenv(cmd, merge(ENV, Dict("OPENBLAS_NUM_THREADS" => "1")))
end

include(joinpath(ROOT, "benchmark", "parity", "decks.jl"))
using .ParityDecks

const DIR = joinpath(ROOT, "benchmark", "results", "latency_cold")
mkpath(DIR)
paths = Dict{String,String}()
for name in DECKS
    path = joinpath(DIR, name * ".cir")
    write(path, case_deck(only(select_cases([String(name)]))))
    paths[name] = path
end

const PROBE = """
t0 = time(); using CircuitDynamics; t1 = time()
run_netlist(ARGS[1]); t2 = time()
print(t1 - t0, " ", t2 - t1, " ", t2)
"""

rows = Dict{String,Vector{NTuple{4,Float64}}}(n => NTuple{4,Float64}[] for n in DECKS)
for rep in 1:REPS, name in DECKS
    spawn = time()
    out = readchomp(julia_cmd("-e", PROBE, paths[name]))
    t_using, t_first, done = parse.(Float64, split(out))
    cli = @elapsed run(pipeline(julia_cmd(joinpath(ROOT, "app", "circuitdynamics-sim.jl"), paths[name]);
        stdout=devnull))
    push!(rows[name], (t_using, t_first, done - spawn, cli))
end

med(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)
f3(x) = string(round(x; digits=3))
cell(v) = length(v) == 1 ? f3(v[1]) : f3(minimum(v)) * " / " * f3(med(v))
println("project: ", PROJECT, isempty(SYSIMAGE) ? "" : "   sysimage: " * abspath(SYSIMAGE), "   repetitions: ", REPS,
    REPS > 1 ? " (min / median)" : "")
println("| Deck | `using` (s) | first `run_netlist` (s) | spawn → first result (s) | CLI process (s) |")
println("|---|---:|---:|---:|---:|")
for name in DECKS
    r = rows[name]
    println("| ", name, " | ", cell(getindex.(r, 1)), " | ", cell(getindex.(r, 2)), " | ", cell(getindex.(r, 3)),
        " | ", cell(getindex.(r, 4)), " |")
end
k = findfirst(a -> startswith(a, "--toml="), ARGS)
k === nothing || open(io -> TOML.print(io, Dict("project" => PROJECT, "sysimage" => SYSIMAGE,
    "rows" => Dict(n => [collect(t) for t in rows[n]] for n in DECKS))), option("toml", ""), "w")
