# Cold-start latency of the SPICE path: `using CircuitDynamics`, then the first and a
# second `run_netlist` of each benchmark deck family, in this (fresh) process.
#   julia --startup-file=no --project=. app/latency_decks.jl [--toml out.toml] [--compilecache]
# `--compilecache` first re-creates the package image in a subprocess and records
# its time (precompilation including the PrecompileTools workloads).
# The decks are the parity suite's small cases (benchmark/parity/decks.jl), not
# the precompile workload's decks, so the numbers show how well the package
# image covers decks it has not seen. Decks run in sequence in one process.
#
# Table mode (no measurement): best of each group of --toml results, one column
# per group (labelled `label=` before the first file, e.g. "no decks="),
#   julia app/latency_decks.jl --table "no decks=off1.toml,off2.toml" "with decks=on1.toml,on2.toml"
if length(ARGS) >= 2 && ARGS[1] == "--table"
    using TOML
    specs = [occursin('=', a) ? split(a, '='; limit=2) : ["group $(k)", a] for (k, a) in enumerate(ARGS[2:end])]
    labels = [String(l) for (l, _) in specs]
    groups = [[TOML.parsefile(f) for f in split(files, ',')] for (_, files) in specs]
    best(g, f) = minimum(f(t) for t in g)
    cases = [r["case"] for r in groups[1][1]["rows"]]
    row(g, c) = best(g, t -> only(filter(r -> r["case"] == c, t["rows"]))["first"])
    r3(x) = string(round(x; digits=3))
    pre(g) = (v = [t["precompile"] for t in g if isfinite(get(t, "precompile", NaN))];
        isempty(v) ? "—" : string(round(minimum(v); digits=1), " s"))
    line(name, f) = println("| ", name, " | ", join([f(g) for g in groups], " | "), " |")
    println("| | ", join(labels, " | "), " |\n|---|", repeat("---:|", length(groups)))
    line("package image", g -> string(round(g[1]["image_mb"]; digits=1), " MB"))
    line("precompilation (`Base.compilecache`)", pre)
    line("`using CircuitDynamics` (best of $(length(groups[1])))", g -> r3(best(g, t -> t["using"])) * " s")
    for c in cases
        line("first `run_netlist`: $c", g -> r3(row(g, c)) * " s")
    end
    line("all first runs", g -> r3(best(g, t -> t["first_total"])) * " s")
    exit(0)
end
const PRECOMPILE = if "--compilecache" in ARGS
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    code = "print(@elapsed Base.compilecache(Base.identify_package(\"CircuitDynamics\")))"
    parse(Float64, readchomp(`$(julia) --startup-file=no --project=$(dirname(@__DIR__)) -e $(code)`))
else
    NaN
end
const T0 = time()
t_using = @elapsed using CircuitDynamics
include(joinpath(@__DIR__, "..", "benchmark", "parity", "decks.jl"))
using .ParityDecks
using TOML

const NAMES = ["rc_ladder_100", "diode_bridge", "bjt_ce_op", "bjt_ce_ac", "bjt_ce_tran", "cmos_ring_5",
    "opamp_filter", "transformer_rect", "diode_clipper_b", "diode_clipper_btime", "buck_smooth", "buck_hard"]

rows = Dict{String,Any}[]
for name in NAMES
    c = only(select_cases([name]))
    text = case_deck(c)
    first_run, compile = try
        s = @timed run_netlist(text)
        s.time, s.compile_time
    catch e
        println(name, " failed: ", sprint(showerror, e))
        NaN, NaN
    end
    second = isnan(first_run) ? NaN : @elapsed run_netlist(text)
    push!(rows, Dict{String,Any}("case" => name, "first" => first_run, "compile" => compile, "second" => second))
end

image = let o = get(Base.pkgorigins, Base.PkgId(CircuitDynamics), nothing)
    o === nothing || o.cachepath === nothing ? NaN : filesize(replace(o.cachepath, r"\.ji$" => "." * Base.BinaryPlatforms.platform_dlext())) / 1e6
end
println("using CircuitDynamics: ", round(t_using; digits=3), " s (package image ", round(image; digits=1), " MB)")
for r in rows
    println(rpad(r["case"], 19), " first ", lpad(round(r["first"]; digits=3), 7), " s (compilation ",
        lpad(round(r["compile"]; digits=3), 6), " s)   second ", lpad(round(r["second"]; digits=4), 7), " s")
end
total = sum(r["first"] for r in rows)
println("first runs total: ", round(total; digits=2), " s; process wall: ", round(time() - T0; digits=2), " s")
k = findfirst(==("--toml"), ARGS)
k === nothing || open(io -> TOML.print(io, Dict("precompile" => PRECOMPILE, "using" => t_using, "image_mb" => image, "rows" => rows, "first_total" => total,
    "process" => time() - T0)), ARGS[k+1], "w")
