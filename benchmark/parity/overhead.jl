# Where the time goes on small device decks: warm `run_netlist`
# with the deck's output grid and with 10× / 100× fewer output points, plus the
# setup (parse → compile) alone. Fits t = a + b·steps + c·outputs per deck.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/overhead.jl [--toml out.toml]
using CircuitDynamics
using TOML
using Printf

include(joinpath(@__DIR__, "decks.jl"))
include(joinpath(@__DIR__, "ltspice.jl"))
using .ParityDecks, .ParityLTspice

const NAMES = isempty(filter(a -> !startswith(a, "--") && !endswith(a, ".toml"), ARGS)) ? ["diode_bridge", "bjt_ce_tran", "cmos_ring_5", "cmos_chain_10", "opamp_filter", "buck_smooth",
    "buck_hard", "transformer_rect", "rc_ladder_100"] : filter(a -> !startswith(a, "--") && !endswith(a, ".toml"), ARGS)

function best(f; reps=5)
    f()
    return minimum(@elapsed(f()) for _ in 1:reps)
end

function coarsen(text, factor)
    return replace(text, r"(?m)^\.tran[ \t]+(\S+)[ \t]+(\S+)[ \t]*$" =>
        m -> (t = split(m); ".tran $(spice_number(t[2]) * factor) $(t[3])"))
end

function main(args)
    rows = Dict{String,Any}[]
    dir = joinpath(@__DIR__, "..", "results", "parity", "overhead")
    mkpath(dir)
    for name in NAMES
        c = only(select_cases([name]))
        text = case_deck(c)
        setup = best(() -> spice_compile(spice_circuit(parse_spice(text))))
        row = Dict{String,Any}("case" => name, "setup" => setup)
        for factor in (1, 10, 100)
            deck = coarsen(text, factor)
            run = run_netlist(deck)
            tr = run["tran"]
            t = best(() -> run_netlist(deck))
            steps = tr.solution isa CircuitDynamics.NonlinearTransientResult ? tr.solution.accepted_steps +
                    tr.solution.rejected_steps : length(tr.scale) - 1
            row["t$factor"], row["outputs$factor"], row["steps$factor"] = t, length(tr.scale), steps
            path = joinpath(dir, "$(name)_$factor.cir")
            write(path, deck)
            lt = [run_ltspice(path) for _ in 1:3]
            row["lt$factor"] = sort([x.seconds for x in lt])[2]
        end
        # Per-output cost from the 1× and 100× runs (step counts nearly equal).
        row["per_output_us"] = 1e6 * (row["t1"] - row["t100"]) / (row["outputs1"] - row["outputs100"])
        row["per_step_us"] = 1e6 * (row["t100"] - setup) / max(row["steps100"], 1)
        push!(rows, row)
        @printf("%-17s setup %6.2f ms | outputs %5d/%4d/%3d: %7.2f / %7.2f / %7.2f ms (steps %d/%d/%d) | LT log %5.1f/%5.1f/%5.1f ms | %.1f µs/output, %.1f µs/step\n",
            name, 1e3setup, row["outputs1"], row["outputs10"], row["outputs100"], 1e3row["t1"], 1e3row["t10"],
            1e3row["t100"], row["steps1"], row["steps10"], row["steps100"], 1e3row["lt1"], 1e3row["lt10"],
            1e3row["lt100"], row["per_output_us"], row["per_step_us"])
    end
    io = IOBuffer()
    println(io, "| Deck | outputs | CircuitDynamics (ms) | 10× fewer | 100× fewer | LTspice log (ms), 1× / 10× / 100× | setup (ms) | µs per output | µs per step |")
    println(io, "|---|---:|---:|---:|---:|---|---:|---:|---:|")
    for r in rows
        linear = r["steps1"] == r["outputs1"] - 1
        @printf(io, "| %s | %d | %.2f | %.2f | %.2f | %.0f / %.0f / %.0f | %.2f | %s | %s |\n",
            r["case"] * (linear ? " (linear engine: steps = outputs)" : ""), r["outputs1"], 1e3r["t1"], 1e3r["t10"],
            1e3r["t100"], 1e3r["lt1"], 1e3r["lt10"], 1e3r["lt100"], 1e3r["setup"],
            linear ? "—" : @sprintf("%.1f", r["per_output_us"]), linear ? "—" : @sprintf("%.1f", r["per_step_us"]))
    end
    table = String(take!(io))
    print("\n", table)
    write(joinpath(dir, "..", "overhead.md"), table)
    k = findfirst(==("--toml"), args)
    k === nothing || open(io -> TOML.print(io, Dict("rows" => rows)), args[k+1], "w")
end

main(ARGS)
