# Demand-driven TD outputs: warm `run_netlist` of the parity decks with
# their `.save` (2–4 vectors) and without it (every vector available, read
# all — LTspice's default), and the adaptive engine's `derivative=:interpolated`
# against the consistent index-1 rates (read all vectors).
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/save_effect.jl [case ...]
using CircuitDynamics
using Printf
include(joinpath(@__DIR__, "decks.jl"))
using .ParityDecks

const NAMES = isempty(ARGS) ? ["diode_bridge", "bjt_ce_tran", "opamp_filter", "transformer_rect", "diode_clipper_b",
    "buck_smooth", "cmos_ring_21", "cmos_chain_100", "rc_ladder_1000", "rc_ladder_10000", "rlc_ladder_1000",
    "rc_mesh_32x32", "rc_mesh_100x100"] : ARGS

best(f; reps=5) = (f(); minimum(@elapsed(f()) for _ in 1:reps))
readall(run) = (r = run["tran"]; foreach(k -> r.vectors[k], collect(keys(r.vectors))); run)

function main()
    io = IOBuffer()
    println(io, "| Deck | unknowns | `.save` (ms) | no `.save`, all vectors read (ms) | ratio | no `.save`, `derivative=:interpolated` (ms) | vectors |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|")
    for name in NAMES
        text = case_deck(only(select_cases([name])))
        bare = replace(text, r"(?m)^\.save.*\n" => "")
        run = run_netlist(bare)
        linear = run["tran"].solution isa TransientResult
        n = linear ? size(run["tran"].solution.state, 1) : length(run["tran"].solution.circuit.unknown_names)
        t_save = best(() -> run_netlist(text))
        t_all = best(() -> readall(run_netlist(bare)))
        t_interp = linear ? NaN : best(() -> readall(run_netlist(bare; tran=(; derivative=:interpolated))))
        @printf(io, "| %s | %d | %.2f | %.2f | %.1f× | %s | %d |\n", name, n, 1e3t_save, 1e3t_all, t_all / t_save,
            linear ? "—" : @sprintf("%.2f", 1e3t_interp), length(run["tran"].vectors))
    end
    table = String(take!(io))
    print(table)
    out = joinpath(@__DIR__, "..", "results", "parity", "save_effect.md")
    mkpath(dirname(out))
    write(out, table)
end

main()
