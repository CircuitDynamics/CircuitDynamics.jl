# Why the adaptive TD engine cannot produce references for the 2-D RC meshes
# from 10^4 nodes: warm `run_netlist` of rc_mesh(k) with the exact
# linear engine and with the adaptive engine (`engine=:nonlinear`, default
# reltol), at the deck's output grid and with 100× fewer output points (same
# accepted steps). The difference is the per-output cost: each output sample
# solves the index-1 rate system `[D·dq; A·df] ẋ = …` with a fresh numeric
# factorization (`_td_output_sample!` → `_nl_rate_from!`).
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/mesh_rate_cost.jl [k ...]
using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "decks.jl"))
using .ParityDecks

const KS = isempty(ARGS) ? [10, 20, 32, 45, 60] : parse.(Int, ARGS)

best(f; reps=3) = (f(); minimum(@elapsed(f()) for _ in 1:reps))

coarsen(text, factor) = replace(text, r"(?m)^\.tran[ \t]+(\S+)[ \t]+(\S+)[ \t]*$" =>
    m -> (t = split(m); ".tran $(spice_number(t[2]) * factor) $(t[3])"))

function main()
    io = IOBuffer()
    println(io, "| Mesh | Unknowns | Linear engine (s) | Adaptive (s) | Adaptive, 100× fewer outputs (s) | Steps (acc./rej.) | ms per output | ms per step |")
    println(io, "|---|---:|---:|---:|---:|---|---:|---:|")
    for k in KS
        text = case_deck(ParityDecks.rc_mesh(k))
        coarse = coarsen(text, 100)
        lin = best(() -> run_netlist(text))
        reps = k >= 45 ? 1 : 3
        ad = best(() -> run_netlist(text; engine=:nonlinear); reps)
        adc = best(() -> run_netlist(coarse; engine=:nonlinear); reps)
        r, rc = run_netlist(text; engine=:nonlinear), run_netlist(coarse; engine=:nonlinear)
        s = r["tran"].solution
        n1, n100 = length(r["tran"].scale), length(rc["tran"].scale)
        steps = s.accepted_steps + s.rejected_steps
        @printf(io, "| %d×%d | %d | %.3f | %.3f | %.3f | %d/%d | %.2f | %.2f |\n", k, k, length(r.compiled.unknown_names),
            lin, ad, adc, s.accepted_steps, s.rejected_steps, 1e3 * (ad - adc) / (n1 - n100), 1e3 * adc / steps)
        flush(stdout)
    end
    table = String(take!(io))
    print(table)
    out = joinpath(@__DIR__, "..", "results", "parity", "mesh_rate_cost.md")
    mkpath(dirname(out))
    write(out, table)
end

main()
