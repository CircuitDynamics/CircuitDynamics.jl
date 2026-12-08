# LTspice inductor defaults (docs/benchmarks/ltspice-parity.md, "Accuracy observations"): the
# 100-section RLC ladder's tight reference in LTspice with the deck as is and
# with explicit inductor `Rser`/`Rpar`, against CircuitDynamics's tight reference.
# Needs LTspice.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/lt_inductor_check.jl
using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "decks.jl"))
include(joinpath(@__DIR__, "ltspice.jl"))
include(joinpath(@__DIR__, "metrics.jl"))
using .ParityDecks, .ParityLTspice, .ParityMetrics

function main()
    dir = joinpath(@__DIR__, "..", "results", "parity", "lt_inductor")
    mkpath(dir)
    case = only(select_cases(["rlc_ladder_100"]))
    tight = case_deck(case; options=LT_TIGHT_OPTIONS, step_cap=true)
    ours = joinpath(dir, "circuitdynamics.raw")
    write_raw(ours, run_netlist(tight; tran=(; force_output_steps=true)), "tran")
    reference = load_waveforms(ours)
    for (label, extra) in [("deck as is (LTspice defaults)", ""), ("Rser=0", " Rser=0"), ("Rpar=1e30", " Rpar=1e30"),
                           ("Rser=0 Rpar=1e30", " Rser=0 Rpar=1e30")]
        deck = replace(tight, r"(?m)^(L\d+ \S+ \S+ 1n)$" => SubstitutionString("\\1" * extra))
        path = joinpath(dir, "rlc.cir")
        write(path, deck)
        r = run_ltspice(path)
        r.status == :ok || (println(label, ": ", r.failure); continue)
        e = waveform_error(reference, load_waveforms(r.raw), case.probes)
        @printf("LTspice inductors %-30s max |CircuitDynamics - LTspice| = %.2e V (swing %.3f V)\n", label, e.error, e.swing)
    end
end

main()
