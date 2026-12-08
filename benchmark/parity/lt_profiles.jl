# LTspice tight-profile check (docs/benchmarks/ltspice-parity.md, "Errors and references": tight
# LTspice profile): the 10-stage CMOS chain deck under several LTspice `.options`
# sets, V(c1) on the first falling edge. Needs LTspice.
#
#   julia --startup-file=no --project=. benchmark/parity/lt_profiles.jl
using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "decks.jl"))
include(joinpath(@__DIR__, "ltspice.jl"))
using .ParityDecks, .ParityLTspice

const PROFILES = ["reltol=1e-5", "reltol=1e-6", "reltol=1e-7", "reltol=1e-6 trtol=0.1", "reltol=1e-7 trtol=0.1",
    "reltol=1e-6 abstol=1e-13", "reltol=1e-6 vntol=1e-10", "reltol=1e-6 chgtol=1e-19",
    "reltol=1e-6 vntol=1e-9 chgtol=1e-18", "reltol=1e-6 vntol=1e-9 chgtol=1e-18 trtol=0.1",
    "reltol=1e-7 abstol=1e-13 vntol=1e-10 chgtol=1e-19 trtol=0.1"]
const TIMES = [1.1e-9, 1.25e-9, 1.3e-9]

function main()
    dir = joinpath(@__DIR__, "..", "results", "parity", "lt_profiles")
    mkpath(dir)
    case = only(select_cases(["cmos_chain_10"]))
    @printf("%-62s %8s  %s   %s\n", "LTspice .options (deck with TMAX = TSTEP)", "points", join(["V(c1) @ $(t*1e9) ns" for t in TIMES], "  "), "log (s)")
    for options in PROFILES
        path = joinpath(dir, "chain.cir")
        write(path, case_deck(case; options=".options " * options, step_cap=true))
        r = run_ltspice(path)
        r.status == :ok || (println(options, ": ", r.failure); continue)
        plot = first(read_raw(r.raw))
        t, v = abs.(real.(plot.data[:, 1])), real.(plot["V(c1)"])
        at(tq) = (i = clamp(searchsortedlast(t, tq), 1, length(t) - 1); v[i] + (tq - t[i]) / (t[i+1] - t[i]) * (v[i+1] - v[i]))
        @printf("%-62s %8d  %s   %.3f\n", options, length(t), join([@sprintf("%15.5f", at(x)) for x in TIMES], "  "), r.seconds)
    end
end

main()
