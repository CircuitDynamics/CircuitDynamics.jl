# Cost per time step of the exact linear engine (`engine=:linear`) on the 2-D RC
# mesh as TMAX shrinks below the output spacing TSTEP. Between two
# output points the engine takes `ceil(TSTEP/TMAX)` equal pieces and reuses
# the factorization of `E/h + θK` while the piece length matches the factored
# step to 1e-12 relative; floating-point jitter of the piece lengths
# (≈ eps·t/h) exceeds that once t/h is large, and every step refactors.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/linear_step_cost.jl [k ...]
using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "decks.jl"))
using .ParityDecks

const KS = isempty(ARGS) ? [32, 60] : parse.(Int, ARGS)
const DIVISORS = (1, 2, 4, 8, 16, 32)

function main()
    io = IOBuffer()
    println(io, "| Mesh | Unknowns | ", join(["TMAX = TSTEP/$d" for d in DIVISORS], " | "), " |")
    println(io, "|---|---:|", repeat("---:|", length(DIVISORS)))
    for k in KS
        c = ParityDecks.rc_mesh(k)
        text = case_deck(c)
        tstep = spice_number(match(r"(?m)^\.tran\s+(\S+)", c.body)[1])
        cells = String[]
        unknowns = 0
        for d in DIVISORS
            run = run_netlist(text; engine=:linear, tran=(maxstep=tstep / d,))
            unknowns = size(run["tran"].solution.state, 1)
            t = @elapsed run_netlist(text; engine=:linear, tran=(maxstep=tstep / d,))
            steps = d * (length(run["tran"].scale) - 1)
            push!(cells, @sprintf("%.2f s (%.0f µs/step)", t, 1e6 * t / steps))
        end
        println(io, "| ", k, "×", k, " | ", unknowns, " | ", join(cells, " | "), " |")
    end
    table = String(take!(io))
    print(table)
    out = joinpath(@__DIR__, "..", "results", "parity", "linear_step_cost.md")
    mkpath(dirname(out))
    write(out, table)
end

main()
