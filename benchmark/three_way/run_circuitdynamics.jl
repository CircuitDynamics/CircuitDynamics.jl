# Usage: julia --project=<repo> run_circuitdynamics.jl DECK_DIR REPS N [N ...]
# Times run_netlist (parse + compile + AC sweep) on each deck and writes |V(out)|.
using CircuitDynamics, Printf, Statistics

dir, reps = ARGS[1], parse(Int, ARGS[2])
sizes = parse.(Int, ARGS[3:end])
for n in sizes
    deck = read(joinpath(dir, "ladder_$n.cir"), String)
    t0 = time_ns()
    run = run_netlist(deck)                       # includes first-call compilation
    cold = (time_ns() - t0) / 1e9
    times = Float64[]
    for _ in 1:reps
        t = time_ns()
        run = run_netlist(deck)
        push!(times, (time_ns() - t) / 1e9)
    end
    ac = run["ac"]
    open(joinpath(dir, "cd_$n.tsv"), "w") do io
        for (f, v) in zip(ac.scale, ac["V(n$n)"])
            @printf(io, "%.12e\t%.17e\t%.17e\n", f, real(v), imag(v))
        end
    end
    @printf("RESULT %d %.9f %.9f\n", n, cold, median(times))
end
