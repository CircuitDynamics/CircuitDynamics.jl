# Usage: julia --project=<repo> run_transient_circuitdynamics.jl DECK OUT_TSV REPS [PROBE_NODE]
# Times run_netlist (parse + compile + transient) and writes the .tran waveform of PROBE_NODE (default: last node).
using CircuitDynamics, Printf, Statistics

deck_path, out, reps = ARGS[1], ARGS[2], parse(Int, ARGS[3])
deck = read(deck_path, String)
n = parse(Int, match(r"RL n(\d+) ", deck).captures[1])
probe = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : n
t0 = time_ns()
run = run_netlist(deck)
cold = (time_ns() - t0) / 1e9
times = Float64[]
for _ in 1:reps
    t = time_ns()
    run = run_netlist(deck)
    push!(times, (time_ns() - t) / 1e9)
end
tr = run["tran"]
open(out, "w") do io
    for (t, v) in zip(tr.scale, tr["V(n$probe)"])
        @printf(io, "%.6e\t%.9e\n", t, real(v))
    end
end
@printf("RESULT %d %.6f %.6f\n", n, cold, median(times))
