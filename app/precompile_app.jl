# Execution trace for a PackageCompiler system image (app/build_sysimage.jl): the
# package workloads, the representative SPICE decks, and the command-line tool
# on each deck (file input, every analysis kind, result printing) and on the
# explicit `--tran`/`--ac` analyses of an example netlist.
using CircuitDynamics
for workload in CircuitDynamics._PRECOMPILE_WORKLOADS
    workload()
end
CircuitDynamics.run_precompile_workload_decks()
include(joinpath(@__DIR__, "circuitdynamics-sim.jl"))
dir = mkpath(joinpath(@__DIR__, "build", "precompile_decks"))
for (name, text) in CircuitDynamics.precompile_workload_named_decks()
    path = joinpath(dir, name * ".cir")
    write(path, text)
    redirect_stdout(devnull) do
        main([path, "--time"])
    end
end
example = joinpath(@__DIR__, "..", "examples", "netlists", "rlc_driven.cir")
redirect_stdout(devnull) do
    for args in ([example, "--tran=1e-8,11"], [example, "--ac=1e6,1e9,5"])
        main(args)
    end
end
# Finalizers of factorization objects (run by the garbage collector in a session).
GC.gc()
