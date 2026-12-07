# Execution trace for a PackageCompiler sysimage (see app/README.md): the
# package workload plus one CLI run of each analysis on an example netlist.
using CircuitDynamics
CircuitDynamics._precompile_workload()
CircuitDynamics.run_precompile_workload_decks()
include(joinpath(@__DIR__, "circuitdynamics-sim.jl"))
example = joinpath(@__DIR__, "..", "examples", "netlists", "rlc_driven.cir")
for args in ([example], [example, "--tran=1e-8,11"], [example, "--ac=1e6,1e9,5"])
    main(args)
end
