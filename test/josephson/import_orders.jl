# Included by runtests.jl; each process starts with a fresh package import order.
using Test

for imports in ("using CircuitDynamics; using JosephsonCircuits; using SuperconductingDevices",
        "using JosephsonCircuits; using CircuitDynamics; using SuperconductingDevices",
        "using SuperconductingDevices; using JosephsonCircuits; using CircuitDynamics")
    code = imports * """
        ; using Test
        const CD = CircuitDynamics
        @test Base.get_extension(CD,:CircuitDynamicsJosephsonCircuitsExt) !== nothing
        registry = CD.load_nonlinear_catalog()
        junction = CD.instantiate_model(registry,"nonlinear.josephson_rcsj","xjj";
            ports=Dict("branch"=>("a","0")))
        circuit = CD.compile_models(CD.ModelAssembly(registry,
            CD.parse_netlist("I1 0 a DC 1e-7");instances=[junction]))
        problem = CD.NonlinearHBProblem(circuit,1e9,1;
            source_spectra=Dict("i1"=>[1e-7,1e-8]))
        result = CD.solve_hb(problem;backend=:josephson,operating_point=:auto)
        @test result.converged && result.residual_norm <= result.tolerance
        @test CD.branch_current(result,"xjj") ≈ [1e-7,1e-8] atol=1e-14
        """
    command = `$(Base.julia_cmd()) --compiled-modules=existing --startup-file=no --project=$(@__DIR__) -e $code`
    @test success(command)
end
