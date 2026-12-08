@testset "Documented catalog junction at 5 GHz" begin
    registry = CD.load_nonlinear_catalog()
    junction = CD.instantiate_model(registry,"nonlinear.josephson_rcsj","xjj";
        parameters=Dict("critical_current"=>1e-6,"resistance"=>50.0,"capacitance"=>1e-12),
        ports=Dict("branch"=>("a","0")))
    circuit = CD.compile_models(CD.ModelAssembly(registry,
        CD.parse_netlist("I1 0 a DC 0.1u");instances=[junction]))
    spectrum = ComplexF64[0.1e-6,0.05e-6,zeros(6)...]
    problem = CD.NonlinearHBProblem(circuit,5e9,7;
        source_spectra=Dict("I1"=>spectrum))
    result = CD.solve_hb(problem;backend=:josephson,operating_point=:auto)
    @test result.converged && result.solver === :josephson
    @test result.residual_norm <= result.tolerance
    @test CD.branch_current(result,"xjj") ≈ spectrum atol=1e-14
    @test 0 < real(CD.model_state(result,"xjj.phase")[1]) < π/2
    residual = CD.hb_coordinates(CD.hb_residual(problem,result.state))
    @test maximum(abs,residual./repeat(circuit.row_scales,15)) <= result.tolerance
end
