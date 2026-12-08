@testset "Zero residual does not hide a singular original MNA" begin
    registry = CD.load_nonlinear_catalog()
    junction = CD.instantiate_model(registry,"nonlinear.josephson_rcsj","xjj";
        ports=Dict("branch"=>("a","0")))
    circuit = CD.compile_models(CD.ModelAssembly(registry,
        CD.parse_netlist("I1 0 a DC 0\nL1 b 0 1\nC1 b 0 1");instances=[junction]))
    problem = CD.NonlinearHBProblem(circuit,1/(2π),1)
    initial = zeros(ComplexF64,size(problem.source))
    @test all(iszero,CD.hb_residual(problem,initial))
    for backend in (:native,:josephson),mode in (:lazy,:auto,:dense,:sparse)
        err = try
            CD.solve_hb(problem;backend,initial,store_jacobian=mode,continuation=:none)
        catch exception
            exception
        end
        @test err isa CD.NonlinearConvergenceError
        @test err.reason === :singular
    end
end
