# Run in an environment containing the registered (pre-typed-API) JC 0.5.4:
# julia --project=benchmark/josephson_circuits/josephson_env test/josephson/reject_legacy.jl
pushfirst!(LOAD_PATH,normpath(joinpath(@__DIR__,"../..")))
pushfirst!(LOAD_PATH,normpath(joinpath(@__DIR__,"../../lib/SuperconductingDevices")))
using CircuitDynamics
using SuperconductingDevices
using JosephsonCircuits
using Test

@testset "Actionable legacy JosephsonCircuits API rejection" begin
    @test !isdefined(JosephsonCircuits,:NoPortTermination)
    registry = load_nonlinear_catalog()
    junction = instantiate_model(registry,"nonlinear.josephson_rcsj","xjj";
        ports=Dict("branch"=>("a","0")))
    circuit = compile_models(ModelAssembly(registry,parse_netlist("I1 0 a DC 1e-7");
        instances=[junction]))
    problem = NonlinearHBProblem(circuit,1e9,1)
    exception = try
        solve_hb(problem;backend=:josephson,operating_point=:auto)
    catch err
        err
    end
    @test exception isa ArgumentError
    message = sprint(showerror,exception)
    @test occursin("registered 0.5.4 release is too old",message)
    @test occursin("0e7bb92f174f82b434e6834dd24fedda407c3f54",message)
    @test occursin("Pkg.add",message)
end
