@testset "Optional linear backend core contracts" begin
    netlist = parse_netlist("V1 in 0 1\nR1 in out 1k\nC1 out 0 1u")
    snapshot = CircuitDynamics._linear_snapshot(compile_netlist(netlist))
    @test snapshot.K == compile_netlist(netlist).K
    original = compile_netlist(netlist)
    owned = CircuitDynamics._linear_snapshot(original)
    original.K[1, 1] += 1
    original.E[2, 2] = 3
    original.source_stamps["v1"][3] = 2
    @test owned.K != original.K
    @test owned.E != original.E
    @test owned.source_stamps != original.source_stamps
    @test_throws ArgumentError CircuitDynamics._linear_snapshot(original)
    if Base.get_extension(CircuitDynamics, :CircuitDynamicsSymbolicsExt) === nothing
        error = try
            symbolic_circuit(netlist)
        catch exception
            exception
        end
        @test error isa ArgumentError
        @test occursin("using Symbolics", sprint(showerror, error))
        c = CircuitDynamics._linear_snapshot(compile_netlist(netlist))
        symbolic = SymbolicCircuit(c, copy(c.K), copy(c.E), zeros(size(c.K, 1), 1),
            ["v1"], Dict{String,Float64}(), Dict{String,Float64}())
        @test_throws ArgumentError symbolic_response(symbolic; outputs=[(:voltage, "out")])
        response = SymbolicResponse(symbolic, zeros(1, 1), 0.0,
            Tuple[(:voltage, "out", "0")], ["v1"], Float64[], String[], identity)
        @test_throws ArgumentError evaluate_symbolic(response, 0)
    end
    if Base.get_extension(CircuitDynamics, :CircuitDynamicsSciMLBaseExt) === nothing
        error = try
            sciml_circuit(netlist, (0, 1))
        catch exception
            exception
        end
        @test error isa ArgumentError
        @test occursin("using SciMLBase", sprint(showerror, error))
        c = CircuitDynamics._linear_snapshot(compile_netlist(netlist))
        n = size(c.K, 1)
        model = SciMLCircuit(c, (;), zeros(0, 0), Float64[], zeros(n, 0),
            zeros(n), Float64[], Matrix{Float64}(I, n, n), copy(c.E), copy(c.K),
            zeros(n), zeros(n), Dict{String,Float64}(), (0.0, 1.0))
        @test_throws ArgumentError sciml_problem(model)
        @test_throws ArgumentError sciml_state(model, Float64[])
    end
end
