@testset "Primitive R/RC circuits retain nonzero mean voltage" begin
    resistance,f0,h = 100.0,1e9,3
    spectrum = ComplexF64[1e-4,2e-6-1e-6im,3e-7im,0]
    for capacitance in (0.0,1e-12)
        text = "I1 0 a DC 1e-4\nR1 a 0 100"
        iszero(capacitance) || (text *= "\nC1 a 0 1e-12")
        compiled = CD.compile_models(CD.ModelAssembly(CD.ModelRegistry(),CD.parse_netlist(text)))
        circuit = compiled isa CD.CompiledModelCircuit ? compiled.dae : compiled
        problem = CD.NonlinearHBProblem(circuit,f0,h;source_spectra=Dict("i1"=>spectrum))
        result = CD.solve_hb(problem;backend=:josephson,operating_point=:auto,
            atol=1e-11,rtol=1e-11)
        native = CD.solve_hb(problem;operating_point=:auto,atol=1e-11,rtol=1e-11)
        expected = [spectrum[k+1]/(1/resistance+im*2π*f0*k*capacitance) for k in 0:h]
        voltage = CD.node_voltage(result,"a")
        @test result.converged && result.solver === :josephson
        @test result.residual_norm <= result.tolerance
        @test real(voltage[1]) ≈ 0.01 atol=1e-14
        @test all(isreal,result.state[:,1])
        @test voltage ≈ expected atol=1e-12
        @test result.state ≈ native.state atol=1e-12
        @test CD.branch_current(result,"r1") ≈ expected/resistance atol=1e-15
        residual = CD.hb_coordinates(CD.hb_residual(problem,result.state))
        @test maximum(abs,residual./repeat(circuit.row_scales,2h+1)) <= result.tolerance
        if !iszero(capacitance)
            @test CD.branch_current(result,"c1") ≈
                [im*2π*f0*k*capacitance*expected[k+1] for k in 0:h] atol=1e-15
        end
    end
end
