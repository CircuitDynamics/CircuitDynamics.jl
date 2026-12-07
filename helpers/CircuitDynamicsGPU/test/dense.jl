function dense_test_adapter(input; precision=Float64, max_unknowns=512)
    return CircuitDynamicsGPU.build_dense(CircuitDynamicsGPU.snapshot_input(input), precision; max_unknowns)
end

function dense_test_assembly(; kinetic=false, affine=false, reverse=false, parallel=false)
    registry = load_nonlinear_catalog()
    model = if kinetic
        KineticInductor(geometric_inductance=2e-6, kinetic_inductance=3e-6, current_scale=1e-3)
    else
        compile_current_charge(CurrentChargeLaw(
            current=VoltagePolynomial(:current, [0.0, 1e-3, 0.0, affine ? 0.0 : 2e-3]),
            charge=VoltagePolynomial(:charge, [0.0, 2e-6, 0.0, affine ? 0.0 : 1e-5])))
    end
    register_model!(registry, ModelDefinition("gpu.test.dense", 1, _ -> model;
        description="Dense GPU adapter test branch", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb], validity="finite smooth branch",
        energy=kinetic ? :lossless : :passive))
    port = reverse ? ("0", "a") : ("a", "0")
    instance = instantiate_model(registry, "gpu.test.dense", "xdense"; ports=Dict("branch" => port))
    text = kinetic ? "V1 s 0 0\nR1 s a 2" : "V1 s 0 0\nR1 s a 100"
    parallel && (text *= "\nC1 a 0 1u")
    return ModelAssembly(registry, parse_netlist(text); instances=[instance])
end

@testset "Dense original MNA CPU integration" begin
    @testset "Floating capacitor and ideal voltage constraints" begin
        netlist = parse_netlist("V1 s 0 1\nR1 s a 100\nR2 b 0 100\nC1 a b 1u")
        circuit = compile_netlist(netlist)
        adapter = dense_test_adapter(circuit)
        times = collect(range(0, 1e-3; length=41))
        initial = Dict("c1" => 0.0)
        for method in (:trapezoidal, :backward_euler)
            reference = CircuitDynamics.solve_transient(circuit, times; initial, method, maxstep=1e-5)
            result = CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(), times;
                initial, method, maxstep=1e-5, save_state=true)
            @test result.state ≈ reference.state rtol=2e-8 atol=2e-12
            @test result.stored_energy ≈ reference.stored_energy rtol=2e-8 atol=1e-18
            @test result.voltage[findfirst(==("s"), result.node_names), :] ≈ ones(length(times))
            @test result.current[findfirst(==("v1"), result.branch_names), :] ≈
                CircuitDynamics.branch_current(reference, "v1") atol=1e-12
            @test result.metadata.topology == :general_mna
            @test result.metadata.original_storage_retained
            @test result.metadata.device_state
            @test result.metadata.converged
            @test result.metadata.maximum_accepted_scaled_residual <=
                result.metadata.maximum_requested_scaled_tolerance + result.metadata.maximum_accepted_roundoff_bound
        end
        selected = CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(), times;
            initial, probes=(nodes=["a", "b"], branches=["v1"]))
        @test selected.node_names == ["a", "b"]
        @test selected.branch_names == ["v1"]
        @test size(selected.state) == (size(adapter.K, 1), 0)
        @test selected.voltage[:, 1] ≈ [0.5, 0.5] atol=1e-11
        @test adapter.K == circuit.K
        @test adapter.E == circuit.E
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(
            adapter, CPUBackend(), times; initial=:zero)
        equilibrium = CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(), times; initial=:dc)
        @test equilibrium.voltage[findfirst(==("a"), equilibrium.node_names), :] ≈ ones(length(times))
    end

    @testset "Primitive inductors and Float32" begin
        netlist = parse_netlist("V1 s 0 1m\nR1 s a 2\nL1 a 0 5u")
        times = collect(range(0, 2e-5; length=31))
        reference = CircuitDynamics.solve_transient(netlist, times;
            initial=Dict("l1" => 0.0), maxstep=1e-7)
        for T in (Float64, Float32)
            result = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(netlist; precision=T),
                CPUBackend(), times; initial=Dict("l1" => 0.0), maxstep=1e-7)
            tolerance = T == Float64 ? 2e-8 : 5e-4
            @test result.current[findfirst(==("l1"), result.branch_names), :] ≈
                CircuitDynamics.branch_current(reference, "l1") rtol=tolerance atol=1e-10
            @test result.stored_energy ≈ reference.stored_energy rtol=tolerance atol=1e-20
            @test all(isfinite, result.voltage)
            @test all(isfinite, result.current)
        end
    end

    @testset "Float32 macroscopic floating storage" begin
        netlist = parse_netlist("V1 s 0 0\nR1 s a 2\nC1 a b 0.5\nR2 b 0 3")
        times = collect(range(0, 1; length=21))
        drive = Dict("v1" => SinusoidalSource(0.2, 0.5; phase=-pi/2))
        reference = CircuitDynamics.solve_transient(netlist, times;
            waveforms=drive, initial=Dict("c1" => 0.0), maxstep=0.01)
        result = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(netlist; precision=Float32),
            CPUBackend(), times; waveforms=drive, maxstep=0.01, save_state=true)
        @test maximum(abs, result.state - reference.state) < 1e-5
        @test result.metadata.device_state
        @test result.metadata.convergence_criterion ==
            :per_row_scaled_residual_le_requested_tolerance_plus_charge_roundoff
        @test result.metadata.maximum_accepted_roundoff_bound > 0
    end

    @testset "Current/charge laws, affine single stamping, and orientation" begin
        times = collect(range(0, 1e-3; length=31))
        drive = Dict("v1" => SinusoidalSource(0.2, 1000; phase=pi/2))
        for affine in (false, true)
            forward = nothing
            for reverse in (false, true)
                assembly = dense_test_assembly(; affine, reverse)
                core = compile_nonlinear(assembly)
                reference = CircuitDynamics.solve_transient(core, times;
                    waveforms=drive, initial=nothing, maxstep=2e-6)
                adapter = dense_test_adapter(core)
                result = CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(), times;
                    waveforms=drive, initial=:dc, maxstep=2e-6, save_state=true)
                @test result.state ≈ reference.state rtol=2e-7 atol=2e-11
                @test result.stored_energy ≈ reference.stored_energy rtol=3e-7 atol=1e-18
                if reverse
                    @test result.voltage ≈ forward.voltage rtol=2e-8 atol=1e-11
                    j = findfirst(==("xdense"), result.branch_names)
                    @test result.current[j, :] ≈ -forward.current[j, :] rtol=2e-8 atol=1e-12
                else
                    forward = result
                end
            end
        end
        assembly32 = dense_test_assembly()
        result32 = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(assembly32; precision=Float32),
            CPUBackend(), times; waveforms=drive, initial=:dc, maxstep=2e-6)
        reference32 = CircuitDynamics.solve_transient(compile_nonlinear(assembly32), times;
            waveforms=drive, initial=nothing, maxstep=2e-6)
        @test result32.voltage ≈ reference32.state[1:length(result32.node_names), :] rtol=5e-4 atol=1e-7
        @test all(isfinite, result32.stored_energy)
        coarse = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(assembly32), CPUBackend(),
            [0.0, 1e-3]; waveforms=Dict("v1" => 1.0),
            initial=Dict("xdense.voltage" => 0.0), maxstep=1e-3, save_state=true)
        @test coarse.steps == 1
        final_voltage = coarse.voltage[findfirst(==("a"), coarse.node_names), end]
        @test abs(0.0075final_voltage + 0.011final_voltage^3 - 0.01) < 1e-10
    end

    @testset "Charge roundoff cannot mask ideal-source constraints" begin
        netlist = parse_netlist("V1 s 0 0\nR1 s a 1\nC1 a 0 1e9")
        change = 2.0^-10
        drive = Dict("v1" => t -> change * t / 1e-3)
        limited = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(netlist; precision=Float32),
            CPUBackend(), [0.0, 1e-3]; waveforms=drive,
            initial=Dict("c1" => 1.0), maxstep=1e-3, atol=1e-5, rtol=0.0)
        source = findfirst(==("s"), limited.node_names)
        branch = findfirst(==("v1"), limited.branch_names)
        @test limited.voltage[source, end] ≈ change atol=1e-9
        @test limited.current[branch, end] ≈ 1-change atol=1e-8
        @test limited.steps == 1
        @test !limited.metadata.requested_tolerance_satisfied
        @test limited.metadata.roundoff_limited_steps == 1
        @test limited.metadata.maximum_accepted_scaled_residual >
            limited.metadata.maximum_requested_scaled_tolerance
        @test limited.metadata.maximum_accepted_scaled_residual <=
            limited.metadata.maximum_requested_scaled_tolerance + limited.metadata.maximum_accepted_roundoff_bound
    end

    @testset "Kinetic flux and energy against core" begin
        assembly = dense_test_assembly(; kinetic=true)
        core = compile_nonlinear(assembly)
        times = collect(range(0, 3e-5; length=31))
        drive = Dict("v1" => SinusoidalSource(2e-3, 50000; offset=1e-3))
        initial = Dict("xdense.current" => 0.5e-3)
        for method in (:trapezoidal, :backward_euler)
            reference = CircuitDynamics.solve_transient(core, times;
                waveforms=drive, initial, method, maxstep=1e-7)
            result = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(assembly), CPUBackend(), times;
                waveforms=drive, initial, method, maxstep=1e-7, save_state=true)
            @test result.state ≈ reference.state rtol=2e-7 atol=2e-11
            @test result.stored_energy ≈ reference.stored_energy rtol=3e-7 atol=1e-21
            @test all(>=(0), result.stored_energy)
        end
    end

    @testset "Parallel nonlinear storage compatibility" begin
        assembly = dense_test_assembly(; parallel=true)
        adapter = dense_test_adapter(assembly)
        initial = Dict("c1" => 0.2, "xdense.voltage" => 0.2)
        result = CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(), [0.0, 1e-6];
            initial, waveforms=Dict("v1" => 1.0), save_state=true)
        v = 0.2
        conductance_current = 1e-3v + 2e-3v^3
        capacitance = 2e-6 + 3e-5v^2
        rate = ((1-v)/100 - conductance_current) / (1e-6 + capacitance)
        j = findfirst(==("xdense"), result.branch_names)
        @test result.current[j, 1] ≈ capacitance * rate + conductance_current rtol=1e-8
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(
            adapter, CPUBackend(), [0.0, 1e-6];
            initial=Dict("c1" => 0.1, "xdense.voltage" => 0.2))
    end

    @testset "Right-sided source events retain physical storage" begin
        netlist = parse_netlist("V1 s 0 0\nR1 s a 1k\nC1 a 0 1u")
        waveform(t) = 1e-3 <= t < 2e-3 ? 1.0 : 0.0
        times = [0.0, 1e-3, 2e-3, 3e-3]
        reference = CircuitDynamics.solve_transient(netlist, times;
            waveforms=Dict("v1" => waveform), breakpoints=[1e-3, 2e-3], maxstep=1e-5)
        result = CircuitDynamicsGPU.solve_adapter(dense_test_adapter(netlist), CPUBackend(), times;
            waveforms=Dict("v1" => waveform), breakpoints=[1e-3, 2e-3],
            maxstep=1e-5, save_state=true)
        @test result.state ≈ reference.state rtol=2e-8 atol=1e-11
        @test result.voltage[findfirst(==("s"), result.node_names), :] ≈ [0, 1, 0, 0] atol=1e-12
        @test result.voltage[findfirst(==("a"), result.node_names), 2] ≈ 0 atol=1e-12
    end

    @testset "Initialization, singular topology, limits, and keyword errors" begin
        grounded = parse_netlist("I1 a 0 1m\nR1 a 0 1k")
        adapter = dense_test_adapter(grounded)
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(
            adapter, CPUBackend(), [0.0, 1.0])
        result = CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(), [0.0, 1.0]; initial=nothing)
        @test result.voltage == [-1.0 -1.0]
        floating = dense_test_adapter(parse_netlist("R1 a b 1k\nC1 a b 1u"))
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(
            floating, CPUBackend(), [0.0, 1.0]; initial=:zero)
        redundant = dense_test_adapter(parse_netlist("V1 a 0 0\nV2 a 0 0\nR1 a 0 1"))
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(
            redundant, CPUBackend(), [0.0, 1.0])
        higher_index = dense_test_adapter(parse_netlist("V1 a 0 0\nC1 a 0 1u"))
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(
            higher_index, CPUBackend(), [0.0, 1.0])
        @test_throws GPUCompileError dense_test_adapter(
            parse_netlist("V1 s 0 0\nR1 s a 1\nL1 a b 1u\nC1 b 0 1u"); max_unknowns=4)
        for keywords in ((method=:gear,), (maxstep=0,), (maxsteps=0,), (maxiter=0,),
                (atol=-1,), (rtol=-1,), (atol=0, rtol=0), (initial=:unknown,))
            @test_throws ArgumentError CircuitDynamicsGPU.solve_adapter(adapter, CPUBackend(),
                [0.0, 1.0]; initial=:dc, keywords...)
        end
        @test_throws CircuitDynamics.CircuitSolveError CircuitDynamicsGPU.solve_adapter(adapter,
            CPUBackend(), [0.0, 1.0]; initial=:dc, maxstep=0.1, maxsteps=1)
        tiny_source = dense_test_adapter(parse_netlist("V1 a 0 0\nR1 a 0 1k"); precision=Float32)
        @test_throws GPUCompileError CircuitDynamicsGPU.solve_adapter(tiny_source,
            CPUBackend(), [0.0, 1.0]; waveforms=Dict("v1" => 1e-60), initial=:dc)
        tiny_state = dense_test_adapter(parse_netlist("R1 a 0 1k"); precision=Float32)
        @test_throws GPUCompileError CircuitDynamicsGPU.solve_adapter(tiny_state,
            CPUBackend(), [0.0, 1.0]; initial=[1e-60])
        large = dense_test_adapter(Netlist([
            NetlistElement("r$j", :R, "n$j", "0"; value=1e3) for j in 1:65]))
        bounded = CircuitDynamicsGPU.solve_adapter(large, CPUBackend(), [0.0, 1.0])
        @test bounded.node_names == ["n1", "n65"]
        @test size(bounded.voltage) == (2, 2)
        @test size(bounded.state) == (65, 0)
    end
end
