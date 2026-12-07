function gpu_law_assembly(model; reversed=false, text="V1 s 0 DC 0\nR1 s a 2\nC1 a 0 0.5")
    registry = ModelRegistry()
    register_model!(registry, ModelDefinition("test.gpu_law", 1, p -> model;
        description="GPU test constitutive model", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:td, :dc, :ac, :hb], validity="test", energy=model.energy))
    instance = instantiate_model(registry, "test.gpu_law", "xlaw";
        ports=Dict("branch" => (reversed ? ("0", "a") : ("a", "0"))))
    return ModelAssembly(registry, parse_netlist(text); instances=[instance])
end

function gpu_ladder(n)
    io = IOBuffer()
    println(io, "Vdrive s 0 DC 0\nRsource s n0 50\nC0 n0 0 0.2p")
    for j in 1:n
        println(io, "L$j n$(j-1) n$j 1n\nC$j n$j 0 $(j == n ? "0.2p" : "0.4p")")
    end
    println(io, "Rload n$n 0 50")
    return parse_netlist(String(take!(io)))
end

function gpu_scalar_charge_reference(model, times, drive)
    voltage, state = zeros(length(times)), 0.0
    rate(v, t) = begin
        values = current_charge_values(model, v)
        ((drive(t)-v)/2-values.current)/values.capacitance
    end
    for j in 2:length(times)
        count = ceil(Int, (times[j]-times[j-1])/1e-4)
        h = (times[j]-times[j-1])/count
        for k in 1:count
            t = times[j-1]+(k-1)*h
            a = rate(state, t)
            b = rate(state+h*a/2, t+h/2)
            c = rate(state+h*b/2, t+h/2)
            d = rate(state+h*c, t+h)
            state += h*(a+2b+2c+d)/6
        end
        voltage[j] = state
    end
    return voltage
end

@testset "Optional GPU package and law IR" begin
    @test Base.get_extension(CircuitDynamicsGPU, :CircuitDynamicsGPUMetalExt) === nothing
    @test Base.get_extension(CircuitDynamicsGPU, :CircuitDynamicsGPUCUDAExt) === nothing
    @test_throws GPUCompileError compile_gpu(parse_netlist("R1 a 0 1"); backend=:metal, precision=Float32)
    @test_throws ArgumentError compile_gpu(parse_netlist("R1 a 0 1"); precision=Float16)
    @test_throws ArgumentError compile_gpu(parse_netlist("R1 a 0 1"); adapter=:unknown)
    @test_throws ArgumentError compile_gpu(parse_netlist("R1 a 0 1"); max_dense_unknowns=true)
    @test_throws GPUCompileError compile_gpu(gpu_law_assembly(DiodeModel()))
    @test_throws GPUCompileError compile_gpu(parse_netlist("C1 a 0 1e-100\nR1 a 0 1"); precision=Float32)
    dc_registry = ModelRegistry()
    dc_model = LossyCapacitor(capacitance=0.5)
    register_model!(dc_registry, ModelDefinition("test.dc_only", 1, p -> dc_model;
        description="DC-only capability test", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc], validity="test", energy=dc_model.energy))
    dc_instance = instantiate_model(dc_registry, "test.dc_only", "xdc";
        ports=Dict("branch" => ("a", "0")))
    dc_assembly = ModelAssembly(dc_registry, parse_netlist("V1 s 0 DC 0\nR1 s a 2");
        instances=[dc_instance])
    @test_throws GPUCompileError compile_gpu(dc_assembly)
    @test_throws GPUCompileError compile_gpu(compile_nonlinear(dc_assembly))
    polynomial_model = compile_current_charge(CurrentChargeLaw(
        current=(@poly (:voltage => :current, v) 0.2v+0.1v^3),
        charge=(@poly (:voltage => :charge, v) 0.5v+0.3v^3)))
    normalized_model = compile_current_charge(CurrentChargeLaw(
        current=(@poly (:voltage => :current, v, input_scale=0.4) (0.2*0.4)*v+(0.1*0.4^3)*v^3),
        charge=(@poly (:voltage => :charge, v, input_scale=0.2) (0.5*0.2)*v+(0.3*0.2^3)*v^3)))
    for model in (polynomial_model, normalized_model, KineticInductor(geometric_inductance=0.2,
            kinetic_inductance=0.8, current_scale=0.4)), v in (-0.3, 0.0, 0.3)
        law = CircuitDynamicsGPU.adapt_law(model, Float64)
        values = CircuitDynamicsGPU.law_values(law, v, 0.2)
        exact = constitutive_values(model, [v, 0.2])
        @test values.q ≈ only(exact.q)
        @test values.f ≈ only(exact.f)
        @test [values.dqv values.dqi] ≈ exact.dq
        @test [values.dfv values.dfi] ≈ exact.df
        @test CircuitDynamicsGPU.law_energy(law, v, 0.2) ≈ constitutive_energy(model, [v, 0.2])
    end
end

@testset "Automatic local-storage graph lowering" begin
    net = parse_netlist("V1 s 0 DC 1\nR1 s a 2\nC1 a 0 0.5")
    compiled = compile_gpu(net)
    @test compiled.adapter isa ChainAdapter
    @test compilation_report(compiled).topology == :chain
    @test !compilation_report(compiled).dense_allocation
    @test !compilation_report(compiled).model_reduction
    t = collect(range(0, 2; length=41))
    trace = simulate_gpu(compiled, t; maxstep=0.005, save_state=true)
    @test node_voltage(trace, "a") ≈ 1 .- exp.(-t) rtol=1e-9 atol=1e-11
    @test node_voltage(trace, "s") == ones(length(t))
    @test branch_current(trace, "r1") ≈ (1 .- node_voltage(trace, "a"))./2
    @test branch_current(trace, "c1") ≈ branch_current(trace, "r1")
    @test branch_current(trace, "v1") ≈ -branch_current(trace, "r1")
    @test trace.stored_energy ≈ node_voltage(trace, "a").^2 ./ 4
    @test size(trace.state) == (1, length(t))
    @test trace.method == :rk4
    reference = solve_transient(compile_netlist(net), t; initial=Dict("c1" => 0.0), maxstep=0.001)
    @test maximum(abs, node_voltage(trace, "a")-node_voltage(reference, "a")) < 1e-7
    selected = simulate_gpu(compiled, t; probes=(nodes=["a"], branches=["r1"]))
    @test selected.node_names == ["a"]
    @test selected.branch_names == ["r1"]
    @test size(selected.state) == (1, 0)
    @test_throws ArgumentError node_voltage(selected, "s")
    @test_throws ArgumentError branch_current(selected, "c1")
    @test_throws ArgumentError simulate_gpu(compiled, t; probes=(nodes=["missing"],))
    @test_throws ArgumentError simulate_gpu(compiled, t; probes=(nodes=["a", "a"],))
    @test_throws ArgumentError simulate_gpu(compiled, t; initial=nothing)
    @test_throws ArgumentError simulate_gpu(compiled, t; method=:trapezoidal)
    @test_throws GPUSimulationError simulate_gpu(compiled, t; maxstep=1e-5, maxsteps=2)
    @test_throws ArgumentError simulate_gpu(compiled, [0.0, 0.0])
    @test_throws ArgumentError simulate_gpu(compiled, t; waveforms=Dict("unknown" => 1))
    @test_throws ArgumentError simulate_gpu(compiled, t; breakpoints=[3.0])
    @test_throws ArgumentError simulate_gpu(compiled, t; waveforms=Dict("v1" => t -> NaN))
    net.elements[2] = NetlistElement("r1", :R, "s", "a"; value=99)
    @test node_voltage(simulate_gpu(compiled, t; maxstep=0.005), "a") ≈ node_voltage(trace, "a")

    cycle = parse_netlist("""
    I1 0 a DC 0.2
    C1 a 0 1
    C2 b 0 1
    C3 c 0 1
    L1 a b 1
    L2 b c 1
    L3 c a 1
    R1 c 0 2
    """)
    general = compile_gpu(cycle)
    @test general.adapter isa GraphAdapter
    @test compilation_report(general).topology == :graph
    @test_throws GPUCompileError compile_gpu(cycle; adapter=:chain)
    result = simulate_gpu(general, t; maxstep=0.001)
    exact = solve_transient(compile_netlist(cycle), t; initial=Dict(
        "c1" => 0.0, "c2" => 0.0, "c3" => 0.0, "l1" => 0.0, "l2" => 0.0, "l3" => 0.0), maxstep=0.001)
    for node in ("a", "b", "c")
        @test maximum(abs, node_voltage(result, node)-node_voltage(exact, node)) < 1e-7
    end
    for branch in ("i1", "l1", "l2", "l3", "r1")
        @test maximum(abs, branch_current(result, branch)-branch_current(exact, branch)) < 1e-7
    end
end

@testset "Shared nonlinear definitions on graph adapter" begin
    t = collect(range(0, 1; length=51))
    drive = Dict("v1" => SinusoidalSource(0.2, 0.5; phase=-pi/2))
    law = CurrentChargeLaw(current=(@poly (:voltage => :current, v) 0.2v+0.1v^3),
        charge=(@poly (:voltage => :charge, v) 0.5v+0.3v^3))
    forward = gpu_law_assembly(compile_current_charge(law); text="V1 s 0 DC 0\nR1 s a 2")
    reversed = gpu_law_assembly(compile_current_charge(law); reversed=true,
        text="V1 s 0 DC 0\nR1 s a 2")
    for input in (forward, compile_nonlinear(forward))
        result = simulate_gpu(input, t; waveforms=drive, maxstep=0.001)
        reference = gpu_scalar_charge_reference(compile_current_charge(law), t, drive["v1"])
        @test maximum(abs, node_voltage(result, "a")-reference) < 1e-9
        @test branch_current(result, "xlaw") ≈ branch_current(result, "r1")
        other = simulate_gpu(reversed, t; waveforms=drive, maxstep=0.001)
        @test node_voltage(result, "a") ≈ node_voltage(other, "a")
        @test branch_current(result, "xlaw") ≈ -branch_current(other, "xlaw")
    end
    kinetic = gpu_law_assembly(KineticInductor(geometric_inductance=0.2,
        kinetic_inductance=0.8, current_scale=0.1))
    coarse = simulate_gpu(kinetic, t; waveforms=drive, maxstep=0.01)
    fine = simulate_gpu(kinetic, t; waveforms=drive, maxstep=0.005)
    @test maximum(abs, node_voltage(coarse, "a")-node_voltage(fine, "a")) < 1e-8
    @test all(isfinite, fine.stored_energy)
    @test minimum(fine.stored_energy) >= 0
    @test compilation_report(compile_gpu(kinetic)).unknowns == 2
    p = PulseSource(0, 0.2, 0.03, 0.01, 0.01, 0.02, 0.1)
    pulsed = simulate_gpu(forward, t; waveforms=Dict("v1" => p), maxstep=0.002)
    @test all(isfinite, pulsed.voltage)
    @test pulsed.steps > length(t)-1
end

@testset "16k cells stay sparse and probes stay bounded" begin
    compiled = compile_gpu(gpu_ladder(16_000); precision=Float32, max_dense_unknowns=1)
    @test compiled.adapter isa ChainAdapter
    report = compilation_report(compiled)
    @test report.unknowns == 32_001
    @test !report.dense_allocation
    @test Base.summarysize(compiled.adapter) < 64_000_000
    @test isfinite(report.suggested_step)
    tiny = simulate_gpu(compiled, [0.0, 1e-12]; maxstep=1e-12)
    @test size(tiny.voltage) == (2, 2)
    @test size(tiny.current) == (0, 2)
    @test size(tiny.state) == (32_001, 0)
    @test tiny.steps == 1
    @test all(iszero, tiny.stored_energy)
end
