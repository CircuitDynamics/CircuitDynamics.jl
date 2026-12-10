using Test
using CircuitDynamics
using SuperconductingDevices
using CircuitDynamicsGPU
using Metal

Metal.functional() || error("Metal tests require a functional Apple Silicon GPU")

@testset "Real Metal execution" begin
    netlist = parse_netlist("V1 s 0 DC 1\nR1 s a 2\nC1 a 0 0.5")
    @test Base.get_extension(CircuitDynamicsGPU, :CircuitDynamicsGPUMetalExt) !== nothing
    @test_throws GPUCompileError compile_gpu(netlist; backend=:metal)
    t = collect(range(0, 1; length=21))
    metal = compile_gpu(netlist; backend=:metal, precision=Float32)
    cpu = compile_gpu(netlist; precision=Float32)
    device = simulate_gpu(metal, t; maxstep=0.01)
    host = simulate_gpu(cpu, t; maxstep=0.01)
    @test device.backend == :metal
    @test device.metadata.device_state
    @test maximum(abs, node_voltage(device, "a")-node_voltage(host, "a")) < 2e-6
    @test maximum(abs, branch_current(device, "r1")-branch_current(host, "r1")) < 2e-6

    drive = Dict("v1" => SinusoidalSource(0.2, 0.5; phase=-pi/2))

    registry = ModelRegistry()
    model = KineticInductor(geometric_inductance=0.2, kinetic_inductance=0.8, current_scale=0.1)
    register_model!(registry, ModelDefinition("test.metal_kinetic", 1, p -> model;
        description="Metal kinetic law", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:td], validity="test", energy=model.energy))
    instance = instantiate_model(registry, "test.metal_kinetic", "xk";
        ports=Dict("branch" => ("a", "0")))
    assembly = ModelAssembly(registry, parse_netlist("V1 s 0 DC 0\nR1 s a 2\nC1 a 0 0.5");
        instances=[instance])
    gpu_kinetic = simulate_gpu(compile_gpu(assembly; backend=:metal, precision=Float32),
        t; waveforms=drive, maxstep=0.005)
    cpu_kinetic = simulate_gpu(compile_gpu(assembly; precision=Float32),
        t; waveforms=drive, maxstep=0.005)
    @test maximum(abs, node_voltage(gpu_kinetic, "a")-node_voltage(cpu_kinetic, "a")) < 2e-6

    charge_model = compile_current_charge(CurrentChargeLaw(
        current=(@poly (:voltage => :current, v) 0.2v+0.1v^3),
        charge=(@poly (:voltage => :charge, v) 0.5v+0.3v^3)))
    register_model!(registry, ModelDefinition("test.metal_charge", 1, p -> charge_model;
        description="Metal authored charge law", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:td], validity="test", energy=charge_model.energy))
    charge_instance = instantiate_model(registry, "test.metal_charge", "xq";
        ports=Dict("branch" => ("a", "0")))
    charge_assembly = ModelAssembly(registry, parse_netlist("V1 s 0 DC 0\nR1 s a 2");
        instances=[charge_instance])
    gpu_charge = simulate_gpu(compile_gpu(charge_assembly; backend=:metal, precision=Float32),
        t; waveforms=drive, maxstep=0.005)
    cpu_charge = simulate_gpu(compile_gpu(charge_assembly; precision=Float32),
        t; waveforms=drive, maxstep=0.005)
    @test maximum(abs, gpu_charge.voltage-cpu_charge.voltage) < 2e-6
    @test maximum(abs, gpu_charge.current-cpu_charge.current) < 2e-6

    io = IOBuffer()
    println(io, "Vdrive s 0 DC 0\nRsource s n0 50\nC0 n0 0 0.2p")
    for j in 1:16_000
        println(io, "L$j n$(j-1) n$j 1n\nC$j n$j 0 $(j == 16_000 ? "0.2p" : "0.4p")")
    end
    println(io, "Rload n16000 0 50")
    large = compile_gpu(parse_netlist(String(take!(io))); backend=:metal, precision=Float32,
        max_dense_unknowns=1)
    large_result = simulate_gpu(large, [0.0, 1e-12]; maxstep=1e-12)
    @test large_result.backend == :metal
    @test compilation_report(large).unknowns == 32_001
    @test size(large_result.voltage) == (2, 2)
    @test all(iszero, large_result.stored_energy)

    catalog = load_nonlinear_catalog()
    elements = parse_netlist("Vdrive s 0 DC 0\nRsource s n0 50\nRload n16000 0 50").elements
    for j in 0:16_000
        push!(elements, NetlistElement("c$j", :C, "n$j", "0";
            value=j in (0, 16_000) ? 0.2e-12 : 0.4e-12))
    end
    instances = [instantiate_model(catalog, "nonlinear.kinetic_inductor", "x$j";
        parameters=Dict("geometric_inductance" => 0.2e-9, "kinetic_inductance" => 0.8e-9),
        ports=Dict("branch" => ("n$(j-1)", "n$j"))) for j in 1:16_000]
    kinetic_line = ModelAssembly(catalog, Netlist(elements); instances)
    requested = (nodes=["n0", "n1", "n16000"], branches=["x1"])
    large_kinetic = compile_gpu(kinetic_line; backend=:metal, precision=Float32, max_dense_unknowns=1)
    gpu_large = simulate_gpu(large_kinetic, [0.0, 1e-12]; maxstep=1e-12,
        waveforms=Dict("vdrive" => 0.1), probes=requested)
    cpu_large = simulate_gpu(compile_gpu(kinetic_line; precision=Float32, max_dense_unknowns=1),
        [0.0, 1e-12]; maxstep=1e-12, waveforms=Dict("vdrive" => 0.1), probes=requested)
    @test compilation_report(large_kinetic).unknowns == 32_001
    @test !compilation_report(large_kinetic).dense_allocation
    @test last(gpu_large.stored_energy) > 0
    @test maximum(abs, gpu_large.voltage-cpu_large.voltage) < 1e-7
    @test maximum(abs, gpu_large.current-cpu_large.current) < 1e-8

    floating = parse_netlist("V1 s 0 DC 0\nR1 s a 2\nC1 a b 0.5\nR2 b 0 3")
    dense = compile_gpu(floating; backend=:metal, precision=Float32)
    @test dense.adapter isa DenseMNAAdapter
    gpu = simulate_gpu(dense, t; waveforms=drive, maxstep=0.01)
    cpu_dense = simulate_gpu(compile_gpu(floating; precision=Float32), t; waveforms=drive, maxstep=0.01)
    @test maximum(abs, node_voltage(gpu, "a")-node_voltage(cpu_dense, "a")) < 1e-5
    @test gpu.metadata.device_state

    dense_charge = simulate_gpu(compile_gpu(charge_assembly; backend=:metal, precision=Float32,
        adapter=:dense), t; waveforms=drive, maxstep=0.005)
    cpu_dense_charge = simulate_gpu(compile_gpu(charge_assembly; precision=Float32, adapter=:dense),
        t; waveforms=drive, maxstep=0.005)
    @test maximum(abs, dense_charge.voltage-cpu_dense_charge.voltage) < 2e-5
    @test maximum(abs, dense_charge.current-cpu_dense_charge.current) < 2e-5
end
