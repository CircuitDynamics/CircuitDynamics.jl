@testset "Source quantization is not a physical discontinuity" begin
    net = parse_netlist("V1 s 0 DC 0\nR1 s a 2\nC1 a 0 0.5")
    compiled = compile_gpu(net; adapter=:dense, precision=Float32)
    lower = nextfloat(1f0)
    midpoint = (Float64(lower)+Float64(nextfloat(lower)))/2
    drive(t) = midpoint-2*(1-t)
    @test Float32(drive(prevfloat(1.0))) != Float32(drive(1.0))
    trace = simulate_gpu(compiled, [0.0, 1.0]; initial=:dc, maxstep=0.1,
        waveforms=Dict("v1" => drive))
    @test trace.metadata.event_projections == 0
    @test all(isfinite, trace.voltage)
end
