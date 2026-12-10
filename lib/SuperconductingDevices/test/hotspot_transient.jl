module HotspotTransientTests
using CircuitDynamics, SuperconductingDevices, Test
include(joinpath(@__DIR__, "..", "..", "..", "examples", "snspd_netlist.jl"))

@testset "Netlist hotspot uses shared source equations and explicit hybrid events" begin
    m = HotspotModel(; kinetic_inductance=200e-9)
    p = hotspot_parameters(m)
    reference = MovingBoundaryNanowire()
    @test p.switching_current ≈ moving_boundary_scales(reference).Isw
    @test p.retrapping_current ≈ moving_boundary_scales(reference).Ihs
    @test p.normal_resistance == 4000
    for current in (0.0, p.retrapping_current, p.switching_current, -2p.switching_current)
        @test hotspot_rate(m, current) == moving_boundary_rate(reference, current)
    end
    detected = snspd_figure_case(18e-6; times=range(0, 100e-9; length=1001))
    trace = detected.trace
    switches = filter(e -> e.kind == :switching, trace.events)
    retraps = filter(e -> e.kind == :retrapping, trace.events)
    @test length(switches) == length(retraps) == 5
    for (k, event) in enumerate(switches)
        trigger = (10+20(k-1))*1e-9
        @test trigger <= event.time <= trigger+3e-12
    end
    @test all(e -> e.current_before ≈ e.current_after, trace.events)
    @test all(e -> e.resistance_after == 0, retraps)
    @test all(e -> isapprox(abs(e.current_before), hotspot_parameters(detected.model).retrapping_current; rtol=1e-6), retraps)
    @test all(0 .<= hotspot_resistance(trace, "Lwire") .<= p.normal_resistance)
    @test maximum(abs, branch_current(trace, "lwire")+branch_current(trace, "rreadoutshunt").-18e-6) < 1e-12
    @test 12e-6 < maximum(branch_current(trace, "rreadoutshunt")) < 16e-6
    @test branch_current(trace, "lwire")[end] > 0.9*18e-6
    @test maximum(abs, node_voltage(trace, "photon")) < 1e-15
    @test maximum(abs, trace.energy_balance) < 2e-19
    @test isempty(solve_transient(detected.circuit, [0, 1e-9];
        waveforms=Dict("iphoton" => 0),
        nanowires=Dict("lwire" => HotspotAttachment(detected.model; trigger_source="iphoton"))).events)
    oscillation = snspd_figure_case(25e-6; times=range(0, 100e-9; length=1001)).trace
    @test count(e -> e.kind == :switching, oscillation.events) > 10
    @test first(oscillation.events).time == 0
    @test maximum(branch_current(oscillation, "rreadoutshunt")) > 19e-6
    unforced = solve_transient(detected.circuit, range(0, 100e-9; length=1001);
        waveforms=Dict("ibias" => 25e-6, "iphoton" => 0),
        nanowires=Dict("lwire" => detected.model), maxstep=0.1e-9)
    @test count(e -> e.kind == :switching, unforced.events) > 10
    @test maximum(abs, unforced.energy_balance) < 2e-19
    bounded = HotspotAttachment(detected.model; initial_normal=true,
                               initial_resistance=p.normal_resistance-1)
    saturation = solve_transient(detected.circuit, [0, 0.1e-9, 1e-9];
        waveforms=Dict("ibias" => 810e-6, "iphoton" => 0),
        nanowires=Dict("lwire" => bounded), maxstep=0.01e-9)
    @test any(e -> e.kind == :upper_bound, saturation.events)
    @test hotspot_resistance(saturation, "lwire")[end] == p.normal_resistance
    @test all(0 .<= hotspot_resistance(saturation, "lwire") .<= p.normal_resistance)
    @test branch_current(saturation, "lwire")[end] ≈ 10e-6 rtol=1e-4
end

@testset "Hotspot refinement, picosecond triggers and explicit failures" begin
    time = range(0, 20e-9; length=201)
    coarse = snspd_figure_case(18e-6; times=time, rtol=1e-4,
                               atol=1e-9, resistance_atol=1e-3)
    fine = snspd_figure_case(18e-6; times=time, maxstep=0.05e-9,
                             rtol=1e-7, atol=1e-12, resistance_atol=1e-6)
    @test maximum(abs, branch_current(coarse.trace, "lwire")-branch_current(fine.trace, "lwire")) < 5e-8
    @test maximum(abs, fine.trace.energy_balance) < maximum(abs, coarse.trace.energy_balance)
    @test abs(first(coarse.trace.events).time-first(fine.trace.events).time) < 1e-15
    circuit, model = coarse.circuit, coarse.model
    attachment = Dict("lwire" => HotspotAttachment(model; trigger_source="iphoton"))
    @test_throws ArgumentError HotspotModel(; kinetic_inductance=0)
    @test_throws ArgumentError HotspotModel(; kinetic_inductance=1e-7, bath_temperature=0)
    @test_throws ArgumentError HotspotModel(; kinetic_inductance=1e-7, interface_conductance=1e9)
    @test_throws ArgumentError HotspotAttachment(model; initial_resistance=-1)
    @test_throws ArgumentError HotspotAttachment(model; initial_resistance=1)
    @test_throws ArgumentError solve_transient(circuit, [0, 1e-9]; nanowires=[])
    @test_throws ArgumentError solve_transient(circuit, [0, 1e-9]; nanowires=Dict("rreadoutshunt" => model))
    @test_throws ArgumentError solve_transient(circuit, [0, 1e-9]; nanowires=Dict("lwire" => HotspotModel(kinetic_inductance=1e-9)))
    @test_throws ArgumentError solve_transient(circuit, [0, 1e-9]; nanowires=Dict("lwire" => HotspotAttachment(model; trigger_source="vphotonprobe")))
    @test_throws ArgumentError solve_transient(circuit, [0, 1e-9]; nanowires=Dict("lwire" => HotspotAttachment(model; trigger_source="missing")))
    @test_throws ArgumentError solve_transient(circuit, [0 1e-9]; nanowires=attachment)
    @test_throws ArgumentError solve_transient(circuit, [0, 1e-9]; nanowires=attachment, rtol=1)
    @test_throws CircuitSolveError solve_transient(circuit, [0, 20e-9]; nanowires=attachment, maxsteps=1)
    @test_throws CircuitSolveError solve_transient(circuit, [0, 1e-9]; nanowires=attachment,
        waveforms=Dict("ibias" => 2e-6, "iphoton" => 2e-6))
    @test_throws ArgumentError PulseSource(0, 1, 1e20, 1e-12, 1e-12, 1e-12, 1)
    @test_throws ArgumentError source_breakpoints(PulseSource(0, 1, 0, 1e-12, 1e-12, 1e-12, 20e-9), 1e12, 1e12+1)
    pulsed = parse_netlist("R1 a 0 50\nI1 a 0 PULSE(0 1u 0 1p 1p 1p 20n)\n.port p a 0 50")
    @test_throws ArgumentError netlist_network(pulsed, Frequency([1e9]))
    zero = parse_netlist("R1 a 0 50\nI1 a 0 PULSE(0 0 0 1p 1p 1p 20n)\n.port p a 0 50")
    @test netlist_network(zero, Frequency([1e9])).s ≈ zeros(ComplexF64, 1, 1, 1) atol=1e-14
end
end
