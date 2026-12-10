module GalvanicNTronTests
using CircuitDynamics, SuperconductingDevices, Test, LinearAlgebra

@testset "Galvanic n-tron branch laws, KCL, power and exact linear dynamics" begin
    gate = Nanowire(; inductance=5e-9, heat_capacity=1e-17,
        thermal_conductance=1e-8, bath_temperature=2, critical_temperature=8,
        critical_current=5e-6, normal_resistance=1000, resistance_law=(w,i,t)->10.0)
    channel = Nanowire(; inductance=80e-9, heat_capacity=2e-17,
        thermal_conductance=2e-8, bath_temperature=2, critical_temperature=8,
        critical_current=25e-6, normal_resistance=1000, resistance_law=(w,i,t)->100.0)
    d = GalvanicNTron(gate, channel; gate_bias_current=1e-6,
                      channel_bias_current=10e-6, thermal_coupling=2e-9)
    mass = [45e-9 40e-9; 40e-9 80e-9]
    dissipation = [110.0 50.0; 50.0 150.0]
    forcing = [50e-6, 500e-6]
    equilibrium = dissipation \ forcing
    time = collect(range(0, 2e-9; length=101))
    trace = simulate_ntron(d, time; initial=[0, 0, 2, 2], rtol=1e-8,
                           atol_current=1e-14, atol_temperature=1e-9)
    oracle = reduce(vcat, transpose.([equilibrium-exp(-(mass \ dissipation)*t)*equilibrium for t in time]))
    @test maximum(abs, trace.current-oracle) < 1e-12
    @test trace.metadata.source_current ≈ trace.current[:, 1]+trace.current[:, 2]
    @test trace.metadata.state_layout == (:gate_current, :drain_current, :gate_temperature, :channel_temperature)
    @test trace.metadata.physical_model == :galvanic_three_terminal_lumped_phenomenological
    @test trace.metadata.drain_resistance == fill(50.0, length(time))
    @test trace.metadata.source_resistance == fill(50.0, length(time))
    @test trace.joule_power[:, 1] ≈ 10 .* trace.current[:, 1].^2
    @test trace.joule_power[:, 2] ≈ 50 .* (trace.current[:, 2].^2+trace.metadata.source_current.^2)
    @test trace.coupling_power[:, 1] == -trace.coupling_power[:, 2]
    @test maximum(abs, trace.energy_balance) < 1e-25
    magnetic = [dot(trace.current[k, :], mass*trace.current[k, :])/2 for k in eachindex(time)]
    thermal = 1e-17 .* (trace.temperature[:, 1].-2)+2e-17 .* (trace.temperature[:, 2].-2)
    @test trace.stored_energy ≈ magnetic+thermal
    for k in (1, 20, 60, 101)
        current, voltage = trace.current[k, :], trace.output_voltage[k, :]
        derivative = mass \ (voltage-(dissipation-50I)*current)
        junction = trace.metadata.junction_voltage[k]
        @test voltage[1] ≈ 5e-9*derivative[1]+10current[1]+junction atol=1e-14
        @test voltage[2] ≈ 40e-9*derivative[2]+50current[2]+junction atol=1e-14
        @test dot(current, voltage) ≈ dot(current, mass*derivative)+sum(trace.joule_power[k, :]) atol=1e-22
    end
    dc = simulate_ntron(d, [0, 1e-10])
    @test dc.current[1, :] ≈ equilibrium atol=1e-13
    @test dc.metadata.initial_condition == :bath_electrical_equilibrium
    @test maximum(abs, dc.current[2, :]-equilibrium) < 1e-13
    frequency = Frequency([0, 1e8, 1e9])
    network = nanowire_network(d, frequency; gate_current=equilibrium[1], drain_current=equilibrium[2])
    @test size(network.s) == (3, 3, 3)
    for (k, f) in enumerate(frequency.hz)
        admittances = 1 ./ ([10, 50, 50] .+ 2pi*im*f .* [5e-9, 40e-9, 40e-9])
        y = Diagonal(admittances)-admittances*transpose(admittances)/sum(admittances)
        expected = (I-50y) / (I+50y)
        @test network.s[:, :, k] ≈ expected atol=1e-12
        @test maximum(svdvals(network.s[:, :, k])) <= 1+1e-12
    end
    @test_throws ArgumentError GalvanicNTron(gate, channel; channel_bias_current=0, drain_inductance_fraction=0)
    @test_throws ArgumentError GalvanicNTron(gate, channel; channel_bias_current=0, drain_resistance_fraction=1.1)
    @test_throws ArgumentError GalvanicNTron(gate, channel; channel_bias_current=0, thermal_coupling=-1)
end

@testset "Galvanic gate pulse with thermal coupling disabled" begin
    include(joinpath(@__DIR__, "..", "..", "..", "examples", "galvanic_ntron.jl"))
    result = galvanic_ntron_demo()
    trace, device = result.trace, result.device
    @test device.thermal_coupling == 0
    @test maximum(trace.output_voltage[:, 2]) > 1e-3
    @test maximum(trace.metadata.source_resistance) == 500
    @test all(iszero, trace.coupling_power)
    @test all(iszero, trace.deposited_energy)
    @test trace.current[end, 2] ≈ device.channel_bias_current rtol=1e-6
    fine = simulate_ntron(device, trace.time; gate_pulses=[CurrentPulse(2e-9, 1e-9, 25e-6)],
                          rtol=1e-8, atol_current=1e-14, atol_temperature=1e-9)
    @test maximum(abs, fine.current-trace.current) < 2e-9
    @test maximum(abs, fine.temperature-trace.temperature) < 0.002
    @test maximum(abs, fine.energy_balance) < 1e-23
end
end
