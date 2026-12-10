using Test

function illustrative_nanowire(; residual_resistance=0, kwargs...)
    return Nanowire(; inductance=80e-9, heat_capacity=2e-18,
                    thermal_conductance=2e-9, bath_temperature=2,
                    critical_temperature=8, critical_current=25e-6,
                    normal_resistance=1000, residual_resistance, kwargs...)
end

@testset "Compact nanowire constitutive and frequency laws" begin
    w = illustrative_nanowire()
    @test !ismutabletype(typeof(w))
    @test critical_current(w, 2) ≈ 25e-6*(1-(2/8)^2)^1.5
    @test critical_current(w, 8) == 0
    @test critical_current(w, 10) == 0
    @test critical_current(w, 4) < critical_current(w, 2)
    @test nanowire_resistance(w, 18e-6, 2) == 0
    @test nanowire_resistance(w, 0, 8) == 1000
    @test nanowire_resistance(w, 26e-6, 2) == 1000
    @test nanowire_resistance(w, -26e-6, 2) == 1000
    wr = illustrative_nanowire(residual_resistance=0.1)
    @test nanowire_resistance(wr, 18e-6, 2) == 0.1
    @test nanowire_resistance(wr, 0, 8) == 1000
    custom = illustrative_nanowire(critical_current_law=(w,T)->1e-6,
                                  resistance_law=(w,I,T)->3.0,
                                  heat_loss_law=(w,T)->w.thermal_conductance*(T-w.bath_temperature))
    @test critical_current(custom, 4) == 1e-6
    @test nanowire_resistance(custom, 0, 2) == 3
    f = Frequency([0, 1e9])
    @test nanowire_impedance(w, 1e9) ≈ 2π*1e9*80e-9*im
    @test nanowire_impedance(w, f; temperature=8) ≈ [1000, 1000+2π*1e9*80e-9*im]
    nw = nanowire_network(w, f)
    @test nw.s ≈ series_impedance(f, nanowire_impedance(w, f)).s
    @test nw.frequency == f
    @test_throws ArgumentError nanowire_impedance(w, -1)
    @test_throws ArgumentError nanowire_resistance(w, NaN, 2)
    @test_throws ArgumentError critical_current(w, 0)
end

@testset "SNSPD bias, deposited optical pulse, recovery and energy" begin
    w = illustrative_nanowire()
    d = SNSPD(w; bias_current=22.6e-6)
    times = collect(range(0, 30e-9; length=301))
    control = simulate_snspd(d, times)
    @test control.current[:,1] ≈ fill(d.bias_current, length(times)) atol=1e-18
    @test control.temperature[:,1] == fill(2.0, length(times))
    @test all(iszero, control.resistance)
    @test maximum(abs.(control.output_voltage)) < 1e-18
    photon = EnergyPulse(2e-9, 5e-12, 1.28e-19)
    pulse = simulate_snspd(d, times; photons=[photon])
    @test pulse.metadata.converged
    @test pulse.metadata.maximum_normalized_error <= 1
    @test pulse.metadata.accepted_steps > 0
    @test pulse.metadata.state_layout == (:wire_current, :temperature)
    @test pulse.metadata.photon_model == :deposited_heat_only
    @test pulse.branches == (:wire,)
    @test size(pulse.state) == (301, 2)
    @test minimum(pulse.current[:,1]) < 0.1d.bias_current
    @test maximum(pulse.output_voltage) > 0.9e-3
    @test pulse.current[end,1] ≈ d.bias_current rtol=1e-6
    @test pulse.temperature[end,1] ≈ 2 atol=1e-5
    @test pulse.deposited_energy[end,1] == photon.energy
    @test pulse.joule_power ≈ pulse.current.^2 .* pulse.resistance
    @test pulse.load_power ≈ pulse.output_voltage.^2 ./ d.load_resistance
    @test pulse.source_power ≈ pulse.bias_current .* pulse.output_voltage
    @test pulse.stored_energy ≈ vec(0.5w.inductance .* pulse.current.^2 .+
                                   w.heat_capacity .* (pulse.temperature .- w.bath_temperature))
    @test maximum(abs.(pulse.energy_balance)) < 1e-21
    @test pulse.time !== times
    original = pulse.current[1,1]
    pulse.state[1,1] = 0
    @test pulse.current[1,1] == original

    # Optical deposition has no direct electrical forcing or forced-switch seed.
    zero_bias = SNSPD(w; bias_current=0)
    thermal = simulate_snspd(zero_bias, times; photons=[photon])
    @test all(iszero, thermal.current)
    @test all(iszero, thermal.resistance)
    @test maximum(thermal.temperature) > 2
    @test all(iszero, thermal.source_energy)

    # An explicit DC operating point with a resistance floor balances Joule heat.
    Rfloor = 0.1
    wr = illustrative_nanowire(residual_resistance=Rfloor)
    dr = SNSPD(wr; bias_current=10e-6)
    Ieq = dr.bias_current*dr.load_resistance/(dr.load_resistance+Rfloor)
    Teq = wr.bath_temperature + Ieq^2*Rfloor/wr.thermal_conductance
    dc = simulate_snspd(dr, times; initial=[Ieq,Teq])
    @test dc.current[:,1] ≈ fill(Ieq,length(times)) atol=1e-17
    @test dc.temperature[:,1] ≈ fill(Teq,length(times)) atol=1e-12
    @test dc.joule_power[:,1] ≈ dc.bath_power[:,1] rtol=1e-10
    normalwire = illustrative_nanowire(resistance_law=(w,I,T)->1000.0)
    normaldevice = SNSPD(normalwire;bias_current=0)
    normaltrace = simulate_snspd(normaldevice,[0,0.1e-9,0.5e-9,2e-9];
                                 initial=[1e-6,2],rtol=1e-7,atol_current=1e-14,maxstep=5e-12)
    analytic_current = 1e-6 .* exp.(-normaltrace.time .*
                                  (normaldevice.load_resistance+1000)/normalwire.inductance)
    @test normaltrace.current[:,1] ≈ analytic_current atol=1e-13
    @test normaltrace.stored_energy[1] == 0.5normalwire.inductance*1e-12
    @test normaltrace.temperature[2,1] > 2
    @test maximum(abs.(normaltrace.energy_balance)) < 1e-25

    coarse = simulate_snspd(d, times; photons=[photon], rtol=1e-4,
                           atol_current=1e-10, atol_temperature=1e-5)
    fine_times = collect(range(0,30e-9;length=601))
    fine = simulate_snspd(d, fine_times; photons=[photon], rtol=1e-7,
                         atol_current=1e-13, atol_temperature=1e-8, maxstep=5e-12)
    @test maximum(abs.(coarse.current - fine.current[1:2:end,:])) < 2e-8
    @test maximum(abs.(coarse.temperature - fine.temperature[1:2:end,:])) < 0.01
    @test maximum(abs.(fine.energy_balance)) < maximum(abs.(coarse.energy_balance))
end

@testset "Short-pulse events and exact deposited energy" begin
    w = illustrative_nanowire()
    d = SNSPD(w; bias_current=0)
    p = EnergyPulse(0.4e-9, 1e-15, 1.28e-19)
    @test pulse_energy(p, 0, 1e-9) == p.energy
    @test pulse_energy(p, 0, p.start) == 0
    @test pulse_energy(p, p.start+p.duration, 1e-9) == 0
    @test pulse_energy(p, p.start, p.start+p.duration/2) ≈ p.energy/2 rtol=1e-9
    trace = simulate_snspd(d, [0, 1e-9, 2e-9]; photons=[p], maxstep=1e-9)
    τ = w.heat_capacity/w.thermal_conductance
    duration = p.start+p.duration-p.start
    analytic = w.bath_temperature + p.energy/(duration*w.thermal_conductance) *
               (-expm1(-duration/τ))*exp(-(2e-9-p.start-duration)/τ)
    @test trace.temperature[end,1] ≈ analytic atol=1e-9
    @test trace.deposited_energy[end,1] == p.energy
    @test maximum(abs.(trace.energy_balance)) < 1e-24
    overlapping = simulate_snspd(d, [0,1e-9]; photons=[p,p])
    @test overlapping.deposited_energy[end,1] == 2p.energy
    partial = simulate_snspd(d, [p.start,p.start+p.duration/2])
    @test all(iszero, partial.deposited_energy)
    tail = simulate_snspd(d, [p.start+p.duration/2,1e-9]; photons=[p])
    @test tail.deposited_energy[end,1] ≈ p.energy/2 rtol=1e-9
    adjacent = EnergyPulse(1e-9, nextfloat(1e-9)-1e-9, p.energy)
    one_ulp = simulate_snspd(d,[0,2e-9];photons=[adjacent])
    expected = 2 + p.energy/w.heat_capacity*exp(-(2e-9-adjacent.start)/τ)
    @test one_ulp.deposited_energy[end,1] == p.energy
    @test one_ulp.temperature[end,1] ≈ expected atol=1e-9
end

@testset "Reduced thermal-gate surrogate coupling, controls and conservation" begin
    gate = Nanowire(; inductance=5e-9, heat_capacity=0.5e-18,
                    thermal_conductance=0.5e-9, bath_temperature=2,
                    critical_temperature=8, critical_current=5e-6,
                    normal_resistance=1000)
    channel = illustrative_nanowire()
    d = NTron(gate, channel; channel_bias_current=22.6e-6, thermal_coupling=2e-9)
    times = collect(range(0,30e-9;length=301))
    gatepulse = CurrentPulse(2e-9,1e-9,25e-6)
    control = simulate_ntron(d,times)
    @test all(iszero, control.current[:,1])
    @test control.current[:,2] ≈ fill(d.channel_bias_current,301) atol=1e-18
    @test control.temperature == fill(2.0,301,2)
    trace = simulate_ntron(d,times;gate_pulses=[gatepulse])
    @test trace.branches == (:gate,:channel)
    @test trace.metadata.state_layout == (:gate_current,:channel_current,:gate_temperature,:channel_temperature)
    @test size(trace.state) == (301,4)
    @test maximum(trace.temperature[:,1]) > 3
    @test maximum(trace.temperature[:,2]) > 3
    @test minimum(trace.current[:,2]) < 0.1d.channel_bias_current
    @test maximum(trace.output_voltage[:,2]) > 0.9e-3
    @test trace.current[end,2] ≈ d.channel_bias_current rtol=1e-6
    @test trace.coupling_power[:,1] == -trace.coupling_power[:,2]
    @test trace.coupling_power[:,2] ≈
          d.thermal_coupling .* (trace.temperature[:,1]-trace.temperature[:,2])
    @test trace.joule_power ≈ trace.current.^2 .* trace.resistance
    @test all(iszero, trace.deposited_energy)
    @test maximum(abs.(trace.energy_balance)) < 1e-21
    off = NTron(gate,channel;channel_bias_current=22.6e-6,thermal_coupling=0)
    disconnected = simulate_ntron(off,times;gate_pulses=[gatepulse])
    @test disconnected.current[:,2] ≈ control.current[:,2] atol=1e-18
    @test disconnected.temperature[:,2] == fill(2.0,301)
    @test all(iszero, disconnected.coupling_power)
    refined = simulate_ntron(d,times;gate_pulses=[gatepulse],rtol=1e-7,
                            atol_current=1e-13,atol_temperature=1e-8,maxstep=0.5e-12)
    @test maximum(abs.(trace.current - refined.current)) < 2e-8
    @test maximum(abs.(trace.temperature - refined.temperature)) < 0.01
    optical_device = NTron(gate,channel;channel_bias_current=0,thermal_coupling=2e-9)
    gp, cp = EnergyPulse(0.5e-9,2e-12,1e-19), EnergyPulse(0.7e-9,3e-12,2e-19)
    optical = simulate_ntron(optical_device,[0,2e-9,10e-9];
                             gate_photons=[gp],channel_photons=[cp])
    @test optical.deposited_energy[end,:] == [gp.energy,cp.energy]
    @test all(iszero,optical.current)
    @test all(iszero,optical.source_energy)
    @test maximum(abs.(optical.energy_balance)) < 1e-24
end

@testset "Nanowire input validation and explicit integration failure" begin
    w = illustrative_nanowire()
    d = SNSPD(w;bias_current=10e-6)
    @test_throws ArgumentError Nanowire(;inductance=0,heat_capacity=1,
        thermal_conductance=1,bath_temperature=2,critical_temperature=8,
        critical_current=1,normal_resistance=1)
    @test_throws ArgumentError illustrative_nanowire(residual_resistance=1001)
    @test_throws ArgumentError illustrative_nanowire(temperature_width=1)
    @test_throws ArgumentError SNSPD(w;bias_current=Inf)
    @test_throws ArgumentError SNSPD(w;bias_current=1,load_resistance=0)
    @test_throws ArgumentError NTron(w,w;channel_bias_current=1,thermal_coupling=-1)
    @test_throws ArgumentError EnergyPulse(0,0,1)
    @test_throws ArgumentError EnergyPulse(-1,1,1)
    @test_throws ArgumentError EnergyPulse(0,1,-1)
    @test_throws ArgumentError EnergyPulse(1e9,1e-30,1)
    @test_throws ArgumentError CurrentPulse(0,1,NaN)
    @test_throws ArgumentError pulse_energy(EnergyPulse(0,1,1),2,1)
    @test_throws ArgumentError simulate_snspd(d,[0,0])
    @test_throws ArgumentError simulate_snspd(d,[-1,0])
    @test_throws ArgumentError simulate_snspd(d,[0,NaN])
    @test_throws ArgumentError simulate_snspd(d,[0,1];rtol=0)
    @test_throws ArgumentError simulate_snspd(d,[0,1];rtol=1)
    @test_throws ArgumentError simulate_snspd(d,[0,1];maxstep=0)
    @test_throws ArgumentError simulate_snspd(d,[0,1];minstep=1)
    @test_throws ArgumentError simulate_snspd(d,[0,1];maxsteps=0)
    @test_throws DimensionMismatch simulate_snspd(d,[0,1e-9];initial=[0])
    @test_throws ArgumentError simulate_snspd(d,[0,1e-9];initial=[0,-1])
    @test_throws ArgumentError simulate_snspd(d,[0,1e-9];photons=[1])
    @test_throws NanowireIntegrationError simulate_snspd(d,[0,1e-9];maxsteps=1)
    @test_throws NanowireIntegrationError simulate_snspd(d,[0,1e-9];initial=[1e300,2])
    linearwire = illustrative_nanowire(resistance_law=(w,I,T)->1000.0)
    minimum_step = 0.25linearwire.inductance/(50+linearwire.normal_resistance)
    @test_throws NanowireIntegrationError simulate_snspd(SNSPD(linearwire;bias_current=0),
        [0,1e-9];initial=[1e-6,2],rtol=1e-12,atol_current=1e-20,minstep=minimum_step)
    badlaw = illustrative_nanowire(resistance_law=(w,I,T)->-1)
    @test_throws ArgumentError nanowire_resistance(badlaw,0,2)
    badheat = illustrative_nanowire(heat_loss_law=(w,T)->-(T-w.bath_temperature))
    @test_throws ArgumentError simulate_snspd(SNSPD(badheat;bias_current=0),
        [0,1e-9];initial=[0,3],maxsteps=4)
end

@testset "Separate source-equation moving-boundary nanowire" begin
    model = MovingBoundaryNanowire()
    scales = moving_boundary_scales(model)
    @test !ismutabletype(typeof(model))
    @test model.length == 1e-6
    @test model.width == 100e-9
    @test model.thickness == 4e-9
    @test model.regularizer == 0.01
    Jc = 50e9*(1-(2/10.5)^2)^1.5
    Isw = Jc*100e-9*4e-9
    psi = 400*(Jc*4e-9)^2/(50e3*(10.5-2))
    v0 = sqrt(50e3*0.108/4e-9)/4400
    Ihs = sqrt(2/psi)*Isw
    @test scales.Jc ≈ Jc
    @test scales.Isw ≈ Isw
    @test scales.psi ≈ psi
    @test scales.v0 ≈ v0
    @test scales.Ihs ≈ Ihs
    @test scales.Rnormal ≈ 4000
    @test scales.Ihs < scales.Isw
    reference_rate = I -> (2*400*v0/100e-9) * (psi*(I/Isw)^2-2) /
                          (sqrt(max(psi*(I/Isw)^2-1,0))+0.01)
    for current in (0.0,0.5Isw,Isw,2Isw,-2Isw)
        @test moving_boundary_rate(model,current) ≈ reference_rate(current)
    end
    @test moving_boundary_rate(model,0.999scales.Ihs) < 0
    @test moving_boundary_rate(model,1.001scales.Ihs) > 0
    @test isfinite(moving_boundary_rate(model,scales.Isw/sqrt(scales.psi)))
    @test moving_boundary_rate(model,2Isw) == moving_boundary_rate(model,-2Isw)

    sc = MovingBoundaryState()
    @test moving_boundary_derivative(model,sc,2Isw) == 0
    @test moving_boundary_transition(model,sc,Isw).event == :none
    onset = moving_boundary_transition(model,sc,nextfloat(scales.Isw))
    @test onset.event == :switch
    @test onset.state.mode == :normal
    @test onset.state.resistance == 0
    @test onset.resistance_correction == 0
    @test moving_boundary_transition(model,sc,-nextfloat(scales.Isw)).event == :switch
    @test moving_boundary_transition(model,sc,0;photon_current=1.01Isw/10).event == :switch
    @test moving_boundary_transition(model,sc,0;photon_current=-1.01Isw/10).event == :switch
    @test moving_boundary_transition(model,sc,0;photon_current=0.99Isw/10).event == :none
    optical_onset = moving_boundary_transition(model,sc,0;photon_current=1.01Isw/10)
    @test optical_onset.state.resistance == 0
    optical_reset = moving_boundary_transition(model,optical_onset.state,0;
                                                photon_current=1.01Isw/10)
    @test optical_reset.event == :retrap
    @test optical_reset.state.resistance == 0
    growing_onset = moving_boundary_transition(model,sc,0.5Isw;photon_current=0.06Isw)
    @test growing_onset.event == :switch
    @test moving_boundary_derivative(model,growing_onset.state,0.5Isw) > 0

    normal = MovingBoundaryState(:normal,scales.Rnormal/2)
    @test moving_boundary_derivative(model,normal,2Isw) ≈ reference_rate(2Isw)
    @test moving_boundary_transition(model,normal,scales.Ihs).event == :none
    reset = moving_boundary_transition(model,normal,prevfloat(scales.Ihs))
    @test reset.event == :retrap
    @test reset.state.mode == :superconducting
    @test reset.state.resistance == 0
    @test reset.resistance_correction == -normal.resistance
    @test moving_boundary_transition(model,normal,-prevfloat(scales.Ihs)).event == :retrap

    upper = moving_boundary_correct(model,MovingBoundaryState(:normal,2scales.Rnormal))
    @test upper.corrected
    @test upper.state.resistance == scales.Rnormal
    @test upper.resistance_correction == -scales.Rnormal
    @test moving_boundary_derivative(model,upper.state,2Isw) > 0
    lower = moving_boundary_correct(model,MovingBoundaryState(:normal,-3))
    @test lower.corrected
    @test lower.state.resistance == 0
    @test lower.resistance_correction == 3
    superconducting = moving_boundary_correct(model,MovingBoundaryState(:superconducting,3))
    @test superconducting.state.resistance == 0
    @test superconducting.resistance_correction == -3
    unchanged = moving_boundary_correct(model,normal)
    @test !unchanged.corrected
    @test unchanged.resistance_correction == 0
    @test unchanged.state.resistance == normal.resistance

    @test_throws ArgumentError MovingBoundaryNanowire(width=0)
    @test_throws ArgumentError MovingBoundaryNanowire(bath_temperature=10.5)
    @test_throws ArgumentError MovingBoundaryNanowire(regularizer=0)
    @test_throws ArgumentError MovingBoundaryNanowire(thermal_conductivity=-1)
    @test_throws ArgumentError MovingBoundaryNanowire(critical_current_density=Inf)
    @test_throws ArgumentError MovingBoundaryNanowire(critical_current_density=1e-300)
    @test_throws ArgumentError MovingBoundaryState(:unknown)
    @test_throws ArgumentError MovingBoundaryState(:normal,NaN)
    @test_throws ArgumentError moving_boundary_rate(model,Inf)
    @test_throws ArgumentError moving_boundary_rate(model,1e300)
    @test_throws ArgumentError moving_boundary_transition(model,sc,0;photon_current=NaN)
    @test_throws ArgumentError moving_boundary_derivative(model,MovingBoundaryState(:normal,-1),Isw)
    @test_throws ArgumentError moving_boundary_transition(model,MovingBoundaryState(:normal,2scales.Rnormal),Isw)
    @test_throws ArgumentError moving_boundary_derivative(model,MovingBoundaryState(:superconducting,1),0)
end
