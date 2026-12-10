using CircuitDynamics
using SuperconductingDevices
using Printf

if !isdefined(@__MODULE__, :NanowireCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "nanowires.jl"))
end
using .NanowireCircuits: snspd_circuit

"""
An illustrative, deterministic compact-model optical-pulse experiment.
The effective thermal volume, material constants and near-critical bias below
are selected for demonstrating a pulse, not fitted to a measured SNSPD.
"""
function snspd_demo()
    wire, detector = snspd_circuit()
    time = collect(range(0,30e-9;length=601))
    energy = 6.62607015e-34*299792458/(1550e-9)
    optical = EnergyPulse(2e-9,5e-12,energy)
    control = simulate_snspd(detector,time)
    pulse = simulate_snspd(detector,time;photons=[optical],
                           rtol=1e-6,atol_current=1e-12,atol_temperature=1e-7)
    @assert minimum(pulse.current[:,1]) < 0.1detector.bias_current
    @assert isapprox(pulse.current[end,1],detector.bias_current;rtol=1e-6)
    @assert all(iszero,control.resistance)
    @assert pulse.deposited_energy[end,1] == energy
    @assert maximum(abs.(pulse.energy_balance)) < 1e-21

    println("SNSPD: illustrative parameters, heat-only optical deposition (not calibrated detection)")
    @printf("Absorbed pulse energy %.6g J; peak output %.4f mV; peak local T %.3f K\n",
            energy,1e3maximum(pulse.output_voltage),maximum(pulse.temperature))
    println("    t/ns    wire/μA    load/mV    local/K   control/μA")
    for i in [1,41,42,45,61,101,201,401,601]
        @printf("%8.3f %10.4f %10.4f %10.4f %12.4f\n",
                1e9time[i],1e6pulse.current[i,1],1e3pulse.output_voltage[i,1],
                pulse.temperature[i,1],1e6control.current[i,1])
    end
    @printf("Accepted steps %d; maximum energy-balance error %.3g J\n",
            pulse.metadata.accepted_steps,maximum(abs.(pulse.energy_balance)))

    frequency = Frequency(0,10,101;unit=:GHz)
    superconducting = nanowire_network(wire,frequency;current=detector.bias_current)
    normal = nanowire_network(wire,frequency;temperature=wire.critical_temperature)
    println("Frozen superconducting and normal two-port RF branches use the SAME immutable wire.")
    return (;wire,detector,optical,control,pulse,superconducting,normal)
end

if abspath(PROGRAM_FILE) == @__FILE__
    snspd_demo()
end
