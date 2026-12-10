using CircuitDynamics
using SuperconductingDevices
using Printf

if !isdefined(@__MODULE__, :NanowireCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "nanowires.jl"))
end
using .NanowireCircuits: ntron_circuits

"""
Illustrative thermal-gate surrogate experiment, including no-gate and
zero-coupling controls. This is n-tron-inspired, h-tron-like gating, not a
galvanic n-tron common-node model. Gate input is an electrical bias pulse: the
channel receives no prescribed resistance switch or direct current forcing.
"""
function ntron_demo()
    gate, channel, device, disconnected = ntron_circuits()
    time = collect(range(0,30e-9;length=601))
    gatepulse = CurrentPulse(2e-9,1e-9,25e-6)
    control = simulate_ntron(device,time)
    pulse = simulate_ntron(device,time;gate_pulses=[gatepulse],rtol=1e-6,
                           atol_current=1e-12,atol_temperature=1e-7)
    uncoupled = simulate_ntron(disconnected,time;gate_pulses=[gatepulse])
    @assert minimum(pulse.current[:,2]) < 0.1device.channel_bias_current
    @assert isapprox(pulse.current[end,2],device.channel_bias_current;rtol=1e-6)
    @assert uncoupled.current[:,2] ≈ control.current[:,2]
    @assert all(iszero,pulse.deposited_energy)
    @assert pulse.coupling_power[:,1] == -pulse.coupling_power[:,2]
    @assert maximum(abs.(pulse.energy_balance)) < 1e-21

    println("n-tron-inspired thermal-gate surrogate (NOT a galvanic n-tron topology)")
    println("Independent gate/channel branches share a reference return and a thermal link.")
    @printf("Gate increment %.3f μA; peak channel output %.4f mV\n",
            1e6gatepulse.amplitude,1e3maximum(pulse.output_voltage[:,2]))
    println("    t/ns   gate/μA channel/μA output/mV gate/K channel/K uncoupled/μA")
    for i in [1,41,42,45,51,61,81,121,201,401,601]
        @printf("%8.3f %9.4f %10.4f %9.4f %7.3f %9.3f %12.4f\n",
                1e9time[i],1e6pulse.current[i,1],1e6pulse.current[i,2],
                1e3pulse.output_voltage[i,2],pulse.temperature[i,1],
                pulse.temperature[i,2],1e6uncoupled.current[i,2])
    end
    @printf("Accepted steps %d; maximum energy-balance error %.3g J\n",
            pulse.metadata.accepted_steps,maximum(abs.(pulse.energy_balance)))
    println("In this independent-branch surrogate, no gate OR zero thermal coupling leaves the channel superconducting.")
    return (;gate,channel,device,gatepulse,control,pulse,uncoupled)
end

if abspath(PROGRAM_FILE) == @__FILE__
    ntron_demo()
end
