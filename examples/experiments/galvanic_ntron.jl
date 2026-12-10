using CircuitDynamics
using SuperconductingDevices
using Printf

if !isdefined(@__MODULE__, :NanowireCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "nanowires.jl"))
end
using .NanowireCircuits: galvanic_ntron_circuit

function galvanic_ntron_demo()
    device = galvanic_ntron_circuit()
    time = range(0, 40e-9; length=801)
    control = simulate_ntron(device, time)
    trace = simulate_ntron(device, time; gate_pulses=[CurrentPulse(2e-9, 1e-9, 25e-6)],
                            rtol=1e-6, atol_current=1e-12, atol_temperature=1e-7)
    @assert trace.metadata.source_current ≈ vec(sum(trace.current; dims=2))
    @assert maximum(abs, trace.energy_balance) < 1e-21
    @assert maximum(trace.output_voltage[:, 2]) > 1e-3
    @assert all(iszero, control.resistance)
    frozen = nanowire_network(device, Frequency(1, 10, 101; unit=:GHz);
                               gate_current=0, drain_current=device.channel_bias_current)
    @assert size(frozen.s) == (3, 3, 101)
    println("Conserved three-terminal galvanic n-tron reduction; illustrative, not calibrated")
    @printf("Peak drain readout %.4f mV; maximum balance error %.3g J\n",
            1e3*maximum(trace.output_voltage[:, 2]), maximum(abs, trace.energy_balance))
    println("Gate and drain currents sum in the source; triggering persists with thermal coupling = 0.")
    println("The frozen three-port RF model uses the same segment laws but excludes thermal feedback.")
    return (; device, control, trace, frozen)
end

if abspath(PROGRAM_FILE) == @__FILE__
    galvanic_ntron_demo()
end
