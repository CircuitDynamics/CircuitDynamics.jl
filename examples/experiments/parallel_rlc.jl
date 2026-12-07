module ParallelRLCExample

using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "..", "circuits", "parallel_rlc.jl"))
using .ParallelRLCCircuits: NETLIST_DIRECTORY, parameters, parallel_rlc_circuits, terminated_tank

function characteristics(resistance, inductance, capacitance)
    omega0 = inv(sqrt(inductance * capacitance))
    bandwidth_omega = inv(resistance * capacitance)
    upper = (hypot(2omega0, bandwidth_omega) + bandwidth_omega) / (4pi)
    f0 = omega0 / (2pi)
    lower = f0^2 / upper
    return (f0=f0, q=omega0 * resistance * capacitance,
            bandwidth=bandwidth_omega / (2pi), lower=lower, upper=upper)
end

function analytic_impedance(frequency, resistance, inductance, capacitance)
    frequency == 0 && return zero(ComplexF64)
    omega = 2pi * frequency
    return inv(inv(resistance) + im * (omega * capacitance - inv(omega * inductance)))
end

function half_power_bandwidth(frequency, power)
    length(frequency) == length(power) || throw(DimensionMismatch("sweep lengths differ"))
    peak = argmax(power)
    threshold = power[peak] / 2
    low = findlast(i -> power[i] < threshold, 1:peak)
    high = findfirst(i -> power[i] < threshold, peak:length(power))
    (low === nothing || high === nothing) &&
        throw(ArgumentError("sweep must bracket both half-power crossings"))
    high += peak - 1
    crossing(i, j) = frequency[i] + (frequency[j] - frequency[i]) *
                    (threshold - power[i]) / (power[j] - power[i])
    lower, upper = crossing(low, low + 1), crossing(high - 1, high)
    return (lower=lower, upper=upper, bandwidth=upper - lower)
end

function main(; points=20001)
    passive, driven = parallel_rlc_circuits()
    r, l, c = parameters(passive)
    prediction = characteristics(r, l, c)
    frequency = Frequency(0.9prediction.f0, 1.1prediction.f0, points)
    ac = solve_ac(driven, frequency)
    current = only(e.ac for e in driven.netlist.elements if e.name == "idrive")
    impedance = node_voltage(ac, "tank") ./ current
    reference = [analytic_impedance(f, r, l, c) for f in frequency.hz]
    @assert maximum(abs, impedance - reference) / r < 1e-11
    measured = half_power_bandwidth(frequency.hz, abs2.(impedance))
    @assert isapprox(measured.bandwidth, prediction.bandwidth; rtol=2e-5)
    peak = argmax(abs2.(impedance))

    exact = solve_ac(driven, Frequency([prediction.lower, prediction.f0, prediction.upper]))
    @assert isapprox(abs2.(node_voltage(exact, "tank")) ./ abs2(current * r),
                     [0.5, 1.0, 0.5]; atol=1e-12)
    dc = solve_dc(driven)
    @assert iszero(only(node_voltage(dc, "tank")))
    @assert only(branch_current(dc, "lres")) == 1e-6
    harmonic = solve_harmonics(driven, prediction.f0, 4)
    @assert isapprox(node_voltage(harmonic, "tank")[2], current * r / 2; atol=1e-12)
    @assert all(iszero, node_voltage(harmonic, "tank")[[1, 3, 4, 5]])

    network = netlist_network(passive, frequency)
    z0 = only(passive.ports).z0
    expected_s = (reference .- z0) ./ (reference .+ z0)
    @assert maximum(abs, vec(network.s) - expected_s) < 1e-12
    @assert ispassive(network) && isreciprocal(network)
    loaded_r = inv(inv(r) + inv(z0))
    loaded = characteristics(loaded_r, l, c)
    terminated = terminated_tank(driven, z0)
    loaded_result = solve_ac(terminated, Frequency([prediction.f0]))
    @assert isapprox(only(node_voltage(loaded_result, "tank")), current * loaded_r; atol=1e-12)

    @printf("Parallel RLC: R = %.0f ohm, L = %.3g H, C = %.3g F\n", r, l, c)
    @printf("Current-drive |Z| peak: %.6f MHz, %.6f ohm (analytic f0: %.6f MHz)\n",
            frequency[peak] / 1e6, abs(impedance[peak]), prediction.f0 / 1e6)
    @printf("Unloaded Q: %.6f; half-power BW: %.6f MHz (analytic %.6f MHz)\n",
            prediction.q, measured.bandwidth / 1e6, prediction.bandwidth / 1e6)
    @printf("Exact half-power edges: %.6f, %.6f MHz\n",
            prediction.lower / 1e6, prediction.upper / 1e6)
    @printf("Adding a physical %.0f-ohm termination gives R_eff = %.6f ohm, Q = %.6f.\n",
            z0, loaded_r, loaded.q)
    @printf("Physically terminated peak voltage: %.9f V with the same 10 uA drive.\n",
            abs(only(node_voltage(loaded_result, "tank"))))
    println(".port alone does not load solve_ac; netlist_network uses matched wave loads.")
    @printf("Physical DC: Vtank = %.3g V; IL = %.3g A, ground-to-node source = +1 uA.\n",
            real(only(node_voltage(dc, "tank"))), real(only(branch_current(dc, "lres"))))
    @printf("AC peak voltage = %.6f V; fundamental Fourier coefficient = %.6f V.\n",
            abs(current * r), abs(node_voltage(harmonic, "tank")[2]))
    println("Use solve_harmonics here: retaining tank in HBProblem cannot eliminate its ideal L at DC.")
    return (prediction=prediction, measured=measured, loaded=loaded)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    ParallelRLCExample.main()
end
