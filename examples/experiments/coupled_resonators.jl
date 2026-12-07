module CoupledResonatorsExample

using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "circuits", "coupled_resonators.jl"))
using .CoupledResonatorCircuits: NETLIST_DIRECTORY, parameters, coupled_resonator_circuits,
    modal_drive, without_coupling, terminated_tanks

function modal_frequencies(inductance, capacitance, coupling)
    symmetric = inv(2pi * sqrt(inductance * capacitance))
    antisymmetric = inv(2pi * sqrt(inductance * (capacitance + 2coupling)))
    return (uncoupled=symmetric, symmetric=symmetric, antisymmetric=antisymmetric)
end

function analytic_admittance(frequency, resistance, inductance, capacitance, coupling)
    omega = 2pi * frequency
    diagonal = inv(resistance) + im * (omega * (capacitance + coupling) -
                                      inv(omega * inductance))
    off_diagonal = -im * omega * coupling
    return ComplexF64[diagonal off_diagonal; off_diagonal diagonal]
end

function local_peak(frequency, voltage, target)
    indices = findall(f -> abs(f - target) < 0.025target, frequency.hz)
    isempty(indices) && throw(ArgumentError("sweep does not cover the requested mode"))
    index = indices[argmax(abs2.(voltage[indices]))]
    return (frequency=frequency[index], voltage=abs(voltage[index]))
end

function main(; points=12001)
    passive, driven = coupled_resonator_circuits()
    r, l, c, cc = parameters(passive)
    modes = modal_frequencies(l, c, cc)
    frequency = Frequency(0.85modes.antisymmetric, 1.1modes.symmetric, points)
    single = modal_drive(driven, :single)
    current = only(e.ac for e in driven.elements if e.name == "idriveleft")
    ac = solve_ac(single, frequency)
    voltage = vcat(permutedims(node_voltage(ac, "left")),
                   permutedims(node_voltage(ac, "right")))
    reference = hcat((analytic_admittance(f, r, l, c, cc) \ [current, 0]
                      for f in frequency.hz)...)
    @assert maximum(abs, voltage - reference) / (abs(current) * r) < 1e-11
    low = local_peak(frequency, voltage[1, :], modes.antisymmetric)
    high = local_peak(frequency, voltage[1, :], modes.symmetric)

    for (mode, f0, sign) in ((:symmetric, modes.symmetric, 1),
                             (:antisymmetric, modes.antisymmetric, -1))
        result = solve_ac(modal_drive(driven, mode), Frequency([f0]))
        @assert isapprox(only(node_voltage(result, "left")), current * r; atol=1e-12)
        @assert isapprox(only(node_voltage(result, "right")), sign * current * r; atol=1e-12)
        @printf("%s forcing at %.6f MHz: Vleft = %.6f V, Vright = %+.6f V peak.\n",
                string(mode), f0 / 1e6, real(only(node_voltage(result, "left"))),
                real(only(node_voltage(result, "right"))))
    end
    decoupled = solve_ac(modal_drive(without_coupling(driven), :single),
                         Frequency([modes.uncoupled]))
    @assert isapprox(only(node_voltage(decoupled, "left")), current * r; atol=1e-12)
    @assert iszero(only(node_voltage(decoupled, "right")))

    dc = solve_dc(single)
    @assert all(iszero, node_voltage(dc, "left")) && all(iszero, node_voltage(dc, "right"))
    @assert only(branch_current(dc, "lleft")) == 1e-6
    @assert only(branch_current(dc, "lright")) == -1e-6
    harmonic = solve_harmonics(single, modes.symmetric, 4)
    fundamental = solve_ac(single, Frequency([modes.symmetric]))
    @assert isapprox(2node_voltage(harmonic, "left")[2],
                     only(node_voltage(fundamental, "left")); atol=1e-12)
    @assert all(iszero, node_voltage(harmonic, "left")[[1, 3, 4, 5]])

    network = netlist_network(passive, frequency)
    identity = Matrix{ComplexF64}(I, 2, 2)
    scale = Diagonal(inv.(sqrt.([p.z0 for p in passive.ports])))
    error = maximum(maximum(abs, network.s[:, :, k] -
                    (2scale * inv(analytic_admittance(f, r, l, c, cc) + scale^2) *
                     scale - identity)) for (k, f) in enumerate(frequency.hz))
    @assert error < 1e-12
    @assert ispassive(network) && isreciprocal(network)

    z0 = only(unique([p.z0 for p in passive.ports]))
    loaded = terminated_tanks(driven, z0)
    loaded_ac = solve_ac(loaded, frequency)
    loaded_reference = hcat(((analytic_admittance(f, r, l, c, cc) + identity / z0) \
                             [current, 0] for f in frequency.hz)...)
    @assert maximum(abs, node_voltage(loaded_ac, "left") - loaded_reference[1, :]) < 1e-11
    loaded_low = local_peak(frequency, node_voltage(loaded_ac, "left"), modes.antisymmetric)
    loaded_high = local_peak(frequency, node_voltage(loaded_ac, "left"), modes.symmetric)

    @printf("L = %.3g H, C = %.3g F, Ccouple = %.3g F; physical shunt R = %.0f ohm.\n",
            l, c, cc, r)
    @printf("Undamped modes: antisymmetric %.6f MHz; symmetric/uncoupled %.6f MHz.\n",
            modes.antisymmetric / 1e6, modes.symmetric / 1e6)
    @printf("Single-drive local |Vleft| peaks: %.6f MHz (%.6f V), %.6f MHz (%.6f V).\n",
            low.frequency / 1e6, low.voltage, high.frequency / 1e6, high.voltage)
    @printf("With physical %.0f-ohm loads: local peaks %.6f, %.6f MHz; R_eff = %.0f ohm.\n",
            z0, loaded_low.frequency / 1e6, loaded_high.frequency / 1e6,
            inv(inv(r) + inv(z0)))
    println("Local peaks include modal interference; do not identify them with undamped eigenfrequencies.")
    println("A 50-ohm matched load would overdamp these high-impedance tanks.")
    @printf("Decoupled limit at %.6f MHz: Vleft = %.6f V, Vright = 0 V.\n",
            modes.uncoupled / 1e6, abs(only(node_voltage(decoupled, "left"))))
    println("Signed DC currents: ILleft = +1 uA, ILright = -1 uA; both tank voltages are zero.")
    println("solve_harmonics keeps exact DC shorts and half-peak Fourier coefficients.")
    println("No retained-node HB reduction: ideal shunt L auxiliary blocks are singular at DC.")
    return (modes=modes, low=low, high=high, loaded_low=loaded_low, loaded_high=loaded_high)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    CoupledResonatorsExample.main()
end
