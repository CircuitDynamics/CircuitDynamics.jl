using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "..", "circuits", "cryogenic_noise.jl"))
using .CryogenicNoiseCircuits: cryogenic_noise_budget

function run_cryogenic_noise(; kwargs...)
    result = cryogenic_noise_budget(; kwargs...)
    k = argmin(abs.(result.frequency.hz .- 6e9))
    @printf("Cryogenic noise budget at %.3f GHz (symmetrized W/Hz)\n",
            result.frequency.hz[k] / 1e9)
    for (component, density) in pairs(result.budget)
        @printf("  %-12s %.6e\n", string(component), density[k])
    end
    @printf("  %-12s %.6e\n", "total", result.output[k])
    @printf("20 mK bath at 6 GHz: classical %.6e, Callen-Welton %.6e W/Hz\n",
            thermal_noise_psd(ThermalNoise(0.020), 6e9),
            thermal_noise_psd(CallenWeltonNoise(0.020), 6e9))
    println("The half-photon contribution is symmetrized noise, not emitted heat.")
    return result
end
