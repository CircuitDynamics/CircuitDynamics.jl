using CircuitDynamics
using LinearAlgebra

if !isdefined(@__MODULE__, :HarmonicBalanceCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "harmonic_balance.jl"))
end
using .HarmonicBalanceCircuits: hb_noise_circuit

f0, harmonics = 1e6, 5
grid = Frequency(collect(0:harmonics) .* f0)
linear, nonlinear = hb_noise_circuit(grid)
source = zeros(ComplexF64, 1, harmonics + 1)
source[1, 1] = 1e-3
source[1, 2] = 4e-3
problem = HBProblem(f0, harmonics, linear, source; devices=[nonlinear])
result = solve_hb(problem)

# Explicit current-coordinate forcing PSD. Positive harmonics have two quadratures.
current_psd = shot_noise_psd(1e-3)
quadratures = fill(current_psd / 2, 2harmonics + 1)
quadratures[1] = current_psd
forcing_covariance = Matrix(Diagonal(quadratures))
voltage_covariance = hb_covariance(result, forcing_covariance)
noise_module_covariance = linearized_covariance(hb_jacobian(result), forcing_covariance)
@assert voltage_covariance / current_psd ≈ noise_module_covariance / current_psd
println("DC voltage perturbation PSD: ", voltage_covariance[1, 1], " V^2/Hz")
println("Fundamental quadrature sum: ",
        voltage_covariance[2, 2] + voltage_covariance[3, 3], " V^2/Hz")
println("Harmonic coupling ratio: ",
        maximum(abs, voltage_covariance - Diagonal(diag(voltage_covariance))) /
        maximum(abs, voltage_covariance))
println("Forcing normalization is explicit; this is not a periodic device-noise generator.")
