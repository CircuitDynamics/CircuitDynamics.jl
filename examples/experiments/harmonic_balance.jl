using CircuitDynamics
using LinearAlgebra
using Printf

if !isdefined(@__MODULE__, :HarmonicBalanceCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "harmonic_balance.jl"))
end
using .HarmonicBalanceCircuits: harmonic_balance_circuit

f0, H = 1e6, 9
Y, devices = harmonic_balance_circuit(f0, H)
source = zeros(ComplexF64, 1, H+1)
source[1, 1] = 0.003
source[1, 2] = 0.0008-0.0003im
source[1, 3] = 0.0001im
problem = HBProblem(f0, H, Y, source; devices)
workspace = HBWorkspace(problem)
result = solve_hb(problem; workspace, atol=1e-13, rtol=1e-10)
@assert result.converged && result.residual_norm <= result.tolerance
@printf("Converged in %d Newton steps; residual %.3e A\n", result.iterations, result.residual_norm)
for k in 0:H
    v = result.voltage[1, k+1]
    @printf("%2d MHz: % .6e %+.6ei V (Fourier coefficient)\n", k, real(v), imag(v))
end

# Increase the integration grid independently of the operating-point grid.
dense_workspace = HBWorkspace(problem; samples=2049)
dense_residual = hb_residual(problem, result.voltage; workspace=dense_workspace)
@assert maximum(abs, dense_residual) < 1e-10
@printf("Dense-grid residual: %.3e A\n", maximum(abs, dense_residual))
times = collect(range(0.0, 1/f0; length=501))
waveform = hb_waveform(result, times)
@printf("Voltage range: %.6f to %.6f V\n", minimum(waveform), maximum(waveform))

# Perturb the fundamental source and inspect the mixed harmonic response.
forcing = zeros(ComplexF64, 1, H+1)
forcing[1, 2] = 1e-6
response = hb_small_signal(result, forcing)
@printf("1 µA Fourier perturbation: ΔV1 = %.3e %+.3ei V, |ΔV2| = %.3e V\n",
        real(response[1, 2]), imag(response[1, 2]), abs(response[1, 3]))

# Explicit REAL-COORDINATE current covariance, not RF power-wave W/Hz.
coordinate_count = length(hb_coordinates(result.voltage))
forcing_covariance = zeros(coordinate_count, coordinate_count)
forcing_covariance[2, 2] = 1e-18
forcing_covariance[3, 3] = 1e-18
voltage_covariance = hb_covariance(result, forcing_covariance)
@printf("Fundamental coefficient quadrature standard deviations: %.3e, %.3e V\n",
        sqrt(voltage_covariance[2, 2]), sqrt(voltage_covariance[3, 3]))
