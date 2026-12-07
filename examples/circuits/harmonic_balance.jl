module HarmonicBalanceCircuits

using CircuitDynamics

"""The existing 100-ohm shunt, linear capacitance and diode/charge branches."""
function harmonic_balance_circuit(f0, H)
    Y = zeros(ComplexF64, 1, 1, H+1)
    for k in 0:H
        Y[1, 1, k+1] = 1/100 + im*(2π*k*f0)*100e-12
    end
    devices = [
        HBBranch(Diode(; saturation_current=1e-8), 1),
        HBBranch(PolynomialDevice([0.0]; charge_coefficients=[0.0, 20e-12, 0.0, 5e-12]), 1),
    ]
    return (; Y, devices)
end

function hb_noise_circuit(grid)
    linear = matched(grid; z0=50)
    nonlinear = HBBranch(PolynomialDevice([0.0, 0.0, 0.0, 0.02]), 1)
    return (; linear, nonlinear)
end

end
