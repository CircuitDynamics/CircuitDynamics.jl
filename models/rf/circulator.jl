function _catalog_circulator(p)
    P = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    RealMultiport(zeros(0, 0), zeros(0, 0), zeros(0, 3), zeros(3, 0), P,
        fill(p["z0"], 3); energy=:lossless)
end

function _catalog_circulator_lowpass(p)
    P = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    amplitude, pole = p["amplitude"], p["pole"]
    RealMultiport(Matrix{Float64}(I, 3, 3), -pole .* Matrix{Float64}(I, 3, 3),
        pole .* Matrix{Float64}(I, 3, 3), amplitude .* P, zeros(3, 3), fill(p["z0"], 3);
        energy=:passive, storage=(2amplitude^2/pole) .* Matrix{Float64}(I, 3, 3),
        state_units=fill(:sqrt_watt, 3))
end
