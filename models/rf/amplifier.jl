function _catalog_amplifier(p)
    g, pole = p["gain"], p["pole"]
    RealMultiport(ones(1, 1), fill(-pole, 1, 1), [pole 0.0], reshape([0.0, g], 2, 1),
        zeros(2, 2), fill(p["z0"], 2); energy=:external,
        storage=fill(2g^2/pole, 1, 1), supply=[g^2-1 0.0; 0.0 0.0],
        state_units=[:sqrt_watt])
end
