module NetworkCircuits

using CircuitDynamics

function network_fixture(frequency)
    line = transmission_line(frequency, f -> 0.15 + 2pi * im * f / 2e8, 50, 0.02)
    filter = cascade(series_impedance(frequency, f -> 2pi * im * f * 1e-9),
                     shunt_admittance(frequency, f -> 2pi * im * f * 0.2e-12))
    network = cascade([line, attenuator(frequency, 3), filter])
    return (; line, filter, network)
end

end
