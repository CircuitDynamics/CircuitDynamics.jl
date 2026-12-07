module CryogenicNoiseCircuits

using CircuitDynamics

"""
    cryogenic_noise_budget(frequency=Frequency(4, 8, 41; unit=:GHz);
                          bath_temperature=0.020, dump_temperature=4.0,
                          source_temperature=300.0)

A matched 20 dB attenuator feeds port 1 of a passive, imperfect circulator.
Port 2 faces the device; port 3 is terminated by a matched dump load. Forward
circulation amplitude is 0.9 and reverse leakage is 0.03. All thermal models
use the symmetrized Callen-Welton convention. The device's incident wave is
noiseless; its own load noise is not included.

Returns the connected two-port, its output PSD, and analytic contributions
from the source, attenuator, circulator and dump in W/Hz. Component temperatures
are uniform and static; the parameters are illustrative, not measured data.
"""
function cryogenic_noise_budget(frequency::Frequency=Frequency(4, 8, 41; unit=:GHz);
                                bath_temperature=0.020, dump_temperature=4.0,
                                source_temperature=300.0)
    bath = CallenWeltonNoise(bath_temperature)
    dump_model = CallenWeltonNoise(dump_temperature)
    source_model = CallenWeltonNoise(source_temperature)
    gain, forward, reverse = 0.01, 0.9, 0.03
    atten = NoiseNetwork(attenuator(frequency, 20; name="cold attenuator"), bath)
    circulation = ComplexF64[0 reverse forward; forward 0 reverse; reverse forward 0]
    circulator = NoiseNetwork(Network(frequency,
        repeat(reshape(circulation, 3, 3, 1), 1, 1, length(frequency));
        name="imperfect circulator"), bath)
    dump = NoiseNetwork(matched(frequency; name="dump load"), dump_model)
    terminated = connect(circulator, 3, dump, 1)
    network = cascade(atten, terminated)

    bath_density = thermal_noise_psd(bath, frequency)
    dump_density = thermal_noise_psd(dump_model, frequency)
    source_density = thermal_noise_psd(source_model, frequency)
    budget = (
        source=gain * forward^2 .* source_density,
        attenuator=(1 - gain) * forward^2 .* bath_density,
        circulator=(1 - forward^2 - reverse^2) .* bath_density,
        dump=reverse^2 .* dump_density,
    )
    output = output_noise_psd(network; source_model=source_model)
    return (; frequency, network, budget, output, source_model)
end

end
