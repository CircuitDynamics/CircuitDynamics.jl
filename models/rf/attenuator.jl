export attenuator

"""Matched attenuator with nonnegative insertion loss in dB."""
function attenuator(f::Frequency, loss_db; z0=50, name="attenuator")
    losses = _frequency_values(loss_db, f)
    all(x -> isreal(x) && x >= 0, losses) || throw(ArgumentError("loss must be real and nonnegative"))
    z = _impedances(z0, 2, length(f))
    all(isreal, z) && z[1, :] == z[2, :] ||
        throw(ArgumentError("matched attenuator requires equal real reference impedances"))
    s = zeros(ComplexF64, 2, 2, length(f))
    for k in 1:length(f)
        s[1, 2, k] = s[2, 1, k] = 10.0^(-losses[k] / 20)
    end
    return Network(f, s; z0=z, name)
end

function _catalog_attenuator(p)
    D = p["amplitude"] .* [0.0 1.0; 1.0 0.0]
    RealMultiport(zeros(0, 0), zeros(0, 0), zeros(0, 2), zeros(2, 0), D,
        fill(p["z0"], 2); energy=p["amplitude"] == 1 ? :lossless : :passive)
end
