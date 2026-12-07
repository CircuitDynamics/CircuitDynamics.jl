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

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_attenuator, :main, "attenuator";
    id="rf.attenuator", version=1,
    description="Ideal real reciprocal matched attenuator; amplitude=1 is an exact thru",
    capabilities=["td", "ac", "linear_hb"],
    validity="Ideal memoryless matched real wave model at fixed real positive references",
    energy="passive", noise="unsupported",
    parameters=[
        (name="amplitude", unit="one", default=0.5, lower=0.0, upper=1.0),
        (name="z0", unit="ohm", default=50.0, lower=0.0, strict_lower=true)],
    ports=[
        (name="input", positive="in_p", negative="in_n", reference="z0"),
        (name="output", positive="out_p", negative="out_n", reference="z0")])
