function _catalog_amplifier(p)
    g, pole = p["gain"], p["pole"]
    RealMultiport(ones(1, 1), fill(-pole, 1, 1), [pole 0.0], reshape([0.0, g], 2, 1),
        zeros(2, 2), fill(p["z0"], 2); energy=:external,
        storage=fill(2g^2/pole, 1, 1), supply=[g^2-1 0.0; 0.0 0.0],
        state_units=[:sqrt_watt])
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_amplifier, :main, "amplifier_lowpass";
    id="rf.amplifier.lowpass", version=1,
    description="Unilateral causal low-pass functional amplifier with explicit energy reservoir",
    capabilities=["td", "ac", "linear_hb"],
    validity="Illustrative S21=g*pole/(s+pole), S11=S12=S22=0; not a fitted transistor device",
    energy="external", noise="unsupported",
    parameters=[
        (name="gain", unit="one", default=2.0, lower=0.0, strict_lower=true),
        (name="pole", unit="radian_per_second", default=6.283185307179586e6, lower=0.0, strict_lower=true),
        (name="z0", unit="ohm", default=50.0, lower=0.0, strict_lower=true)],
    ports=[
        (name="input", positive="in_p", negative="in_n", reference="z0"),
        (name="output", positive="out_p", negative="out_n", reference="z0")])
