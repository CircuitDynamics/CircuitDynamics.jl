function _catalog_resistor(p)
    MetaComponent("catalog_resistor", ["p", "n"], "R1 p n {r}"; parameters=Dict("r" => p["r"]))
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_resistor, :main, "resistor";
    id="electrical.resistor", version=1,
    description="Ideal positive lumped resistor",
    capabilities=["td", "ac", "linear_hb"],
    validity="Positive finite SI resistance; ideal frequency-independent lumped model",
    energy="lumped_passive", noise="unsupported",
    parameters=[
        (name="r", unit="ohm", default=50.0, lower=0.0, strict_lower=true)],
    ports=[
        (name="branch", positive="p", negative="n")])
