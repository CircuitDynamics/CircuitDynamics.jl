function _catalog_capacitor(p)
    MetaComponent("catalog_capacitor", ["p", "n"], "C1 p n {c}"; parameters=Dict("c" => p["c"]))
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_capacitor, :main, "capacitor";
    id="electrical.capacitor", version=1,
    description="Ideal positive lumped capacitor",
    capabilities=["td", "ac", "linear_hb"],
    validity="Positive finite SI capacitance; ideal lumped model without parasitics",
    energy="lumped_passive", noise="unsupported",
    parameters=[
        (name="c", unit="farad", default=1.0e-12, lower=0.0, strict_lower=true)],
    ports=[
        (name="branch", positive="p", negative="n")])
