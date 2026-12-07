function _catalog_inductor(p)
    MetaComponent("catalog_inductor", ["p", "n"], "L1 p n {l}"; parameters=Dict("l" => p["l"]))
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_inductor, :main, "inductor";
    id="electrical.inductor", version=1,
    description="Ideal positive lumped inductor",
    capabilities=["td", "ac", "linear_hb"],
    validity="Positive finite SI inductance; ideal lumped model without parasitics",
    energy="lumped_passive", noise="unsupported",
    parameters=[
        (name="l", unit="henry", default=1.0e-6, lower=0.0, strict_lower=true)],
    ports=[
        (name="branch", positive="p", negative="n")])
