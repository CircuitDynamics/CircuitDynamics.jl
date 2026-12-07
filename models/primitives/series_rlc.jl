export SeriesRLC

"""Series RLC branch, with resistance in ohms, inductance in H and capacitance in F."""
struct SeriesRLC
    resistance::Float64
    inductance::Float64
    capacitance::Float64
    function SeriesRLC(resistance::Real, inductance::Real, capacitance::Real)
        r, l, c = Float64(resistance), Float64(inductance), Float64(capacitance)
        isfinite(r) && r >= 0 || throw(ArgumentError("resistance must be finite and nonnegative"))
        isfinite(l) && l > 0 || throw(ArgumentError("inductance must be finite and positive"))
        isfinite(c) && c > 0 || throw(ArgumentError("capacitance must be finite and positive"))
        new(r, l, c)
    end
end

function _catalog_series_rlc(p)
    MetaComponent("catalog_series_rlc", ["p", "n"], """
    XR p r catalog_resistor r={r}
    XL r c catalog_inductor l={l}
    XC c n catalog_capacitor c={c}
    """; parameters=Dict("r" => p["r"], "l" => p["l"], "c" => p["c"]))
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_series_rlc, :main, "series_rlc";
    id="electrical.series_rlc", version=1,
    description="Series RLC composite assembled from catalog meta primitives",
    capabilities=["td", "ac", "linear_hb"],
    validity="Positive finite SI R/L/C; no distributed or nonlinear effects",
    energy="lumped_passive", noise="unsupported",
    parameters=[
        (name="r", unit="ohm", default=20.0, lower=0.0, strict_lower=true),
        (name="l", unit="henry", default=0.001, lower=0.0, strict_lower=true),
        (name="c", unit="farad", default=1.0e-6, lower=0.0, strict_lower=true)],
    ports=[
        (name="branch", positive="p", negative="n")])
