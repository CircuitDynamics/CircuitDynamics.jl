export NonlinearCapacitor

function _capacitor_current_charge(; capacitance, cubic=0.0, conductance=0.0)
    c = _check_real(capacitance,"capacitance";minimum=0,strict=true)
    a = _check_real(cubic,"cubic capacitance (F/V²)";minimum=0)
    g = _check_real(conductance,"parallel leakage conductance";minimum=0)
    return CurrentChargeLaw(current=VoltagePolynomial(:current, [0.0, g]),
        charge=VoltagePolynomial(:charge, [0.0, c, 0.0, a/3]))
end

"""
Positive differential charge Q=C*v+alpha*v³/3, with energy C*v²/2+alpha*v⁴/4.
Optional parallel leakage is I=G*v (not ESR). The legacy constructor/catalog
parameters retain G=0; all numerical laws lower through CurrentChargeLaw.
"""
function NonlinearCapacitor(; conductance=0.0, kw...)
    (; capacitance, cubic) = _declared_values(_NONLINEAR_CAPACITOR_PARAMETERS, kw)
    return compile_current_charge(_capacitor_current_charge(; capacitance, cubic, conductance))
end
_catalog_nonlinear_capacitor(p) = NonlinearCapacitor(capacitance=p["capacitance"],cubic=p["cubic"])

# Declared parameters (units, defaults, bounds): read by the constructor and
# the catalog declaration.
const _NONLINEAR_CAPACITOR_PARAMETERS = (
    capacitance=(unit="farad", default=1.0e-12, lower=0, strict_lower=true),
    cubic=(unit="farad_per_volt_squared", default=0.0, lower=0))

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_nonlinear_capacitor, :main, "nonlinear_capacitor";
    id="nonlinear.capacitor", version=1,
    description="Positive differential nonlinear charge branch",
    capabilities=["dc", "ac", "td", "hb"],
    validity="q=C*v+alpha*v^3/3 with C>0 and alpha>=0; no hysteresis or events.",
    energy="lossless", noise="unsupported",
    parameters=_parameter_table(_NONLINEAR_CAPACITOR_PARAMETERS),

    ports=[
        (name="branch", positive="p", negative="n")])
