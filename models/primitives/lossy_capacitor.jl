export LossyCapacitor

"""
Capacitor with parallel leakage: i=G*v+d(C*v)/dt, C>0 and G>=0.
Energy is C*v²/2 and dissipated power G*v²; this is not series resistance,
frequency-dependent dielectric loss or dispersion.
"""
function LossyCapacitor(; capacitance=1e-12, conductance=1e-6)
    return compile_current_charge(_capacitor_current_charge(; capacitance, conductance))
end
_catalog_lossy_capacitor(p) = LossyCapacitor(capacitance=p["capacitance"], conductance=p["conductance"])

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_lossy_capacitor, :main, "lossy_capacitor";
    id="electrical.lossy_capacitor", version=1,
    description="Current-law capacitor with passive parallel leakage",
    capabilities=["dc", "ac", "td", "hb"],
    validity="i=G*v+d(C*v)/dt with C>0,G>=0. Parallel leakage only; not ESR or dielectric dispersion.",
    energy="passive", noise="unsupported",
    parameters=[
        (name="capacitance", unit="farad", default=1.0e-12, lower=0, strict_lower=true),
        (name="conductance", unit="siemens", default=1.0e-6, lower=0)],
    ports=[
        (name="branch", positive="p", negative="n")])
