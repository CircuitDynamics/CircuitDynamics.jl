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
