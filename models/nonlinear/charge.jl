export NonlinearCapacitor

function _capacitor_current_charge(; capacitance, cubic=0.0, conductance=0.0)
    c = _transient_real(capacitance,"capacitance";minimum=0,strict=true)
    a = _transient_real(cubic,"cubic capacitance (F/V²)";minimum=0)
    g = _transient_real(conductance,"parallel leakage conductance";minimum=0)
    return CurrentChargeLaw(current=VoltagePolynomial(:current, [0.0, g]),
        charge=VoltagePolynomial(:charge, [0.0, c, 0.0, a/3]))
end

"""
Positive differential charge Q=C*v+alpha*v³/3, with energy C*v²/2+alpha*v⁴/4.
Optional parallel leakage is I=G*v (not ESR). The legacy constructor/catalog
parameters retain G=0; all numerical laws lower through CurrentChargeLaw.
"""
function NonlinearCapacitor(; capacitance=1e-12, cubic=0.0, conductance=0.0)
    return compile_current_charge(_capacitor_current_charge(; capacitance, cubic, conductance))
end
_catalog_nonlinear_capacitor(p) = NonlinearCapacitor(capacitance=p["capacitance"],cubic=p["cubic"])
