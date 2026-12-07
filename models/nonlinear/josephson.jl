export JosephsonJunction, REDUCED_FLUX_QUANTUM

"""Reduced flux quantum `Φ₀/2π = ħ/2e` (Wb), relating Josephson phase and voltage (`v = Φ₀/2π · dδ/dt`)."""
const REDUCED_FLUX_QUANTUM = 2.067833848e-15/(2π)

"""
RCSJ: i=Ic*sin(delta)+v/R+C*vdot; v=phi_bar*deltadot.
Phase is an actual radian unknown, not a voltage proxy. Stationary DC/AC and
periodic HB select the stable zero-well branch |delta|<pi/2; HB is librating only.
TD can traverse phase wells. This is not a pumped gain/noise model.
"""
function JosephsonJunction(; critical_current=1e-6, resistance=1000.0,
                          capacitance=1e-12, phi_bar=REDUCED_FLUX_QUANTUM)
    ic = _transient_real(critical_current,"critical current";minimum=0,strict=true)
    r = _transient_real(resistance,"junction resistance";minimum=0,strict=true)
    c = _transient_real(capacitance,"junction capacitance";minimum=0)
    phi = _transient_real(phi_bar,"reduced flux quantum";minimum=0,strict=true)
    phase = ConstitutiveQuantity("phase",:phase,:radian)
    kernel = function(y)
        v,i,d = y[1],y[2],y[3]
        sn,cs = sincos(d)
        (SVector(c*v,phi*d),SVector(ic*sn+v/r-i,-v),
         SMatrix{2,3,Float64}(c,0.0,0.0,0.0,0.0,phi),
         SMatrix{2,3,Float64}(1/r,-1.0,-1.0,0.0,ic*cs,0.0))
    end
    return BranchConstitutive([_nl_v(),_nl_i(),phase],[_nl_i(),_nl_v()],
        [_nl_q(),_nl_flux()],c>0 ? [1,3] : [3],kernel;
        energy_kernel=y->c*y[1]^2/2+phi*ic*(1-cos(y[3])),
        loss_kernel=y->y[1]^2/r,energy=:passive,validity=:librating_phase)
end
_catalog_rcsj(p) = JosephsonJunction(critical_current=p["critical_current"],
    resistance=p["resistance"],capacitance=p["capacitance"])
