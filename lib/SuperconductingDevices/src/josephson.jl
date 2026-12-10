export JosephsonJunction, REDUCED_FLUX_QUANTUM

"""Reduced flux quantum `Φ₀/2π = ħ/2e` (Wb), relating Josephson phase and voltage (`v = Φ₀/2π · dδ/dt`)."""
const REDUCED_FLUX_QUANTUM = 2.067833848e-15/(2π)

struct _JosephsonKernel <: Function
    critical_current::Float64
    resistance::Float64
    capacitance::Float64
    phi_bar::Float64
end

function (k::_JosephsonKernel)(y)
    v,i,d = y[1],y[2],y[3]
    sn,cs = sincos(d)
    ic,r,c,phi = k.critical_current,k.resistance,k.capacitance,k.phi_bar
    return (SVector(c*v,phi*d),SVector(ic*sn+v/r-i,-v),
        SMatrix{2,3}(c,0.0,0.0,0.0,0.0,phi),
        SMatrix{2,3}(1/r,-1.0,-1.0,0.0,ic*cs,0.0))
end

"""
    JosephsonJunction(; critical_current=1e-6, resistance=1000, capacitance=1e-12,
                      phi_bar=REDUCED_FLUX_QUANTUM)

RCSJ: i=Ic*sin(delta)+v/R+C*vdot; v=phi_bar*deltadot.
Phase is an actual radian unknown, not a voltage proxy. Stationary DC/AC and
periodic HB select the stable zero-well branch |delta|<pi/2; HB is librating only.
TD can traverse phase wells. This is not a pumped gain/noise model.
"""
function JosephsonJunction(; phi_bar=REDUCED_FLUX_QUANTUM, kw...)
    (; critical_current, resistance, capacitance) = declared_values(_RCSJ_PARAMETERS, kw)
    ic, r, c = critical_current, resistance, capacitance
    phi = check_real(phi_bar,"reduced flux quantum";minimum=0,strict=true)
    phase = ConstitutiveQuantity("phase",:phase,:radian)
    kernel = _JosephsonKernel(ic,r,c,phi)
    return BranchConstitutive([_VOLTAGE,_CURRENT,phase],[_CURRENT,_VOLTAGE],
        [_CHARGE,_FLUX],c>0 ? [1,3] : [3],kernel;
        energy_kernel=y->c*y[1]^2/2+phi*ic*(1-cos(y[3])),
        loss_kernel=y->y[1]^2/r,energy=:passive,validity=:librating_phase)
end

# Backend-neutral description for external HB backends (`hb_backend_descriptor`).
function hb_backend_descriptor(m::BranchConstitutive{<:_JosephsonKernel})
    k = m.kernel
    return (; kind=:rcsj, critical_current=k.critical_current,
        resistance=k.resistance, capacitance=k.capacitance, phi_bar=k.phi_bar)
end

_catalog_rcsj(p) = JosephsonJunction(critical_current=p["critical_current"],
    resistance=p["resistance"],capacitance=p["capacitance"])

# Declared parameters (units, defaults, bounds): read by the constructor and
# the catalog declaration.
const _RCSJ_PARAMETERS = (
    critical_current=(unit="ampere", default=1.0e-6, lower=0, strict_lower=true),
    resistance=(unit="ohm", default=1000.0, lower=0, strict_lower=true),
    capacitance=(unit="farad", default=1.0e-12, lower=0))

# Catalog declaration (registered in `__init__`; see `write_model_catalog`).
_declare_catalog!(_catalog_rcsj, "rcsj";
    id="nonlinear.josephson_rcsj", version=1,
    description="RCSJ with physical radian phase and reduced flux quantum",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Stationary stable zero-well subcritical bias; HB librating zero-well only. TD may traverse wells. No pumped gain/noise claim.",
    energy="passive", noise="unsupported",
    parameters=parameter_table(_RCSJ_PARAMETERS),

    ports=[
        (name="branch", positive="p", negative="n")])
