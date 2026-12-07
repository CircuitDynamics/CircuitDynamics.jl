export Diode, DiodeModel

"""
    Diode(; saturation_current=1e-12, thermal_voltage=0.02585, ideality=1.0)

Shockley diode: `i(v) = saturation_current * expm1(v/(ideality*thermal_voltage))`.
There is no artificial voltage/exponential clipping. Unrepresentable current
or conductance raises `DomainError`; Newton trial points with such values are
rejected by the line search. This model has zero charge.
"""
struct Diode <: AbstractNonlinearDevice
    saturation_current::Float64
    thermal_voltage::Float64
    ideality::Float64
    function Diode(; saturation_current=1e-12, thermal_voltage=0.02585, ideality=1.0)
        is = _hb_real(saturation_current, "saturation_current"; minimum=0, strict=true)
        vt = _hb_real(thermal_voltage, "thermal_voltage"; minimum=0, strict=true)
        n = _hb_real(ideality, "ideality"; minimum=0, strict=true)
        isfinite(n*vt) && n*vt > 0 ||
            throw(ArgumentError("ideality*thermal_voltage must be finite and positive"))
        new(is, vt, n)
    end
end

function device_current(d::Diode, v::Real)
    z = _hb_device_value(v, "diode voltage") / (d.ideality*d.thermal_voltage)
    # Log scaling prevents intermediate exp(z) overflow when Is*exp(z) is finite.
    i = abs(z) < 1 ? d.saturation_current*expm1(z) :
        exp(log(d.saturation_current) + z) - d.saturation_current
    return _hb_device_value(i, "diode current")
end

function device_conductance(d::Diode, v::Real)
    scale = d.ideality*d.thermal_voltage
    z = _hb_device_value(v, "diode voltage") / scale
    g = exp(log(d.saturation_current) - log(scale) + z)
    return _hb_device_value(g, "diode conductance")
end

struct _DiodeKernel <: Function
    diode::Diode
    capacitance::Float64
    transit_time::Float64
end

function (k::_DiodeKernel)(y)
    v,i = y[1],y[2]
    c,tau = k.capacitance,k.transit_time
    current,g = device_current(k.diode,v),device_conductance(k.diode,v)
    return SVector(c*v+tau*current),SVector(current-i),
        SMatrix{1,2,Float64}(c+tau*g,0.0),SMatrix{1,2,Float64}(g,-1.0)
end

"""
    _pnjlim(vnew, vold, vt, vcrit) -> v

SPICE3 `pnjlim` junction-voltage limiting: a forward step above the critical
voltage `vcrit` that changes the junction voltage by more than `2vt` is replaced
by a logarithmic step, so the exponential current cannot overflow or overshoot.
Small steps and steps below `vcrit` are returned unchanged.
"""
function _pnjlim(vnew::Float64, vold::Float64, vt::Float64, vcrit::Float64)
    if vnew > vcrit && abs(vnew-vold) > 2vt
        if vold > 0
            arg = 1+(vnew-vold)/vt
            return arg > 0 ? vold+vt*log(arg) : vcrit
        end
        return vt*log(vnew/vt)
    end
    return vnew
end

"""SPICE critical junction voltage `nVt*log(nVt/(√2*Is))`."""
_diode_vcrit(d::Diode) = (d.ideality*d.thermal_voltage)*
    log((d.ideality*d.thermal_voltage)/(sqrt(2)*d.saturation_current))

struct _DiodeLimiter <: Function
    vt::Float64
    vcrit::Float64
end
(l::_DiodeLimiter)(ynew, yold) =
    SVector(_pnjlim(Float64(ynew[1]),Float64(yold[1]),l.vt,l.vcrit),Float64(ynew[2]))

"""
Shockley diode using the existing unclipped Diode law. Optional charge is
`q(v)=capacitance*v + transit_time*device_current(d,v)`; its derivative is analytic.
No reverse breakdown, depletion-charge fit or noise is inferred. Newton steps of
the junction voltage are limited with SPICE `pnjlim` (see `limit_step!`).
"""
function DiodeModel(d::Diode=Diode(); capacitance=0.0, transit_time=0.0)
    c = _transient_real(capacitance,"diode capacitance";minimum=0)
    tau = _transient_real(transit_time,"transit time";minimum=0)
    kernel = _DiodeKernel(d,c,tau)
    energy_coefficients = [(k-1)/factorial(k) for k in 2:12]
    energy = function(y)
        v,scale = y[1],d.ideality*d.thermal_voltage
        z = v/scale
        # This series avoids cancellation in v*I-integral(I) near zero bias.
        diffusion = if abs(z)<0.1
            d.saturation_current*scale*z^2*first(_hb_polynomial(energy_coefficients,z))
        else
            (v-scale)*device_current(d,v)+d.saturation_current*v
        end
        c*v^2/2+tau*diffusion
    end
    vcrit = _diode_vcrit(d)
    limiter = isfinite(vcrit) ? _DiodeLimiter(d.ideality*d.thermal_voltage,vcrit) : nothing
    return BranchConstitutive([_nl_v(),_nl_i()],[_nl_i()],[_nl_q()],
        c>0 || tau>0 ? [1] : Int[],kernel; energy_kernel=energy,
        loss_kernel=y->y[1]*device_current(d,y[1]),energy=:passive,limit_kernel=limiter)
end
_catalog_diode(p) = DiodeModel(Diode(saturation_current=p["saturation_current"],
    thermal_voltage=p["thermal_voltage"],ideality=p["ideality"]);
    capacitance=p["capacitance"],transit_time=p["transit_time"])
