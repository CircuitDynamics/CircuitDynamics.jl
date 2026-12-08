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
    function Diode(; kw...)
        is, vt, n = _declared_values(_DIODE_LAW_PARAMETERS, kw)
        isfinite(n*vt) && n*vt > 0 ||
            throw(ArgumentError("ideality*thermal_voltage must be finite and positive"))
        new(is, vt, n)
    end
end

"""
Shockley junction current `is*(exp(v/nvt)-1)`, the one diode law shared by
`Diode`, `DiodeModel` (`nonlinear.diode`), `SpiceDiode` (`spice.diode`) and the
junctions of `SpiceBJT`, `SpiceJFET` and `SpiceMOSFET`.
`is*expm1(v/nvt)` (the SPICE form) while `exp(v/nvt)` is representable; beyond,
log scaling keeps the current finite when `is*exp(v/nvt)` is. Generic in `v`
(ForwardDiff duals).
"""
@inline function _shockley_current(is, nvt, v)
    z = v/nvt
    return _dvalue(z) < 709.0 ? is*expm1(z) : exp(log(is)+z)-is
end
"""Analytic derivative of `_shockley_current` with respect to `v`."""
@inline _shockley_conductance(is, nvt, v) = exp(log(is)-log(nvt)+v/nvt)

device_current(d::Diode, v::Real) = _hb_device_value(_shockley_current(d.saturation_current,
    d.ideality*d.thermal_voltage, _hb_device_value(v, "diode voltage")), "diode current")
device_conductance(d::Diode, v::Real) = _hb_device_value(_shockley_conductance(d.saturation_current,
    d.ideality*d.thermal_voltage, _hb_device_value(v, "diode voltage")), "diode conductance")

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

"""SPICE critical junction voltage `nVt*log(nVt/(√2*Is))`."""
_diode_vcrit(d::Diode) = _spice_vcrit(d.ideality*d.thermal_voltage, d.saturation_current)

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
    # Charge-free by default (the catalog `nonlinear.diode` declares 1 pF);
    # bounds from the declared table.
    spec = _NONLINEAR_DIODE_PARAMETERS
    c = _check_declared(:capacitance, spec.capacitance, capacitance)
    tau = _check_declared(:transit_time, spec.transit_time, transit_time)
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

# Declared parameters (units, defaults, bounds): read by the constructor and
# the catalog declaration.
const _DIODE_LAW_PARAMETERS = (
    saturation_current=(unit="ampere", default=1.0e-12, lower=0, strict_lower=true),
    thermal_voltage=(unit="volt", default=0.02585, lower=0, strict_lower=true),
    ideality=(unit="one", default=1.0, lower=0, strict_lower=true))
const _NONLINEAR_DIODE_PARAMETERS = (; _DIODE_LAW_PARAMETERS...,
    capacitance=(unit="farad", default=1.0e-12, lower=0),
    transit_time=(unit="second", default=0.0, lower=0))

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_diode, :main, "diode";
    id="nonlinear.diode", version=1,
    description="Unclipped Shockley diode with linear and diffusion charge",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Smooth finite exponential regime; no breakdown or depletion fitting. Charge=C*v+tau*i(v).",
    energy="passive", noise="unsupported",
    parameters=_parameter_table(_NONLINEAR_DIODE_PARAMETERS),

    ports=[
        (name="branch", positive="p", negative="n")])
