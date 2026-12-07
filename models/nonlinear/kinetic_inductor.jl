export KineticInductor

struct _KineticInductorKernel <: Function
    geometric::Float64
    kinetic::Float64
    current_scale::Float64
end

function (k::_KineticInductorKernel)(y)
    v,i = y[1],y[2]
    lg,lk,star = k.geometric,k.kinetic,k.current_scale
    return SVector((lg+lk)*i+lk*i*(i/star)^2/3),SVector(-v),
        SMatrix{1,2,Float64}(0.0,lg+lk*(1+(i/star)^2)),SMatrix{1,2,Float64}(-1.0,0.0)
end

function _kinetic_from_flux(k::_KineticInductorKernel,flux)
    total = k.geometric+k.kinetic
    fraction = k.kinetic/total
    current = if iszero(fraction)
        flux/total
    else
        root = sqrt(fraction)
        2k.current_scale/root*sinh(asinh(1.5root*flux/(total*k.current_scale))/3)
    end
    slope = inv(total+k.kinetic*(current/k.current_scale)^2)
    energy = total*current^2/2+k.kinetic*current^2*(current/k.current_scale)^2/4
    all(isfinite,(current,slope,energy)) && slope>0 ||
        throw(DomainError(flux,"kinetic flux inversion overflowed"))
    return (; current,slope,energy)
end

"""
Kinetic flux law with separate geometric and kinetic inductances:
Ldiff=Lgeo+Lkin*(1+(i/Istar)^2), flux=(Lgeo+Lkin)*i+Lkin*i^3/(3Istar²).
Energy is (Lgeo+Lkin)*i²/2+Lkin*i⁴/(4Istar²), so dE/di=i*Ldiff.
"""
function KineticInductor(; geometric_inductance=1e-9, kinetic_inductance=1e-9,
                         current_scale=1e-3)
    lg = _transient_real(geometric_inductance,"geometric inductance";minimum=0)
    lk = _transient_real(kinetic_inductance,"kinetic inductance";minimum=0)
    lg+lk>0 && isfinite(lg+lk) || throw(ArgumentError("total inductance must be positive and finite"))
    star = _transient_real(current_scale,"current scale";minimum=0,strict=true)
    kernel = _KineticInductorKernel(lg,lk,star)
    return BranchConstitutive([_nl_v(),_nl_i()],[_nl_v()],[_nl_flux()],[2],kernel;
        energy_kernel=y->(lg+lk)*y[2]^2/2+lk*y[2]^2*(y[2]/star)^2/4,energy=:lossless)
end
_catalog_kinetic_inductor(p) = KineticInductor(geometric_inductance=p["geometric_inductance"],
    kinetic_inductance=p["kinetic_inductance"],current_scale=p["current_scale"])

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_kinetic_inductor, :main, "kinetic_inductor";
    id="nonlinear.kinetic_inductor", version=1,
    description="Positive differential kinetic flux law with distinct geometric and kinetic inductance",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Smooth cubic flux approximation, finite coordinates; not a distributed KTWPA or a heating model.",
    energy="lossless", noise="unsupported",
    parameters=[
        (name="geometric_inductance", unit="henry", default=1.0e-9, lower=0),
        (name="kinetic_inductance", unit="henry", default=1.0e-9, lower=0),
        (name="current_scale", unit="ampere", default=0.001, lower=0, strict_lower=true)],
    ports=[
        (name="branch", positive="p", negative="n")])
