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
        SMatrix{2,3,Float64}(c,0.0,0.0,0.0,0.0,phi),
        SMatrix{2,3,Float64}(1/r,-1.0,-1.0,0.0,ic*cs,0.0))
end

"""
RCSJ: i=Ic*sin(delta)+v/R+C*vdot; v=phi_bar*deltadot.
Phase is an actual radian unknown, not a voltage proxy. Stationary DC/AC and
periodic HB select the stable zero-well branch |delta|<pi/2; HB is librating only.
TD can traverse phase wells. This is not a pumped gain/noise model.
"""
function JosephsonJunction(; phi_bar=REDUCED_FLUX_QUANTUM, kw...)
    (; critical_current, resistance, capacitance) = _declared_values(_RCSJ_PARAMETERS, kw)
    ic, r, c = critical_current, resistance, capacitance
    phi = _check_real(phi_bar,"reduced flux quantum";minimum=0,strict=true)
    phase = ConstitutiveQuantity("phase",:phase,:radian)
    kernel = _JosephsonKernel(ic,r,c,phi)
    return BranchConstitutive([_nl_v(),_nl_i(),phase],[_nl_i(),_nl_v()],
        [_nl_q(),_nl_flux()],c>0 ? [1,3] : [3],kernel;
        energy_kernel=y->c*y[1]^2/2+phi*ic*(1-cos(y[3])),
        loss_kernel=y->y[1]^2/r,energy=:passive,validity=:librating_phase)
end
_catalog_rcsj(p) = JosephsonJunction(critical_current=p["critical_current"],
    resistance=p["resistance"],capacitance=p["capacitance"])

# Librating-phase domain (stationary DC/AC and periodic HB select the stable
# zero-well branch; see `_branch_stationary_check` and friends).
function _branch_domain_check(::Val{:librating_phase}, kind::Symbol, m, args...)
    if kind == :stationary
        b, x = args
        y = b.map*x
        critical = constitutive_values(m,zeros(3)).df[1,3]
        abs(y[1]) <= 1e-12 && abs(y[3]) < π/2 && abs(y[2]) < critical*(1-128eps()) ||
            throw(ArgumentError("junction $(b.instance.name) requires zero voltage and stable zero-well phase |delta|<pi/2; specify a subcritical bias/guess"))
    elseif kind == :hb_problem
        c, b, values = args
        for e in c.netlist.elements
            e.kind == :V || continue
            a = _incidence(c.nodes,e.positive,e.negative,length(c.unknown_names))
            (a == b.map[1,:] || a == -b.map[1,:]) && !iszero(real(values[e.name][1])) &&
                throw(ArgumentError("imposed mean junction voltage requires phase winding; librating HB cannot represent it"))
        end
    elseif kind == :hb_solution
        b, state, samples = args
        y = b.map*samples
        critical = constitutive_values(m,zeros(3)).df[1,3]
        abs(real(dot(b.map[1,:],state[:,1]))) <= 1e-12 && maximum(abs,y[3,:]) < π &&
            abs(real(dot(b.map[2,:],state[:,1]))) < critical*(1-128eps()) ||
            throw(ArgumentError("HB junction trajectory leaves the zero phase well or has mean voltage; winding/running states unsupported"))
        abs(real(dot(b.map[3,:],state[:,1]))) < π/2 ||
            throw(ArgumentError("HB junction mean phase is on an unstable/out-of-well branch"))
    elseif kind == :multitone
        throw(ArgumentError("phase (Josephson) blocks are unsupported in multi-tone HB"))
    end
    return nothing
end

# Declared parameters (units, defaults, bounds): read by the constructor and
# the catalog declaration.
const _RCSJ_PARAMETERS = (
    critical_current=(unit="ampere", default=1.0e-6, lower=0, strict_lower=true),
    resistance=(unit="ohm", default=1000.0, lower=0, strict_lower=true),
    capacitance=(unit="farad", default=1.0e-12, lower=0))

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_rcsj, :main, "rcsj";
    id="nonlinear.josephson_rcsj", version=1,
    description="RCSJ with physical radian phase and reduced flux quantum",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Stationary stable zero-well subcritical bias; HB librating zero-well only. TD may traverse wells. No pumped gain/noise claim.",
    energy="passive", noise="unsupported",
    parameters=_parameter_table(_RCSJ_PARAMETERS),

    ports=[
        (name="branch", positive="p", negative="n")])
