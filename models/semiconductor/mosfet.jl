export SpiceMOSFET

# SPICE level-1 (Shichman–Hodges) MOSFET with Meyer-type gate charges.
# Parameters: VTO KP GAMMA PHI LAMBDA RD RS CBD CBS CGSO CGDO CGBO TOX W L M.

const _EPS_OX = 3.9*8.854187817e-12

struct _SpiceMOSKernel{HD,HS} end

@inline _mos_di(::_SpiceMOSKernel{HD,HS}) where {HD,HS} = HD ? 5 : 1
@inline _mos_si(::_SpiceMOSKernel{HD,HS}) where {HD,HS} = HS ? 5+HD : 3

# Threshold with body effect (type-scaled); SPICE tangent extension for vbs > 0.
@inline function _mos_von(vbs, p)
    sarg = _dvalue(vbs) <= 0 ? sqrt(p.phi-vbs) : max(zero(vbs), p.sqphi-vbs/(2p.sqphi))
    return p.vth0+p.gamma*(sarg-p.sqphi)
end

# Drain current for vds >= 0 (normal mode).
@inline function _mos_ids(vgst, vds, p)
    _dvalue(vgst) <= 0 && return zero(vgst)+zero(vds)
    clm = 1+p.lambda*vds
    if _dvalue(vgst) <= _dvalue(vds)
        return p.beta/2*vgst*vgst*clm
    end
    return p.beta*vds*(vgst-vds/2)*clm
end

# Meyer gate-bulk charge: dQ/du = Cox (u <= -phi), Cox*(-u)/phi (-phi < u < 0), 0.
@inline function _mos_qgb(u, p)
    uv = _dvalue(u)
    uv >= 0 && return zero(u)
    uv > -p.phi && return -p.cox*u*u/(2p.phi)
    return p.cox*(u+p.phi/2)
end

@inline function (k::_SpiceMOSKernel{HD,HS})(y::SVector{L}, p) where {HD,HS,L}
    di, si = _mos_di(k), _mos_si(k)
    pol = p.pol
    vgs = pol*(y[2]-y[si])
    vgd = pol*(y[2]-y[di])
    vbs = pol*(y[4]-y[si])
    vbd = pol*(y[4]-y[di])
    vgb = pol*(y[2]-y[4])
    vds = pol*(y[di]-y[si])
    vons, vond = _mos_von(vbs, p), _mos_von(vbd, p)
    ids = _dvalue(vds) >= 0 ? _mos_ids(vgs-vons, vds, p) : -_mos_ids(vgd-vond, -vds, p)
    # Intrinsic Meyer charges: d qgs/d vgs and d qgd/d vgd equal Meyer's Cgs/Cgd.
    a, b = _spice_pos(vgs-vons), _spice_pos(vgd-vond)
    s = a+b
    k23 = 2p.cox/3
    qgs = _dvalue(s) > 0 ? k23*a*a/s : zero(s)
    qgd = _dvalue(s) > 0 ? k23*b*b/s : zero(s)
    qgb = _mos_qgb(vgb-p.vth0, p)
    qgs += p.cgs*vgs
    qgd += p.cgd*vgd
    qgb += p.cgb*vgb
    qbd, qbs = p.cbd*vbd, p.cbs*vbs
    ibd, ibs = p.is*expm1(vbd/p.vt)+p.gmin*vbd, p.is*expm1(vbs/p.vt)+p.gmin*vbs
    ird = HD ? (y[1]-y[di])/p.rd : zero(ids)
    irs = HS ? (y[3]-y[si])/p.rs : zero(ids)
    z = zero(ids)+zero(qgs)+zero(qgd)+zero(qgb)+zero(qbd)+zero(ird)+zero(ibd)
    f = _spice_rows(Val(L), z, ((di, pol*ids), (si, -pol*ids),
        (4, pol*(ibd+ibs)), (di, -pol*ibd), (si, -pol*ibs),
        (1, ird), (di, -ird), (3, irs), (si, -irs)))
    q = _spice_rows(Val(L), z, ((2, pol*(qgs+qgd+qgb)), (si, -pol*(qgs+qbs)),
        (di, -pol*(qgd+qbd)), (4, pol*(qbd+qbs-qgb))))
    return q, f
end

struct _SpiceMOSLimiter{HD,HS} end
function (::_SpiceMOSLimiter{HD,HS})(yn, yo, p) where {HD,HS}
    k = _SpiceMOSKernel{HD,HS}()
    di, si = _mos_di(k), _mos_si(k)
    pol = p.pol
    vgs, vgso = pol*(yn[2]-yn[si]), pol*(yo[2]-yo[si])
    vds, vdso = pol*(yn[di]-yn[si]), pol*(yo[di]-yo[si])
    vbs, vbso = pol*(yn[4]-yn[si]), pol*(yo[4]-yo[si])
    von = _mos_von(vbso, p)
    vgd, vgdo = vgs-vds, vgso-vdso
    if vdso >= 0
        vgs2 = _fetlim(vgs, vgso, von)
        vds2 = _limvds(vgs2 == vgs ? vds : vgs2-vgd, vdso)
    else
        vgd2 = _fetlim(vgd, vgdo, von)
        vds2 = -_limvds(-(vgd2 == vgd ? vds : vgs-vgd2), -vdso)
        vgs2 = vgd2 == vgd && vds2 == vds ? vgs : vgd2+vds2
    end
    return SVector(pol*vgs2, pol*vds2, pol*_pnjlim(vbs, vbso, p.vt, p.vcrit))
end

"""
    SpiceMOSFET(; polarity=:nmos, vto=0, kp=2e-5, gamma=0, phi=0.6, lambda=0,
                rd=0, rs=0, cbd=0, cbs=0, cgso=0, cgdo=0, cgbo=0, tox=0,
                w=100e-6, l=100e-6, m=1, gmin=1e-12)

SPICE level-1 MOSFET, terminals `(d, g, s, b)`, `polarity` `:nmos`/`:pmos`
(PMOS uses SPICE's type-scaled convention: give `vto < 0`). With
`β = kp·w/l·m` and `vth = vto + γ(√(φ - vbs) - √φ)` (SPICE tangent extension for
`vbs > 0`): cutoff `0`, saturation `β/2·vgst²(1+λvds)`, triode
`β·vds(vgst - vds/2)(1+λvds)`; source/drain swap for `vds < 0`.

Charges (charge conserving, so usable in the `d q(x)/dt` DAE): gate–source and
gate–drain intrinsic charges `(2/3)Cox·a²/(a+b)` and `(2/3)Cox·b²/(a+b)`
(`a, b` = gate overdrive at source/drain, `Cox = ε_ox/tox·w·l·m`, `tox = 0`
disables them), whose self-derivatives are exactly Meyer's `Cgs`/`Cgd`; Meyer's
gate–bulk charge in depletion/accumulation as a function of `vgb - vto` (equal
to Meyer's `vgs - vth` at `vbs = 0`, and a true g–b charge otherwise); overlap `cgso·w`, `cgdo·w`,
`cgbo·l` (×m); constant bulk junction capacitances `cbd`, `cbs` (×m). Series
`rd`, `rs` (÷m) add internal nodes. Bulk–drain/bulk–source junction diodes use
the SPICE default saturation current `IS = 1e-14 A` (×m; the SPICE parameter set
has no `is`), each with `gmin` (SPICE GMIN) in parallel. Newton steps use SPICE `fetlim`/`limvds` and `pnjlim` on `vbs`.
Temperature and noise are not modelled. With
`tox > 0` and zero overlap capacitances the gate charge Jacobian loses rank in
cutoff; give overlap capacitances for transient analysis from such states.
"""
function SpiceMOSFET(; polarity::Symbol=:nmos, vto=0.0, kp=2e-5, gamma=0.0, phi=0.6, lambda=0.0,
                     rd=0.0, rs=0.0, cbd=0.0, cbs=0.0, cgso=0.0, cgdo=0.0, cgbo=0.0, tox=0.0,
                     w=100e-6, l=100e-6, m=1.0, gmin=1e-12)
    polarity in (:nmos, :pmos) || throw(ArgumentError("MOSFET polarity must be :nmos or :pmos"))
    nonneg(name, v) = _spice_check(name, v; minimum=0)
    pos(name, v) = _spice_check(name, v; minimum=0, strict=true)
    W, Lg, M = pos("w", w), pos("l", l), pos("m", m)
    t = nonneg("tox", tox)
    pol = polarity == :nmos ? 1.0 : -1.0
    ph = pos("phi", phi)
    p = (; pol, vth0=pol*_spice_check("vto", vto), beta=pos("kp", kp)*W/Lg*M,
        gamma=nonneg("gamma", gamma), phi=ph, sqphi=sqrt(ph), lambda=nonneg("lambda", lambda),
        rd=nonneg("rd", rd)/M, rs=nonneg("rs", rs)/M, cbd=nonneg("cbd", cbd)*M,
        cbs=nonneg("cbs", cbs)*M, cgs=nonneg("cgso", cgso)*W*M, cgd=nonneg("cgdo", cgdo)*W*M,
        cgb=nonneg("cgbo", cgbo)*Lg*M, cox=t > 0 ? _EPS_OX/t*W*Lg*M : 0.0,
        vt=_SPICE_VT, is=1e-14*M, vcrit=_spice_vcrit(_SPICE_VT, 1e-14*M), gmin=nonneg("gmin", gmin))
    HD, HS = p.rd > 0, p.rs > 0
    k = _SpiceMOSKernel{HD,HS}()
    states = Tuple((name, :voltage) for (name, present) in (("d_int", HD), ("s_int", HS)) if present)
    return TerminalDevice("spice.$polarity", ("d", "g", "s", "b"), k; parameters=p, states,
        limiter=_SpiceMOSLimiter{HD,HS}(), limit_pairs=((2, _mos_si(k)), (_mos_di(k), _mos_si(k)), (4, _mos_si(k))),
        energy=:passive)
end
_catalog_spice_nmos(p) = SpiceMOSFET(; polarity=:nmos, (Symbol(k) => v for (k, v) in p)...)
_catalog_spice_pmos(p) = SpiceMOSFET(; polarity=:pmos, (Symbol(k) => v for (k, v) in p)...)

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_spice_nmos, :semiconductor, "spice_nmos";
    id="spice.nmos", version=1,
    description="SPICE level-1 NMOS (Shichman-Hodges) with Meyer-type charges",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Level-1 square law; charge-conserving Meyer-type gate charges; bulk junction diodes with SPICE default IS and gmin; no temperature or noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="vto", unit="volt", default=0.0),
        (name="kp", unit="ampere_per_volt_squared", default=2.0e-5, lower=0, strict_lower=true),
        (name="gamma", unit="sqrt_volt", default=0.0, lower=0),
        (name="phi", unit="volt", default=0.6, lower=0, strict_lower=true),
        (name="lambda", unit="per_volt", default=0.0, lower=0),
        (name="rd", unit="ohm", default=0.0, lower=0),
        (name="rs", unit="ohm", default=0.0, lower=0),
        (name="cbd", unit="farad", default=0.0, lower=0),
        (name="cbs", unit="farad", default=0.0, lower=0),
        (name="cgso", unit="farad_per_meter", default=0.0, lower=0),
        (name="cgdo", unit="farad_per_meter", default=0.0, lower=0),
        (name="cgbo", unit="farad_per_meter", default=0.0, lower=0),
        (name="tox", unit="meter", default=0.0, lower=0),
        (name="w", unit="meter", default=0.0001, lower=0, strict_lower=true),
        (name="l", unit="meter", default=0.0001, lower=0, strict_lower=true),
        (name="m", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["d", "g", "s", "b"])

_declare_catalog!(_catalog_spice_pmos, :semiconductor, "spice_pmos";
    id="spice.pmos", version=1,
    description="SPICE level-1 PMOS (Shichman-Hodges) with Meyer-type charges",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Level-1 square law; charge-conserving Meyer-type gate charges; bulk junction diodes with SPICE default IS and gmin; no temperature or noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="vto", unit="volt", default=0.0),
        (name="kp", unit="ampere_per_volt_squared", default=2.0e-5, lower=0, strict_lower=true),
        (name="gamma", unit="sqrt_volt", default=0.0, lower=0),
        (name="phi", unit="volt", default=0.6, lower=0, strict_lower=true),
        (name="lambda", unit="per_volt", default=0.0, lower=0),
        (name="rd", unit="ohm", default=0.0, lower=0),
        (name="rs", unit="ohm", default=0.0, lower=0),
        (name="cbd", unit="farad", default=0.0, lower=0),
        (name="cbs", unit="farad", default=0.0, lower=0),
        (name="cgso", unit="farad_per_meter", default=0.0, lower=0),
        (name="cgdo", unit="farad_per_meter", default=0.0, lower=0),
        (name="cgbo", unit="farad_per_meter", default=0.0, lower=0),
        (name="tox", unit="meter", default=0.0, lower=0),
        (name="w", unit="meter", default=0.0001, lower=0, strict_lower=true),
        (name="l", unit="meter", default=0.0001, lower=0, strict_lower=true),
        (name="m", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["d", "g", "s", "b"])
