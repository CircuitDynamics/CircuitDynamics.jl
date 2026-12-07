export SpiceJFET, SmoothSwitch, HystereticSwitch

# SPICE JFET level 1 (Shichman–Hodges): VTO BETA LAMBDA RD RS CGS CGD IS AREA.

struct _SpiceJFETKernel{HD,HS} end

@inline _jfet_di(::_SpiceJFETKernel{HD,HS}) where {HD,HS} = HD ? 4 : 1
@inline _jfet_si(::_SpiceJFETKernel{HD,HS}) where {HD,HS} = HS ? 4+HD : 3

@inline function _jfet_ids(vgst, vds, p)
    _dvalue(vgst) <= 0 && return zero(vgst)+zero(vds)
    betap = p.beta*(1+p.lambda*vds)
    _dvalue(vgst) >= _dvalue(vds) && return betap*vds*(2vgst-vds)
    return betap*vgst*vgst
end

@inline function (k::_SpiceJFETKernel{HD,HS})(y::SVector{L}, p) where {HD,HS,L}
    di, si = _jfet_di(k), _jfet_si(k)
    pol = p.pol
    vgs = pol*(y[2]-y[si])
    vgd = pol*(y[2]-y[di])
    vds = vgs-vgd
    igs = p.is*expm1(vgs/p.vt)+p.gmin*vgs
    igd = p.is*expm1(vgd/p.vt)+p.gmin*vgd
    id = _dvalue(vds) >= 0 ? _jfet_ids(vgs-p.vto, vds, p) : -_jfet_ids(vgd-p.vto, -vds, p)
    qgs = _spice_depletion(vgs, p.cgs, 1.0, 0.5)
    qgd = _spice_depletion(vgd, p.cgd, 1.0, 0.5)
    ird = HD ? (y[1]-y[di])/p.rd : zero(id)
    irs = HS ? (y[3]-y[si])/p.rs : zero(id)
    z = zero(id)+zero(igs)+zero(qgs)+zero(qgd)+zero(ird)
    f = _spice_rows(Val(L), z, ((2, pol*(igs+igd)), (si, -pol*igs), (di, -pol*igd),
        (di, pol*id), (si, -pol*id), (1, ird), (di, -ird), (3, irs), (si, -irs)))
    q = _spice_rows(Val(L), z, ((2, pol*(qgs+qgd)), (si, -pol*qgs), (di, -pol*qgd)))
    return q, f
end

struct _SpiceJFETLimiter{HD,HS} end
function (::_SpiceJFETLimiter{HD,HS})(yn, yo, p) where {HD,HS}
    k = _SpiceJFETKernel{HD,HS}()
    di, si = _jfet_di(k), _jfet_si(k)
    pol = p.pol
    vgs, vgso = pol*(yn[2]-yn[si]), pol*(yo[2]-yo[si])
    vgd, vgdo = pol*(yn[2]-yn[di]), pol*(yo[2]-yo[di])
    return SVector(_pnjlim(vgs, vgso, p.vt, p.vcrit), _pnjlim(vgd, vgdo, p.vt, p.vcrit))
end

"""
    SpiceJFET(; polarity=:njf, vto=-2, beta=1e-4, lambda=0, rd=0, rs=0, cgs=0,
              cgd=0, is=1e-14, area=1, gmin=1e-12)

SPICE level-1 JFET, terminals `(d, g, s)`, `polarity` `:njf`/`:pjf` (type
scaled like SPICE; `vto` is not sign flipped). Drain current `0` below
threshold, `β(1+λvds)·vds(2vgst - vds)` (linear) and `β(1+λvds)·vgst²`
(saturation), `β = beta·area`; gate junction diodes `is·area·(e^{v/Vt}-1) + gmin·v` (`gmin` = SPICE GMIN);
depletion charges with `cgs`, `cgd` (×area; `pb = 1`, `m = 0.5`, `fc = 0.5`).
`rd`, `rs` (÷area) add internal nodes. Gate junctions use SPICE `pnjlim`.
"""
function SpiceJFET(; polarity::Symbol=:njf, vto=-2.0, beta=1e-4, lambda=0.0, rd=0.0, rs=0.0,
                   cgs=0.0, cgd=0.0, is=1e-14, area=1.0, gmin=1e-12)
    polarity in (:njf, :pjf) || throw(ArgumentError("JFET polarity must be :njf or :pjf"))
    nonneg(name, v) = _spice_check(name, v; minimum=0)
    ar = _spice_check("area", area; minimum=0, strict=true)
    csat = _spice_check("is", is; minimum=0, strict=true)*ar
    p = (; pol=polarity == :njf ? 1.0 : -1.0, vt=_SPICE_VT, vto=_spice_check("vto", vto),
        beta=_spice_check("beta", beta; minimum=0, strict=true)*ar, lambda=nonneg("lambda", lambda),
        rd=nonneg("rd", rd)/ar, rs=nonneg("rs", rs)/ar, cgs=nonneg("cgs", cgs)*ar,
        cgd=nonneg("cgd", cgd)*ar, is=csat, vcrit=_spice_vcrit(_SPICE_VT, csat),
        gmin=nonneg("gmin", gmin))
    HD, HS = p.rd > 0, p.rs > 0
    k = _SpiceJFETKernel{HD,HS}()
    di, si = _jfet_di(k), _jfet_si(k)
    states = Tuple((name, :voltage) for (name, present) in (("d_int", HD), ("s_int", HS)) if present)
    pairs = polarity == :njf ? ((2, si), (2, di)) : ((si, 2), (di, 2))
    return TerminalDevice("spice.$polarity", ("d", "g", "s"), k; parameters=p, states,
        limiter=_SpiceJFETLimiter{HD,HS}(), limit_pairs=pairs, energy=:passive)
end
_catalog_spice_njf(p) = SpiceJFET(; polarity=:njf, (Symbol(k) => v for (k, v) in p)...)
_catalog_spice_pjf(p) = SpiceJFET(; polarity=:pjf, (Symbol(k) => v for (k, v) in p)...)

# ---------------------------------------------------------------------------
# Smooth voltage-controlled switch (SPICE S element without hysteresis).

@inline function _switch_blend(x)
    xv = _dvalue(x)
    xv <= -1 && return zero(x)
    xv >= 1 && return one(x)
    t = (x+1)/2
    return t*t*(3-2t)
end

"""
    SmoothSwitch(; ron=1, roff=1e12, vt=0, vh=0.1)

Smooth voltage-controlled switch, terminals `(p, n, cp, cn)`, defined with
`@device`. The conductance is interpolated geometrically (`log g`) between
`1/roff` and `1/ron` with a C¹ smoothstep of the control voltage `V(cp, cn)`:
exactly `1/roff` below `vt - vh`, exactly `1/ron` above `vt + vh` (`vh > 0`
is the transition half-width). The catalog id `spice.vswitch` uses it for
LTspice's smooth transition `vh < 0` (half-width `|vh|`); `vh ≥ 0` selects the
event-driven `HystereticSwitch`.
"""
@device SmoothSwitch(p, n, cp, cn; ron=1.0, roff=1e12, vt=0.0, vh=0.1) energy=:passive begin
    s = _switch_blend((V(cp, cn)-vt)/vh)
    g = exp(s*(log(roff)-log(ron))-log(roff))
    I(p, n) <= g*V(p, n)
end

# Mutable two-mode state of a hysteretic switch (`on`) and whether the TD
# engine has frozen the kernel to that mode (`frozen`, set only on the TD
# engine's private circuit copy).
mutable struct _SwitchMode
    on::Bool
    frozen::Bool
end

struct _HystSwitchKernel end

@inline function (::_HystSwitchKernel)(y::SVector{4}, p)
    vpn = y[1]-y[2]
    vc = y[3]-y[4]
    m = p.mode
    if m.frozen
        g = m.on ? 1/p.ron : 1/p.roff
        i = g*vpn
    else
        s = _switch_blend((vc-p.vt)/_switch_static_width(p))
        i = exp(s*(log(p.roff)-log(p.ron))-log(p.roff))*vpn
    end
    z = zero(i)
    return SVector(z, z, z, z), SVector(i, -i, z, z)
end

"""
    HystereticSwitch(; ron=1, roff=1e12, vt=0, vh=0, on=false)

SPICE/LTspice voltage-controlled switch `S` with hysteresis `vh ≥ 0`
(`spice.vswitch` with `vh ≥ 0`), terminals `(p, n, cp, cn)`. In transient
analysis it is a two-mode event device: conductance exactly
`1/ron` (on) or `1/roff` (off); it turns on when `V(cp,cn)` rises above
`vt + vh` and off when it falls below `vt - vh` (`vh = 0`: hard switch at
`vt`, the SPICE/LTspice default). The adaptive TD engine locates each
threshold crossing, steps exactly to it and restarts there; the initial mode
is the one consistent with the TD initial point (inside the hysteresis band:
`on`, default off as in SPICE). Static analyses (DC, AC, HB) have no history:
`vh > 0` uses the smooth geometric transition over `vt ± vh` of
`SmoothSwitch`; `vh = 0` (no memory, and DC Newton cannot follow a
conductance jump) uses the same transition over `vt ± 0.1 V` (the static
characteristic of the former default `vh = 0.1`). Only the transient switching
is hard.
"""
function HystereticSwitch(; ron::Real=1.0, roff::Real=1e12, vt::Real=0.0, vh::Real=0.0, on::Bool=false)
    r1, r0 = Float64(ron), Float64(roff)
    isfinite(r1) && r1 > 0 && isfinite(r0) && r0 > 0 ||
        throw(ArgumentError("switch ron and roff must be finite and positive"))
    t, h = Float64(vt), Float64(vh)
    isfinite(t) && isfinite(h) && h >= 0 ||
        throw(ArgumentError("HystereticSwitch needs finite vt and vh ≥ 0 (vh < 0: SmoothSwitch)"))
    return TerminalDevice("HystereticSwitch", ("p", "n", "cp", "cn"), _HystSwitchKernel();
        parameters=(; ron=r1, roff=r0, vt=t, vh=h, mode=_SwitchMode(on, false)), energy=:passive)
end

# Static (DC/AC/HB) transition half-width: the hysteresis band, or for the
# hard switch (`vh = 0`) the 0.1 V band of the former catalog default (DC
# Newton cannot follow a conductance jump; narrower bands lose robustness).
const _SWITCH_STATIC_HARD_WIDTH = 0.1
_switch_static_width(p) = p.vh > 0 ? p.vh : _SWITCH_STATIC_HARD_WIDTH

# SPICE/LTspice `vh`: < 0 requests a smooth transition over vt ± |vh| (LTspice);
# ≥ 0 is true hysteresis (event-driven in TD; `vh = 0` hard switch).
function _catalog_spice_vswitch(p)
    ron = _spice_check("ron", p["ron"]; minimum=0, strict=true)
    roff = _spice_check("roff", p["roff"]; minimum=0, strict=true)
    vh = _spice_check("vh", p["vh"])
    vt = _spice_check("vt", p["vt"])
    vh < 0 && return SmoothSwitch(; ron, roff, vt, vh=abs(vh))
    return HystereticSwitch(; ron, roff, vt, vh)
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_spice_njf, :semiconductor, "spice_njf";
    id="spice.njf", version=1,
    description="SPICE level-1 N-channel JFET",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Shichman-Hodges JFET with gate junctions (plus gmin) and depletion charges at 27 C; no noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="vto", unit="volt", default=-2.0),
        (name="beta", unit="ampere_per_volt_squared", default=0.0001, lower=0, strict_lower=true),
        (name="lambda", unit="per_volt", default=0.0, lower=0),
        (name="rd", unit="ohm", default=0.0, lower=0),
        (name="rs", unit="ohm", default=0.0, lower=0),
        (name="cgs", unit="farad", default=0.0, lower=0),
        (name="cgd", unit="farad", default=0.0, lower=0),
        (name="is", unit="ampere", default=1.0e-14, lower=0, strict_lower=true),
        (name="area", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["d", "g", "s"])

_declare_catalog!(_catalog_spice_pjf, :semiconductor, "spice_pjf";
    id="spice.pjf", version=1,
    description="SPICE level-1 P-channel JFET",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Shichman-Hodges JFET with gate junctions (plus gmin) and depletion charges at 27 C; no noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="vto", unit="volt", default=-2.0),
        (name="beta", unit="ampere_per_volt_squared", default=0.0001, lower=0, strict_lower=true),
        (name="lambda", unit="per_volt", default=0.0, lower=0),
        (name="rd", unit="ohm", default=0.0, lower=0),
        (name="rs", unit="ohm", default=0.0, lower=0),
        (name="cgs", unit="farad", default=0.0, lower=0),
        (name="cgd", unit="farad", default=0.0, lower=0),
        (name="is", unit="ampere", default=1.0e-14, lower=0, strict_lower=true),
        (name="area", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["d", "g", "s"])

_declare_catalog!(_catalog_spice_vswitch, :semiconductor, "spice_vswitch";
    id="spice.vswitch", version=1,
    description="Voltage-controlled switch (SPICE/LTspice S): event-driven hysteresis (vh >= 0) or smooth transition (vh < 0)",
    capabilities=["dc", "ac", "td", "hb"],
    validity="vh >= 0: two-mode switch (1/ron, 1/roff) with located threshold events vt+-vh in TD (vh = 0 hard switch), static analyses use the smooth vt+-vh transition (vh > 0) or the hard characteristic (vh = 0); vh < 0: log-conductance C1 smoothstep over vt+-|vh| in every analysis",
    energy="passive", noise="unsupported",
    parameters=[
        (name="ron", unit="ohm", default=1.0, lower=0, strict_lower=true),
        (name="roff", unit="ohm", default=1.0e12, lower=0, strict_lower=true),
        (name="vt", unit="volt", default=0.0),
        (name="vh", unit="volt", default=0.0)],
    terminals=["p", "n", "cp", "cn"])
