export SpiceBJT

# Gummel–Poon BJT subset (SPICE): IS BF BR NF NR VAF VAR IKF IKR ISE NE ISC NC
# RB RE RC CJE VJE MJE CJC VJC MJC TF TR AREA. Terminals (c, b, e, s); the
# substrate has no modelled element (no CJS), it only completes the SPICE
# terminal list. Internal nodes c_int/b_int/e_int exist when rc/rb/re > 0.

struct _SpiceBJTKernel{HC,HB,HE} end

@inline _bjt_ci(::_SpiceBJTKernel{HC,HB,HE}) where {HC,HB,HE} = HC ? 5 : 1
@inline _bjt_bi(::_SpiceBJTKernel{HC,HB,HE}) where {HC,HB,HE} = HB ? 5+HC : 2
@inline _bjt_ei(::_SpiceBJTKernel{HC,HB,HE}) where {HC,HB,HE} = HE ? 5+HC+HB : 3

@inline function _bjt_currents(vbe, vbc, p)
    vt = p.vt
    cbe = p.is*expm1(vbe/(p.nf*vt))
    cbc = p.is*expm1(vbc/(p.nr*vt))
    cben = p.ise > 0 ? p.ise*expm1(vbe/(p.ne*vt)) : zero(cbe)
    cbcn = p.isc > 0 ? p.isc*expm1(vbc/(p.nc*vt)) : zero(cbc)
    q1 = 1/(1-p.ivaf*vbc-p.ivar*vbe)
    q2 = p.iikf*cbe+p.iikr*cbc
    qb = q1*(1+sqrt(1+4q2))/2
    ic = (cbe-cbc)/qb-cbc/p.br-cbcn
    ib = cbe/p.bf+cben+cbc/p.br+cbcn
    return ic, ib, cbe, cbc, qb
end

@inline function (k::_SpiceBJTKernel{HC,HB,HE})(y::SVector{L}, p) where {HC,HB,HE,L}
    ci, bi, ei = _bjt_ci(k), _bjt_bi(k), _bjt_ei(k)
    pol = p.pol
    vbe = pol*(y[bi]-y[ei])
    vbc = pol*(y[bi]-y[ci])
    ic, ib, cbe, cbc, qb = _bjt_currents(vbe, vbc, p)
    qbe = p.tf*cbe/qb+_spice_depletion(vbe, p.cje, p.vje, p.mje)
    qbc = p.tr*cbc+_spice_depletion(vbc, p.cjc, p.vjc, p.mjc)
    irc = HC ? (y[1]-y[ci])/p.rc : zero(ic)
    irb = HB ? (y[2]-y[bi])/p.rb : zero(ic)
    ire = HE ? (y[3]-y[ei])/p.re : zero(ic)
    gbe, gbc = p.gmin*vbe, p.gmin*vbc
    z = zero(ic)+zero(qbe)+zero(qbc)+zero(irc)
    f = _spice_rows(Val(L), z, ((ci, pol*ic), (bi, pol*ib), (ei, -pol*(ic+ib)),
        (bi, pol*(gbe+gbc)), (ei, -pol*gbe), (ci, -pol*gbc),
        (1, irc), (ci, -irc), (2, irb), (bi, -irb), (3, ire), (ei, -ire)))
    q = _spice_rows(Val(L), z, ((bi, pol*(qbe+qbc)), (ei, -pol*qbe), (ci, -pol*qbc)))
    return q, f
end

struct _SpiceBJTLimiter{HC,HB,HE} end
function (l::_SpiceBJTLimiter{HC,HB,HE})(yn, yo, p) where {HC,HB,HE}
    k = _SpiceBJTKernel{HC,HB,HE}()
    ci, bi, ei = _bjt_ci(k), _bjt_bi(k), _bjt_ei(k)
    pol = p.pol
    vbe, vbeo = pol*(yn[bi]-yn[ei]), pol*(yo[bi]-yo[ei])
    vbc, vbco = pol*(yn[bi]-yn[ci]), pol*(yo[bi]-yo[ci])
    return SVector(_pnjlim(vbe, vbeo, p.vt, p.vcrit), _pnjlim(vbc, vbco, p.vt, p.vcrit))
end

_spice_inverse(x) = x > 0 ? 1/x : 0.0

"""
    SpiceBJT(; polarity=:npn, is=1e-16, bf=100, br=1, nf=1, nr=1, vaf=0, var=0,
             ikf=0, ikr=0, ise=0, ne=1.5, isc=0, nc=2, rb=0, re=0, rc=0,
             cje=0, vje=0.75, mje=0.33, cjc=0, vjc=0.75, mjc=0.33, tf=0, tr=0, area=1,
             gmin=1e-12)

SPICE Gummel–Poon BJT subset with terminals `(c, b, e, s)` (`polarity` `:npn`
or `:pnp`). `vaf`, `var`, `ikf`, `ikr = 0` mean infinite (SPICE convention).
Transport current `(ibe - ibc)/qb` with `qb = q1 (1 + sqrt(1 + 4 q2))/2`,
`q1 = 1/(1 - vbc/vaf - vbe/var)`, `q2 = ibe/ikf + ibc/ikr`; base current
`ibe/bf + ise·(e^{vbe/(ne Vt)}-1) + ibc/br + isc·(e^{vbc/(nc Vt)}-1)`.
Charges `tf·ibe/qb + depletion(cje)` (b–e) and `tr·ibc + depletion(cjc)` (b–c).
`gmin` (SPICE GMIN) adds conductances in parallel with the b–e and b–c
junctions (SPICE folds them into the junction currents; here they are explicit
parallel conductances). Series `rb/re/rc` (constant, divided by `area`) add internal nodes. Newton
steps limit `vbe`, `vbc` with SPICE `pnjlim`. No substrate junction, no
quasi-saturation, temperature or noise; the substrate terminal is inert.
"""
function SpiceBJT(; polarity::Symbol=:npn, is=1e-16, bf=100.0, br=1.0, nf=1.0, nr=1.0,
                  vaf=0.0, var=0.0, ikf=0.0, ikr=0.0, ise=0.0, ne=1.5, isc=0.0, nc=2.0,
                  rb=0.0, re=0.0, rc=0.0, cje=0.0, vje=0.75, mje=0.33, cjc=0.0, vjc=0.75,
                  mjc=0.33, tf=0.0, tr=0.0, area=1.0, gmin=1e-12)
    polarity in (:npn, :pnp) || throw(ArgumentError("BJT polarity must be :npn or :pnp"))
    ar = _spice_check("area", area; minimum=0, strict=true)
    pos(name, v) = _spice_check(name, v; minimum=0, strict=true)
    nonneg(name, v) = _spice_check(name, v; minimum=0)
    csat = pos("is", is)*ar
    p = (; pol=polarity == :npn ? 1.0 : -1.0, vt=_SPICE_VT, is=csat, bf=pos("bf", bf),
        br=pos("br", br), nf=pos("nf", nf), nr=pos("nr", nr),
        ivaf=_spice_inverse(nonneg("vaf", vaf)), ivar=_spice_inverse(nonneg("var", var)),
        iikf=_spice_inverse(nonneg("ikf", ikf)*ar), iikr=_spice_inverse(nonneg("ikr", ikr)*ar),
        ise=nonneg("ise", ise)*ar, ne=pos("ne", ne), isc=nonneg("isc", isc)*ar, nc=pos("nc", nc),
        rb=nonneg("rb", rb)/ar, re=nonneg("re", re)/ar, rc=nonneg("rc", rc)/ar,
        cje=nonneg("cje", cje)*ar, vje=pos("vje", vje), mje=_spice_check("mje", mje; minimum=0, upper=1),
        cjc=nonneg("cjc", cjc)*ar, vjc=pos("vjc", vjc), mjc=_spice_check("mjc", mjc; minimum=0, upper=1),
        tf=nonneg("tf", tf), tr=nonneg("tr", tr), vcrit=_spice_vcrit(_SPICE_VT, csat),
        gmin=nonneg("gmin", gmin))
    HC, HB, HE = p.rc > 0, p.rb > 0, p.re > 0
    k = _SpiceBJTKernel{HC,HB,HE}()
    states = Tuple((name, :voltage) for (name, present) in
        (("c_int", HC), ("b_int", HB), ("e_int", HE)) if present)
    ci, bi, ei = _bjt_ci(k), _bjt_bi(k), _bjt_ei(k)
    pairs = polarity == :npn ? ((bi, ei), (bi, ci)) : ((ei, bi), (ci, bi))
    return TerminalDevice("spice.$polarity", ("c", "b", "e", "s"), k; parameters=p, states,
        limiter=_SpiceBJTLimiter{HC,HB,HE}(), limit_pairs=pairs, energy=:passive)
end
_catalog_spice_npn(p) = SpiceBJT(; polarity=:npn, (Symbol(k) => v for (k, v) in p)...)
_catalog_spice_pnp(p) = SpiceBJT(; polarity=:pnp, (Symbol(k) => v for (k, v) in p)...)

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_spice_npn, :semiconductor, "spice_npn";
    id="spice.npn", version=1,
    description="SPICE Gummel-Poon NPN transistor (subset)",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Gummel-Poon DC/charge subset at 27 C; gmin across b-e and b-c; no substrate junction, quasi-saturation, temperature or noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="is", unit="ampere", default=1.0e-16, lower=0, strict_lower=true),
        (name="bf", unit="one", default=100.0, lower=0, strict_lower=true),
        (name="br", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="nf", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="nr", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="vaf", unit="volt", default=0.0, lower=0),
        (name="var", unit="volt", default=0.0, lower=0),
        (name="ikf", unit="ampere", default=0.0, lower=0),
        (name="ikr", unit="ampere", default=0.0, lower=0),
        (name="ise", unit="ampere", default=0.0, lower=0),
        (name="ne", unit="one", default=1.5, lower=0, strict_lower=true),
        (name="isc", unit="ampere", default=0.0, lower=0),
        (name="nc", unit="one", default=2.0, lower=0, strict_lower=true),
        (name="rb", unit="ohm", default=0.0, lower=0),
        (name="re", unit="ohm", default=0.0, lower=0),
        (name="rc", unit="ohm", default=0.0, lower=0),
        (name="cje", unit="farad", default=0.0, lower=0),
        (name="vje", unit="volt", default=0.75, lower=0, strict_lower=true),
        (name="mje", unit="one", default=0.33, lower=0, upper=1, strict_upper=true),
        (name="cjc", unit="farad", default=0.0, lower=0),
        (name="vjc", unit="volt", default=0.75, lower=0, strict_lower=true),
        (name="mjc", unit="one", default=0.33, lower=0, upper=1, strict_upper=true),
        (name="tf", unit="second", default=0.0, lower=0),
        (name="tr", unit="second", default=0.0, lower=0),
        (name="area", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["c", "b", "e", "s"],
    required_terminals=3)

_declare_catalog!(_catalog_spice_pnp, :semiconductor, "spice_pnp";
    id="spice.pnp", version=1,
    description="SPICE Gummel-Poon PNP transistor (subset)",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Gummel-Poon DC/charge subset at 27 C; gmin across b-e and b-c; no substrate junction, quasi-saturation, temperature or noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="is", unit="ampere", default=1.0e-16, lower=0, strict_lower=true),
        (name="bf", unit="one", default=100.0, lower=0, strict_lower=true),
        (name="br", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="nf", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="nr", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="vaf", unit="volt", default=0.0, lower=0),
        (name="var", unit="volt", default=0.0, lower=0),
        (name="ikf", unit="ampere", default=0.0, lower=0),
        (name="ikr", unit="ampere", default=0.0, lower=0),
        (name="ise", unit="ampere", default=0.0, lower=0),
        (name="ne", unit="one", default=1.5, lower=0, strict_lower=true),
        (name="isc", unit="ampere", default=0.0, lower=0),
        (name="nc", unit="one", default=2.0, lower=0, strict_lower=true),
        (name="rb", unit="ohm", default=0.0, lower=0),
        (name="re", unit="ohm", default=0.0, lower=0),
        (name="rc", unit="ohm", default=0.0, lower=0),
        (name="cje", unit="farad", default=0.0, lower=0),
        (name="vje", unit="volt", default=0.75, lower=0, strict_lower=true),
        (name="mje", unit="one", default=0.33, lower=0, upper=1, strict_upper=true),
        (name="cjc", unit="farad", default=0.0, lower=0),
        (name="vjc", unit="volt", default=0.75, lower=0, strict_lower=true),
        (name="mjc", unit="one", default=0.33, lower=0, upper=1, strict_upper=true),
        (name="tf", unit="second", default=0.0, lower=0),
        (name="tr", unit="second", default=0.0, lower=0),
        (name="area", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["c", "b", "e", "s"],
    required_terminals=3)
