export SpiceDiode

# SPICE compact models as N-terminal `TerminalDevice`s. Each model
# is a typed kernel functor (optional series resistances select the number of
# internal nodes at construction), so evaluation is specialized and static.

"""Thermal voltage kT/q at the SPICE nominal temperature 27 °C (300.15 K)."""
const _SPICE_VT = 1.380649e-23*300.15/1.602176634e-19

# Sum of `(index, value)` contributions per local row, as an `SVector{L}`.
@inline _spice_sum(j, z, ::Tuple{}) = z
@inline _spice_sum(j, z, c::Tuple) =
    _spice_sum(j, first(c)[1] == j ? z+first(c)[2] : z, Base.tail(c))
@inline _spice_rows(::Val{L}, z, contributions::Tuple) where L =
    SVector{L}(ntuple(j -> _spice_sum(j, z, contributions), Val(L)))
@inline _spice_pos(x) = _dvalue(x) > 0 ? x : zero(x)

"""
SPICE depletion charge of a junction with zero-bias capacitance `cj0`, built-in
potential `vj` and grading `m < 1`; linearly extrapolated capacitance above
`fc*vj` (`fc = 0.5`), so charge and capacitance are continuous.
"""
@inline function _spice_depletion(v, cj0, vj, m, fc=0.5)
    iszero(cj0) && return zero(v)
    fcv = fc*vj
    if _dvalue(v) < fcv
        return cj0*vj*(1-(1-v/vj)^(1-m))/(1-m)
    end
    f1 = vj*(1-(1-fc)^(1-m))/(1-m)
    f2 = (1-fc)^(1+m)
    f3 = 1-fc*(1+m)
    return cj0*(f1+(f3*(v-fcv)+m/(2vj)*(v*v-fcv*fcv))/f2)
end

function _spice_check(name, value; minimum=-Inf, strict=false, upper=Inf)
    x = _transient_real(value, name; minimum, strict)
    x < upper || throw(ArgumentError("$name must be below $upper"))
    return x
end

# ---------------------------------------------------------------------------
# Diode (SPICE level 1): IS, N, RS, CJO, VJ, M, TT, BV, IBV, AREA.

struct _SpiceDiodeKernel{R} end

@inline function (::_SpiceDiodeKernel{R})(y::SVector{L}, p) where {R,L}
    a = R ? 3 : 1
    v = y[a]-y[2]
    id = _shockley_current(p.is, p.vte, v)+p.gmin*v
    p.bv > 0 && (id -= p.ibv*exp(-(v+p.bv)/p.vte))
    qd = p.tt*id+_spice_depletion(v, p.cjo, p.vj, p.m)
    z = zero(id)+zero(qd)
    if R
        ir = (y[1]-y[3])/p.rs
        f = _spice_rows(Val(L), z, ((1, ir), (3, -ir), (3, id), (2, -id)))
    else
        f = _spice_rows(Val(L), z, ((1, id), (2, -id)))
    end
    q = _spice_rows(Val(L), z, ((a, qd), (2, -qd)))
    return q, f
end

struct _SpiceDiodeLimiter{R} end
function (::_SpiceDiodeLimiter{R})(yn, yo, p) where R
    a = R ? 3 : 1
    vn, vo = yn[a]-yn[2], yo[a]-yo[2]
    if p.bv > 0 && vn < min(0.0, -p.bv+10p.vte)
        vr, vro = -(vn+p.bv), -(vo+p.bv)
        vl = _pnjlim(vr, vro, p.vte, p.vcrit)
        return SVector(vl == vr ? vn : -(vl+p.bv))
    end
    return SVector(_pnjlim(vn, vo, p.vte, p.vcrit))
end

"""
    SpiceDiode(; is=1e-14, n=1, rs=0, cjo=0, vj=1, m=0.5, tt=0, bv=0, ibv=1e-3, area=1, gmin=1e-12)

SPICE level-1 junction diode, terminals `(a, k)`. Current
`is*area*(exp(v/(n*Vt))-1) + gmin*v` with `Vt = kT/q` at 27 °C (`gmin`, SPICE
GMIN, is a conductance in parallel with the intrinsic junction; it is part of the
SPICE diffusion charge `tt*i` as in SPICE3); reverse breakdown
(`bv > 0`; `bv = 0` disables it) adds `-ibv*exp(-(v+bv)/(n*Vt))`, i.e. `-ibv`
at `v = -bv`. Charge `tt*i + q_depletion(cjo*area, vj, m)` (SPICE `fc = 0.5`
linearization). `rs > 0` adds the series resistance `rs/area` with an internal
anode node `a_int`. Newton steps use SPICE `pnjlim` (also in breakdown).
No temperature or noise model.
"""
function SpiceDiode(; is=1e-14, n=1.0, rs=0.0, cjo=0.0, vj=1.0, m=0.5, tt=0.0, bv=0.0,
                    ibv=1e-3, area=1.0, gmin=1e-12)
    ar = _spice_check("area", area; minimum=0, strict=true)
    csat = _spice_check("is", is; minimum=0, strict=true)*ar
    vte = _spice_check("n", n; minimum=0, strict=true)*_SPICE_VT
    r = _spice_check("rs", rs; minimum=0)/ar
    p = (; is=csat, vte, rs=r, cjo=_spice_check("cjo", cjo; minimum=0)*ar,
        vj=_spice_check("vj", vj; minimum=0, strict=true), m=_spice_check("m", m; minimum=0, upper=1),
        tt=_spice_check("tt", tt; minimum=0), bv=_spice_check("bv", bv; minimum=0),
        ibv=_spice_check("ibv", ibv; minimum=0, strict=true), vcrit=_spice_vcrit(vte, csat),
        gmin=_spice_check("gmin", gmin; minimum=0))
    R = r > 0
    return TerminalDevice("spice.diode", ("a", "k"), _SpiceDiodeKernel{R}(); parameters=p,
        states=R ? (("a_int", :voltage),) : (), limiter=_SpiceDiodeLimiter{R}(),
        limit_pairs=(R ? (3, 2) : (1, 2),), energy=:passive)
end
_catalog_spice_diode(p) = SpiceDiode(; (Symbol(k) => v for (k, v) in p)...)

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_spice_diode, :semiconductor, "spice_diode";
    id="spice.diode", version=1,
    description="SPICE level-1 junction diode with series resistance, junction capacitance and breakdown",
    capabilities=["dc", "ac", "td", "hb"],
    validity="Smooth exponential junction at 27 C; additive exponential breakdown; gmin in parallel with the junction; no temperature or noise",
    energy="passive", noise="unsupported",
    parameters=[
        (name="is", unit="ampere", default=1.0e-14, lower=0, strict_lower=true),
        (name="n", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="rs", unit="ohm", default=0.0, lower=0),
        (name="cjo", unit="farad", default=0.0, lower=0),
        (name="vj", unit="volt", default=1.0, lower=0, strict_lower=true),
        (name="m", unit="one", default=0.5, lower=0, upper=1, strict_upper=true),
        (name="tt", unit="second", default=0.0, lower=0),
        (name="bv", unit="volt", default=0.0, lower=0),
        (name="ibv", unit="ampere", default=0.001, lower=0, strict_lower=true),
        (name="area", unit="one", default=1.0, lower=0, strict_lower=true),
        (name="gmin", unit="siemens", default=1.0e-12, lower=0)],
    terminals=["a", "k"])
