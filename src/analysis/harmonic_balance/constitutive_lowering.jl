# Sparse algebra over traced coordinates and analytic function atoms. Terms are
# canonicalized algebraically: recognition never depends on numerical samples.
const _HB_LOWERING_TERMS = 4096
const _HB_LOWERING_ORDER = 64

struct _HBLoweringTraceError <: Exception
    message::String
end
Base.showerror(io::IO, e::_HBLoweringTraceError) = print(io, e.message)

struct _HBLoweringExpr
    terms::Dict{Tuple,Float64}
    depth::Int
    nodes::Int
end
Base.isequal(a::_HBLoweringExpr, b::_HBLoweringExpr) = isequal(a.terms, b.terms)
Base.:(==)(a::_HBLoweringExpr, b::_HBLoweringExpr) = isequal(a, b)
Base.hash(a::_HBLoweringExpr, h::UInt) = hash(a.terms, h)

function _hb_lowering_expr(terms::Dict{Tuple,Float64})
    filter!(p -> !iszero(last(p)), terms)
    all(isfinite, values(terms)) ||
        throw(_HBLoweringTraceError("nonfinite arithmetic in the constitutive equation"))
    length(terms) <= _HB_LOWERING_TERMS ||
        throw(_HBLoweringTraceError("constitutive expansion exceeds the $_HB_LOWERING_TERMS-term budget"))
    depth, nodes = 1, 1
    for key in keys(terms), atom in key
        depth = max(depth, atom[1] == :var ? 1 : atom[2].depth+1)
        nodes += atom[1] == :var ? 1 : atom[2].nodes
        depth <= _HB_LOWERING_ORDER && nodes <= _HB_LOWERING_TERMS ||
            throw(_HBLoweringTraceError("constitutive expression exceeds the expansion budget"))
    end
    return _HBLoweringExpr(terms, depth, nodes)
end
_hb_lowering_expr(x::Real) = _hb_lowering_expr(
    iszero(x) ? Dict{Tuple,Float64}() : Dict{Tuple,Float64}(() => Float64(x)))
_hb_lowering_atom(a::Tuple) = _hb_lowering_expr(Dict{Tuple,Float64}((a,) => 1.0))
_hb_lowering_var(i::Int) = _hb_lowering_atom((:var, i))
_hb_lowering_constant(e::_HBLoweringExpr) = all(isempty, keys(e.terms))
_hb_lowering_offset(e::_HBLoweringExpr) = get(e.terms, (), 0.0)
_hb_lowering_without_offset(e::_HBLoweringExpr) =
    _hb_lowering_expr(Dict{Tuple,Float64}(k => v for (k,v) in e.terms if !isempty(k)))

function _hb_lowering_add(a::_HBLoweringExpr, b::_HBLoweringExpr, scale=1.0)
    terms = copy(a.terms)
    for (k,v) in b.terms
        terms[k] = get(terms, k, 0.0) + scale*v
    end
    return _hb_lowering_expr(terms)
end
function _hb_lowering_scale(a::_HBLoweringExpr, c::Real)
    return _hb_lowering_expr(Dict{Tuple,Float64}(k => v*c for (k,v) in a.terms))
end
function _hb_lowering_atom_less(a, b)
    isequal(a, b) && return false
    ha, hb = hash(a), hash(b)
    return ha == hb ? repr(a) < repr(b) : ha < hb
end
function _hb_lowering_mul(a::_HBLoweringExpr, b::_HBLoweringExpr)
    length(a.terms)*length(b.terms) <= _HB_LOWERING_TERMS ||
        throw(_HBLoweringTraceError("constitutive product exceeds the $_HB_LOWERING_TERMS-term budget"))
    terms = Dict{Tuple,Float64}()
    for (ka,va) in a.terms, (kb,vb) in b.terms
        length(ka)+length(kb) <= _HB_LOWERING_ORDER ||
            throw(_HBLoweringTraceError("constitutive polynomial exceeds degree $_HB_LOWERING_ORDER"))
        k = Tuple(sort!(collect((ka..., kb...)); lt=_hb_lowering_atom_less))
        terms[k] = get(terms, k, 0.0) + va*vb
    end
    return _hb_lowering_expr(terms)
end
function _hb_lowering_power(a::_HBLoweringExpr, n::Integer)
    abs(big(n)) <= _HB_LOWERING_ORDER ||
        throw(_HBLoweringTraceError("constitutive power exceeds the $_HB_LOWERING_ORDER-order budget"))
    _hb_lowering_constant(a) && return _hb_lowering_expr(_hb_lowering_offset(a)^n)
    n < 0 && return _hb_lowering_atom((:inv, _hb_lowering_power(a, -n)))
    result = _hb_lowering_expr(1)
    for _ in 1:n
        result = _hb_lowering_mul(result, a)
    end
    return result
end
function _hb_lowering_function(op::Symbol, a::_HBLoweringExpr)
    if _hb_lowering_constant(a)
        return _hb_lowering_expr(getfield(Base, op)(_hb_lowering_offset(a)))
    end
    return _hb_lowering_atom((op, a))
end

struct _HBLoweringNumber <: Real
    expr::_HBLoweringExpr
end
_HBLoweringNumber(x::Real) = _HBLoweringNumber(_hb_lowering_expr(x))
_HBLoweringNumber(x::_HBLoweringNumber) = x
Base.promote_rule(::Type{_HBLoweringNumber}, ::Type{<:Real}) = _HBLoweringNumber
Base.convert(::Type{_HBLoweringNumber}, x::Real) = _HBLoweringNumber(x)
Base.convert(::Type{_HBLoweringNumber}, x::_HBLoweringNumber) = x
Base.zero(::Type{_HBLoweringNumber}) = _HBLoweringNumber(0)
Base.one(::Type{_HBLoweringNumber}) = _HBLoweringNumber(1)
Base.zero(::_HBLoweringNumber) = zero(_HBLoweringNumber)
Base.one(::_HBLoweringNumber) = one(_HBLoweringNumber)

function _hb_lowering_number(a::_HBLoweringNumber)
    _hb_lowering_constant(a.expr) || throw(_HBLoweringTraceError(
        "state-dependent numeric conversion; keep the kernel generic in eltype(y)"))
    return _hb_lowering_offset(a.expr)
end
(::Type{T})(a::_HBLoweringNumber) where {T<:AbstractFloat} = T(_hb_lowering_number(a))
Base.Float64(a::_HBLoweringNumber) = _hb_lowering_number(a)
Base.float(a::_HBLoweringNumber) = _hb_lowering_number(a)
(::Type{T})(a::_HBLoweringNumber) where {T<:Integer} = T(_hb_lowering_number(a))
_dvalue(a::_HBLoweringNumber) = _hb_lowering_number(a)
Base.:+(a::_HBLoweringNumber) = a
Base.:-(a::_HBLoweringNumber) = _HBLoweringNumber(_hb_lowering_scale(a.expr, -1))
Base.:+(a::_HBLoweringNumber, b::_HBLoweringNumber) =
    _HBLoweringNumber(_hb_lowering_add(a.expr, b.expr))
Base.:-(a::_HBLoweringNumber, b::_HBLoweringNumber) =
    _HBLoweringNumber(_hb_lowering_add(a.expr, b.expr, -1))
Base.:*(a::_HBLoweringNumber, b::_HBLoweringNumber) =
    _HBLoweringNumber(_hb_lowering_mul(a.expr, b.expr))
function Base.:/(a::_HBLoweringNumber, b::_HBLoweringNumber)
    if _hb_lowering_constant(b.expr)
        return _HBLoweringNumber(_hb_lowering_scale(a.expr, inv(_hb_lowering_offset(b.expr))))
    end
    return _HBLoweringNumber(_hb_lowering_mul(a.expr, _hb_lowering_atom((:inv, b.expr))))
end
Base.inv(a::_HBLoweringNumber) = one(a)/a
Base.:^(a::_HBLoweringNumber, n::Integer) = _HBLoweringNumber(_hb_lowering_power(a.expr, n))
function Base.:^(a::_HBLoweringNumber, n::Real)
    isinteger(n) || throw(_HBLoweringTraceError("only integer powers are supported in constitutive lowering"))
    return a^Int(n)
end
Base.:^(a::_HBLoweringNumber, n::_HBLoweringNumber) = a^_hb_lowering_number(n)
Base.literal_pow(::typeof(^), a::_HBLoweringNumber, ::Val{n}) where {n} = a^n
Base.muladd(a::_HBLoweringNumber, b::_HBLoweringNumber, c::_HBLoweringNumber) = a*b+c
Base.fma(a::_HBLoweringNumber, b::_HBLoweringNumber, c::_HBLoweringNumber) = a*b+c
for op in (:sin, :cos, :exp)
    @eval Base.$op(a::_HBLoweringNumber) = _HBLoweringNumber(_hb_lowering_function($(QuoteNode(op)), a.expr))
end
Base.sincos(a::_HBLoweringNumber) = (sin(a), cos(a))
Base.expm1(a::_HBLoweringNumber) = exp(a)-1
Base.abs2(a::_HBLoweringNumber) = a*a
for op in (:log, :sqrt, :tan, :tanh, :sinh, :cosh, :atan, :asin, :acos,
           :log1p, :log10, :log2, :exp2, :exp10, :abs, :sign, :cbrt,
           :floor, :ceil, :round, :trunc, :sec, :csc, :cot, :asinh, :acosh, :atanh)
    @eval function Base.$op(a::_HBLoweringNumber)
        _hb_lowering_constant(a.expr) && return _HBLoweringNumber(Base.$op(_hb_lowering_number(a)))
        throw(_HBLoweringTraceError("unsupported state-dependent operation " * $(string(op)) *
            "; supported analytic operations are sin, cos, exp and integer powers"))
    end
end
for op in (:<, :<=, :isless, :(==), :isequal)
    @eval function Base.$op(a::_HBLoweringNumber, b::_HBLoweringNumber)
        _hb_lowering_constant(a.expr) && _hb_lowering_constant(b.expr) ||
            throw(_HBLoweringTraceError("state-dependent comparison/control flow; use a single analytic constitutive equation"))
        return Base.$op(_hb_lowering_number(a), _hb_lowering_number(b))
    end
end
for op in (:isfinite, :isnan, :isinf, :iszero, :signbit)
    @eval function Base.$op(a::_HBLoweringNumber)
        _hb_lowering_constant(a.expr) || throw(_HBLoweringTraceError(
            "state-dependent " * $(string(op)) * " test/control flow is unsupported"))
        return Base.$op(_hb_lowering_number(a))
    end
end
for op in (:min, :max)
    @eval Base.$op(a::_HBLoweringNumber, b::_HBLoweringNumber) =
        _HBLoweringNumber(Base.$op(_hb_lowering_number(a), _hb_lowering_number(b)))
end

_hb_lowering_output(x::_HBLoweringNumber) = x.expr
_hb_lowering_output(x::Real) = _hb_lowering_expr(x)
function _hb_lowering_trace(kernel, inputs, context)
    applicable(kernel, inputs) || throw(ArgumentError(
        "$context cannot be lowered to JC: the kernel needs a method generic in eltype(y)"))
    try
        return kernel(inputs)
    catch e
        e isa _HBLoweringTraceError || rethrow()
        throw(ArgumentError("$context cannot be lowered to JC: $(e.message)"))
    end
end
_hb_lowering_inputs(n) = SVector{n}(ntuple(i -> _HBLoweringNumber(_hb_lowering_var(i)), n))

function _hb_lowering_depends(e::_HBLoweringExpr, variable::Int)
    return any(k -> any(a -> a[1] == :var ? a[2] == variable :
        _hb_lowering_depends(a[2], variable), k), keys(e.terms))
end
_hb_lowering_linear(e::_HBLoweringExpr, variable::Int) =
    get(e.terms, ((:var, variable),), 0.0)
function _hb_lowering_remove_linear(e::_HBLoweringExpr, variable::Int)
    terms = copy(e.terms)
    delete!(terms, ((:var, variable),))
    return _hb_lowering_expr(terms)
end
function _hb_lowering_only(e::_HBLoweringExpr, variable::Int)
    return all(k -> all(a -> a[1] == :var ? a[2] == variable :
        _hb_lowering_only(a[2], variable), k), keys(e.terms))
end
_hb_lowering_require(ok, message) = ok || throw(ArgumentError("JC constitutive lowering: $message"))
function _hb_lowering_linear_only(e::_HBLoweringExpr, variable::Int, message)
    _hb_lowering_require(isempty(_hb_lowering_remove_linear(e, variable).terms), message)
    return _hb_lowering_linear(e, variable)
end
function _hb_lowering_nonnegative(value, name)
    _hb_lowering_require(isfinite(value) && value >= 0, "$name must be finite and nonnegative")
    return value
end
function _hb_lowering_inductive(relation, variable; phase_index=nothing, phi_bar=nothing,
                                conductance=0.0, capacitance=0.0, inverse=true)
    _hb_lowering_require(_hb_lowering_only(relation, variable),
        "the inductive relation depends on voltage or an extra state")
    series = _hb_lowering_series(relation, 1)
    if inverse && !iszero(series[1])
        relation = _hb_lowering_add(relation, _hb_lowering_expr(-series[1]))
        series[1] = 0.0
    end
    _hb_lowering_require(iszero(series[1]), "current/flux offsets in the inductive relation are unsupported")
    slope = series[2]
    _hb_lowering_require(isfinite(slope) && slope > 0,
        "the inductive relation must have a finite positive small-signal slope")
    inductance = inverse ? slope : phi_bar/slope
    _hb_lowering_require(isfinite(inductance) && inductance > 0,
        "the small-signal inductance must be finite and positive")
    return (; kind=:inductive, phase_index, phi_bar, inductance,
        conductance=_hb_lowering_nonnegative(conductance, "conductance"),
        capacitance=_hb_lowering_nonnegative(capacitance, "capacitance"),
        relation, inverse)
end
function _hb_lowering_admittance(conductance, capacitance)
    return (; kind=:admittance, phase_index=nothing, phi_bar=nothing, inductance=Inf,
        conductance=_hb_lowering_nonnegative(conductance, "conductance"),
        capacitance=_hb_lowering_nonnegative(capacitance, "capacitance"),
        relation=_hb_lowering_expr(0), inverse=false)
end

function _hb_lower_constitutive(m::BranchConstitutive)
    n = length(m.coordinates)
    _hb_lowering_require(n == 2 || (n == 3 && m.coordinates[3].quantity == :phase),
        "expected [voltage,current] or [voltage,current,phase] coordinates")
    output = _hb_lowering_trace(m.kernel, _hb_lowering_inputs(n), "branch kernel")
    _hb_lowering_require(length(output) == 4, "branch kernel must return q, f, dq, df")
    q, f = _hb_lowering_output.(output[1]), _hb_lowering_output.(output[2])
    _hb_lowering_require(length(q) == n-1 && length(f) == n-1,
        "branch kernel returned the wrong number of equation rows")
    if n == 2 && m.rows[1].quantity == :voltage
        a = -_hb_lowering_linear_only(f[1], 1, "the flux equation must be dΦ(i)/dt - v = 0")
        _hb_lowering_require(!iszero(a), "the flux equation has no branch voltage")
        relation = _hb_lowering_scale(_hb_lowering_without_offset(q[1]), inv(a))
        return _hb_lowering_inductive(relation, 2)
    elseif n == 2
        a = -_hb_lowering_linear(f[1], 2)
        _hb_lowering_require(!iszero(a), "the admittance equation has no branch current")
        stat = _hb_lowering_scale(_hb_lowering_remove_linear(f[1], 2), inv(a))
        charge = _hb_lowering_scale(_hb_lowering_without_offset(q[1]), inv(a))
        g = _hb_lowering_linear_only(stat, 1, "nonlinear or offset I(V) is not a linear admittance")
        c = _hb_lowering_linear_only(charge, 1, "nonlinear Q(V) or extra storage is not a linear capacitance")
        return _hb_lowering_admittance(g, c)
    end
    vr = findfirst(r -> r.quantity == :voltage, m.rows)
    cr = findfirst(r -> r.quantity == :current, m.rows)
    _hb_lowering_require(vr !== nothing && cr !== nothing,
        "a phase device needs one current row and one voltage row")
    a = -_hb_lowering_linear_only(f[vr], 1, "the phase equation must be phi_bar*dphase/dt - v = 0")
    _hb_lowering_require(!iszero(a), "the phase equation has no branch voltage")
    flux = _hb_lowering_scale(_hb_lowering_without_offset(q[vr]), inv(a))
    phi_bar = _hb_lowering_linear_only(flux, 3, "the phase storage must be linear in phase only")
    _hb_lowering_require(isfinite(phi_bar) && phi_bar > 0, "physical flux per phase must be finite and positive")
    b = -_hb_lowering_linear(f[cr], 2)
    _hb_lowering_require(!iszero(b), "the current equation has no branch current")
    stat = _hb_lowering_scale(_hb_lowering_remove_linear(f[cr], 2), inv(b))
    charge = _hb_lowering_scale(_hb_lowering_without_offset(q[cr]), inv(b))
    capacitance = _hb_lowering_linear_only(charge, 1, "phase-device charge must be linear in voltage only")
    conductance = _hb_lowering_linear(stat, 1)
    relation = _hb_lowering_remove_linear(stat, 1)
    return _hb_lowering_inductive(relation, 3; phase_index=3, phi_bar,
        conductance, capacitance, inverse=false)
end

function _hb_lower_constitutive(m::TerminalDevice{N,S,L}) where {N,S,L}
    _hb_lowering_require(N == 2 && (S == 0 || (S == 1 && m.states[1].quantity == :current)),
        "terminal devices need two terminals and at most one :current state")
    _hb_lowering_require(!_device_reads_time(m) && !event_device(m),
        "time-dependent or event-driven terminal devices are unsupported")
    # Keep common mode independent, rather than silently grounding terminal b.
    v, common = _hb_lowering_var(1), _hb_lowering_var(2)
    inputs = S == 0 ?
        SVector(_HBLoweringNumber(_hb_lowering_add(v, common)), _HBLoweringNumber(common)) :
        SVector(_HBLoweringNumber(_hb_lowering_add(v, common)), _HBLoweringNumber(common),
            _HBLoweringNumber(_hb_lowering_var(3)))
    output = _hb_lowering_trace(y -> m.kernel(y, m.parameters), inputs, "terminal kernel $(m.name)")
    _hb_lowering_require(length(output) == 2, "terminal kernel must return q, f")
    q, f = _hb_lowering_output.(output[1]), _hb_lowering_output.(output[2])
    _hb_lowering_require(length(q) == L && length(f) == L, "terminal kernel returned the wrong number of rows")
    q = _hb_lowering_without_offset.(q)
    _hb_lowering_require(isempty(_hb_lowering_add(q[1], q[2]).terms) &&
        isempty(_hb_lowering_add(f[1], f[2]).terms), "terminal contributions must conserve charge and current")
    capacitance = _hb_lowering_linear_only(q[1], 1, "terminal charge must be C*(v(a)-v(b))")
    conductance = _hb_lowering_linear(f[1], 1)
    remainder = _hb_lowering_remove_linear(f[1], 1)
    if S == 0
        _hb_lowering_require(isempty(remainder.terms), "nonlinear I(V), offsets or common-mode dependence are unsupported")
        return _hb_lowering_admittance(conductance, capacitance)
    end
    s = _hb_lowering_linear_only(remainder, 3, "terminal current must be i + G*(v(a)-v(b))")
    _hb_lowering_require(s == 1,
        "the internal current must equal current leaving the first terminal, excluding G/C shunts; scaled or reversed internal-current coordinates are unsupported")
    a = -_hb_lowering_linear_only(f[3], 1, "the internal flux row must be dΦ(i)/dt - (v(a)-v(b)) = 0")
    _hb_lowering_require(!iszero(a), "the internal flux row has no differential voltage")
    relation = _hb_lowering_scale(q[3], inv(a))
    _hb_lowering_require(_hb_lowering_only(relation, 3),
        "the internal flux depends on voltage or common mode")
    return _hb_lowering_inductive(relation, 3; conductance, capacitance)
end

function _hb_lowering_value(e::_HBLoweringExpr, scalar::Real)
    result = zero(scalar)
    for (key, coefficient) in e.terms
        term = coefficient*one(scalar)
        for atom in key
            value = atom[1] == :var ? scalar : _hb_lowering_value(atom[2], scalar)
            term *= atom[1] == :var ? value : getfield(Base, atom[1])(value)
        end
        result += term
    end
    return result
end
"""Evaluate the exact implicit physical flux law relative to zero current."""
function _hb_constitutive_flux(descriptor, current::Real)
    _hb_lowering_require(descriptor.kind == :inductive && descriptor.inverse,
        "physical flux(current) is available only for implicit flux-current laws")
    return _hb_lowering_value(descriptor.relation, current) -
        _hb_lowering_value(descriptor.relation, zero(current))
end

function _hb_lowering_series_mul(a, b, order)
    result = zeros(Float64, order+1)
    for i in 0:order, j in 0:order-i
        result[i+j+1] += a[i+1]*b[j+1]
    end
    return result
end
function _hb_lowering_series_function(op, a, order)
    result = zeros(Float64, order+1)
    if op == :inv
        _hb_lowering_require(!iszero(a[1]), "Taylor expansion has a singular denominator at zero")
        result[1] = inv(a[1])
        for n in 1:order
            result[n+1] = -sum(a[k+1]*result[n-k+1] for k in 1:n)/a[1]
        end
    elseif op == :exp
        result[1] = exp(a[1])
        for n in 1:order
            result[n+1] = sum(k*a[k+1]*result[n-k+1] for k in 1:n)/n
        end
    else
        sine, cosine = zeros(Float64, order+1), zeros(Float64, order+1)
        sine[1], cosine[1] = sincos(a[1])
        for n in 1:order
            sine[n+1] = sum(k*a[k+1]*cosine[n-k+1] for k in 1:n)/n
            cosine[n+1] = -sum(k*a[k+1]*sine[n-k+1] for k in 1:n)/n
        end
        result = op == :sin ? sine : cosine
    end
    _hb_lowering_require(all(isfinite, result), "Taylor expansion produced nonfinite coefficients")
    return result
end
function _hb_lowering_series(e::_HBLoweringExpr, order::Int; scale=1.0)
    result = zeros(Float64, order+1)
    for (key, coefficient) in e.terms
        term = zeros(Float64, order+1)
        term[1] = coefficient
        for atom in key
            factor = if atom[1] == :var
                variable = zeros(Float64, order+1)
                order > 0 && (variable[2] = scale)
                variable
            else
                _hb_lowering_series_function(atom[1],
                    _hb_lowering_series(atom[2], order; scale), order)
            end
            term = _hb_lowering_series_mul(term, factor, order)
        end
        result .+= term
    end
    _hb_lowering_require(all(isfinite, result), "Taylor expansion produced nonfinite coefficients")
    return result
end
function _hb_lowering_polynomial_order(e::_HBLoweringExpr)
    all(k -> all(a -> a[1] == :var, k), keys(e.terms)) || return nothing
    return maximum(length, keys(e.terms); init=0)
end
function _hb_lowering_sine(e::_HBLoweringExpr, scale)
    length(e.terms) == 1 || return false
    key, _ = only(e.terms)
    length(key) == 1 && key[1][1] == :sin || return false
    arg = key[1][2]
    length(arg.terms) == 1 || return false
    argkey, coefficient = only(arg.terms)
    return length(argkey) == 1 && argkey[1][1] == :var && abs(coefficient*scale) == 1
end
function _hb_lowering_series_compose(a, b, order)
    result = zeros(Float64, order+1)
    for k in reverse(eachindex(a))
        result = _hb_lowering_series_mul(result, b, order)
        result[1] += a[k]
    end
    return result
end
function _hb_lowering_revert(a, order)
    result = zeros(Float64, order+1)
    result[2] = inv(a[2])
    for n in 2:order
        result[n+1] = -_hb_lowering_series_compose(a, result, n)[n+1]/a[2]
    end
    return result
end

"""
    _hb_polynomial_cpr(descriptor, phi; degree=5, allow_approximation=false)

Return the JC current law in units `I_L = phi/L0`, with argument physical
flux/`phi`. `coefficients[k]` multiplies argument^k; no constant is stored.
Exact finite polynomials retain all terms regardless of `degree`. A nonlinear
implicit flux law or a nonpolynomial law requires approximation permission.
"""
function _hb_polynomial_cpr(descriptor, phi; degree::Int=5, allow_approximation::Bool=false)
    _hb_lowering_require(descriptor.kind == :inductive, "a linear admittance has no inductive CPR")
    _hb_lowering_require(isfinite(phi) && phi > 0, "JC flux scale must be finite and positive")
    _hb_lowering_require(1 <= degree <= _HB_LOWERING_ORDER,
        "Taylor degree must lie between 1 and $_HB_LOWERING_ORDER")
    current_scale = phi/descriptor.inductance
    _hb_lowering_require(isfinite(current_scale) && current_scale > 0,
        "JC small-signal current scale must be finite and positive")
    relation = descriptor.relation
    polynomial_order = _hb_lowering_polynomial_order(relation)
    if descriptor.inverse
        exact = polynomial_order == 1
        _hb_lowering_require(exact || allow_approximation,
            "nonlinear flux(current) requires Taylor-series inversion; enable approximation or use an exact native HB backend")
        order = exact ? 1 : degree
        flux_series = _hb_lowering_series(relation, order; scale=current_scale)./phi
        coefficients = _hb_lowering_revert(flux_series, order)[2:end]
        approximate = !exact
        sinusoidal = false
    else
        scale = phi/descriptor.phi_bar
        if _hb_lowering_sine(relation, scale)
            return (; coefficients=[1.0], sinusoidal=true, approximate=false)
        end
        exact = polynomial_order !== nothing
        _hb_lowering_require(exact || allow_approximation,
            "a nonpolynomial current-phase law requires a finite Taylor approximation; enable approximation or use an exact native HB backend")
        order = exact ? polynomial_order : degree
        coefficients = (_hb_lowering_series(relation, order; scale)./current_scale)[2:end]
        approximate = !exact
        sinusoidal = false
    end
    _hb_lowering_require(!isempty(coefficients) && all(isfinite, coefficients),
        "CPR coefficients must be finite with a positive linear term")
    _hb_lowering_require(coefficients[1] > 0, "CPR must have a positive linear term")
    coefficients[1] = 1.0
    return (; coefficients, sinusoidal, approximate)
end
