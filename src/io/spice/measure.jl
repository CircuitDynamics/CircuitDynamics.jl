# `.meas` subset: FIND ... AT= / FIND ... WHEN, WHEN, AVG, RMS, PP, MAX, MIN,
# INTEG, TRIG ... TARG and PARAM, with RISE/FALL/CROSS (incl. LAST) and TD=.

struct _SpiceCondition
    lhs::_SExpr
    rhs::_SExpr
    edge::Symbol           # :rise, :fall or :cross
    count::Int             # 0 = LAST
    td::Float64
end

struct _SpiceMeasure
    name::String
    analysis::Union{Nothing,Symbol}
    kind::Symbol           # :find_at, :find_when, :when, :avg, :rms, :pp, :max, :min, :integ, :trig_targ, :param
    expression::Union{Nothing,_SExpr}
    at::Union{Nothing,_SExpr}
    from::Union{Nothing,_SExpr}
    to::Union{Nothing,_SExpr}
    condition::Union{Nothing,_SpiceCondition}
    trig::Union{Nothing,_SpiceCondition,_SExpr}
    targ::Union{Nothing,_SpiceCondition,_SExpr}
    card::SpiceCard
end

const _MEAS_QUALIFIERS = ("at", "from", "to", "val", "td", "rise", "fall", "cross")

function _meas_split(tokens)
    # Split tokens into an expression part and `key=value` qualifiers / WHEN / TARG.
    expression = String[]
    i, depth = 1, 0
    while i <= length(tokens)
        t = tokens[i]
        k = lowercase(t)
        if depth == 0 && (k in ("when", "targ", "trig") ||
                (k in _MEAS_QUALIFIERS && i < length(tokens) && tokens[i+1] == "="))
            break
        end
        t == "(" && (depth += 1)
        t == ")" && (depth -= 1)
        push!(expression, t)
        i += 1
    end
    return expression, tokens[i:end]
end

_meas_expression(tokens) = isempty(tokens) ?
    throw(ArgumentError("missing measurement expression")) : _spice_parse_expression(join(tokens, " "))

function _meas_qualifiers(tokens)
    values = Dict{String,String}()
    i = 1
    while i <= length(tokens)
        k = lowercase(tokens[i])
        k in _MEAS_QUALIFIERS && i + 2 <= length(tokens) && tokens[i+1] == "=" ||
            throw(ArgumentError("unexpected '$(join(tokens[i:end], " "))' in .meas"))
        haskey(values, k) && throw(ArgumentError("duplicate .meas qualifier $k"))
        j = i + 3
        value = [tokens[i+2]]
        while j <= length(tokens) && !(lowercase(tokens[j]) in _MEAS_QUALIFIERS && j < length(tokens) && tokens[j+1] == "=")
            push!(value, tokens[j])
            j += 1
        end
        values[k] = join(value, " ")
        i = j
    end
    return values
end

function _meas_edge(q)
    edges = [k for k in ("rise", "fall", "cross") if haskey(q, k)]
    length(edges) <= 1 || throw(ArgumentError("use only one of RISE, FALL or CROSS"))
    isempty(edges) && return :cross, 1
    text = lowercase(strip(q[only(edges)]))
    count = text == "last" ? 0 : (n = tryparse(Int, text); n !== nothing && n >= 1 ? n :
        throw(ArgumentError("$(uppercase(only(edges))) must be a positive integer or LAST")))
    return Symbol(only(edges)), count
end

_meas_number(q, key) = haskey(q, key) ? _spice_parse_expression(q[key]) : nothing

"""`lhs=rhs` condition followed by qualifiers (WHEN) or `expr VAL=v` (TRIG/TARG)."""
function _meas_condition(tokens; when::Bool)
    if when
        eq = findfirst(==("="), tokens)
        eq === nothing && throw(ArgumentError("WHEN requires expr=value"))
        lhs = _meas_expression(tokens[1:eq-1])
        rhs_tokens, rest = _meas_split(tokens[eq+1:end])
        rhs = _meas_expression(rhs_tokens)
    else
        lhs_tokens, rest = _meas_split(tokens)
        lhs = _meas_expression(lhs_tokens)
        rhs = nothing
    end
    q = _meas_qualifiers(rest)
    if !when
        haskey(q, "val") || throw(ArgumentError("TRIG/TARG require VAL="))
        rhs = _spice_parse_expression(q["val"])
    end
    for key in keys(q)
        key in ("val", "td", "rise", "fall", "cross") ||
            throw(ArgumentError("qualifier $(uppercase(key)) is not valid in a crossing condition"))
    end
    edge, count = _meas_edge(q)
    td = haskey(q, "td") ? spice_number(strip(q["td"])) : 0.0
    return _SpiceCondition(lhs, rhs, edge, count, td)
end

function _spice_measure(card::SpiceCard)
    t = card.tokens[2:end]
    isempty(t) && throw(ArgumentError(".meas requires a name"))
    analysis = nothing
    if lowercase(t[1]) in ("tran", "ac", "dc", "op")
        analysis = Symbol(lowercase(t[1]))
        t = t[2:end]
    end
    length(t) >= 2 || throw(ArgumentError(".meas syntax: .meas [tran|ac|dc] name FIND|WHEN|AVG|... "))
    name = lowercase(t[1])
    occursin(r"^[a-z_][a-z0-9_]*$", name) || throw(ArgumentError("invalid measurement name '$(t[1])'"))
    keyword = lowercase(t[2])
    rest = t[3:end]
    nothing_ = nothing
    if keyword == "find"
        expr_tokens, tail = _meas_split(rest)
        expression = _meas_expression(expr_tokens)
        if !isempty(tail) && lowercase(tail[1]) == "when"
            condition = _meas_condition(tail[2:end]; when=true)
            return _SpiceMeasure(name, analysis, :find_when, expression, nothing_, nothing_, nothing_, condition, nothing_, nothing_, card)
        end
        q = _meas_qualifiers(tail)
        # FIND without AT is only meaningful for operating points (checked at evaluation).
        issubset(keys(q), ["at"]) || throw(ArgumentError("FIND requires AT=value or WHEN"))
        return _SpiceMeasure(name, analysis, :find_at, expression, _meas_number(q, "at"), nothing_, nothing_, nothing_, nothing_, nothing_, card)
    elseif keyword == "when"
        condition = _meas_condition(rest; when=true)
        return _SpiceMeasure(name, analysis, :when, nothing_, nothing_, nothing_, nothing_, condition, nothing_, nothing_, card)
    elseif keyword in ("avg", "rms", "pp", "max", "min", "integ", "integral")
        expr_tokens, tail = _meas_split(rest)
        q = _meas_qualifiers(tail)
        all(k -> k in ("from", "to"), keys(q)) || throw(ArgumentError("$(uppercase(keyword)) accepts FROM= and TO= only"))
        kind = keyword == "integral" ? :integ : Symbol(keyword)
        return _SpiceMeasure(name, analysis, kind, _meas_expression(expr_tokens), nothing_,
            _meas_number(q, "from"), _meas_number(q, "to"), nothing_, nothing_, nothing_, card)
    elseif keyword == "trig"
        targ = findfirst(x -> lowercase(x) == "targ", rest)
        targ === nothing && throw(ArgumentError("TRIG requires a TARG clause"))
        parts = (rest[1:targ-1], rest[targ+1:end])
        conditions = map(parts) do part
            if length(part) >= 3 && lowercase(part[1]) == "at" && part[2] == "="
                _spice_parse_expression(join(part[3:end], " "))
            else
                _meas_condition(part; when=false)
            end
        end
        return _SpiceMeasure(name, analysis, :trig_targ, nothing_, nothing_, nothing_, nothing_, nothing_,
            conditions[1], conditions[2], card)
    elseif keyword == "param"
        return _SpiceMeasure(name, analysis, :param, _meas_expression(rest), nothing_, nothing_, nothing_, nothing_, nothing_, nothing_, card)
    end
    throw(ArgumentError("unsupported .meas type '$(t[2])' (FIND, WHEN, AVG, RMS, PP, MAX, MIN, INTEG, TRIG/TARG, PARAM)"))
end

function _spice_measures(deck)
    measures = _SpiceMeasure[]
    for card in deck.cards
        _spice_directive(card.tokens) in (".meas", ".measure") || continue
        m = _spice_located(() -> _spice_measure(card), card)
        any(x -> x.name == m.name, measures) && throw(_spice_error(card, "duplicate measurement '$(m.name)'"))
        push!(measures, m)
    end
    return measures
end

# --- evaluation -----------------------------------------------------------------

function _meas_interpolate(x, y, at)
    x[1] <= at <= x[end] || throw(ArgumentError("AT=$at lies outside the analysis range [$(x[1]), $(x[end])]"))
    k = searchsortedlast(x, at)
    k >= length(x) && return y[end]
    x[k] == at && return y[k]
    w = (at - x[k]) / (x[k+1] - x[k])
    return y[k] + w * (y[k+1] - y[k])
end

"""Abscissa of the requested crossing of `y` (real samples) through zero."""
function _meas_crossing(x, y, edge, count, td)
    found = Float64[]
    for k in 1:length(y)-1
        a, b = y[k], y[k+1]
        rising = a < 0 && b >= 0
        falling = a > 0 && b <= 0
        (edge == :rise && rising) || (edge == :fall && falling) || (edge == :cross && (rising || falling)) || continue
        xc = b == a ? x[k+1] : x[k] + (x[k+1] - x[k]) * (-a) / (b - a)
        xc >= td || continue
        push!(found, xc)
        count > 0 && length(found) == count && return xc
    end
    count == 0 && !isempty(found) && return found[end]
    throw(ArgumentError("crossing condition not met ($(edge) $(count == 0 ? "LAST" : count), found $(length(found)))"))
end

function _meas_window(x, y, from, to)
    from = from === nothing ? x[1] : from
    to = to === nothing ? x[end] : to
    from < to || throw(ArgumentError("measurement window needs FROM < TO"))
    x[1] <= from && to <= x[end] || throw(ArgumentError("measurement window [$from, $to] lies outside [$(x[1]), $(x[end])]"))
    inside = findall(v -> from < v < to, x)
    xs = vcat(from, x[inside], to)
    ys = vcat(_meas_interpolate(x, y, from), y[inside], _meas_interpolate(x, y, to))
    return xs, ys
end

_meas_trapz(x, y) = sum((x[k+1] - x[k]) * (y[k] + y[k+1]) / 2 for k in 1:length(x)-1; init=zero(eltype(y)))

function _meas_real(v, what)
    v isa AbstractArray || (v = [v])
    all(z -> iszero(imag(z)), v) ||
        throw(ArgumentError("$what needs a real-valued expression; wrap AC values in mag(), db(), ph(), re() or im()"))
    return Float64[real(z) for z in v]
end

function _meas_condition_x(r, env, x, c::_SpiceCondition)
    n = length(x)
    y = _meas_real(_meas_vector(_spice_eval(c.lhs, env), n) .- _meas_vector(_spice_eval(c.rhs, env), n),
        "crossing condition")
    return _meas_crossing(x, y, c.edge, c.count, c.td)
end
_meas_condition_x(r, env, x, e::_SExpr) = _spice_real_value(_spice_eval(e, env), "TRIG/TARG AT")

function _meas_vector(value, n)
    value isa AbstractArray && return value
    return fill(value, n)
end

function _spice_measure_value(m::_SpiceMeasure, results, scope, known)
    variable(name) = haskey(known, name) ? known[name] : _scope_lookup(scope, name)
    if m.kind == :param
        env = _SpiceEnv(variable, _no_probe, scope.functions)
        value = _spice_eval(m.expression, env)
        return value isa Complex && iszero(imag(value)) ? real(value) : value
    end
    candidates = [r for r in results if (m.analysis === nothing ? r.kind != :op : r.kind == m.analysis)]
    if isempty(candidates) && m.analysis === :op
        candidates = [r for r in results if r.kind == :op]
    end
    isempty(candidates) && throw(ArgumentError("no $(m.analysis === nothing ? "" : string(m.analysis, " "))analysis result to measure"))
    r = first(candidates)
    env = _SpiceEnv(variable, (k, a) -> _result_probe(r, k, a), scope.functions)
    number(e) = _spice_real_value(_spice_eval(e, env), "measurement bound")
    if r.kind == :op
        m.kind == :find_at || m.kind in (:max, :min, :avg) ||
            throw(ArgumentError("operating-point measurements support FIND/AVG/MAX/MIN of an expression"))
        value = _spice_eval(m.expression, env)
        return value isa AbstractArray ? only(value) : value
    end
    x = r.scale
    length(x) >= 2 || throw(ArgumentError("measurement needs at least two analysis points"))
    issorted(x) || throw(ArgumentError("measurements need a monotonically increasing sweep"))
    if m.kind == :find_at
        m.at === nothing && throw(ArgumentError("FIND requires AT=value or WHEN for swept analyses"))
        y = _meas_vector(_spice_eval(m.expression, env), length(x))
        return _meas_interpolate(x, y, number(m.at))
    elseif m.kind == :when
        return _meas_condition_x(r, env, x, m.condition)
    elseif m.kind == :find_when
        at = _meas_condition_x(r, env, x, m.condition)
        return _meas_interpolate(x, _meas_vector(_spice_eval(m.expression, env), length(x)), at)
    elseif m.kind == :trig_targ
        return _meas_condition_x(r, env, x, m.targ) - _meas_condition_x(r, env, x, m.trig)
    end
    y = _meas_vector(_spice_eval(m.expression, env), length(x))
    from = m.from === nothing ? nothing : number(m.from)
    to = m.to === nothing ? nothing : number(m.to)
    if m.kind in (:max, :min, :pp, :rms)
        y = _meas_real(y, uppercase(string(m.kind)))
    end
    xs, ys = _meas_window(x, y, from, to)
    m.kind == :max && return maximum(ys)
    m.kind == :min && return minimum(ys)
    m.kind == :pp && return maximum(ys) - minimum(ys)
    m.kind == :integ && return _meas_trapz(xs, ys)
    m.kind == :avg && return _meas_trapz(xs, ys) / (xs[end] - xs[1])
    return sqrt(_meas_trapz(xs, ys .^ 2) / (xs[end] - xs[1]))
end

"""Evaluate measurements in deck order; later ones may reference earlier values."""
function _spice_evaluate_measures(measures, results, scope)
    values = Dict{String,Tuple{Any,String}}()
    known = Dict{String,Any}()
    for m in measures
        value, message = try
            v = _spice_measure_value(m, results, scope, known)
            v isa Complex && iszero(imag(v)) && (v = real(v))
            v, ""
        catch e
            e isa ArgumentError || e isa DimensionMismatch || rethrow()
            missing, "$(m.card.file):$(m.card.line): " * (e isa ArgumentError ? e.msg : sprint(showerror, e))
        end
        values[m.name] = (value, message)
        value === missing || (known[m.name] = value)
    end
    return values
end
