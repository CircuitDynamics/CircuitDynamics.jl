# Safe SPICE expression language: numbers with engineering suffixes, parameters,
# arithmetic/comparison/logical operators, a whitelist of functions, `.func`
# user functions and V()/I() probes. Expressions are parsed into a small AST and
# interpreted; nothing is ever passed to Julia's `eval`/`Meta.parse`.

export spice_number

const _SPICE_NUMBER_SUFFIXES = (("meg", 6, 1e6), ("mil", 0, 25.4e-6),
    ("t", 12, 1e12), ("g", 9, 1e9), ("k", 3, 1e3), ("m", -3, 1e-3),
    ("u", -6, 1e-6), ("µ", -6, 1e-6), ("μ", -6, 1e-6),
    ("n", -9, 1e-9), ("p", -12, 1e-12), ("f", -15, 1e-15))

const _SPICE_NUMBER_UNITS = ("", "a", "amp", "amps", "ampere", "amperes",
    "v", "volt", "volts", "f", "farad", "farads", "h", "henry", "henries",
    "ohm", "ohms", "s", "sec", "secs", "second", "seconds", "hz", "hertz",
    "siemens", "mho", "mhos", "w", "watt", "watts", "c", "coulomb", "coulombs",
    "j", "joule", "joules", "k", "kelvin", "deg", "degree", "degrees")

function _spice_numeric_suffix(letters::AbstractString)
    for (suffix, exponent, scale) in _SPICE_NUMBER_SUFFIXES
        if startswith(letters, suffix)
            units = SubString(letters, nextind(letters, firstindex(letters), length(suffix)))
            # Decimal parsing and behavioral multiplication retain their own rounding.
            factor = suffix == "mil" ? scale : 1.0
            return (; exponent, factor, scale, units)
        end
    end
    return (; exponent=0, factor=1.0, scale=1.0, units=letters)
end

function _spice_warn_numeric_units(token, units, value)
    if !(units in _SPICE_NUMBER_UNITS)
        @warn "SPICE number '$token' has unrecognized or ambiguous trailing unit letters '$units'; interpreted as $value. Use base-SI scientific notation (e.g. 1e-18) to avoid suffix ambiguity."
    end
    return nothing
end

const _SPICE_NUMBER = r"^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))(?:[eEdD]([+-]?[0-9]+))?([A-Za-zµμ]*)$"

"""
    spice_number(token) -> Float64

SPICE number: decimal/scientific mantissa followed by an optional, case-insensitive
scale suffix `T G MEG K M MIL U N P F` (`1M` is milli; `1MEG` is mega). Letters
after the suffix are units and ignored, as in SPICE (`10pF`, `1kOhm`; note that
`1F` is one femto). Ordinary trailing units such as `A`, `V`, `F`, `H`, `Ohm`,
`s` and `Hz` are accepted without warnings. Unrecognized or ambiguous remaining
letters warn with the input and interpreted value, recommending base-SI
scientific notation; the value is unchanged (`1aF` is still `1.0`, not atto).
Decimal suffixes are applied exactly (`10u` parses as `10e-6`). Malformed or
nonfinite values raise `ArgumentError`.
"""
function spice_number(token::AbstractString)
    m = match(_SPICE_NUMBER, token)
    m === nothing && throw(ArgumentError("invalid SPICE number '$token'"))
    exponent = m.captures[2] === nothing ? 0 : parse(Int, m.captures[2])
    letters = lowercase(m.captures[3])
    suffix = _spice_numeric_suffix(letters)
    exponent += suffix.exponent
    base = tryparse(Float64, string(m.captures[1], "e", exponent))
    base === nothing && throw(ArgumentError("invalid SPICE number '$token'"))
    value = base * suffix.factor
    isfinite(value) || throw(ArgumentError("SPICE number '$token' is outside Float64 range"))
    _spice_warn_numeric_units(token, suffix.units, value)
    return value
end
_spice_isnumber(token) = match(_SPICE_NUMBER, token) !== nothing

abstract type _SExpr end
struct _SNum <: _SExpr
    value::Float64
end
struct _SVar <: _SExpr
    name::String
end
struct _SCall <: _SExpr
    name::String
    args::Vector{_SExpr}
end
"""`V(a)`, `V(a,b)` or `I(name)` probe; names are lowercase."""
struct _SProbe <: _SExpr
    kind::Char
    args::Vector{String}
end

"""A parsed `.func name(args) {body}` definition."""
struct _SpiceFunction
    name::String
    arguments::Vector{String}
    body::_SExpr
end

const _SPICE_FUNCTIONS = Dict{String,Tuple{Int,Int}}(
    "sin"=>(1,1), "cos"=>(1,1), "tan"=>(1,1), "asin"=>(1,1), "acos"=>(1,1), "atan"=>(1,1),
    "arcsin"=>(1,1), "arccos"=>(1,1), "arctan"=>(1,1), "atan2"=>(2,2),
    "sinh"=>(1,1), "cosh"=>(1,1), "tanh"=>(1,1), "asinh"=>(1,1), "acosh"=>(1,1), "atanh"=>(1,1),
    "exp"=>(1,1), "ln"=>(1,1), "log"=>(1,1), "log10"=>(1,1), "sqrt"=>(1,1), "abs"=>(1,1),
    "sgn"=>(1,1), "sign"=>(1,1), "floor"=>(1,1), "ceil"=>(1,1), "int"=>(1,1), "round"=>(1,1),
    "min"=>(2,64), "max"=>(2,64), "pow"=>(2,2), "pwr"=>(2,2), "pwrs"=>(2,2), "limit"=>(3,3),
    "if"=>(3,3), "u"=>(1,1), "uramp"=>(1,1),
    # complex helpers for AC measurements
    "mag"=>(1,1), "db"=>(1,1), "ph"=>(1,1), "phase"=>(1,1), "re"=>(1,1), "real"=>(1,1),
    "im"=>(1,1), "imag"=>(1,1), "conj"=>(1,1))

const _SPICE_OPERATORS = ("+", "-", "*", "/", "%", "^", "neg", "!", "&&", "||",
    "==", "!=", "<", ">", "<=", ">=")

const _SPICE_CONSTANTS = Dict("pi" => Float64(pi))

mutable struct _SpiceParser
    tokens::Vector{String}
    index::Int
    depth::Int
    text::String
end

function _spice_unwrap(text::AbstractString)
    s = strip(text)
    if (startswith(s, "{") && endswith(s, "}")) || (length(s) >= 2 && startswith(s, "'") && endswith(s, "'"))
        s = strip(s[nextind(s, firstindex(s)):prevind(s, lastindex(s))])
    end
    return String(s)
end

function _spice_expression_tokens(text::AbstractString)
    s = _spice_unwrap(text)
    isempty(s) && throw(ArgumentError("empty expression"))
    ncodeunits(s) <= 20_000 || throw(ArgumentError("expression is too long"))
    tokens = String[]
    i = firstindex(s)
    while i <= lastindex(s)
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
            continue
        end
        rest = SubString(s, i)
        m = match(r"^(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?[A-Za-zµμ]*", rest)
        m === nothing && (m = match(r"^[A-Za-z_][A-Za-z0-9_.$]*", rest))
        m === nothing && (m = match(r"^(?:\*\*|<=|>=|==|!=|&&|\|\||[-+*/^(),<>!?:%&|])", rest))
        m === nothing && throw(ArgumentError("unsupported character '$c' in expression '$s'"))
        push!(tokens, m.match)
        length(tokens) <= 4096 || throw(ArgumentError("expression has too many tokens"))
        i = nextind(s, i, length(m.match))
    end
    return _SpiceParser(tokens, 1, 0, s)
end

_sp_peek(p::_SpiceParser) = p.index > length(p.tokens) ? "" : p.tokens[p.index]
function _sp_next!(p::_SpiceParser)
    t = _sp_peek(p)
    p.index += 1
    return t
end
function _sp_expect!(p::_SpiceParser, token)
    _sp_next!(p) == token || throw(ArgumentError("expected '$token' in expression '$(p.text)'"))
    return nothing
end

"""Parse a SPICE expression (optionally wrapped in `{}` or quotes) into an AST."""
function _spice_parse_expression(text::AbstractString)
    p = _spice_expression_tokens(text)
    ast = _sp_ternary!(p)
    _sp_peek(p) == "" || throw(ArgumentError("unexpected '$(_sp_peek(p))' in expression '$(p.text)'"))
    return ast
end

function _sp_enter!(p)
    p.depth += 1
    p.depth <= 128 || throw(ArgumentError("expression nesting is too deep"))
    return nothing
end

function _sp_ternary!(p)
    _sp_enter!(p)
    condition = _sp_binary!(p, 1)
    if _sp_peek(p) == "?"
        _sp_next!(p)
        a = _sp_ternary!(p)
        _sp_expect!(p, ":")
        b = _sp_ternary!(p)
        condition = _SCall("if", _SExpr[condition, a, b])
    end
    p.depth -= 1
    return condition
end

const _SP_BINARY_LEVELS = (("||", "|"), ("&&", "&"), ("==", "!=", "<", ">", "<=", ">="),
    ("+", "-"), ("*", "/", "%"))

function _sp_binary!(p, level)
    level > length(_SP_BINARY_LEVELS) && return _sp_unary!(p)
    left = _sp_binary!(p, level + 1)
    while _sp_peek(p) in _SP_BINARY_LEVELS[level]
        op = _sp_next!(p)
        op = op == "|" ? "||" : op == "&" ? "&&" : op
        right = _sp_binary!(p, level + 1)
        left = _SCall(op, _SExpr[left, right])
    end
    return left
end

function _sp_unary!(p)
    t = _sp_peek(p)
    if t in ("-", "+", "!")
        _sp_next!(p)
        _sp_enter!(p)
        value = _sp_unary!(p)
        p.depth -= 1
        return t == "+" ? value : _SCall(t == "-" ? "neg" : "!", _SExpr[value])
    end
    return _sp_power!(p)
end

function _sp_power!(p)
    base = _sp_primary!(p)
    if _sp_peek(p) in ("^", "**")
        _sp_next!(p)
        exponent = _sp_unary!(p)   # right associative
        return _SCall("^", _SExpr[base, exponent])
    end
    return base
end

function _sp_primary!(p)
    _sp_enter!(p)
    t = _sp_next!(p)
    node = if t == "("
        value = _sp_ternary!(p)
        _sp_expect!(p, ")")
        value
    elseif t == ""
        throw(ArgumentError("incomplete expression '$(p.text)'"))
    elseif occursin(r"^(?:[0-9]|\.[0-9])", t)
        _SNum(spice_number(t))
    elseif occursin(r"^[A-Za-z_]", t)
        name = lowercase(t)
        if _sp_peek(p) == "("
            _sp_next!(p)
            if name in ("v", "i")
                _sp_probe!(p, name)
            else
                args = _SExpr[]
                if _sp_peek(p) != ")"
                    push!(args, _sp_ternary!(p))
                    while _sp_peek(p) == ","
                        _sp_next!(p)
                        push!(args, _sp_ternary!(p))
                    end
                end
                _sp_expect!(p, ")")
                _SCall(name, args)
            end
        else
            _SVar(name)
        end
    else
        throw(ArgumentError("unexpected '$t' in expression '$(p.text)'"))
    end
    p.depth -= 1
    return node
end

function _sp_probe!(p, name)
    args = String[]
    while true
        t = _sp_next!(p)
        t in ("", ")", ",", "(") && throw(ArgumentError("malformed $(uppercase(name))() probe in '$(p.text)'"))
        # Node names may contain characters the tokenizer splits (e.g. `x1:n`).
        buffer = IOBuffer()
        print(buffer, t)
        while !(_sp_peek(p) in (",", ")", ""))
            print(buffer, _sp_next!(p))
        end
        push!(args, lowercase(String(take!(buffer))))
        _sp_peek(p) == "," || break
        _sp_next!(p)
    end
    _sp_expect!(p, ")")
    if name == "v"
        length(args) in (1, 2) || throw(ArgumentError("V() takes one or two nodes"))
    else
        length(args) == 1 || throw(ArgumentError("I() takes one element name"))
    end
    return _SProbe(name == "v" ? 'V' : 'I', [name == "v" ? _node_name(a) : a for a in args])
end

# --- evaluation -------------------------------------------------------------

"""
Evaluation environment: `variable(name)` resolves parameters, `probe(kind, args)`
resolves V()/I() (or throws), `functions` holds `.func` definitions.
Values are `Float64`, `ComplexF64` or vectors of either (elementwise semantics).
"""
struct _SpiceEnv{V,P}
    variable::V
    probe::P
    functions::Dict{String,_SpiceFunction}
end

_no_probe(kind, args) = throw(ArgumentError("$(kind)() probes are not allowed in parameter expressions"))

_sp_check(x::Number) = isfinite(x) ? x : throw(ArgumentError("expression produced a nonfinite value"))
_sp_check(x::AbstractArray) = all(isfinite, x) ? x : throw(ArgumentError("expression produced a nonfinite value"))

_sp_real(x::Real, name) = Float64(x)
_sp_real(x::Complex, name) = iszero(imag(x)) ? real(x) :
    throw(ArgumentError("$name requires a real operand; wrap complex AC values in mag(), db(), ph(), re() or im()"))
_sp_bool(x) = _sp_real(x, "logical operator") != 0

function _sp_scalar(name::String, a::Vector)
    if name == "+" return a[1] + a[2]
    elseif name == "-" return a[1] - a[2]
    elseif name == "*" return a[1] * a[2]
    elseif name == "/"
        iszero(a[2]) && throw(ArgumentError("division by zero in expression"))
        return a[1] / a[2]
    elseif name == "%"
        x, y = _sp_real(a[1], "%"), _sp_real(a[2], "%")
        y == 0 && throw(ArgumentError("modulo by zero in expression"))
        return rem(x, y)
    elseif name == "^" || name == "pow"
        x, y = a[1], a[2]
        if x isa Real && y isa Real && x < 0 && !isinteger(y)
            throw(ArgumentError("power of a negative base with a noninteger exponent has no real value"))
        end
        x isa Real && y isa Real && x == 0 && y < 0 && throw(ArgumentError("zero raised to a negative power"))
        return x^y
    elseif name == "pwr"
        return abs(_sp_real(a[1], "pwr"))^_sp_real(a[2], "pwr")
    elseif name == "pwrs"
        x = _sp_real(a[1], "pwrs")
        return sign(x) * abs(x)^_sp_real(a[2], "pwrs")
    elseif name == "neg" return -a[1]
    elseif name == "!" return Float64(!_sp_bool(a[1]))
    elseif name == "&&" return Float64(_sp_bool(a[1]) && _sp_bool(a[2]))
    elseif name == "||" return Float64(_sp_bool(a[1]) || _sp_bool(a[2]))
    elseif name in ("==", "!=", "<", ">", "<=", ">=")
        x, y = _sp_real(a[1], name), _sp_real(a[2], name)
        r = name == "==" ? x == y : name == "!=" ? x != y : name == "<" ? x < y :
            name == ">" ? x > y : name == "<=" ? x <= y : x >= y
        return Float64(r)
    elseif name == "if" return _sp_bool(a[1]) ? a[2] : a[3]
    elseif name == "sin" return sin(a[1])
    elseif name == "cos" return cos(a[1])
    elseif name == "tan" return tan(a[1])
    elseif name == "sinh" return sinh(a[1])
    elseif name == "cosh" return cosh(a[1])
    elseif name == "tanh" return tanh(a[1])
    elseif name == "exp" return exp(a[1])
    elseif name == "asinh" return asinh(a[1])
    elseif name == "sqrt"
        x = a[1]
        x isa Real && x < 0 && throw(ArgumentError("sqrt of a negative value"))
        return sqrt(x)
    elseif name in ("asin", "arcsin") return asin(_sp_real(a[1], name))
    elseif name in ("acos", "arccos") return acos(_sp_real(a[1], name))
    elseif name in ("atan", "arctan") return atan(_sp_real(a[1], name))
    elseif name == "atan2" return atan(_sp_real(a[1], name), _sp_real(a[2], name))
    elseif name == "acosh" return acosh(_sp_real(a[1], name))
    elseif name == "atanh" return atanh(_sp_real(a[1], name))
    elseif name in ("ln", "log")
        x = a[1]
        x isa Real && x <= 0 && throw(ArgumentError("log of a nonpositive value"))
        return log(x)
    elseif name == "log10"
        x = a[1]
        x isa Real && x <= 0 && throw(ArgumentError("log10 of a nonpositive value"))
        return log10(x)
    elseif name == "abs" || name == "mag" return abs(a[1])
    elseif name in ("sgn", "sign") return sign(_sp_real(a[1], name))
    elseif name == "floor" return floor(_sp_real(a[1], name))
    elseif name == "ceil" return ceil(_sp_real(a[1], name))
    elseif name == "int" return trunc(_sp_real(a[1], name))
    elseif name == "round" return round(_sp_real(a[1], name))
    elseif name == "min" return minimum(_sp_real(x, name) for x in a)
    elseif name == "max" return maximum(_sp_real(x, name) for x in a)
    elseif name == "limit"
        x, lo, hi = (_sp_real(v, name) for v in a)
        return clamp(x, min(lo, hi), max(lo, hi))
    elseif name == "u" return Float64(_sp_real(a[1], name) > 0)
    elseif name == "uramp" return max(_sp_real(a[1], name), 0.0)
    elseif name == "db"
        m = abs(a[1])
        m > 0 || throw(ArgumentError("db of zero magnitude"))
        return 20log10(m)
    elseif name in ("ph", "phase") return rad2deg(angle(a[1]))
    elseif name in ("re", "real") return real(a[1])
    elseif name in ("im", "imag") return imag(a[1])
    elseif name == "conj" return conj(a[1])
    end
    throw(ArgumentError("unsupported function '$name'"))
end

function _sp_apply(name::String, args::Vector)
    if any(x -> x isa AbstractArray, args)
        n = maximum(length(x) for x in args if x isa AbstractArray)
        all(x -> !(x isa AbstractArray) || length(x) == n, args) ||
            throw(DimensionMismatch("expression vectors have different lengths"))
        return [_sp_check(_sp_scalar(name, Any[x isa AbstractArray ? x[k] : x for x in args])) for k in 1:n]
    end
    return _sp_check(_sp_scalar(name, Any[args...]))
end

_spice_eval(e::_SNum, env, depth=0) = e.value
function _spice_eval(e::_SVar, env, depth=0)
    haskey(_SPICE_CONSTANTS, e.name) && return _SPICE_CONSTANTS[e.name]
    return env.variable(e.name)
end
_spice_eval(e::_SProbe, env, depth=0) = env.probe(e.kind, e.args)
function _spice_eval(e::_SCall, env, depth=0)
    depth <= 64 || throw(ArgumentError("user function recursion is too deep"))
    if e.name == "if" && length(e.args) == 3 && !haskey(env.functions, "if")
        condition = _spice_eval(e.args[1], env, depth)
        if !(condition isa AbstractArray)
            return _sp_bool(condition) ? _spice_eval(e.args[2], env, depth) : _spice_eval(e.args[3], env, depth)
        end
        return _sp_apply("if", Any[condition, _spice_eval(e.args[2], env, depth), _spice_eval(e.args[3], env, depth)])
    end
    definition = get(env.functions, e.name, nothing)
    if definition !== nothing
        length(e.args) == length(definition.arguments) ||
            throw(ArgumentError("function $(e.name) expects $(length(definition.arguments)) arguments"))
        values = Dict(zip(definition.arguments, Any[_spice_eval(a, env, depth) for a in e.args]))
        local_env = _SpiceEnv(name -> haskey(values, name) ? values[name] : env.variable(name),
            env.probe, env.functions)
        return _spice_eval(definition.body, local_env, depth + 1)
    end
    arity = get(_SPICE_FUNCTIONS, e.name, nothing)
    if arity === nothing
        e.name in _SPICE_OPERATORS || throw(ArgumentError("unsupported function '$(e.name)'"))
    else
        arity[1] <= length(e.args) <= arity[2] || throw(ArgumentError(
            "function $(e.name) takes $(arity[1] == arity[2] ? arity[1] : "$(arity[1])-$(arity[2])") arguments"))
    end
    return _sp_apply(e.name, Any[_spice_eval(a, env, depth) for a in e.args])
end

"""
Lazily resolved parameter scope. `definitions` are expression ASTs in this scope,
`values` already evaluated ones, `parent` resolves names not defined here.
Cycles and undefined names raise `ArgumentError`.
"""
mutable struct _SpiceScope
    definitions::Dict{String,_SExpr}
    values::Dict{String,Float64}
    parent::Union{Nothing,_SpiceScope}
    functions::Dict{String,_SpiceFunction}
    active::Set{String}
end
_SpiceScope(parent=nothing; functions=parent === nothing ? Dict{String,_SpiceFunction}() : parent.functions) =
    _SpiceScope(Dict{String,_SExpr}(), Dict{String,Float64}(), parent, functions, Set{String}())

function _scope_lookup(scope::_SpiceScope, name::String)
    haskey(scope.values, name) && return scope.values[name]
    if haskey(scope.definitions, name)
        name in scope.active && throw(ArgumentError("cyclic parameter definition involving '$name'"))
        length(scope.active) < 256 || throw(ArgumentError("parameter dependency chain is too deep"))
        push!(scope.active, name)
        value = try
            _spice_real_value(_spice_eval(scope.definitions[name], _scope_env(scope)), "parameter $name")
        finally
            delete!(scope.active, name)
        end
        scope.values[name] = value
        return value
    end
    scope.parent === nothing && throw(ArgumentError("undefined parameter '$name'"))
    return _scope_lookup(scope.parent, name)
end
_scope_env(scope::_SpiceScope) = _SpiceEnv(name -> _scope_lookup(scope, name), _no_probe, scope.functions)

"""Evaluate every definition of `scope` (reports errors eagerly)."""
function _scope_resolve!(scope::_SpiceScope)
    for name in sort!(collect(keys(scope.definitions)))
        _scope_lookup(scope, name)
    end
    return scope
end

function _spice_real_value(x, context)
    x isa AbstractArray && throw(ArgumentError("$context must be a scalar"))
    v = Float64(_sp_real(x, context))::Float64
    isfinite(v) || throw(ArgumentError("$context is not finite"))
    return v
end

"""Evaluate a value token (number or `{expr}`/`'expr'`) in `scope`."""
function _spice_value(token::AbstractString, scope::_SpiceScope)
    t = strip(token)
    _spice_isnumber(t) && return spice_number(t)
    if startswith(t, "{") || startswith(t, "'")
        return _spice_real_value(_spice_eval(_spice_parse_expression(t), _scope_env(scope)), "expression $t")
    end
    throw(ArgumentError("invalid value '$token'; use a number or a {expression}"))
end

"""Evaluate a parameter-assignment right-hand side (braces optional)."""
_spice_parameter_value(text::AbstractString, scope::_SpiceScope) =
    _spice_real_value(_spice_eval(_spice_parse_expression(text), _scope_env(scope)), "expression $text")

# --- serialization and renaming (B sources) --------------------------------

_spice_string(e::_SNum) = repr(e.value)
_spice_string(e::_SVar) = e.name
_spice_string(e::_SProbe) = string(e.kind, "(", join(e.args, ","), ")")
function _spice_string(e::_SCall)
    # Typed: broadcasting this recursive method computes its element type with
    # run-time inference in every session.
    args = String[_spice_string(a) for a in e.args]
    e.name == "neg" && return "(-$(args[1]))"
    e.name == "!" && return "(!$(args[1]))"
    length(args) == 2 && e.name in _SPICE_OPERATORS && return "($(args[1])$(e.name)$(args[2]))"
    return "$(e.name)($(join(args, ",")))"
end

"""Map probe node/element names through `nodes`/`elements` (flattening)."""
_spice_rename(e::_SNum, nodes, elements) = e
_spice_rename(e::_SVar, nodes, elements) = e
_spice_rename(e::_SProbe, nodes, elements) =
    _SProbe(e.kind, e.kind == 'V' ? [nodes(a) for a in e.args] : [elements(a) for a in e.args])
_spice_rename(e::_SCall, nodes, elements) = _SCall(e.name, _SExpr[_spice_rename(a, nodes, elements) for a in e.args])

"""Substitute parameters that resolve in `scope` (names in `keep`, e.g. `time`, stay symbolic)."""
_spice_substitute(e::_SNum, scope, keep) = e
_spice_substitute(e::_SProbe, scope, keep) = e
function _spice_substitute(e::_SVar, scope, keep)
    (e.name in keep || haskey(_SPICE_CONSTANTS, e.name)) && return e
    return _SNum(_scope_lookup(scope, e.name))
end
_spice_substitute(e::_SCall, scope, keep) = _SCall(e.name, _SExpr[_spice_substitute(a, scope, keep) for a in e.args])

"""Collect probes of an AST."""
_spice_probes!(set, e::_SExpr) = set
_spice_probes!(set, e::_SProbe) = push!(set, e)
function _spice_probes!(set, e::_SCall)
    foreach(a -> _spice_probes!(set, a), e.args)
    return set
end
