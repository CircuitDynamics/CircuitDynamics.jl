export behavioral_device

# ---------------------------------------------------------------------------
# Safe behavioral expression language (SPICE B sources).
#
# The expression string is tokenized and parsed by a hand-written recursive
# descent parser into a tree of typed nodes (no `eval`, `Meta.parse` or
# `getfield` on user names). Device kernels evaluate the tree flattened into a
# `_BProgram` by a small interpreter (see below), so every B source has the
# same kernel type and new expressions do not recompile the engine; evaluation
# stays ForwardDiff-compatible and allocation-free.

struct _BConst
    value::Float64
end
struct _BCoord
    index::Int
end
struct _BDiff
    a::Int
    b::Int
end
struct _BNeg{A}
    a::A
end
struct _BBin{F,A,B}
    op::F
    a::A
    b::B
end
struct _BCall1{F,A}
    f::F
    a::A
end
struct _BIf{C,A,B}
    c::C
    a::A
    b::B
end
struct _BCmp{F,A,B}
    op::F
    a::A
    b::B
end
struct _BNot{A}
    a::A
end
struct _BAnd{A,B}
    a::A
    b::B
end
struct _BOr{A,B}
    a::A
    b::B
end

@inline (n::_BConst)(y) = n.value
@inline (n::_BCoord)(y) = @inbounds y[n.index]
@inline (n::_BDiff)(y) = @inbounds y[n.a]-y[n.b]
@inline (n::_BNeg)(y) = -n.a(y)
@inline (n::_BBin)(y) = n.op(n.a(y), n.b(y))
@inline (n::_BCall1)(y) = n.f(n.a(y))
@inline (n::_BIf)(y) = _btruth(n.c(y)) ? n.a(y) : n.b(y)
@inline (n::_BCmp)(y) = n.op(_dvalue(n.a(y)), _dvalue(n.b(y))) ? 1.0 : 0.0
@inline (n::_BNot)(y) = _btruth(n.a(y)) ? 0.0 : 1.0
@inline (n::_BAnd)(y) = _btruth(n.a(y)) && _btruth(n.b(y)) ? 1.0 : 0.0
@inline (n::_BOr)(y) = _btruth(n.a(y)) || _btruth(n.b(y)) ? 1.0 : 0.0
@inline _btruth(x) = !iszero(_dvalue(x))

_bpow(x, y) = x^y
_blimit(x, lo, hi) = min(max(x, lo), hi)
_bstep(x) = _dvalue(x) > 0 ? one(x) : zero(x)
_bsgn(x) = _dvalue(x) > 0 ? one(x) : _dvalue(x) < 0 ? -one(x) : zero(x)

const _B_UNARY = Dict{String,Function}("exp" => exp, "log" => log, "ln" => log,
    "log10" => log10, "sqrt" => sqrt, "abs" => abs, "sin" => sin, "cos" => cos,
    "tan" => tan, "tanh" => tanh, "sinh" => sinh, "cosh" => cosh, "atan" => atan,
    "asin" => asin, "acos" => acos, "u" => _bstep, "sgn" => _bsgn)
const _B_BINARY = Dict{String,Function}("min" => min, "max" => max, "pow" => _bpow,
    "pwr" => _bpow, "atan2" => atan)

"""
Parse a SPICE number with optional scale suffix (`1.5k`, `10meg`, `2e-3`, `5mA`).
Unknown trailing units warn as in [`spice_number`](@ref), without changing the value.
"""
function _spice_number(text::AbstractString)
    m = match(r"^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)([a-zA-Zµ]*)$", text)
    m === nothing && throw(ArgumentError("invalid number '$text'"))
    value = parse(Float64, m.captures[1])
    suffix = _spice_numeric_suffix(lowercase(m.captures[2]))
    value *= suffix.scale
    _spice_warn_numeric_units(text, suffix.units, value)
    return value
end

struct _BToken
    kind::Symbol   # :num :id :op :lp :rp :comma :end
    text::String
end

function _btokenize(src::AbstractString)
    tokens = _BToken[]
    s = collect(src)
    i = 1
    while i <= length(s)
        c = s[i]
        if isspace(c)
            i += 1
        elseif isdigit(c) || (c == '.' && i < length(s) && isdigit(s[i+1]))
            j = i
            while j <= length(s) && (isdigit(s[j]) || s[j] == '.')
                j += 1
            end
            if j <= length(s) && s[j] in ('e', 'E') && j < length(s) &&
                    (isdigit(s[j+1]) || (s[j+1] in ('+', '-') && j+1 < length(s) && isdigit(s[j+2])))
                j += 2
                while j <= length(s) && isdigit(s[j])
                    j += 1
                end
            end
            while j <= length(s) && (isletter(s[j]) || s[j] == 'µ')
                j += 1
            end
            push!(tokens, _BToken(:num, String(s[i:j-1])))
            i = j
        elseif isletter(c) || c == '_'
            j = i
            while j <= length(s) && (isletter(s[j]) || isdigit(s[j]) || s[j] in ('_', '.', '#', ':'))
                j += 1
            end
            name = String(s[i:j-1])
            push!(tokens, _BToken(:id, name))
            i = j
            # V(...) arguments are node names in raw form (flattened hierarchy
            # names such as `x1:n`, numeric nodes), not expressions.
            k = i
            while k <= length(s) && isspace(s[k])
                k += 1
            end
            if lowercase(name) == "v" && k <= length(s) && s[k] == '('
                close = findnext(==(')'), s, k)
                close === nothing && throw(ArgumentError("behavioral expression: unterminated V("))
                push!(tokens, _BToken(:lp, "("))
                for (a, part) in enumerate(split(String(s[k+1:close-1]), ','))
                    a > 1 && push!(tokens, _BToken(:comma, ","))
                    node = strip(part)
                    occursin(r"^[A-Za-z0-9_.#:$\[\]<>!-]+$", node) ||
                        throw(ArgumentError("behavioral expression: invalid node name '$node' in V()"))
                    push!(tokens, _BToken(:node, String(node)))
                end
                push!(tokens, _BToken(:rp, ")"))
                i = close+1
            elseif lowercase(name) == "i" && k <= length(s) && s[k] == '('
                # I(Vname): one element name, raw (flattened hierarchy names
                # such as `v:x1/vs` contain ':' and '/').
                close = findnext(==(')'), s, k)
                close === nothing && throw(ArgumentError("behavioral expression: unterminated I("))
                element = strip(String(s[k+1:close-1]))
                occursin(r"^[A-Za-z0-9_.#:/$\[\]<>!-]+$", element) ||
                    throw(ArgumentError("behavioral expression: I(...) takes one element name, got '$element'"))
                push!(tokens, _BToken(:lp, "("), _BToken(:node, String(element)), _BToken(:rp, ")"))
                i = close+1
            end
        elseif c == '('
            push!(tokens, _BToken(:lp, "(")); i += 1
        elseif c == ')'
            push!(tokens, _BToken(:rp, ")")); i += 1
        elseif c == ','
            push!(tokens, _BToken(:comma, ",")); i += 1
        else
            two = i < length(s) ? String(s[i:i+1]) : ""
            if two in ("**", "<=", ">=", "==", "!=", "&&", "||")
                push!(tokens, _BToken(:op, two)); i += 2
            elseif c in ('+', '-', '*', '/', '^', '<', '>', '!', '&', '|')
                op = c == '&' ? "&&" : c == '|' ? "||" : string(c)
                push!(tokens, _BToken(:op, op)); i += 1
            else
                throw(ArgumentError("unexpected character '$c' in behavioral expression"))
            end
        end
    end
    push!(tokens, _BToken(:end, ""))
    return tokens
end

mutable struct _BParser
    tokens::Vector{_BToken}
    pos::Int
    parameters::Dict{String,Float64}
    nodes::Vector{String}      # referenced circuit nodes (terminal order after outputs)
    uses_time::Bool
    time_node::String          # node read by `time` (`_TIME_NODE`: exact simulation time)
    current_control::Bool      # I(Vname) allowed (opt-in)
end

_bpeek(p::_BParser) = p.tokens[p.pos]
_bnext!(p::_BParser) = (t = p.tokens[p.pos]; p.pos += 1; t)
function _bexpect!(p::_BParser, kind::Symbol, text="")
    t = _bnext!(p)
    t.kind == kind && (isempty(text) || t.text == text) ||
        throw(ArgumentError("behavioral expression: expected $(isempty(text) ? kind : text), found '$(t.text)'"))
    return t
end
_bisop(t::_BToken, ops...) = t.kind == :op && t.text in ops

function _bnode!(p::_BParser, name::AbstractString)
    node = _node_name(_netlist_name(name, "behavioral node"))
    node == "0" && return 0
    k = findfirst(==(node), p.nodes)
    k === nothing && (push!(p.nodes, node); k = length(p.nodes))
    return k
end

_bparse_expr(p) = _bparse_or(p)
function _bparse_or(p)
    a = _bparse_and(p)
    while _bisop(_bpeek(p), "||")
        _bnext!(p); a = _BOr(a, _bparse_and(p))
    end
    return a
end
function _bparse_and(p)
    a = _bparse_cmp(p)
    while _bisop(_bpeek(p), "&&")
        _bnext!(p); a = _BAnd(a, _bparse_cmp(p))
    end
    return a
end
const _B_CMP = Dict("<" => (<), ">" => (>), "<=" => (<=), ">=" => (>=), "==" => (==), "!=" => (!=))
function _bparse_cmp(p)
    a = _bparse_add(p)
    while _bpeek(p).kind == :op && haskey(_B_CMP, _bpeek(p).text)
        op = _B_CMP[_bnext!(p).text]
        a = _BCmp(op, a, _bparse_add(p))
    end
    return a
end
function _bparse_add(p)
    a = _bparse_mul(p)
    while _bisop(_bpeek(p), "+", "-")
        op = _bnext!(p).text == "+" ? (+) : (-)
        a = _BBin(op, a, _bparse_mul(p))
    end
    return a
end
function _bparse_mul(p)
    a = _bparse_unary(p)
    while _bisop(_bpeek(p), "*", "/")
        op = _bnext!(p).text == "*" ? (*) : (/)
        a = _BBin(op, a, _bparse_unary(p))
    end
    return a
end
function _bparse_unary(p)
    t = _bpeek(p)
    if _bisop(t, "-")
        _bnext!(p); return _BNeg(_bparse_unary(p))
    elseif _bisop(t, "+")
        _bnext!(p); return _bparse_unary(p)
    elseif _bisop(t, "!")
        _bnext!(p); return _BNot(_bparse_unary(p))
    end
    return _bparse_pow(p)
end
function _bparse_pow(p)
    base = _bparse_atom(p)
    if _bisop(_bpeek(p), "^", "**")
        _bnext!(p)
        return _BBin(_bpow, base, _bparse_unary(p))   # right associative
    end
    return base
end

function _bargs!(p)
    _bexpect!(p, :lp)
    args = Any[]
    if _bpeek(p).kind != :rp
        push!(args, _bparse_expr(p))
        while _bpeek(p).kind == :comma
            _bnext!(p); push!(args, _bparse_expr(p))
        end
    end
    _bexpect!(p, :rp)
    return args
end

function _bnode_token!(p)
    t = _bnext!(p)
    t.kind in (:id, :num, :node) || throw(ArgumentError("behavioral expression: node name expected in V(...)"))
    return t.text
end

function _bparse_atom(p)
    t = _bpeek(p)
    if t.kind == :num
        _bnext!(p)
        return _BConst(_spice_number(t.text))
    elseif t.kind == :lp
        _bnext!(p)
        e = _bparse_expr(p)
        _bexpect!(p, :rp)
        return e
    elseif t.kind == :id
        _bnext!(p)
        name = lowercase(t.text)
        if _bpeek(p).kind == :lp
            if name == "v"
                _bexpect!(p, :lp)
                a = _bnode!(p, _bnode_token!(p))
                b = 0
                if _bpeek(p).kind == :comma
                    _bnext!(p); b = _bnode!(p, _bnode_token!(p))
                end
                _bexpect!(p, :rp)
                # Indices refer to `p.nodes`; offsets are applied when the device is built.
                return a == 0 && b == 0 ? _BConst(0.0) : b == 0 ? _BCoord(a) :
                    a == 0 ? _BNeg(_BCoord(b)) : _BDiff(a, b)
            elseif name == "i"
                # Branch current of a V/L/E/H element or constitutive branch,
                # sensed through a reserved `#i:<name>` binding (see `compile_nonlinear`).
                p.current_control || throw(ArgumentError("current-controlled behavioral expressions I(...) " *
                    "depend on circuit element names; enable them with current_control=true " *
                    "(SPICE B sources do), or use a voltage-controlled form or a CCCS/CCVS element"))
                _bexpect!(p, :lp)
                t = _bnext!(p)
                t.kind == :node || throw(ArgumentError("behavioral expression: element name expected in I(...)"))
                element = _netlist_name(t.text, "I(...) element")
                _bexpect!(p, :rp)
                return _BCoord(_bnode!(p, _BRANCH_SENSE * element))
            end
            args = _bargs!(p)
            if haskey(_B_UNARY, name)
                length(args) == 1 || throw(ArgumentError("$name expects one argument"))
                return _BCall1(_B_UNARY[name], args[1])
            elseif haskey(_B_BINARY, name)
                length(args) == 2 || throw(ArgumentError("$name expects two arguments"))
                return _BBin(_B_BINARY[name], args[1], args[2])
            elseif name == "limit"
                length(args) == 3 || throw(ArgumentError("limit expects (x, lo, hi)"))
                return _BBin(max, _BBin(min, args[1], args[3]), args[2])
            elseif name == "if"
                length(args) == 3 || throw(ArgumentError("if expects (condition, then, else)"))
                return _BIf(args[1], args[2], args[3])
            end
            throw(ArgumentError("function '$name' is not in the behavioral whitelist"))
        end
        name == "pi" && return _BConst(Float64(pi))
        if name in ("time", "t")
            p.uses_time = true
            return _BCoord(_bnode!(p, p.time_node))
        end
        haskey(p.parameters, name) && return _BConst(p.parameters[name])
        throw(ArgumentError("unknown identifier '$(t.text)' in behavioral expression"))
    end
    throw(ArgumentError("behavioral expression: unexpected '$(t.text)'"))
end

"""
    _compile_behavioral(expression; parameters=Dict(), time_node=_TIME_NODE)

Parse and compile a behavioral expression into a typed expression tree; returns
`(tree, nodes, uses_time)` with `tree(y)` indexing `nodes` (1-based).
"""
function _compile_behavioral(expression::AbstractString; parameters=Dict(), time_node=_TIME_NODE,
                             current_control::Bool=false)
    params = Dict{String,Float64}()
    for (k, v) in parameters
        key = lowercase(string(k))
        haskey(params, key) && throw(ArgumentError("duplicate behavioral parameter $key"))
        value = v isa AbstractString ? _spice_number(strip(v)) : v
        params[key] = _transient_real(value, "behavioral parameter $key")
    end
    text = strip(expression)
    isempty(text) && throw(ArgumentError("empty behavioral expression"))
    length(text) <= 10_000 || throw(ArgumentError("behavioral expression is too long"))
    p = _BParser(_btokenize(text), 1, params, String[], false, _node_name(time_node), current_control)
    tree = _bparse_expr(p)
    _bpeek(p).kind == :end || throw(ArgumentError("behavioral expression: trailing '$(_bpeek(p).text)'"))
    return tree, p.nodes, p.uses_time
end

# ---------------------------------------------------------------------------
# Interpreted (type-erased) evaluation. The typed tree above specializes the
# device type on the expression, so every new expression recompiled the whole
# engine (2.6–2.9 s per new B source in a fresh deck). Device kernels instead
# evaluate a flat program (`_BProgram`, same concrete type for every
# expression) with a small recursive interpreter, generic in the number type
# (Float64, ForwardDiff duals, affine tracers) and allocation free.

const _BOP_CONST, _BOP_COORD, _BOP_DIFF, _BOP_NEG, _BOP_BIN, _BOP_CALL1, _BOP_IF, _BOP_CMP,
    _BOP_NOT, _BOP_AND, _BOP_OR = 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b
const _B_BIN_FUNCS = (+, -, *, /, _bpow, min, max, atan)
const _B_UNARY_FUNCS = (exp, log, log10, sqrt, abs, sin, cos, tan, tanh, sinh, cosh, atan, asin, acos,
    _bstep, _bsgn)
const _B_CMP_FUNCS = (<, >, <=, >=, ==, !=)

struct _BNode
    op::UInt8
    fn::UInt8
    a::Int32
    b::Int32
    c::Int32
    value::Float64
end
_bnode(op, fn=0x00, a=0, b=0, c=0, value=0.0) = _BNode(UInt8(op), UInt8(fn), Int32(a), Int32(b), Int32(c), Float64(value))

struct _BProgram
    nodes::Vector{_BNode}
    root::Int
end

function _bcode(f, table, what)
    k = findfirst(g -> g === f, table)
    k === nothing && throw(ArgumentError("behavioral $what $f has no interpreter code"))
    return UInt8(k)
end

_bflatten!(nodes, n::_BConst, map) = (push!(nodes, _bnode(_BOP_CONST, 0, 0, 0, 0, n.value)); length(nodes))
_bflatten!(nodes, n::_BCoord, map) = (push!(nodes, _bnode(_BOP_COORD, 0, map[n.index])); length(nodes))
_bflatten!(nodes, n::_BDiff, map) = (push!(nodes, _bnode(_BOP_DIFF, 0, map[n.a], map[n.b])); length(nodes))
_bflatten!(nodes, n::_BNeg, map) = (a = _bflatten!(nodes, n.a, map); push!(nodes, _bnode(_BOP_NEG, 0, a)); length(nodes))
function _bflatten!(nodes, n::_BBin, map)
    a, b = _bflatten!(nodes, n.a, map), _bflatten!(nodes, n.b, map)
    push!(nodes, _bnode(_BOP_BIN, _bcode(n.op, _B_BIN_FUNCS, "operator"), a, b))
    return length(nodes)
end
function _bflatten!(nodes, n::_BCall1, map)
    a = _bflatten!(nodes, n.a, map)
    push!(nodes, _bnode(_BOP_CALL1, _bcode(n.f, _B_UNARY_FUNCS, "function"), a))
    return length(nodes)
end
function _bflatten!(nodes, n::_BIf, map)
    c, a, b = _bflatten!(nodes, n.c, map), _bflatten!(nodes, n.a, map), _bflatten!(nodes, n.b, map)
    push!(nodes, _bnode(_BOP_IF, 0, c, a, b))
    return length(nodes)
end
function _bflatten!(nodes, n::_BCmp, map)
    a, b = _bflatten!(nodes, n.a, map), _bflatten!(nodes, n.b, map)
    push!(nodes, _bnode(_BOP_CMP, _bcode(n.op, _B_CMP_FUNCS, "comparison"), a, b))
    return length(nodes)
end
_bflatten!(nodes, n::_BNot, map) = (a = _bflatten!(nodes, n.a, map); push!(nodes, _bnode(_BOP_NOT, 0, a)); length(nodes))
function _bflatten!(nodes, n::Union{_BAnd,_BOr}, map)
    a, b = _bflatten!(nodes, n.a, map), _bflatten!(nodes, n.b, map)
    push!(nodes, _bnode(n isa _BAnd ? _BOP_AND : _BOP_OR, 0, a, b))
    return length(nodes)
end

"""Flatten a typed expression tree into an interpreted program, mapping parser
coordinate `k` to device local `map[k]`."""
function _bprogram(tree, map)
    nodes = _BNode[]
    root = _bflatten!(nodes, tree, map)
    return _BProgram(nodes, root)
end

@inline function _bunary(fn::UInt8, x)
    fn == 0x01 && return exp(x)
    fn == 0x02 && return log(x)
    fn == 0x03 && return log10(x)
    fn == 0x04 && return sqrt(x)
    fn == 0x05 && return abs(x)
    fn == 0x06 && return sin(x)
    fn == 0x07 && return cos(x)
    fn == 0x08 && return tan(x)
    fn == 0x09 && return tanh(x)
    fn == 0x0a && return sinh(x)
    fn == 0x0b && return cosh(x)
    fn == 0x0c && return atan(x)
    fn == 0x0d && return asin(x)
    fn == 0x0e && return acos(x)
    fn == 0x0f && return _bstep(x)
    return _bsgn(x)
end
@inline function _bbinary(fn::UInt8, x, y)
    fn == 0x01 && return x+y
    fn == 0x02 && return x-y
    fn == 0x03 && return x*y
    fn == 0x04 && return x/y
    fn == 0x05 && return _bpow(x, y)
    fn == 0x06 && return min(x, y)
    fn == 0x07 && return max(x, y)
    return atan(x, y)
end
@inline function _bcompare(fn::UInt8, x::Float64, y::Float64)
    fn == 0x01 && return x < y
    fn == 0x02 && return x > y
    fn == 0x03 && return x <= y
    fn == 0x04 && return x >= y
    fn == 0x05 && return x == y
    return x != y
end

# Recursive interpreter; every node value has the coordinate number type T.
function _beval(nodes::Vector{_BNode}, i::Int, y::SVector{L,T})::T where {L,T}
    @inbounds n = nodes[i]
    op = n.op
    op == _BOP_CONST && return convert(T, n.value)
    op == _BOP_COORD && return @inbounds y[n.a]
    op == _BOP_DIFF && return @inbounds y[n.a]-y[n.b]
    op == _BOP_NEG && return -_beval(nodes, Int(n.a), y)
    if op == _BOP_BIN
        return convert(T, _bbinary(n.fn, _beval(nodes, Int(n.a), y), _beval(nodes, Int(n.b), y)))
    elseif op == _BOP_CALL1
        return convert(T, _bunary(n.fn, _beval(nodes, Int(n.a), y)))
    elseif op == _BOP_IF
        return _btruth(_beval(nodes, Int(n.a), y)) ? _beval(nodes, Int(n.b), y) : _beval(nodes, Int(n.c), y)
    elseif op == _BOP_CMP
        return _bcompare(n.fn, _dvalue(_beval(nodes, Int(n.a), y)), _dvalue(_beval(nodes, Int(n.b), y))) ?
            one(T) : zero(T)
    elseif op == _BOP_NOT
        return _btruth(_beval(nodes, Int(n.a), y)) ? zero(T) : one(T)
    elseif op == _BOP_AND
        return _btruth(_beval(nodes, Int(n.a), y)) && _btruth(_beval(nodes, Int(n.b), y)) ? one(T) : zero(T)
    end
    return _btruth(_beval(nodes, Int(n.a), y)) || _btruth(_beval(nodes, Int(n.b), y)) ? one(T) : zero(T)
end
@inline (p::_BProgram)(y::SVector) = _beval(p.nodes, p.root, y)

struct _BehavioralKernel{K}
    expression::_BProgram
    time::Int     # local coordinate reading the exact simulation time (0: none)
end
_BehavioralKernel{K}(expression) where {K} = _BehavioralKernel{K}(expression, 0)

function _kernel_default_bindings(k::_BehavioralKernel, names)
    k.time == 0 && return names
    bindings = copy(names)
    bindings[k.time] = _TIME_NODE
    return bindings
end
_kernel_reads_time(k::_BehavioralKernel) = k.time != 0

@inline function (k::_BehavioralKernel{:I})(y::SVector{L,T}, p) where {L,T}
    i = k.expression(y)
    z = zero(T)+zero(i)
    f = SVector{L}(ntuple(j -> j == 1 ? z+i : j == 2 ? z-i : z, Val(L)))
    return zero(f), f
end

@inline function (k::_BehavioralKernel{:V})(y::SVector{L,T}, p) where {L,T}
    v = k.expression(y)
    i = y[L]
    z = zero(T)+zero(v)
    f = SVector{L}(ntuple(Val(L)) do j
        j == 1 ? z+i : j == 2 ? z-i : j == L ? z+(y[1]-y[2])-v : z
    end)
    return zero(f), f
end

"""
    behavioral_device(kind, expression; terminals=("p", "n"), parameters=Dict(),
                      time_node=nothing, current_control=false) -> TerminalDevice

SPICE B-source realization `kind = :I` is a current source
`I(p→n) = expression` (current flows from `p` through the source to `n`, like
SPICE B/I sources); `kind = :V` a voltage source `V(p) - V(n) = expression`
with a branch-current internal state `i` (p → n through the source).

`terminals` are the circuit nodes of the output pair. The expression language
is a safe whitelist (no Julia evaluation): numbers with SPICE suffixes
(`1.5k`, `10meg`, `2u`; ordinary trailing units are ignored, while unknown
letters warn as in [`spice_number`](@ref)), `+ - * / ^ **`, comparisons `< > <= >= == !=`,
`&& || !`, `V(node)`, `V(a,b)`, `I(Vname)`, `time`, `pi`, parameters
(case-insensitive names from `parameters`) and the functions `exp log ln log10
sqrt abs sin cos tan tanh sinh cosh atan asin acos min max pow pwr atan2
limit(x,lo,hi) if(c,a,b) u sgn`.

Every node referenced by `V(...)` becomes an extra terminal; the device's
terminal names are the circuit node names (output pair first), so
`device_instance(device, "xb1"; reservoir="xb1")` binds it directly (behavioral
sources are active: energy `:external`).

`I(Vname)` (opt-in with `current_control=true`, since the device then depends
on a circuit element name rather than on its terminals; SPICE B sources enable
it) reads the branch current of element `Vname` (SPICE sign: from its
positive terminal through it to the negative one). Supported are elements with
a branch-current MNA unknown: `V`, `L`, `E` and `H` elements and constitutive
branch instances (`i:<name>`). It becomes a read-only terminal named
`#i:<vname>`, bound to that unknown by `compile_nonlinear` (an unknown name is
an `ArgumentError` there).

`time` (or `t`) is the exact simulation time: it becomes a terminal
named `time` whose default binding (`device_instance`) is the reserved node
`#time`, driven by the source `v#time` (value `t`, DC value 0 so operating
points are at `t = 0`) that `compile_nonlinear` inserts automatically. No
user node or source is needed. Such devices do not declare HB capability
(time is not periodic). The legacy behaviour (read the voltage of a node that
the user drives with a source equal to time) is selected with an explicit
`time_node="name"`, or by binding the `time` terminal to a node explicitly.
"""
function behavioral_device(kind::Symbol, expression::AbstractString; terminals=("p", "n"),
                           parameters=Dict(), time_node=nothing, current_control::Bool=false)
    kind in (:I, :V) || throw(ArgumentError("behavioral device kind must be :I or :V"))
    length(terminals) == 2 || throw(ArgumentError("behavioral devices have one output terminal pair"))
    out = [_node_name(_netlist_name(t, "behavioral terminal")) for t in terminals]
    out[1] != out[2] || throw(ArgumentError("behavioral output terminals must differ"))
    any(n -> startswith(n, "#"), out) &&
        throw(ArgumentError("behavioral output terminals cannot be reserved '#' bindings"))
    exact = time_node === nothing
    reader = exact ? _TIME_NODE : _node_name(_netlist_name(time_node, "time node"))
    exact || reader != _TIME_NODE || (exact = true)
    tree, nodes, _ = _compile_behavioral(expression; parameters, time_node=reader, current_control)
    names = copy(out)
    for node in nodes
        node in names || push!(names, node)
    end
    map = [findfirst(==(node), names) for node in nodes]
    # Ground output terminals stay as terminals bound to "0" (they read 0 V).
    expr = _bprogram(tree, map)
    time = exact ? something(findfirst(==(_TIME_NODE), names), 0) : 0
    if time != 0
        # The exact-time coordinate is the terminal `time` (bound to `#time`).
        "time" in names && throw(ArgumentError("behavioral expression uses both `time` and a node named " *
            "'time'; rename the node or pass time_node=\"time\" for the legacy node reading"))
        names[time] = "time"
    end
    label = "B$(kind)"
    states = kind == :V ? ((("i", :current)),) : ()
    any(==("i"), names) && kind == :V &&
        throw(ArgumentError("node name 'i' clashes with the behavioral branch-current state"))
    return TerminalDevice(label, Tuple(names), _BehavioralKernel{kind}(expr, time);
        states, energy=:external)
end
