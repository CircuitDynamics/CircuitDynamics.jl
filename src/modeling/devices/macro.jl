export @device, DeviceTemplate

"""
Device template produced by `@device`: calling it with keyword parameters
returns a concrete `TerminalDevice` (`template(; Is=1e-12)`); see `@device` and
`register_device!`.
"""
struct DeviceTemplate{K,LF,NT<:NamedTuple}
    name::String
    terminals::Vector{String}
    states::Vector{ConstitutiveQuantity}
    defaults::NT
    kernel::K
    limit_pairs::Vector{Tuple{Int,Int}}
    limiter::LF
    energy::Symbol
    linear::Union{Nothing,Bool}
    stored_energy::Any
end
DeviceTemplate(name, terminals, states, defaults, kernel, limit_pairs, limiter, energy) =
    DeviceTemplate(name, terminals, states, defaults, kernel, limit_pairs, limiter, energy, nothing)
DeviceTemplate(name, terminals, states, defaults, kernel, limit_pairs, limiter, energy, linear) =
    DeviceTemplate(name, terminals, states, defaults, kernel, limit_pairs, limiter, energy, linear, nothing)

_device_parameter_value(x::Real) = x isa Bool ? x : Float64(x)
_device_parameter_value(x) = x

function (t::DeviceTemplate)(; kwargs...)
    for key in keys(kwargs)
        haskey(t.defaults, key) || throw(ArgumentError("device $(t.name) has no parameter $key"))
    end
    merged = merge(t.defaults, values(kwargs))
    parameters = NamedTuple{keys(merged)}(map(_device_parameter_value, values(merged)))
    for (key, value) in pairs(parameters)
        value === nothing && throw(ArgumentError("device $(t.name) requires parameter $key"))
        value isa Float64 && !isfinite(value) &&
            throw(ArgumentError("device $(t.name) parameter $key must be finite"))
    end
    return TerminalDevice(t.name, t.terminals, t.kernel; states=t.states, parameters,
        limiter=t.limiter, limit_pairs=t.limit_pairs, energy=t.energy, linear=t.linear,
        stored_energy=t.stored_energy)
end

# ---------------------------------------------------------------------------
# Limiting helpers usable from `@device` (`limit(v, kind; ...)`).

_device_limit(::Val{:pn}, vnew, vold; vt, is=nothing, vcrit=nothing) =
    _pnjlim(Float64(vnew), Float64(vold), Float64(vt),
        vcrit === nothing ? _spice_vcrit(vt, is) : Float64(vcrit))
_device_limit(::Val{:fet}, vnew, vold; vto) = _fetlim(Float64(vnew), Float64(vold), Float64(vto))
_device_limit(::Val{:vds}, vnew, vold) = _limvds(Float64(vnew), Float64(vold))
_device_limit(::Val{K}, vnew, vold; kwargs...) where K =
    throw(ArgumentError("unknown device limiter :$K (use :pn, :fet or :vds or a function)"))
_device_limit(f::Function, vnew, vold) = Float64(f(Float64(vnew), Float64(vold)))

# ---------------------------------------------------------------------------
# @device macro

_device_iscall(ex, name) = ex isa Expr && ex.head == :call && ex.args[1] === name

function _device_split_args(args)
    positional, keywords = Any[], Any[]
    for a in args
        if a isa Expr && a.head == :parameters
            append!(keywords, a.args)
        elseif a isa Expr && a.head == :kw
            push!(keywords, a)
        else
            push!(positional, a)
        end
    end
    return positional, keywords
end

function _device_index(slots, s, context)
    s isa Symbol || error("@device: $context expects terminal or state names, got $(repr(s))")
    haskey(slots, s) || error("@device: unknown terminal or state $s in $context")
    return slots[s]
end

# Rewrite V/I/Q in the body into local-coordinate reads and accumulator updates.
# `stored_energy(expression)` adds to `eacc` (energy function) or is dropped
# (`eacc === nothing`: the charge/current kernel).
function _device_rewrite(ex, slots, y, qacc, facc, eacc=nothing)
    ex isa Expr || return ex
    if _device_iscall(ex, :stored_energy)
        length(ex.args) == 2 || error("@device: stored_energy(expression) expects one expression")
        eacc === nothing && return :nothing
        value = _device_rewrite(ex.args[2], slots, y, qacc, facc, eacc)
        return :($eacc += $value)
    end
    if ex.head == :call && ex.args[1] === :(<=) && length(ex.args) == 3 &&
            (_device_iscall(ex.args[2], :I) || _device_iscall(ex.args[2], :Q))
        target = ex.args[2]
        acc = target.args[1] === :I ? facc : qacc
        nodes = target.args[2:end]
        1 <= length(nodes) <= 2 || error("@device: $(target.args[1])(a) or $(target.args[1])(a, b) expected")
        idx = [_device_index(slots, s, string(target.args[1])) for s in nodes]
        value = _device_rewrite(ex.args[3], slots, y, qacc, facc, eacc)
        tmp = gensym("contribution")
        body = Any[:($tmp = $value), :($(acc[idx[1]]) += $tmp)]
        length(idx) == 2 && push!(body, :($(acc[idx[2]]) -= $tmp))
        return Expr(:let, Expr(:block), Expr(:block, body...))
    elseif ex.head == :call && ex.args[1] === :V
        nodes = ex.args[2:end]
        1 <= length(nodes) <= 2 || error("@device: V(a) or V(a, b) expected")
        idx = [_device_index(slots, s, "V") for s in nodes]
        return length(idx) == 1 ? :($y[$(idx[1])]) : :($y[$(idx[1])]-$y[$(idx[2])])
    elseif ex.head == :call && (ex.args[1] === :I || ex.args[1] === :Q)
        error("@device: $(ex.args[1])(...) may only appear on the left of `<=` contributions")
    end
    return Expr(ex.head, (_device_rewrite(a, slots, y, qacc, facc, eacc) for a in ex.args)...)
end
_device_declares_energy(ex) = ex isa Expr && (_device_iscall(ex, :stored_energy) || any(_device_declares_energy, ex.args))

function _device_limit_target(v, slots, aliases)
    if v isa Symbol
        haskey(aliases, v) && return aliases[v]
        haskey(slots, v) && return (slots[v], 0)
        error("@device: limit target $v must be a terminal/state or a variable assigned from V(...)")
    elseif _device_iscall(v, :V)
        nodes = v.args[2:end]
        idx = [_device_index(slots, s, "V") for s in nodes]
        return length(idx) == 1 ? (idx[1], 0) : (idx[1], idx[2])
    end
    error("@device: unsupported limit target $(repr(v))")
end

"""
    @device Name(t1, t2, ...; p1=default, p2=default, ...) begin
        v = V(t1, t2)                    # terminal voltage difference (V(t) to ground)
        x = state(:x, :voltage)          # optional internal state (:voltage or :current)
        I(t1, t2) <= expression          # static current t1 → device → t2 (I(t) to ground)
        Q(t1, t2) <= expression          # charge t1 → t2 (its time derivative flows)
        I(x) <= expression; Q(x) <= ...  # equation of an internal state: d Q/dt + I = 0
        stored_energy(expression)        # optional closed-form stored energy W (J)
        limit(v, :pn; vt=..., is=...)    # optional SPICE limiting (:pn, :fet, :vds, function)
    end

Define a device template `Name` (top-level only). `Name(; p1=...)` returns a
`TerminalDevice`; `register_device!(registry, Name; id="user.name")` makes it
available by id. Only the physics is written: contributions accumulate, so
several `I`/`Q` lines may target the same terminals, and ordinary Julia control
flow and functions may be used. Parameters are bound as local variables;
numeric defaults are stored as `Float64`, a parameter without default is
required (`p::T` type annotations are accepted and ignored). Jacobians are
derived with ForwardDiff, so the body must be generic in the number type.
`limit` keyword arguments may only depend on parameters.
`stored_energy(expression)` (optional, may appear several times: the values
add) declares the stored energy `W(y)` in joules, a potential of the charges
(`∇W = (∂Q/∂y)ᵀ y`, i.e. `dW = Σ V⋅dQ`; checked at construction), used by TD
energy bookkeeping instead of the automatic quadrature (see
`TerminalDevice`). Energy metadata (default `:unverified`) goes between header
and body:
`@device Name(a, b; R=1.0) energy=:passive begin ... end`. `linear=true`
(checked: construction fails unless the body is affine in the terminal
voltages and states) or `linear=false` (never fold) may be given the same way;
by default affine devices are folded into the constant circuit matrices
automatically (see `TerminalDevice`). See [Devices](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/devices/).
"""
macro device(call, args...)
    length(args) >= 1 || error("@device: missing body")
    body = args[end]
    energy = :unverified
    linear = nothing
    for opt in args[1:end-1]
        opt isa Expr && opt.head == :(=) && opt.args[1] in (:energy, :linear) ||
            error("@device: only `energy=:symbol` and `linear=true|false` metadata may precede the body")
        if opt.args[1] === :linear
            opt.args[2] isa Bool || error("@device: linear must be a literal true or false")
            linear = opt.args[2]
        else
            e = opt.args[2]
            energy = e isa QuoteNode ? e.value : e
        end
    end
    call isa Expr && call.head == :call && call.args[1] isa Symbol ||
        error("@device: expected Name(terminals...; parameters...)")
    name = call.args[1]
    positional, keywords = _device_split_args(call.args[2:end])
    terminals = Symbol[]
    for t in positional
        t isa Symbol || error("@device: terminals must be plain names")
        push!(terminals, t)
    end
    isempty(terminals) && error("@device: at least one terminal is required")
    pnames, pdefaults = Symbol[], Any[]
    for kw in keywords
        if kw isa Symbol
            push!(pnames, kw); push!(pdefaults, nothing)
        elseif kw isa Expr && kw.head == :(::)
            push!(pnames, kw.args[1]); push!(pdefaults, nothing)
        elseif kw isa Expr && kw.head == :kw
            key = kw.args[1]
            key isa Expr && key.head == :(::) && (key = key.args[1])
            key isa Symbol || error("@device: invalid parameter declaration $(repr(kw))")
            push!(pnames, key); push!(pdefaults, kw.args[2])
        else
            error("@device: invalid parameter declaration $(repr(kw))")
        end
    end
    allunique(vcat(terminals, pnames)) || error("@device: terminal/parameter names must be unique")
    body isa Expr && body.head == :block || error("@device: the body must be a begin ... end block")

    slots = Dict{Symbol,Int}(t => k for (k, t) in enumerate(terminals))
    states = Any[]
    aliases = Dict{Symbol,Tuple{Int,Int}}()
    limits = Any[]
    statements = Any[]
    N = length(terminals)
    # First pass: internal states, V aliases and limit statements (top level).
    for st in body.args
        if st isa Expr && st.head == :(=) && st.args[1] isa Symbol && _device_iscall(st.args[2], :state)
            sargs = st.args[2].args[2:end]
            1 <= length(sargs) <= 2 || error("@device: state(:name[, :voltage|:current]) expected")
            sname = sargs[1] isa QuoteNode ? sargs[1].value : sargs[1]
            quantity = length(sargs) == 2 ? (sargs[2] isa QuoteNode ? sargs[2].value : sargs[2]) : :voltage
            sname isa Symbol && quantity in (:voltage, :current) ||
                error("@device: state(:name, :voltage|:current) expects literal symbols")
            haskey(slots, st.args[1]) && error("@device: duplicate terminal/state $(st.args[1])")
            push!(states, (string(sname), quantity))
            slots[st.args[1]] = N+length(states)
        end
    end
    L = N+length(states)
    for st in body.args
        if st isa Expr && st.head == :(=) && st.args[1] isa Symbol && _device_iscall(st.args[2], :V)
            nodes = st.args[2].args[2:end]
            if all(s -> s isa Symbol && haskey(slots, s), nodes) && 1 <= length(nodes) <= 2
                idx = [slots[s] for s in nodes]
                aliases[st.args[1]] = length(idx) == 1 ? (idx[1], 0) : (idx[1], idx[2])
            end
        end
        if _device_iscall(st, :limit)
            largs, lkw = _device_split_args(st.args[2:end])
            length(largs) == 2 || error("@device: limit(v, kind; parameters...) expected")
            kind = largs[2] isa QuoteNode ? Val(largs[2].value) : largs[2]
            push!(limits, (_device_limit_target(largs[1], slots, aliases), kind,
                [k.args[1] => k.args[2] for k in lkw]))
        else
            push!(statements, st)
        end
    end
    y, p = gensym("y"), gensym("p")
    qacc = [gensym("q$i") for i in 1:L]
    facc = [gensym("f$i") for i in 1:L]
    T = gensym("T")
    unpack = [:($(pn) = $p.$(pn)) for pn in pnames]
    rewritten = Any[]
    for st in statements
        if st isa Expr && st.head == :(=) && st.args[1] isa Symbol && _device_iscall(st.args[2], :state)
            push!(rewritten, :($(st.args[1]) = $y[$(slots[st.args[1]])]))
        else
            push!(rewritten, _device_rewrite(st, slots, y, qacc, facc))
        end
    end
    kfn = gensym(string(name, "_kernel"))
    kernel = quote
        @inline function $kfn($y::$(SVector){$L,$T}, $p) where {$T}
            $(unpack...)
            $((:($a = $(zero)($T)) for a in qacc)...)
            $((:($a = $(zero)($T)) for a in facc)...)
            $(rewritten...)
            return ($(SVector){$L}($(qacc...)), $(SVector){$L}($(facc...)))
        end
    end
    energyfn = :nothing
    if any(_device_declares_energy, statements)
        eacc = gensym("energy")
        efn = gensym(string(name, "_energy"))
        erewritten = Any[]
        for st in statements
            if st isa Expr && st.head == :(=) && st.args[1] isa Symbol && _device_iscall(st.args[2], :state)
                push!(erewritten, :($(st.args[1]) = $y[$(slots[st.args[1]])]))
            else
                push!(erewritten, _device_rewrite(st, slots, y, qacc, facc, eacc))
            end
        end
        energyfn = efn
        kernel = quote
            $kernel
            function $efn($y::$(SVector){$L,$T}, $p) where {$T}
                $(unpack...)
                $((:($a = $(zero)($T)) for a in qacc)...)
                $((:($a = $(zero)($T)) for a in facc)...)
                $eacc = $(zero)($T)
                $(erewritten...)
                return $eacc
            end
        end
    end
    limiter = :nothing
    pairs = Tuple{Int,Int}[]
    lfn = gensym(string(name, "_limiter"))
    if !isempty(limits)
        yn, yo = gensym("ynew"), gensym("yold")
        entries = Any[]
        for (target, kind, kws) in limits
            push!(pairs, target)
            a, b = target
            vn = b == 0 ? :($yn[$a]) : :($yn[$a]-$yn[$b])
            vo = b == 0 ? :($yo[$a]) : :($yo[$a]-$yo[$b])
            kwexprs = [Expr(:kw, k, v) for (k, v) in kws]
            push!(entries, :($(_device_limit)($kind, $vn, $vo; $(kwexprs...))))
        end
        limiter = lfn
        kernel = quote
            $kernel
            function $lfn($yn, $yo, $p)
                $(unpack...)
                return $(SVector){$(length(entries)),Float64}($(entries...))
            end
        end
    end
    defaults = Expr(:tuple, (Expr(:(=), pn, d === nothing ? :nothing : d) for (pn, d) in zip(pnames, pdefaults))...)
    isempty(pnames) && (defaults = :(NamedTuple()))
    template = :($(DeviceTemplate)($(string(name)), $([string(t) for t in terminals]),
        $(ConstitutiveQuantity)[$((:($(_terminal_state)($s)) for s in states)...)],
        $defaults, $kfn, $(pairs), $limiter, $(QuoteNode(energy)), $linear, $energyfn))
    assignment = Expr(:macrocall, GlobalRef(Base, Symbol("@__doc__")), __source__, :($name = $template))
    return esc(quote
        $kernel
        $assignment
    end)
end
