export NonlinearTransientResult, TransientEvent

"""
    TransientEvent(time, device, guard, kind, before, after)

One located event of a TD run: `device` instance name, guard
index, the `kind` label returned by the device's `event_apply!`, and the
device's local coordinates (terminal voltages, internal states) before and
after the transition (internal states may be reset).
"""
struct TransientEvent <: AbstractTransientEvent
    time::Float64
    device::String
    guard::Int
    kind::Symbol
    before::Vector{Float64}
    after::Vector{Float64}
end

const _NL_SOURCE_LAWS = Union{SinusoidalSource,PulseSource,PWLSource,ExpSource,SFFMSource}

function _nl_law(name, law)
    law isa Bool &&
        throw(ArgumentError("waveform $name must be a real constant, source law or callable law(t), not Bool"))
    (law isa Real || law isa _NL_SOURCE_LAWS) && return law
    applicable(law, 0.0) ||
        throw(ArgumentError("waveform $name must be a real constant, source law or callable law(t)"))
    return law
end
function _nl_laws(c,waveforms)
    elements = filter(e->e.kind in (:V,:I),c.netlist.elements)
    overrides = _transient_overrides(waveforms,[e.name for e in elements],"waveform")
    raw = Any[_nl_law(e.name,get(overrides,e.name,e.waveform===nothing ? e.dc : e.waveform)) for e in elements]
    # Built-in laws are type-erased to one law type, so every deck with them
    # (any mix of DC, SIN, PULSE, PWL, EXP, SFFM, the reserved time source)
    # shares one compiled TD engine (and this vector its element type, so no
    # collection code is compiled per law combination); user callables keep
    # their own type.
    all(_nl_erasable,raw) && return _NLErasedSource[(name=e.name,stamp=c.source_stamps[e.name],
        law=_NLErasedLaw(law isa Integer ? Float64(law) : law),indices=findall(!iszero,c.source_stamps[e.name]))
        for (e,law) in zip(elements,raw)]
    return [(name=e.name,stamp=c.source_stamps[e.name],law=law,indices=findall(!iszero,c.source_stamps[e.name]))
            for (e,law) in zip(elements,raw)]
end

# A built-in source law behind one concrete type. Evaluation branches on the
# known law types (static calls, no allocation), with the same arithmetic as
# calling the law itself.
struct _NLErasedLaw
    law::Any
end
const _NLErasedSource = @NamedTuple{name::String,stamp::Vector{Float64},law::_NLErasedLaw,indices::Vector{Int}}
# (Plain reals only: other `Real` scalars keep their own law type.)
_nl_erasable(law) = law isa Union{Float64,Integer} && !(law isa Bool) || law isa _NL_SOURCE_LAWS || law isa SpicePulseSource ||
    law isa SpiceSineSource || law isa SpicePWLSource || law isa _TimeWaveform
# Explicit branches: each is a static call returning `Float64` (built-in laws
# return finite reals; a concrete return type keeps the step loop
# allocation-free).
macro _nl_erased_branches(f)
    types = (:SinusoidalSource,:PulseSource,:PWLSource,:ExpSource,:SFFMSource,
        :SpicePulseSource,:SpiceSineSource,:SpicePWLSource,:_TimeWaveform)
    body = Expr(:block, :(law isa Float64 && return Float64($f(law::Float64,t))))
    for T in types
        push!(body.args, :(law isa $T && return Float64($f(law::$T,t))))
    end
    push!(body.args, :(return Float64($f(law,t))::Float64))
    return esc(body)
end
function _nl_law_value(l::_NLErasedLaw,t::Float64)
    law = l.law
    @_nl_erased_branches(_nl_law_value)
end
function _model_source_rate(l::_NLErasedLaw,t::Float64)
    law = l.law
    @_nl_erased_branches(_model_source_rate)
end
_nl_law_value(l::_NLErasedLaw,t) = _nl_law_value(l,Float64(t))
_model_source_rate(l::_NLErasedLaw,t) = _model_source_rate(l,Float64(t))
source_breakpoints(l::_NLErasedLaw,start::Real,stop::Real) = source_breakpoints(l.law,start,stop)
(l::_NLErasedLaw)(t) = _nl_law_value(l,t)
function _nl_inputs(c,laws,t)
    values,rhs = _transient_inputs(laws,length(c.unknown_names),t)
    rate = zeros(length(rhs))
    for l in laws
        rate .+= l.stamp .* _model_source_rate(l.law,t)
    end
    return values,rhs,rate
end
# Non-allocating forcing for the step loop (values validated like _transient_inputs).
# Only stamp nonzeros are added (zero entries would add exact zeros); the
# error message is built only on failure.
function _nl_rhs!(rhs,values,laws,t)
    fill!(rhs,0.0)
    for (k,l) in enumerate(laws)
        value = _nl_law_value(l.law,t)
        v = value isa Real && !(value isa Bool) && isfinite(value) ? Float64(value) :
            _check_real(value,"source $(l.name) at t=$t s")
        values[k] = v
        stamp = l.stamp
        @inbounds for i in l.indices
            rhs[i] += stamp[i]*v
        end
    end
    all(isfinite,rhs) || throw(CircuitSolveError("transient sources overflowed at t=$t s"))
    return rhs
end

"""
Nonlinear TD samples. `time`/`state`/`derivative`/`currents`/`sources` are at
the requested output times (plus every accepted step when `save_steps=true`).
`steps` counts accepted integration steps and `refinements` rejected ones
(Newton failures and, in adaptive mode, local-error rejections);
`accepted_steps`/`rejected_steps` repeat them explicitly. `newton_iterations`
is the total number of corrector Newton iterations and `step_times` lists every
accepted step time when `save_steps=true` (otherwise empty).
`events` lists located device events (`TransientEvent`, see `event_times`);
`error_ratio` is the largest local-error ratio (≤ 1) of the accepted adaptive
steps (`NaN` in legacy mode).
`energy_tracking` reports whether `energy_balance` used source power integrated
over every accepted step (`true`) or over the output samples only (`false`).
`derivative`, `currents[name]`, `stored_energy` and `energy_balance` are
computed from the stored states on first access and cached (demand-driven
outputs; identical to an eager computation); [`energy_terms`](@ref) itemizes
the energies.
"""
struct NonlinearTransientResult
    circuit::CompiledNonlinearCircuit
    time::Vector{Float64}
    state::Matrix{Float64}
    derivative::Matrix{Float64}
    currents::AbstractDict{String,Vector{Float64}}
    sources::Dict{String,Vector{Float64}}
    stored_energy::Vector{Float64}
    energy_balance::Vector{Float64}
    method::Symbol
    steps::Int
    refinements::Int
    accepted_steps::Int
    rejected_steps::Int
    newton_iterations::Int
    step_times::Vector{Float64}
    adaptive::Bool
    energy_tracking::Bool
    events::Vector{TransientEvent}
    error_ratio::Float64
    lazy::Union{Nothing,_TDLazy}
end
NonlinearTransientResult(c, time, state, derivative, currents, sources, stored, balance, method, steps,
        refinements, accepted, rejected, iterations, step_times, adaptive, tracking, events=TransientEvent[],
        error_ratio=NaN) =
    NonlinearTransientResult(c, time, state, derivative, currents, sources, stored, balance, method, steps,
        refinements, accepted, rejected, iterations, step_times, adaptive, tracking, events, error_ratio, nothing)
function Base.getproperty(r::NonlinearTransientResult, s::Symbol)
    if s === :derivative || s === :stored_energy || s === :energy_balance
        l = getfield(r, :lazy)
        l === nothing && return getfield(r, s)
        s === :derivative && return _td_lazy_get!(l, :derivative)::Matrix{Float64}
        return _td_lazy_get!(l, :energy)[s === :stored_energy ? 1 : 2]::Vector{Float64}
    end
    return getfield(r, s)
end

# Devices outside `c.blocks` (N-terminal devices, `c.devices`/terminal-device
# groups): stored energy and non-stored absorbed power at state `x`
# (`_nl_device_energy`, `_nl_device_dissipation`, energy.jl), and terminal
# currents added to the result's `currents` from the `state`/`derivative`
# sample matrices.
_nl_has_terminal_devices(c) = hasproperty(c, :devices) && !isempty(c.devices)
# `events`/`times`: event devices are evaluated in the mode valid at each sample.
function _nl_device_currents!(currents,c,state,derivative,events=nothing,times=nothing)
    _nl_has_terminal_devices(c) || return currents
    for b in c.devices
        m = b.instance.implementation
        d = events === nothing ? nothing : findfirst(==(b.instance.name),events.names)
        out = _nl_terminal_currents(m,b,state,derivative,d,events,times)
        for (t,terminal) in enumerate(m.terminals)
            currents["$(b.instance.name).$(terminal)"] = out[t]
        end
    end
    return currents
end

# out[i][k] += Σ_j A[i,j] X[cols[j],k] for the terminal rows i of a constant stamp.
function _nl_stamp_currents!(out,A::SparseMatrixCSC{Float64,Int},X::AbstractMatrix{Float64},cols)
    nt = length(out)
    rv, nz = rowvals(A), nonzeros(A)
    for j in axes(A,2)
        col = cols[j]
        col == 0 && continue
        for p in nzrange(A,j)
            i = rv[p]
            i <= nt || continue
            a, o = nz[p], out[i]
            @inbounds for k in axes(X,2)
                o[k] += a*X[col,k]
            end
        end
    end
    return out
end

# Terminal currents `f + dq*ydot` of one device at every sample (function
# barrier; folded linear devices use their constant stamps, no kernel call).
function _nl_terminal_currents(m,b,state,derivative,d,events,times)
    nt = length(m.terminals)
    out = [zeros(size(state,2)) for _ in 1:nt]
    if _is_linear_device(m)
        lin = _linear_device_stamps(m)
        _nl_stamp_currents!(out,lin.df,state,b.cols)
        derivative === nothing || _nl_stamp_currents!(out,lin.dq,derivative,b.cols)
        return out
    end
    _nl_terminal_currents!(out,m,b.cols,state,derivative,d,events,times)
    return out
end

_nl_jacobian_finite(j) = all(isfinite,j[1]) && all(isfinite,j[2]) && all(isfinite,j[3]) && all(isfinite,j[4])

# Type-stable per-sample loop (static local coordinates, the kernel's own
# Jacobian, no per-sample allocation); nonfinite currents raise like
# `device_values`.
function _nl_terminal_currents!(out,m::TerminalDevice{N,S,L},cols,state,derivative,d,events,times) where {N,S,L}
    nt = length(out)
    for k in axes(state,2)
        d === nothing || event_state!(events.devices[d],events.states[d][searchsortedfirst(events.state_times[d],times[k])])
        y = SVector{L,Float64}(ntuple(i -> (j = cols[i]; j == 0 ? 0.0 : state[j,k]), Val(L)))
        ydot = SVector{L,Float64}(ntuple(i -> (j = cols[i]; j == 0 || derivative === nothing ? 0.0 :
            derivative[j,k]), Val(L)))
        jac = _terminal_jacobian(m,y)
        _nl_jacobian_finite(jac) || _terminal_check(jac,y,m.name)
        @inbounds for t in 1:nt
            out[t][k] = _terminal_current(jac[2], jac[3], ydot, t)
        end
    end
    return out
end

# State energy (ideal lines carry energy in flight, added from their history
# by `_td_output_energy`).
function _nl_energy(c,x,branches=_transient_branches(c))
    energy = _transient_energy(branches,x)
    for b in c.blocks
        b.instance.implementation.energy == :unverified &&
            throw(ArgumentError("TD energy bookkeeping needs a declared constitutive energy/loss contract"))
        energy += constitutive_energy(b.instance.implementation,b.map*x)
    end
    _nl_has_terminal_devices(c) && (energy += _nl_device_energy(c,x))
    return _hb_device_value(energy,"stored energy")
end
function _nl_power(c,x,values,branches=_transient_branches(c))
    p = _transient_power(branches,x,values)
    for b in c.blocks
        p -= constitutive_dissipation(b.instance.implementation,b.map*x)
    end
    _nl_has_terminal_devices(c) && (p -= _nl_device_dissipation(c,x))
    return _hb_device_value(p,"source power minus losses")
end

# Constitutive blocks grouped by concrete model type and coordinate count, so
# energy/loss kernels are called through a typed function barrier (one dynamic
# dispatch per group instead of per block and sample). The local maps of a
# group are flattened into one CSR-like array set (`ptr[(k-1)N+j]` ranges of
# `col`/`val`), filled into a reused coordinate buffer per block.
struct _NLBlockGroup{T}
    models::Vector{T}
    ptr::Vector{Int}
    col::Vector{Int}
    val::Vector{Float64}
    y::Vector{Float64}
end
struct _NLEnergyWorkspace
    circuit::CompiledNonlinearCircuit
    terms::_BranchTerms
    groups::Vector{Any}
    unverified::Bool
    devices::Base.RefValue{Any}   # `_NLDeviceEnergy` (energy.jl), built on first use
end
function _NLEnergyWorkspace(c,branches=_transient_branches(c))
    keys,groups = Any[],Any[]
    for b in c.blocks
        m = b.instance.implementation
        S = parent(b.map)
        N = size(S,2)
        key = (typeof(m),N)
        k = findfirst(isequal(key),keys)
        if k === nothing
            push!(keys,key)
            push!(groups,_NLBlockGroup(typeof(m)[],[1],Int[],Float64[],zeros(N)))
            k = length(groups)
        end
        g = groups[k]
        push!(g.models,m)
        rv,nz = rowvals(S),nonzeros(S)
        for j in 1:N
            for p in nzrange(S,j)
                push!(g.col,rv[p]); push!(g.val,nz[p])
            end
            push!(g.ptr,length(g.col)+1)
        end
    end
    unverified = any(b->b.instance.implementation.energy == :unverified,c.blocks)
    return _NLEnergyWorkspace(c,_branch_terms(branches),groups,unverified,Ref{Any}(nothing))
end
@inline function _nl_block_local!(g::_NLBlockGroup,k,x)
    y = g.y
    N = length(y)
    base = (k-1)*N
    @inbounds for j in 1:N
        s = 0.0
        for p in g.ptr[base+j]:g.ptr[base+j+1]-1
            s += g.val[p]*x[g.col[p]]
        end
        y[j] = s
    end
    return y
end
function _nl_group_energy(g::_NLBlockGroup,x)
    e = 0.0
    for k in eachindex(g.models)
        e += constitutive_energy(g.models[k],_nl_block_local!(g,k,x))
    end
    return e
end
function _nl_group_loss(g::_NLBlockGroup,x)
    p = 0.0
    for k in eachindex(g.models)
        p += constitutive_dissipation(g.models[k],_nl_block_local!(g,k,x))
    end
    return p
end
function _nl_energy(w::_NLEnergyWorkspace,x)
    w.unverified &&
        throw(ArgumentError("TD energy bookkeeping needs a declared constitutive energy/loss contract"))
    energy = _transient_energy(w.terms,x)
    for g in w.groups
        energy += _nl_group_energy(g,x)
    end
    energy += _nl_device_energy(w,x)
    return _hb_device_value(energy,"stored energy")
end
function _nl_power(w::_NLEnergyWorkspace,x,values)
    p = _transient_power(w.terms,x,values)
    for g in w.groups
        p -= _nl_group_loss(g,x)
    end
    p -= _nl_device_dissipation(w,x)
    return _hb_device_value(p,"source power minus losses")
end

# Non-allocating `_nl_inputs` (values, forcing and forcing rate at `t`).
function _nl_inputs!(values,rhs,rate,laws,t)
    _nl_rhs!(rhs,values,laws,t)
    fill!(rate,0.0)
    for l in laws
        v = _model_source_rate(l.law,t)
        stamp = l.stamp
        @inbounds for i in l.indices
            rate[i] += stamp[i]*v
        end
    end
    return values,rhs,rate
end

# ---------------------------------------------------------------------------
# Output samples: state, consistent rate, sources, stored energy and power.

_td_inner(ev::NonlinearEvaluator) = ev

# Per-task output-rate workspace. `prime` is the rate-matrix factorization at
# the first sample: every task (and the serial path) refactors from that pivot
# order, and restarts from it after a pivoting fallback, so each sample's
# arithmetic is independent of how samples are split over tasks.
struct _TDOutputWork{E,R}
    ev::E
    rate::R
    values::Vector{Float64}
    rhs::Vector{Float64}
    rhsrate::Vector{Float64}
end
function _TDOutputWork(c,ev,nlaws)
    n = length(c.unknown_names)
    return _TDOutputWork(ev,_NLRateWorkspace(c,ev),zeros(nlaws),zeros(n),zeros(n))
end

function _td_output_sample!(o::_TDOutputWork,laws,τ,x)
    _nl_inputs!(o.values,o.rhs,o.rhsrate,laws,τ)
    evaluate!(o.ev,x)
    fallbacks = o.rate.cache.refactor_fallbacks
    xdot = _nl_rate_from!(o.rate,o.ev,o.rhs,o.rhsrate)
    return xdot, o.rate.cache.refactor_fallbacks != fallbacks
end

function _td_output_range!(derivative,o,c,laws,T,X,ks)
    reprime(o) = begin
        o = _TDOutputWork(o.ev,_NLRateWorkspace(c,o.ev),o.values,o.rhs,o.rhsrate)
        _td_output_sample!(o,laws,T[1],view(X,:,1))
        o
    end
    first(ks) == 1 || (o = reprime(o))
    for k in ks
        xdot,fallback = _td_output_sample!(o,laws,T[k],view(X,:,k))
        derivative[:,k] .= xdot
        fallback && k != last(ks) && (o = reprime(o))
    end
    return nothing
end

# Consistent index-1 output rates of the states `X` (columns). Samples are
# independent; with `threads` they are split into contiguous chunks on
# separate tasks (own evaluator and workspaces) and the first error in sample
# order is rethrown, as in the serial loop.
function _td_output_rates(c,ev,laws,T,X,threads::Bool)
    n,nt = size(X)
    derivative = zeros(n,nt)
    tasks = threads ? min(Threads.nthreads(),nt) : 1
    if tasks <= 1
        _td_output_range!(derivative,_TDOutputWork(c,ev,length(laws)),c,laws,T,X,1:nt)
        return derivative
    end
    bounds = round.(Int,range(0,nt;length=tasks+1))
    errors = Vector{Any}(nothing,tasks)
    @sync for i in 1:tasks
        Threads.@spawn begin
            try
                o = _TDOutputWork(c,i == 1 ? ev : NonlinearEvaluator(c),length(laws))
                _td_output_range!(derivative,o,c,laws,T,X,bounds[i]+1:bounds[i+1])
            catch e
                errors[i] = e
            end
        end
    end
    for e in errors
        e === nothing || throw(e)
    end
    return derivative
end

# Lazy current entries: branch currents (capacitors and N-terminal devices
# need the output rates, which are computed once on first need), block
# currents and per-device terminal currents (one thunk per device fills all
# its terminals; typed static-array pass).
function _td_lazy_currents(c,branches,X,rates,source_values,events,T,wanted=nothing)
    keep(name) = wanted === nothing || lowercase(name) in wanted
    currents = _LazyVectors{Float64}()
    for b in branches
        # Shared helper also covers E/G/F/H; K has no current.
        _reports_current(b.element) && keep(b.element.name) || continue
        currents.pending[b.element.name] = () ->
            _branch_current_series(b,X,b.element.kind == :C ? rates() : X,source_values)
    end
    for b in c.blocks
        keep(b.instance.name) || continue
        currents.pending[b.instance.name] = () -> vec(copy(X[b.current,:]))
    end
    if _nl_has_terminal_devices(c)
        for b in c.devices
            keep(b.instance.name) || continue
            m = b.instance.implementation
            # One pass per device fills every terminal (cached for its siblings).
            cache = Ref{Union{Nothing,Vector{Vector{Float64}}}}(nothing)
            device() = begin
                if cache[] === nothing
                    d = events === nothing ? nothing : findfirst(==(b.instance.name),events.names)
                    cache[] = _nl_terminal_currents(m,b,X,rates(),d,events,T)
                end
                cache[]
            end
            for (t,terminal) in enumerate(m.terminals)
                currents.pending["$(b.instance.name).$(terminal)"] = () -> device()[t]
            end
        end
    end
    return currents
end

# ---------------------------------------------------------------------------
# Projection screening mask (`Bool` per unknown; empty: none projected).
# `save` (an `OutputSelection` or what its constructor takes): currents kept
# (`restrict`: only the elements/blocks/devices of `selected`) and the
# unknowns screened by the dense-output projection (`mask`).
function _td_save_selection(c,save)
    sel = OutputSelection(save)
    keep_nodes,keep_elements = selection_keep_set(sel,c)
    restrict = !_selects_all_currents(sel)
    selected = Set{String}(keep_elements)
    n = length(c.unknown_names)
    _selects_all_nodes(sel) && return restrict,selected,trues(n)
    names = lowercase.(c.unknown_names)
    nodes = Set("v:" .* keep_nodes)
    mask = _td_save_unknowns(c,selected) .| BitVector([nm in nodes for nm in names])
    return restrict,selected,mask
end

# Unknowns behind selected elements: terminals and branch rows, block
# currents, device coordinates.
function _td_save_unknowns(c,selected)
    mask = falses(length(c.unknown_names))
    mark(i) = i > 0 && (mask[i] = true)
    for b in _transient_branches(c)
        lowercase(b.element.name) in selected || continue
        mark(b.positive); mark(b.negative); mark(b.row)
    end
    for b in c.blocks
        lowercase(b.instance.name) in selected && foreach(mark,b.current)
    end
    if _nl_has_terminal_devices(c)
        for b in c.devices
            lowercase(b.instance.name) in selected && foreach(mark,b.cols)
        end
    end
    return mask
end

function _td_projection_mask(c,projection,save_mask=trues(length(c.unknown_names)))
    n = length(c.unknown_names)
    projection === :all && return save_mask
    projection === :none && return falses(n)
    projection isa Union{AbstractVector,AbstractSet,Tuple} && all(x -> x isa AbstractString, projection) ||
        throw(ArgumentError("projection must be :all, :none or a collection of unknown names"))
    wanted = Set(lowercase.(collect(projection)))
    names = lowercase.(c.unknown_names)
    for w in wanted
        w in names || throw(ArgumentError("projection: unknown '$w'"))
    end
    return BitVector([nm in wanted for nm in names])
end

# Projection of dense outputs onto the fast/algebraic manifold.
#
# The interpolating polynomial x̃ through the accepted points is accurate for
# slow states, but unknowns that follow the sources and the slow states
# quasi-statically (no storage, or storage with a time constant far below the
# step: source-driven nodes behind diode junction capacitances, algebraic
# branch currents) are polynomials through samples of a nonlinear function of
# the sources, and the local error estimate does not see them (a source node
# interpolated quadratically through 100 µs steps of a 1 kHz sine misses by
# 0.1 V). At each dense output τ inside the step (t_n, t_{n+1}] the residual
#   r(x) = a·(q(x) − q(x̃)) + q̇̃(τ) + f(x) − b(τ),
# with q̇̃ the rate of the charge polynomial through the dense output's points
# (the method's order) and a the
# coefficient of the corrector's factored matrix a·∂q + ∂f (`w.cache_a`), is
# driven to zero. Modes with time constants ≪ 1/a = O(h) and the algebraic
# rows go to their values at τ; slow modes move by O(h·rate interpolation
# error), the order of the interpolant. The exact solution makes r vanish.
# The first update, an evaluation at x̃ and a back substitution with the
# corrector's factorization, decides: within the step's local-error
# tolerance (trtol·(reltol·max|x| + atol), as for the steps) the interpolant
# is kept unchanged (most samples; no factorization). Otherwise chord
# iterations with that factorization continue while they contract (update
# norm ≤ 0.3× the previous); if they do not (a junction switching inside the
# step), Newton with the projection's own Jacobian restarts from the
# interpolant. Device limiting acts on every update; at most 10 iterations
# to the corrector's update tolerance, else the interpolant is kept.
mutable struct _TDProjection{E,M}
    ev::E
    J::M
    cache::LinearSolveCache
    q0::Vector{Float64}
    qd::Vector{Float64}
    r::Vector{Float64}
    dx::Vector{Float64}
    x::Vector{Float64}
    xt::Vector{Float64}
    b::Vector{Float64}
    values::Vector{Float64}
    mask::BitVector         # unknowns whose interpolation error is screened
end
function _TDProjection(c,n,nlaws,limiting::Bool,mask::BitVector)
    ev = NonlinearEvaluator(c)
    ev.limiting = limiting
    return _TDProjection(ev,copy(ev.dq),LinearSolveCache(context="TD dense-output projection"),
        zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(nlaws),mask)
end

function _td_project_dense!(P::_TDProjection,w,S,method,order,laws,τ,tnew,x,trtol,reltol,atols)
    _td_projection_update!(P,w,S,method,order,laws,τ,tnew,x) || return x
    _td_projection_small(P,S,x,trtol,reltol,atols) && return x
    return _td_project_newton!(P,w,w.cache_a,x)
end

# First update of the projection at the interpolant `x` (into `P.dx`, with
# `P.q0`, `P.qd`, `P.b` set for the iterations); false if it cannot be formed.
function _td_projection_update!(P::_TDProjection,w,S,method,order,laws,τ,tnew,x)
    a = w.cache_a
    isfinite(a) && a > 0 && w.cache.valid || return false
    _nl_rhs!(P.b,P.values,laws,τ)
    _td_try_evaluate!(P.ev,x;jacobian=false) || return false
    copyto!(P.q0,P.ev.q)
    _td_dense_charge_rate!(P.qd,S,method,order,τ,tnew)
    @. P.r = P.qd + P.ev.f - P.b
    solve!(P.dx,w.cache,P.r)
    return true
end

# Whether the screened unknowns of `P.dx` are within `scale` × the step's
# local-error tolerance.
function _td_projection_small(P::_TDProjection,S,x,trtol,reltol,atols,scale=1.0)
    @inbounds for i in eachindex(x)
        P.mask[i] || continue
        abs(P.dx[i]) <= scale*(trtol*(reltol*max(S.xmax[i],abs(x[i])) + atols[i])) || return false
    end
    return true
end

# Step-level screening of the dense outputs `t[first:last]` inside one step.
# Across one step the first projection update is a smooth, low-degree
# function of the output time (interpolation and rate-interpolation errors of
# the step polynomials). It is evaluated at five outputs spread evenly over
# the step's outputs (middle, quarters, ends); when all are within
# `_TD_SCREEN_MARGIN` of the tolerance, the other outputs are within the
# tolerance as well (a quartic through five such samples stays within about
# 0.55 of it: Lebesgue constant 2.2) and keep the interpolant without being
# screened one by one. Otherwise every output is screened and projected as
# usual. Steps with fewer than `_TD_SCREEN_MIN_OUTPUTS` dense outputs are
# always screened per output.
const _TD_SCREEN_MIN_OUTPUTS = 8
const _TD_SCREEN_MARGIN = 0.25

function _td_screen_step(P::_TDProjection,A,w,S,method,order,laws,t,first,last,t0,tnew,x,trtol,reltol,atols)
    last-first+1 >= _TD_SCREEN_MIN_OUTPUTS || return false
    for f in (0.5,0.25,0.75,0.0,1.0)
        j = first+round(Int,f*(last-first))
        _td_screen_output(P,A,w,S,method,order,laws,t[j],t0,tnew,x,trtol,reltol,atols) || return false
    end
    return true
end

# The screened output is the one that would be recorded: the dense output,
# midpoint-corrected where the algebraic check computed the step's update.
function _td_screen_output(P,A,w,S,method,order,laws,τ,t0,tnew,x,trtol,reltol,atols)
    _td_dense!(x,S,method,order,τ,tnew)
    A === nothing || _td_midpoint_correct!(x,nothing,A,τ,t0,tnew)
    return _td_projection_update!(P,w,S,method,order,laws,τ,tnew,x) &&
        _td_projection_small(P,S,x,trtol,reltol,atols,_TD_SCREEN_MARGIN)
end

function _td_project_newton!(P,w,a,x)
    copyto!(P.x,x)
    fresh = false
    previous = _td_update_norm(w,P.dx,x)
    for iteration in 1:10
        @. P.xt = P.x - P.dx
        limit_step!(P.ev,P.xt,P.x)
        copyto!(P.x,P.xt)
        _td_try_evaluate!(P.ev,P.x;jacobian=fresh) || return x
        @. P.r = a*(P.ev.q - P.q0) + P.qd + P.ev.f - P.b
        if fresh
            combine_jacobian!(P.J,P.ev,a,1.0)
            try
                factorize!(P.cache,P.J)
            catch err
                err isa CircuitSolveError || rethrow()
                return x
            end
            solve!(P.dx,P.cache,P.r)
        else
            solve!(P.dx,w.cache,P.r)
        end
        all(isfinite,P.dx) || return x
        _td_delta_small(w,P.dx,P.x) && (copyto!(x,P.x); return x)
        norm = _td_update_norm(w,P.dx,P.x)
        if !fresh && norm > 0.3*previous
            # The step-end linearization does not contract here (a junction
            # switches inside the step): Newton from the interpolant.
            fresh = true
            copyto!(P.x,x)
            _td_try_evaluate!(P.ev,P.x) || return x
            @. P.r = P.qd + P.ev.f - P.b
            combine_jacobian!(P.J,P.ev,a,1.0)
            try
                factorize!(P.cache,P.J)
            catch err
                err isa CircuitSolveError || rethrow()
                return x
            end
            solve!(P.dx,P.cache,P.r)
        end
        previous = norm
    end
    return x
end

# Algebraic (midpoint) error control.
#
# Truncation-error control sees the storage unknowns only. Unknowns without
# storage (source and branch currents, nodes tied to sources or behind
# resistive and junction networks) are solved exactly at the step points, but
# between them the method assumes the step's polynomial, both for the dense
# output and for the charge it integrates from them. Around device events (a
# junction turning on or off, a conduction pulse into a large capacitor, a
# rail limit) that polynomial can miss the algebraic solution by far more
# than the Newton tolerance while every charge's divided-difference estimate
# stays within tolerance: a rectifier's conduction pulse into its reservoir
# capacitor leaves a charge error that shows only once the diodes turn off.
# The check evaluates the residual of the dense output at the step midpoint τ,
#   r = q̇̃(τ) + f(x̃(τ)) − b(τ),
# and maps it through the corrector's factorization (the first update of the
# dense-output projection): δ = J⁻¹r is the interpolation error of the
# unknowns without storage. The step passes when
# |δ_i| <= reltol·max|x_i| + atol_i for each of them, the tolerance to which
# the step points themselves are solved (no `trtol`: δ is a direct estimate,
# not a divided-difference bound). A kink away from the midpoint (a junction
# turning on late in the step) can leave the midpoint residual small, so the
# divided-difference estimate of the same interpolation error (the
# predictor's miss at the step end through the third divided difference,
# scaled to the midpoint; no evaluation) is held to the same tolerance; it
# also screens: below `_TD_ALGEBRAIC_SCREEN` of the tolerance the unknowns
# are smooth and the evaluation is skipped. The ratio enters the step-size
# controller with the truncation-error ratio (the interpolation error of the
# order-k polynomial is O(h^(k+1)), as the local error). A jump of an
# algebraic unknown cannot be resolved by shrinking the step, so the check
# rejects at most `_TD_ALGEBRAIC_REJECTS` attempts per step. The midpoint
# update of the accepted step also corrects its dense output
# (`_td_midpoint_correct!`).
const _TD_ALGEBRAIC_SCREEN = 0.02
const _TD_ALGEBRAIC_REJECTS = 4

mutable struct _TDAlgebraicCheck{P}
    P::P                      # projection workspace (evaluator, buffers)
    unknowns::Vector{Int}     # unknowns without storage
    xp::Vector{Float64}
    delta::Vector{Float64}    # midpoint update δ of the step (t0, t1)
    t0::Float64
    t1::Float64
end
_TDAlgebraicCheck(P,unknowns,n) = _TDAlgebraicCheck(P,unknowns,zeros(n),zeros(n),NaN,NaN)

function _td_algebraic_ratio!(A::_TDAlgebraicCheck,S,w,method,order,laws,t,tnew,reltol,atols)
    P = A.P
    τ = (t+tnew)/2
    A.t0 = A.t1 = NaN
    screen = 0.0
    if S.npts >= 3
        _td_predict!(A.xp,S,tnew)
        t0,t1,t2 = S.ts[3],S.ts[2],S.ts[1]
        ω = abs((τ-t1)*(τ-t2)*(τ-tnew))/((tnew-t0)*(tnew-t1)*(tnew-t2))
        m = 0.0
        @inbounds for i in A.unknowns
            m = max(m,ω*abs(S.x[i]-A.xp[i])/(reltol*max(S.xmax[i],abs(S.x[i])) + atols[i]))
        end
        m < _TD_ALGEBRAIC_SCREEN && return m
        screen = m
    end
    a = w.cache_a
    isfinite(a) && a > 0 && w.cache.valid || return screen
    _td_dense!(P.x,S,method,order,τ,tnew)
    _nl_rhs!(P.b,P.values,laws,τ)
    _td_try_evaluate!(P.ev,P.x;jacobian=false) || return screen
    _td_dense_charge_rate!(P.qd,S,method,order,τ,tnew)
    @. P.r = P.qd + P.ev.f - P.b
    solve!(P.dx,w.cache,P.r)
    m = 0.0
    @inbounds for i in A.unknowns
        m = max(m,abs(P.dx[i])/(reltol*max(S.xmax[i],abs(S.x[i])) + atols[i]))
    end
    isfinite(m) && all(isfinite,P.dx) || return screen
    copyto!(A.delta,P.dx)
    A.t0,A.t1 = t,tnew
    return max(m,screen)
end

# Midpoint-corrected dense output of a step whose midpoint update δ the check
# computed: x̃(τ) − ℓ(τ)·δ with the quadratic bump ℓ = 4s(1−s), s = (τ−t0)/h
# (zero at the step points, one at the midpoint), and its rate. The
# interpolation error of the step polynomial vanishes at the step points and
# is bump-shaped in between, so the correction removes most of it while the
# output stays a polynomial in τ (rates consistent with the states) and
# linear algebraic relations hold exactly (δ satisfies their homogeneous form).
function _td_midpoint_correct!(x,rate,A::_TDAlgebraicCheck,τ,t0,t1)
    _td_close(A.t0,t0) && _td_close(A.t1,t1) || return x
    h = t1-t0
    s = (τ-t0)/h
    ℓ = 4s*(1-s)
    @. x -= ℓ*A.delta
    if rate !== nothing
        ℓ′ = 4*(1-2s)/h
        @. rate -= ℓ′*A.delta
    end
    return x
end

# Whether the midpoint update of the step (t0, t1) already passes the
# dense-output projection's test (`_td_project_dense!`) on the screened
# unknowns. δ is that projection's first update at the midpoint, where the
# bump-shaped interpolation error peaks, and the corrected output removes most
# of it, so outputs inside the step keep the corrected interpolant without
# another evaluation.
function _td_midpoint_within(A::_TDAlgebraicCheck,mask,S,trtol,reltol,atols,t0,t1)
    _td_close(A.t0,t0) && _td_close(A.t1,t1) || return false
    @inbounds for i in eachindex(A.delta)
        mask[i] || continue
        abs(A.delta[i]) <= trtol*(reltol*max(S.xmax[i],abs(S.x[i])) + atols[i]) || return false
    end
    return true
end

# ---------------------------------------------------------------------------
# Specialized corrector Newton (one LinearSolveCache per run).

mutable struct _TDCorrector{E,M<:AbstractMatrix{Float64}}
    ev::E
    J::M
    dense::Union{Nothing,Matrix{Float64}}
    cache::LinearSolveCache
    r::Vector{Float64}
    dx::Vector{Float64}
    xt::Vector{Float64}
    q::Vector{Float64}
    f::Vector{Float64}
    tmp::Vector{Float64}
    scales::Vector{Float64}
    state_scales::Vector{Float64}
    xtol_abs::Vector{Float64}
    rtol_abs::Vector{Float64}
    xtol_rel::Float64
    spice::Bool
    maxiter::Int
    max_backtracks::Int
    iterations::Int
    # Jacobian reuse (modified Newton): the factorization in `cache` is of
    # `fact_a*Mq + Mf` (copies of dq/df when it was formed); `rho` is the last
    # measured contraction `‖δ_{k+1}‖/‖δ_k‖` in the update-tolerance norm.
    reuse::Bool
    fact_a::Float64
    rho::Float64
    Mq::SparseMatrixCSC{Float64,Int}
    Mf::SparseMatrixCSC{Float64,Int}
    reused::Int
    # Post-event re-solve (events.jl): full Newton that takes device-limited
    # steps without a residual decrease (SPICE-like), with more iterations.
    relaxed::Bool
    # `a` of the matrix `a*dq + df` currently factored in `cache` (any mode;
    # NaN before the first factorization). Used by the dense-output projection.
    cache_a::Float64
end

# Modified Newton keeps a factorization while the measured contraction is at
# most `_TD_REUSE_RHO`; a stale factorization may declare convergence only with
# contraction at most `_TD_CONVERGE_RHO` (remaining error ≤ ρ/(1-ρ)·|δ| ≤ |δ|).
# `jacobian_reuse=:auto` enables reuse from `_TD_REUSE_MIN_UNKNOWNS` unknowns,
# where factorization dominates the device evaluation cost.
const _TD_REUSE_RHO = 0.3
const _TD_CONVERGE_RHO = 0.5
const _TD_REUSE_MIN_UNKNOWNS = 64
const _TD_REUSE_MODES = (:auto, :always, :never)

# Structural MNA pattern (E, K and constitutive rows x mapped columns).
function _td_structural_pattern(c,n)
    I,J = Int[],Int[]
    for M in (c.E,c.K)
        S = _nl_sparse(M)
        i,j,_ = findnz(S)
        append!(I,i); append!(J,j)
    end
    for b in c.blocks
        columns = [j for j in axes(b.map,2) if any(!iszero,view(b.map,:,j))]
        for r in b.rows, j in columns
            push!(I,r); push!(J,j)
        end
    end
    append!(I,1:n); append!(J,1:n)
    return sparse(I,J,zeros(length(I)),n,n)
end

function _TDCorrector(c,ev; sparse_jacobian=nothing, xtol_abs, rtol_abs, xtol_rel, spice,
        maxiter, max_backtracks, jacobian_reuse::Symbol=:never, linear_options=NamedTuple())
    n = length(c.unknown_names)
    prototype = jacobian_prototype(ev)
    use_sparse = sparse_jacobian === nothing ? (prototype isa SparseMatrixCSC || n >= 32) : sparse_jacobian
    if prototype isa SparseMatrixCSC || !use_sparse
        J,dense = prototype,nothing
    else
        J,dense = _td_structural_pattern(c,n),Matrix{Float64}(undef,n,n)
    end
    cache = LinearSolveCache(; context="nonlinear TD Newton Jacobian", linear_options...)
    jacobian_reuse in _TD_REUSE_MODES ||
        throw(ArgumentError("jacobian_reuse must be one of $(join(_TD_REUSE_MODES,", "))"))
    reuse = spice && J isa SparseMatrixCSC && ev.dq isa SparseMatrixCSC &&
        (jacobian_reuse == :always || (jacobian_reuse == :auto && n >= _TD_REUSE_MIN_UNKNOWNS))
    copyof(M) = reuse ? SparseMatrixCSC(n,n,SparseArrays.getcolptr(M),rowvals(M),copy(nonzeros(M))) :
        spzeros(0,0)
    return _TDCorrector(ev,J,dense,cache,zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),copy(c.row_scales),
        copy(c.state_scales),xtol_abs,rtol_abs,Float64(xtol_rel),spice,maxiter,max_backtracks,0,
        reuse,NaN,Inf,copyof(ev.dq),copyof(ev.df),0,false,NaN)
end

# Copy a dense combined Jacobian into the sparse pattern, growing the pattern
# (one new symbolic analysis) only if a structurally unexpected entry appears.
function _td_fill_sparse!(w,D)
    J = w.J
    rv,nz = rowvals(J),nonzeros(J)
    filled = 0
    @inbounds for j in axes(J,2), p in nzrange(J,j)
        v = D[rv[p],j]
        nz[p] = v
        filled += !iszero(v)
    end
    filled == count(!iszero,D) && return J
    i1,j1,_ = findnz(J)
    i2,j2,_ = findnz(sparse(D))
    I,K = vcat(i1,i2),vcat(j1,j2)
    w.J = sparse(I,K,zeros(length(I)),size(J)...)
    return _td_fill_sparse!(w,D)
end
function _td_jacobian!(w,a)
    if w.dense === nothing
        combine_jacobian!(w.J,w.ev,a,1.0)
        return w.J
    end
    combine_jacobian!(w.dense,w.ev,a,1.0)
    return _td_fill_sparse!(w,w.dense)
end

function _td_residual!(r,ev,a,history,b)
    q,f = ev.q,ev.f
    @inbounds for i in eachindex(r)
        r[i] = a*q[i] + history[i] + f[i] - b[i]
    end
    return r
end
function _td_norm(r,scales)
    m = 0.0
    @inbounds for i in eachindex(r)
        m = max(m,abs(r[i])/scales[i])
    end
    return m
end
# SPICE residual test: every row within reltol of its largest term
# (dq/dt, f or forcing) plus the row's absolute tolerance, plus the
# floating-point noise floor of the individual terms (a*q and history can be
# large and cancel at tiny steps; their round-off is not reducible by Newton).
function _td_rows_converged(w,ev,a,history,b)
    q,f,r = ev.q,ev.f,w.r
    @inbounds for i in eachindex(r)
        aq = a*q[i]
        size = max(abs(aq + history[i]),abs(f[i]),abs(b[i]))
        noise = 8eps()*(abs(aq) + abs(history[i]) + abs(f[i]) + abs(b[i]))
        abs(r[i]) <= w.xtol_rel*size + w.rtol_abs[i] + noise || return false
    end
    return true
end
# Converged when every row passes the SPICE residual test and the next
# (modified) Newton update predicted with the current factorization is small.
function _td_spice_converged(w,ev,a,history,b)
    _td_rows_converged(w,ev,a,history,b) || return false
    return _td_delta_small(w,solve!(w.dx,w.cache,w.r),w.xt)
end
function _td_delta_small(w,δ,x)
    @inbounds for i in eachindex(δ)
        abs(δ[i]) <= w.xtol_rel*abs(x[i]) + w.xtol_abs[i] || return false
    end
    return true
end
# Legacy (scaled-residual) convergence with the per-row floating-point noise
# floor of the individual terms, as in `_td_rows_converged`: at tiny steps
# a*q and the history are large and cancel, and their round-off is not
# reducible by Newton. `w.r` must hold the residual of `ev`.
function _td_legacy_converged(w,ev,a,history,b,tolerance)
    q,f,r = ev.q,ev.f,w.r
    @inbounds for i in eachindex(r)
        noise = 8eps()*(abs(a*q[i]) + abs(history[i]) + abs(f[i]) + abs(b[i]))
        abs(r[i]) <= tolerance*w.scales[i] + noise || return false
    end
    return true
end
function _td_update_negligible(w,x,xt,tolerance)
    @inbounds for i in eachindex(x)
        abs(xt[i]-x[i]) <= tolerance*max(abs(xt[i]),abs(x[i]),w.state_scales[i]) || return false
    end
    return true
end
function _td_update_small(w,x,xt)
    @inbounds for i in eachindex(x)
        abs(xt[i]-x[i]) <= w.xtol_rel*max(abs(xt[i]),abs(x[i])) + w.xtol_abs[i] || return false
    end
    return true
end
function _td_try_evaluate!(ev,x;jacobian=true)
    try
        evaluate!(ev,x;jacobian)
        return true
    catch e
        e isa DomainError || rethrow()
        return false
    end
end

# Store converged q/f in `w.q/w.f`. In SPICE mode the last predicted update
# `δ = J\r` is applied without re-evaluation (as SPICE accepts its last solve):
# x -= δ, q -= dq*δ, f -= df*δ, so the stored values satisfy the discrete
# equations to round-off (exact discrete charge balance); the stored q/f differ
# from q(x)/f(x) only by O(|δ|²) curvature terms.
function _td_store!(w,correct::Bool)
    ev = w.ev
    copyto!(w.q,ev.q); copyto!(w.f,ev.f)
    if correct
        δ = w.dx
        mul!(w.tmp,ev.dq,δ); w.q .-= w.tmp
        mul!(w.tmp,ev.df,δ); w.f .-= w.tmp
    end
    return true
end

"""
Solve `a*q(x) + history + f(x) = b` for `x` starting from `x` (predictor).
Returns `(converged, reason, residual_norm)`.

`spice=true` (adaptive mode): at least one iteration; converged when every
residual row is within `reltol` of its largest term plus its absolute
tolerance and the next Newton update predicted with the current factorization
satisfies `|δx_i| <= reltol*|x_i| + atol_i`. `spice=false` (legacy): scaled residual `<= tolerance` only.
Line-search trials are residual-only, except that a full step which cannot
pass the update test is evaluated with its Jacobian (it will be needed for the
next iteration). Device limiting (`limit_step!`) blocks convergence on the
iteration it acts. On success `w.ev.q/f` hold values at `x`.
"""
function _td_correct!(w,x,a,history,b,tolerance)
    w.reuse && return _td_correct_reuse!(w,x,a,history,b,tolerance)
    ev = w.ev
    _td_try_evaluate!(ev,x) || return (false,:domain,Inf)
    rn = _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales)
    !w.spice && _td_legacy_converged(w,ev,a,history,b,tolerance) &&
        return (_td_store!(w,false),:converged,rn)
    for k in 1:w.maxiter
        w.iterations += 1
        try
            w.cache_a = NaN
            factorize!(w.cache,_td_jacobian!(w,a))
            w.cache_a = a
            solve!(w.dx,w.cache,w.r)
        catch e
            e isa CircuitSolveError || rethrow()
            return (false,:singular,rn)
        end
        @. w.xt = x - w.dx
        limited = limit_step!(ev,w.xt,x)
        @. w.dx = w.xt - x
        small = !w.spice || (!limited && _td_update_small(w,x,w.xt))
        # Legacy mode: a full update negligible against the residual tolerance
        # (relative to max(|x|, state scale)) is at the round-off floor.
        negligible = !w.spice && !limited && _td_update_negligible(w,x,w.xt,tolerance)
        alpha,accepted,tn,jacobian = 1.0,false,Inf,false
        for trial in 0:w.max_backtracks
            trial > 0 && (@. w.xt = x + alpha*w.dx)
            jacobian = trial == 0 && !small
            tn = _td_try_evaluate!(ev,w.xt;jacobian) ?
                _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales) : Inf
            # A full step whose update is already within the SPICE update
            # tolerances (adaptive) or negligible (legacy) cannot reduce a
            # residual at its round-off floor (large a*q terms cancelling
            # history); accept it and let the convergence test decide.
            (tn <= tolerance || tn < (1-1e-4alpha)*rn ||
                (trial == 0 && (w.spice ? small : negligible) && isfinite(tn)) ||
                (!w.spice && isfinite(tn) && _td_legacy_converged(w,ev,a,history,b,tolerance)) ||
                (w.relaxed && limited && trial == 0 && isfinite(tn))) &&
                (accepted = true; negligible &= trial == 0; break)
            alpha /= 2
        end
        accepted || return (false,:line_search,rn)
        converged = !limited && (w.spice ? _td_spice_converged(w,ev,a,history,b) :
            negligible || _td_legacy_converged(w,ev,a,history,b,tolerance))
        copyto!(x,w.xt)
        rn = tn
        converged && w.spice && (x .-= w.dx)
        converged && return (_td_store!(w,w.spice),:converged,rn)
        k == w.maxiter && break
        jacobian || _td_try_evaluate!(ev,x) || return (false,:domain,rn)
    end
    return (false,:maxiter,rn)
end

# Update norm in units of the SPICE update tolerance.
function _td_update_norm(w,v,x)
    m = 0.0
    @inbounds for i in eachindex(v)
        m = max(m,abs(v[i])/(w.xtol_rel*abs(x[i]) + w.xtol_abs[i]))
    end
    return m
end
function _td_refactor!(w,a)
    w.fact_a = w.cache_a = NaN
    factorize!(w.cache,_td_jacobian!(w,a))
    copyto!(nonzeros(w.Mq),nonzeros(w.ev.dq)); copyto!(nonzeros(w.Mf),nonzeros(w.ev.df))
    w.fact_a = w.cache_a = a
    return nothing
end
function _td_solve!(w)
    try
        solve!(w.dx,w.cache,w.r)
        return true
    catch e
        e isa CircuitSolveError || rethrow()
        return false
    end
end

"""
Modified-Newton variant of `_td_correct!` (`jacobian_reuse`, SPICE mode only).
The factorization of `fact_a*Mq + Mf` is kept across iterations and steps while
the Newton-matrix coefficient is unchanged (same step size and formula) and the
measured contraction `ρ = ‖δ_{k+1}‖/‖δ_k‖` stays at most `_TD_REUSE_RHO`;
otherwise the Jacobian is refreshed at the current iterate (full Newton). A
stale factorization may declare convergence only with `ρ ≤ _TD_CONVERGE_RHO`
(on top of the SPICE row/update tests), so the remaining error after applying
the last update is at most `ρ/(1-ρ)·|δ| ≤ |δ|`, i.e. within the update
tolerance. A rejected full stale step refreshes instead of backtracking. The
stored `q/f` are corrected with the factorized `Mq/Mf`, so the discrete
equations still hold to round-off (exact discrete charge balance).
"""
function _td_correct_reuse!(w,x,a,history,b,tolerance)
    ev = w.ev
    refresh = !(abs(a-w.fact_a) <= 1e-9*abs(a)) || w.rho > _TD_REUSE_RHO
    _td_try_evaluate!(ev,x;jacobian=refresh) || return (false,:domain,Inf)
    jac_at_x = refresh
    rn = _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales)
    have_dx = false
    for k in 1:w.maxiter
        w.iterations += 1
        fresh = refresh
        if refresh
            if !jac_at_x
                _td_try_evaluate!(ev,x) || return (false,:domain,rn)
                rn = _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales)
            end
            try
                _td_refactor!(w,a)
            catch e
                e isa CircuitSolveError || rethrow()
                return (false,:singular,rn)
            end
            have_dx = refresh = false
        else
            w.reused += 1
        end
        have_dx || _td_solve!(w) || return (false,:singular,rn)
        @. w.xt = x - w.dx
        limited = limit_step!(ev,w.xt,x)
        @. w.dx = w.xt - x
        small = !limited && _td_update_small(w,x,w.xt)
        step_norm = _td_update_norm(w,w.dx,x)
        # Evaluate the trial Jacobian only when a refresh is expected next.
        jacobian = !small && w.rho > _TD_REUSE_RHO
        tn = _td_try_evaluate!(ev,w.xt;jacobian) ? _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales) : Inf
        accepted = tn <= tolerance || tn < (1-1e-4)*rn || (small && isfinite(tn))
        backtracked = false
        if !accepted
            if !fresh
                # The stale direction failed: refresh at x and retry.
                _td_try_evaluate!(ev,x) || return (false,:domain,rn)
                rn = _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales)
                jac_at_x = refresh = true
                w.rho = Inf
                k == w.maxiter && break
                continue
            end
            alpha = 1.0
            for _ in 1:w.max_backtracks
                alpha /= 2
                @. w.xt = x + alpha*w.dx
                tn = _td_try_evaluate!(ev,w.xt;jacobian=false) ?
                    _td_norm(_td_residual!(w.r,ev,a,history,b),w.scales) : Inf
                (tn <= tolerance || tn < (1-1e-4alpha)*rn) && (accepted = true; break)
            end
            accepted || return (false,:line_search,rn)
            jacobian = false
            backtracked = true
        end
        rows = _td_rows_converged(w,ev,a,history,b)
        # Next update with the current factorization: the convergence test and,
        # if the factorization is kept, the next modified-Newton step.
        _td_solve!(w) || return (false,:singular,rn)
        ρ = backtracked || limited ? Inf : step_norm > 0 ? _td_update_norm(w,w.dx,w.xt)/step_norm : 0.0
        w.rho = ρ
        converged = !limited && rows && (fresh || ρ <= _TD_CONVERGE_RHO) && _td_delta_small(w,w.dx,w.xt)
        copyto!(x,w.xt)
        rn = tn
        if converged
            x .-= w.dx
            copyto!(w.q,ev.q); copyto!(w.f,ev.f)
            mul!(w.tmp,w.Mq,w.dx); w.q .-= (w.fact_a/a) .* w.tmp
            mul!(w.tmp,w.Mf,w.dx); w.f .-= w.tmp
            return (true,:converged,rn)
        end
        k == w.maxiter && break
        jac_at_x = jacobian
        refresh = ρ > _TD_REUSE_RHO
        have_dx = !refresh
    end
    return (false,:maxiter,rn)
end

# ---------------------------------------------------------------------------
# Variable-order BDF (`method=:gear`) history: the last `cap = maxorder+2`
# accepted points (index 1 newest; index 1 itself is read from `S.X[1]/S.Q[1]`,
# which event resets may update), order bookkeeping and allocation-free
# scratch for the formula weights, predictor, dense output and the
# divided-difference error estimates.

mutable struct _GearHistory
    cap::Int
    maxorder::Int
    ts::Vector{Float64}
    X::Vector{Vector{Float64}}
    Q::Vector{Vector{Float64}}
    order::Int
    steps_at_order::Int
    tau::Vector{Float64}
    w::Vector{Float64}
    xs::Vector{Vector{Float64}}
    dd::Vector{Vector{Float64}}
    err::Vector{Float64}
    r::Vector{Float64}         # error ratios at orders k-1, k, k+1 (Inf: unavailable)
    reversals::Vector{Int}     # significant sign reversals of dx_i/dt since the restart
    ratemax::Vector{Float64}   # largest |dx_i/dt| since the restart
    oscillatory::Bool
    stabcap::Int               # stability order cap once oscillatory
    a::Float64                 # leading coefficient of the last formula
    V::Matrix{Float64}         # Arnoldi basis (stability check)
    z::Vector{Float64}
end
function _GearHistory(n, maxorder, active::Bool)
    cap = active ? maxorder+2 : 0
    z() = zeros(n)
    return _GearHistory(cap, maxorder, zeros(cap), [z() for _ in 1:cap], [z() for _ in 1:cap], 1, 0,
        zeros(cap+1), zeros(cap+1), Vector{Vector{Float64}}(undef, cap+1),
        [zeros(active ? n : 0) for _ in 1:cap+1], zeros(active ? n : 0), fill(Inf, 3),
        zeros(Int, active ? n : 0), zeros(active ? n : 0), false, maxorder, NaN,
        zeros(active ? n : 0, active ? min(_GEAR_ARNOLDI, n)+1 : 0), zeros(active ? n : 0))
end
_gear_active(G::_GearHistory) = G.cap > 0

function _gear_accept!(G::_GearHistory, t, x, q)
    _gear_active(G) || return G
    cap = G.cap
    xl, ql = G.X[cap], G.Q[cap]
    @inbounds for j in cap:-1:2
        G.ts[j] = G.ts[j-1]; G.X[j] = G.X[j-1]; G.Q[j] = G.Q[j-1]
    end
    G.ts[1] = t; G.X[1] = xl; G.Q[1] = ql
    copyto!(xl, x); copyto!(ql, q)
    return G
end

# Accepted points usable since the last restart.
_gear_points(G, S) = min(S.npts, G.cap)
_gear_X(G, S, j) = j == 1 ? S.X[1] : G.X[j]
_gear_Q(G, S, j) = j == 1 ? S.Q[1] : G.Q[j]

# Order-k BDF step: `a*q + history` approximates dq/dt at `t+h`; the predictor
# extrapolates the polynomial through the last `min(k+1, points)` states.
function _gear_formula!(history, S, G, k, h)
    t = S.ts[1]
    tn = t + h
    G.tau[1] = tn
    @inbounds for j in 1:k
        G.tau[j+1] = G.ts[j]
    end
    _gear_deriv_weights!(G.w, G.tau, k+1, tn)
    a = G.w[1]
    G.a = a
    # history = -a*Q1 + Σ_{j≥2} α_j (Q_j - Q1) (the weights sum to zero): exact
    # cancellation for constant charges, as with the fixed-order formulas.
    Q1 = S.Q[1]
    @inbounds for i in eachindex(history)
        history[i] = -a * Q1[i]
    end
    @inbounds for j in 2:k
        wj = G.w[j+1]
        Qj = G.Q[j]
        for i in eachindex(history)
            history[i] += wj * (Qj[i] - Q1[i])
        end
    end
    return a
end
function _gear_predict!(out, S, G, k, τ)
    p = min(_gear_points(G, S), k+1)
    p == 1 && return copyto!(out, S.X[1])
    _gear_interp_weights!(G.w, G.ts, p, τ)
    for j in 1:p
        G.xs[j] = _gear_X(G, S, j)
    end
    return _gear_combine!(out, G.w, G.xs, p, S.X[1], false)
end
# Dense output (or its rate) of the order-k step polynomial through the new
# point and the k newest accepted points.
function _gear_dense!(out, S, G, k, τ, tnew; rate::Bool=false)
    m = min(k, _gear_points(G, S)) + 1
    G.tau[1] = tnew
    G.xs[1] = S.x
    for j in 1:m-1
        G.tau[j+1] = G.ts[j]
        G.xs[j+1] = _gear_X(G, S, j)
    end
    rate ? _gear_deriv_weights!(G.w, G.tau, m, τ) : _gear_interp_weights!(G.w, G.tau, m, τ)
    return _gear_combine!(out, G.w, G.xs, m, S.X[1], rate)
end

"""
Local-error ratios of an order-k gear step at orders `k-1`, `k`, `k+1` (into
`G.r`; `Inf` where too few points exist): the BDF_j defect in `dq/dt` units is
`q[t_{n+1},…,t_{n+1-j-1}]·Π_{m=1}^{j}(t_{n+1}-t_{n+1-m})` (Newton divided
differences of the charges through the new and accepted points), mapped to
the unknowns through the Newton matrix and weighted like the other methods.
Right after a restart (one accepted point) order 1 uses the rate-based
backward-Euler defect.
"""
function _gear_errors!(S, G, w, k, h, reltol, trtol, atols, rate_atols)
    fill!(G.r, Inf)
    old = _gear_points(G, S)
    maxp = min(k+2, old)                 # highest divided-difference order
    if maxp < k+1                        # only possible for k == 1, one point
        _td_defect_order1!(S.defect, h, S.ts[1], S.QD[1], S.ts[1]+h, S.qd)
        G.r[2] = _gear_ratio!(S, G, w, S.defect, reltol, trtol, rate_atols)
        return G.r
    end
    G.tau[1] = S.ts[1] + h
    copyto!(G.dd[1], S.q)
    @inbounds for j in 1:maxp
        G.tau[j+1] = G.ts[j]
        copyto!(G.dd[j+1], _gear_Q(G, S, j))
    end
    @inbounds for p in 1:maxp, i in (maxp+1):-1:(p+1)
        d, e = G.dd[i], G.dd[i-1]
        s = 1 / (G.tau[i] - G.tau[i-p])
        for l in eachindex(d)
            d[l] = (d[l] - e[l]) * s
        end
    end
    for (slot, j) in enumerate((k-1, k, k+1))
        (j < 1 || j+1 > maxp) && continue
        scale = 1.0
        for m in 1:j
            scale *= G.tau[1] - G.tau[m+1]
        end
        @. S.defect = scale * G.dd[j+2]
        G.r[slot] = _gear_ratio!(S, G, w, S.defect, reltol, trtol, atols)
    end
    return G.r
end
function _gear_order!(G, S)
    if S.npts == 1
        G.order, G.steps_at_order = 1, 0
        fill!(G.reversals, 0)
        fill!(G.ratemax, 0.0)
        G.oscillatory = false
        G.stabcap = G.maxorder
    end
    return min(G.order, _gear_points(G, S))
end

# Stability safeguard: BDF3–5 are only A(α)-stable (sectors 86.0°, 73.4°,
# 51.8° around the negative real axis); a lightly damped oscillatory mode
# outside the sector of the order in use grows (by about the local error per
# step, accumulating over every step). Once any unknown's increment has
# reversed sign `_GEAR_OSC_REVERSALS` times since the last restart (increments
# above the error-control tolerance, rates of at least `_GEAR_OSC_LEVEL` of the
# largest since the restart: an oscillation, not round-off or a small
# overshoot), the modes of the linearized circuit around the current step
# scale are estimated (shift-invert Arnoldi on `(a·dq + df)⁻¹·dq` with the
# existing factorization) and the order is capped at the highest order whose
# stability sector contains them all (2 for a lightly damped resonance; no
# cap for forced oscillations of well-damped circuits) until the next restart.
const _GEAR_OSC_REVERSALS = 4
const _GEAR_OSC_LEVEL = 0.1
const _GEAR_ARNOLDI = 12
const _GEAR_SECTOR = (90.0, 90.0, 86.03, 73.35, 51.84)

function _gear_watch!(G, S, w, reltol, atols)
    (G.oscillatory || S.npts < 3) && return G
    X1, X2, X3 = S.X[1], S.X[2], S.X[3]
    h1, h0 = S.ts[1]-S.ts[2], S.ts[2]-S.ts[3]
    @inbounds for i in eachindex(G.reversals)
        d1, d0 = X1[i]-X2[i], X2[i]-X3[i]
        r1, r0 = abs(d1)/h1, abs(d0)/h0
        G.ratemax[i] = max(G.ratemax[i], r1, r0)
        d1*d0 < 0 || continue
        # Changes resolved by the error control (not round-off) and of
        # oscillation size (not a small overshoot).
        tol = reltol*S.xmax[i] + atols[i]
        min(abs(d1), abs(d0)) > tol || continue
        max(r1, r0) >= _GEAR_OSC_LEVEL*G.ratemax[i] || continue
        G.reversals[i] += 1
        if G.reversals[i] >= _GEAR_OSC_REVERSALS
            G.oscillatory = true
            G.stabcap = _gear_stability_order(G, S, w)
            break
        end
    end
    return G
end

# Highest order whose stability sector contains the estimated modes
# λ = a - 1/μ (μ: Ritz values of (a·dq + df)⁻¹·dq, the modes nearest the
# step scale); 2 if the estimate fails.
function _gear_stability_order(G, S, w)
    n = length(S.x)
    m = min(_GEAR_ARNOLDI, n)
    (m >= 1 && isfinite(G.a)) || return 2
    V, z = G.V, G.z
    dq = w.ev.dq
    v1 = view(V, :, 1)
    v1 .= S.qd .+ 1e-3 .* maximum(abs, S.qd; init=0.0) .* sin.(1:n)
    nv = norm(v1)
    nv > 0 || (v1 .= 1.0; nv = norm(v1))
    v1 ./= nv
    H = zeros(m+1, m)
    k = m
    try
        for j in 1:m
            mul!(z, dq, view(V, :, j))
            solve!(z, w.cache, copy(z))
            for _ in 1:2, i in 1:j
                c = dot(view(V, :, i), z)
                H[i, j] += c
                z .-= c .* view(V, :, i)
            end
            H[j+1, j] = norm(z)
            if H[j+1, j] <= 1e-12*maximum(abs, view(H, 1:j, j); init=1.0)
                k = j
                break
            end
            view(V, :, j+1) .= z ./ H[j+1, j]
        end
    catch e
        e isa CircuitSolveError || rethrow()
        return 2
    end
    cap = G.maxorder
    for μ in eigvals(H[1:k, 1:k])
        abs(μ) > 1e-6/G.a || continue
        λ = G.a - 1/μ
        real(λ) < 0 || continue
        θ = atand(abs(imag(λ)), -real(λ))
        while cap > 2 && θ > _GEAR_SECTOR[cap]
            cap -= 1
        end
    end
    return cap
end

# Order and step-size selection after an accepted order-k step (DASSL-like):
# lower the order when the order-(k-1) error estimate is not larger than the
# order-k one; raise it after k+1 steps at constant order when the order-(k+1)
# estimate is smaller; at most the stability cap once oscillatory. The step follows
# the chosen order's estimate.
# Returns the step-size factor.
function _gear_select!(G, k, retried)
    growth(r, j) = 0.9*max(r, 1e-4)^(-1/(j+1))
    r = G.r
    G.steps_at_order += 1
    new, g = k, growth(r[2], k)
    if k > 1 && isfinite(r[1]) && r[1] <= r[2]
        new, g = k-1, growth(r[1], k-1)
    elseif k < G.maxorder && isfinite(r[3]) && G.steps_at_order >= k+1 && r[3] < r[2] &&
            !(G.oscillatory && k >= G.stabcap)
        new, g = k+1, growth(r[3], k+1)
    end
    if G.oscillatory && new > G.stabcap
        new, g = G.stabcap, isfinite(r[1]) && k == G.stabcap+1 ? growth(r[1], G.stabcap) : min(g, 1.0)
    end
    if new != k
        G.order = new
        G.steps_at_order = 0
    end
    g = clamp(g, 0.2, 2.0)
    retried && (g = min(g, 1.0))
    return g
end

function _gear_ratio!(S, G, w, defect, reltol, trtol, atols)
    err = G.err
    solve!(err, w.cache, defect)
    ratio = 0.0
    @inbounds for i in eachindex(err)
        scale = trtol*(reltol*max(S.xmax[i], abs(S.x[i])) + atols[i])
        ratio = max(ratio, abs(err[i])/scale)
    end
    return ratio
end

# ---------------------------------------------------------------------------
# Integration state: last three accepted points since the last restart
# (`npts` counts all accepted points since the restart).

mutable struct _TDState
    ts::Vector{Float64}
    X::Vector{Vector{Float64}}
    Q::Vector{Vector{Float64}}
    QD::Vector{Vector{Float64}}
    npts::Int
    # trial results at t+h (and TR-BDF2 stage)
    x::Vector{Float64}
    q::Vector{Float64}
    qd::Vector{Float64}
    tg::Float64
    xg::Vector{Float64}
    qg::Vector{Float64}
    qdg::Vector{Float64}
    b::Vector{Float64}
    history::Vector{Float64}
    defect::Vector{Float64}
    values::Vector{Float64}
    xmax::Vector{Float64}
    f::Vector{Float64}
    bnorm::Float64
    gear::_GearHistory
end
function _TDState(n,nsources,gear=_GearHistory(n,_GEAR_MAXORDER,false))
    z() = zeros(n)
    return _TDState(zeros(3),[z() for _ in 1:3],[z() for _ in 1:3],[z() for _ in 1:3],0,
        z(),z(),z(),0.0,z(),z(),z(),z(),z(),z(),zeros(nsources),z(),z(),0.0,gear)
end
function _td_accept!(S,t)
    S.X[3],S.X[2],S.X[1] = S.X[2],S.X[1],S.X[3]
    S.Q[3],S.Q[2],S.Q[1] = S.Q[2],S.Q[1],S.Q[3]
    S.QD[3],S.QD[2],S.QD[1] = S.QD[2],S.QD[1],S.QD[3]
    S.ts[3],S.ts[2],S.ts[1] = S.ts[2],S.ts[1],t
    copyto!(S.X[1],S.x); copyto!(S.Q[1],S.q); copyto!(S.QD[1],S.qd)
    S.npts += 1
    _gear_accept!(S.gear,t,S.x,S.q)
    @. S.xmax = max(S.xmax,abs(S.x))
    return S
end

function _td_qdot!(qd,f::AbstractVector,b)
    @. qd = b - f
    return qd
end

# Predict x at time τ from the accepted history (degree ≤ 2).
function _td_predict!(out,S,τ)
    if S.npts >= 3
        _td_polynomial!(out,τ,(S.ts[3],S.ts[2],S.ts[1]),(S.X[3],S.X[2],S.X[1]))
    elseif S.npts == 2
        _td_polynomial!(out,τ,(S.ts[2],S.ts[1]),(S.X[2],S.X[1]))
    else
        copyto!(out,S.X[1])
    end
    return out
end

_td_reference(b,scales) = _td_norm(b,scales)

"""
One step of `method` (with the given `order`) from the newest accepted point to
`t+h`. `btime` is where sources are sampled at the step end (the left limit at
a breakpoint). Leaves the solution in `S.x/S.q/S.qd`. Returns `(ok, reason)`.
"""
function _td_step!(S,w,c,laws,method,order,h,btime,predict::Bool,atol,rtol,D=nothing)
    t = S.ts[1]
    b,history = S.b,S.history
    if method === :gear
        _td_rhs!(b,S.values,laws,btime,D)
        a = _gear_formula!(history,S,S.gear,order,h)
        predict ? _gear_predict!(S.x,S,S.gear,order,t+h) : copyto!(S.x,S.X[1])
        tolerance = atol + rtol*max(1.0,_td_reference(b,w.scales),S.bnorm)
        ok,reason,_ = _td_correct!(w,S.x,a,history,b,tolerance)
        ok || return (false,reason)
        copyto!(S.q,w.q); copyto!(S.f,w.f); _td_qdot!(S.qd,w.f,b)
        return (true,:converged)
    elseif method == :trbdf2 && order == 2
        γ = _TRBDF2_GAMMA
        S.tg = t + γ*h
        _td_rhs!(b,S.values,laws,S.tg,D)
        formula = _td_trapezoidal(γ*h)
        _td_history!(history,formula,S.Q[1],S.Q[1],S.QD[1])
        predict ? _td_predict!(S.xg,S,S.tg) : copyto!(S.xg,S.X[1])
        tolerance = atol + rtol*max(1.0,_td_reference(b,w.scales),S.bnorm)
        ok,reason,_ = _td_correct!(w,S.xg,formula.a,history,b,tolerance)
        ok || return (false,reason)
        copyto!(S.qg,w.q); _td_qdot!(S.qdg,w.f,b)
        _td_rhs!(b,S.values,laws,btime,D)
        formula = _td_bdf2((1-γ)*h,γ*h)
        _td_history!(history,formula,S.qg,S.Q[1],S.QD[1])
        if predict
            _td_polynomial!(S.x,t+h,(t,S.tg),(S.X[1],S.xg))
        else
            copyto!(S.x,S.xg)
        end
    else
        _td_rhs!(b,S.values,laws,btime,D)
        formula = order == 1 ? _td_backward_euler(h) :
            method == :trapezoidal ? _td_trapezoidal(h) : _td_bdf2(h,t-S.ts[2])
        _td_history!(history,formula,S.Q[1],S.Q[2],S.QD[1])
        predict ? _td_predict!(S.x,S,t+h) : copyto!(S.x,S.X[1])
    end
    tolerance = atol + rtol*max(1.0,_td_reference(b,w.scales),S.bnorm)
    ok,reason,_ = _td_correct!(w,S.x,formula.a,history,b,tolerance)
    ok || return (false,reason)
    copyto!(S.q,w.q); copyto!(S.f,w.f); _td_qdot!(S.qd,w.f,b)
    return (true,:converged)
end

# Weighted local-error ratio (≤1 accepts), filtered through the Newton matrix.
# Points since the last restart for a charge-based defect of this step.
_td_charge_history(S,method,order) =
    S.npts >= (order == 1 || (method == :trbdf2 && order == 2) ? 2 : 3)

# Charge-based defects (dq/dt units, same coefficients as the rate-based ones):
# q'' ≈ 2·DD2(q), q''' ≈ 6·DD3(q) over accepted points since the last restart.
function _td_charge_defect!(S,method,order,h)
    t, d = S.ts[1], S.defect
    tn = t+h
    if order == 1
        t0, t1, t2 = S.ts[2], t, tn
        q0, q1, q2 = S.Q[2], S.Q[1], S.q
        s = 2*(h/2)/(t2-t0)
        @inbounds for i in eachindex(d)
            d[i] = s*((q2[i]-q1[i])/(t2-t1) - (q1[i]-q0[i])/(t1-t0))
        end
        return d
    end
    if method == :trbdf2
        ts, qs = (S.ts[2],t,S.tg,tn), (S.Q[2],S.Q[1],S.qg,S.q)
        coefficient = _TRBDF2_DEFECT*h^2
    else
        ts, qs = (S.ts[3],S.ts[2],t,tn), (S.Q[3],S.Q[2],S.Q[1],S.q)
        hprev = t - S.ts[2]
        coefficient = method == :trapezoidal ? h^2/6 : h*(h+hprev)/6
    end
    x0, x1, x2, x3 = ts
    q0, q1, q2, q3 = qs
    s = 6coefficient/(x3-x0)
    @inbounds for i in eachindex(d)
        a = (q1[i]-q0[i])/(x1-x0); b = (q2[i]-q1[i])/(x2-x1); c = (q3[i]-q2[i])/(x3-x2)
        d[i] = s*((c-b)/(x3-x1) - (b-a)/(x2-x0))
    end
    return d
end

function _td_error_ratio!(S,w,method,order,h,reltol,trtol,atols;charge::Bool=false)
    t = S.ts[1]
    if charge
        _td_charge_defect!(S,method,order,h)
    elseif method == :trbdf2 && order == 2
        _td_defect_order2!(S.defect,_TRBDF2_DEFECT*h^2,t,S.QD[1],S.tg,S.qdg,t+h,S.qd)
    elseif order == 1
        _td_defect_order1!(S.defect,h,t,S.QD[1],t+h,S.qd)
    else
        hprev = t - S.ts[2]
        coefficient = method == :trapezoidal ? h^2/6 : h*(h+hprev)/6
        _td_defect_order2!(S.defect,coefficient,S.ts[2],S.QD[2],t,S.QD[1],t+h,S.qd)
    end
    err = w.dx
    solve!(err,w.cache,S.defect)
    ratio = 0.0
    @inbounds for i in eachindex(err)
        scale = trtol*(reltol*max(S.xmax[i],abs(S.x[i])) + atols[i])
        ratio = max(ratio,abs(err[i])/scale)
    end
    return ratio
end

# Dense output at τ in (t_n, t_{n+1}) after the step has been computed (before
# acceptance): polynomial of the method's order through the step's points.
function _td_dense!(out,S,method,order,τ,tnew;rate::Bool=false)
    method === :gear && return _gear_dense!(out,S,S.gear,order,τ,tnew;rate)
    t = S.ts[1]
    poly! = rate ? _td_polynomial_rate! : _td_polynomial!
    if method == :trbdf2 && order == 2
        poly!(out,τ,(t,S.tg,tnew),(S.X[1],S.xg,S.x))
    elseif order >= 2 && S.npts >= 2
        poly!(out,τ,(S.ts[2],t,tnew),(S.X[2],S.X[1],S.x))
    else
        poly!(out,τ,(t,tnew),(S.X[1],S.x))
    end
    return out
end

# Rate at τ of the polynomial through the charges of the dense-output points.
function _td_dense_charge_rate!(out,S,method,order,τ,tnew)
    if method === :gear
        G = S.gear
        m = min(order,_gear_points(G,S)) + 1
        G.tau[1] = tnew
        G.xs[1] = S.q
        for j in 1:m-1
            G.tau[j+1] = G.ts[j]
            G.xs[j+1] = _gear_Q(G,S,j)
        end
        _gear_deriv_weights!(G.w,G.tau,m,τ)
        return _gear_combine!(out,G.w,G.xs,m,S.Q[1],true)
    end
    t = S.ts[1]
    if method == :trbdf2 && order == 2
        _td_polynomial_rate!(out,τ,(t,S.tg,tnew),(S.Q[1],S.qg,S.q))
    elseif order >= 2 && S.npts >= 2
        _td_polynomial_rate!(out,τ,(S.ts[2],t,tnew),(S.Q[2],S.Q[1],S.q))
    else
        _td_polynomial_rate!(out,τ,(t,tnew),(S.Q[1],S.q))
    end
    return out
end

# Rate at an accepted point `τ` from the accepted points since the last
# restart (`m` newest, at least two): derivative of their interpolating
# polynomial (left-sided at a breakpoint). Used when the index-1 rate system
# is singular (storage on source-determined nodes).
function _td_history_rate!(out,S,τ,m=min(S.npts,3))
    if m >= 3
        _td_polynomial_rate!(out,τ,(S.ts[3],S.ts[2],S.ts[1]),(S.X[3],S.X[2],S.X[1]))
    else
        _td_polynomial_rate!(out,τ,(S.ts[2],S.ts[1]),(S.X[2],S.X[1]))
    end
    return out
end

function _nl_storage_unknown(c,i)
    S = c.storage
    return any(!iszero, nonzeros(S)[p] for p in nzrange(S,i))
end

_td_unit_tolerance(unit,vntol,abstol,chgtol) =
    unit == :volt ? vntol : unit == :ampere ? abstol : unit == :coulomb ? chgtol : vntol

_td_close(a,b) = abs(a-b) <= 8eps(max(abs(a),abs(b)))

# The first output time `_td_close` to `v`, else `v`. Output times are
# strictly increasing and non-negative, so only the neighbours of `v`'s
# insertion point can be that close.
function _td_snap(t,v)
    i = searchsortedfirst(t,v)
    for k in max(1,i-2):min(length(t),i+1)
        _td_close(t[k],v) && return t[k]
    end
    return v
end

"""
    solve_transient(c::CompiledNonlinearCircuit, times; waveforms=Dict(),
        initial=nothing, guess=nothing, method=:trapezoidal, adaptive=true,
        reltol=1e-3, abstol=1e-12, vntol=1e-6, chgtol=1e-14, trtol=7,
        xtol_abs=nothing, residual_abstol=nothing,
        signal_magnitudes=Dict(), tolerance_fraction=1e-3,
        maxstep=nothing, minstep=nothing, maxsteps=1_000_000, breakpoints=[],
        save_steps=false, force_output_steps=false, energy=!adaptive,
        atol=1e-10, rtol=1e-8, maxiter=nothing, max_backtracks=nothing,
        sparse_jacobian=nothing, jacobian_reuse=:auto, threaded=:auto, maxorder=5,
        bypass=false, partition=nothing, domain_size=nothing, latency_tol=nothing,
        derivative=:consistent, projection=:all, save=:all, optimize=:none)

Charge-form implicit integration of `d q(x)/dt + f(x) = b(t)` with the
original nonlinear charges/fluxes (no `C*v` linearization, so charge is
conserved to Newton tolerance).

Methods (`method`): `:trapezoidal` (default, SPICE-like), `:backward_euler`,
variable-coefficient `:bdf2` (Gear-2), L-stable `:trbdf2` (γ = 2-√2) and
`:gear` (alias `:bdf`): variable-order, variable-step BDF of orders
1–`maxorder` (default 5) in Lagrange form on the same charge-form corrector,
with divided-difference error estimates at orders k-1, k, k+1, DASSL-style
order selection, order-matched predictor/dense output, order 1 after
restarts, and a stability cap for lightly damped oscillatory modes (BDF3–5 are
only A(α)-stable; see [Transient analysis](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/transient/#Variable-order-BDF)). Trapezoidal can ring on
stiff/algebraic modes; BDF2/TR-BDF2 damp them; `:gear` pays off at tight
tolerances on non-oscillatory or well-damped circuits.

Adaptive mode (default): local truncation error is estimated per step from
divided differences of `dq/dt`, mapped to the unknowns through the Newton
matrix, and required to satisfy
`|err_i| <= trtol*(reltol*max|x_i| + atol_i)` with `max|x_i|` the largest
magnitude reached so far and `atol_i` = `vntol` (volts and other
dimensionless/radian unknowns), `abstol` (amperes) or `chgtol` (coulombs).
Unknowns without storage (source and branch currents, resistive and
source-driven nodes) have no truncation error at the step points; with the
second-order one-step methods (not `:gear`) and consistent rates (not with
events, ideal lines or history rates) the step's interpolating polynomial
must also reproduce them at the step midpoint to the Newton tolerance:
the dense output's residual there, mapped through the Newton matrix, and the
divided-difference estimate of the same interpolation error must satisfy
`|δ_i| <= reltol*max|x_i| + atol_i` (no `trtol`; direct estimates). This
resolves conduction pulses, junction turn-on/off and rail limits that a
charge's divided differences pass over; where the divided-difference
estimate is far below the tolerance the midpoint evaluation is skipped, and
a step is rejected for it at most 4 times (`projection=:none` turns it off).
Rejected steps shrink by at most ×0.125 (safety 0.9, exponent 1/(order+1));
accepted ones follow a PI controller (exponents 0.7/(order+1), 0.4/(order+1))
and grow by at most ×2, not at all right after a rejection. Newton starts from a polynomial
predictor; each step allows `maxiter` (default 10, SPICE ITL4) corrector
iterations and a failed corrector shrinks the step by 8. `maxstep` defaults to
`(t_end-t_start)/50`, `minstep` to `1e-9*maxstep`; reaching `minstep` raises
`NonlinearConvergenceError`. `maxsteps` bounds attempted steps.

This is per-step error control with SPICE/Spectre semantics (`trtol` is
SPICE's TRTOL; `max|x_i|` is Spectre's `relref=sigglobal`). Global error is
therefore not proportional to `reltol`: tightening `reltol` by 8 (orders 2) or
4 (backward Euler) reduces it about 4x / 2x. In the damped test circuits the
global error is a few `trtol*reltol*max|x|` at default settings and about
2–10 `reltol*max|x|` with `trtol=1`; oscillatory circuits accumulate phase
error per period. `vntol` (1 µV) is an absolute floor: lower it for µV-scale
signals (e.g. Josephson junctions).

`xtol_abs` overrides the absolute unknown tolerances for both local-error
control and Newton updates: a partial dictionary keyed by `c.unknown_names`
(case-insensitive), or a full vector in that order. `signal_magnitudes`
declares positive expected unknown magnitudes; their tolerances are
`tolerance_fraction*magnitude` (default `1e-3`, in `(0,1]`), with explicit
`xtol_abs` entries taking precedence. Unspecified unknowns keep unit defaults.
`residual_abstol` independently overrides Newton residual-row absolute
tolerances by `c.row_names`, or a full vector in that order. All values use
base SI units, optionally checked with `SIValue`; residual rows have their
own units (e.g. KCL in amperes, not volts). These options require
`adaptive=true`; they do not change solver scaling or promise global accuracy.
Unknown tolerances also apply to DC/held-storage initialization Newton updates;
initialization residual checks still use `atol`/`rtol`.
For ideal transmission lines, configured unknown floors also propagate to
the voltage-wave history error test as `atol_p + atol_n + Z0*atol_i`.

Breakpoints (`breakpoints` plus every source's `source_breakpoints`, e.g. PULSE,
PWL and EXP corners) are never stepped over; integration restarts there with a
first-order step. Outputs at `times` use dense output (interpolating polynomial
of the method's order) unless a step lands on them; `force_output_steps=true`
makes steps land on every output time, `save_steps=true` also returns every
accepted step (listed in `step_times`). Where the step control evaluated the
midpoint update δ (see above), the dense output of the step is
`x̃(τ) - 4s(1-s)*δ` with `s` the fraction of the step (zero correction at the
step points): it stays a polynomial, its rates are consistent with it, and
most of the interpolation error of algebraic unknowns is removed. Dense
outputs are then projected onto the fast/algebraic manifold where the
interpolant misses it by more than the step's local-error tolerance
`trtol*(reltol*max|x|+atol)`: unknowns without storage, or with time
constants far below the step (source-driven nodes behind junction
capacitances), are re-solved at the output time with the slow states held
(chord/Newton iterations on the corrector's factorization; not with events,
ideal lines or history rates; a step whose midpoint update δ already
passes this test on the screened unknowns keeps its corrected outputs without
further evaluation). `projection=:none` keeps the plain
interpolant (and SPICE's step control without the midpoint check); a
collection of unknown names restricts the screening to those unknowns (a
projected sample is still solved as a whole); with
`save`, `:all` screens the unknowns behind the saved outputs. A step with
eight or more dense outputs is screened as a whole first: when the first
projection update at five outputs spread evenly over the step is within a
quarter of the tolerance, the step's outputs keep the (corrected) interpolant
without being screened one by one.

`save` ([`OutputSelection`](@ref): `:all`, the default, or selectors such as
`"V(out)"`, `"V(a,b)"`, `"I(R1)"`, `"I(x_d1)"`, `"I(xm1.d)"` and the classes
`:nodes`, `:currents`, `:derivatives`, `:energy`) selects the outputs a
caller will read: unless `:currents` is selected, `currents` holds only the
selected elements/blocks/devices (all terminals of a device), and the
dense-output projection screens only the unknowns behind the selection.
States are always complete; `derivative` and the energies stay available on
demand. `run_netlist` passes the selection of `.save` (no `.meas`).
`optimize` (`:none` default, `:exact`, `:reduced`) integrates the circuit
optimized for `save` ([`optimize_for_selection`](@ref)) and returns a
`SelectedResult` answering the saved quantities under their original names
(other fields forwarded). `:exact` removes what cannot influence the selection
and simplifies exactly; local error control covers every retained state.
`:reduced` also replaces unobserved linear subnetworks by PRIMA blocks
validated to `tolerance` (relative, default 1e-3, or `ReductionOptions`) over
`bandwidth` Hz (required). Initial/guess dictionaries and vectors are mapped by
unknown names. See [Output selection](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/reduction/#Output-selection).

Outputs are demand-driven: the run stores states and source values;
`derivative`, `currents[name]`, `stored_energy` and `energy_balance` are
computed from them on first access and cached (identical to an eager pass).
Resistor/inductor/source currents need only the states; capacitor and
N-terminal device currents (`f + dq*ydot`, typed per device) need the rates.
`derivative=:consistent` (default) gives the consistent index-1 rate at every
sample (one index-1 solve per sample on first need; the factorization is
reused while the matrix is unchanged, e.g. once for linear circuits);
`derivative=:interpolated` takes the rates of the method's interpolating
polynomial through the accepted points (no solve; accurate to the
integration error, as always with events, ideal lines or source-determined
storage).

`adaptive=false` restores legacy fixed stepping: steps of at most `maxstep`
(default the smallest output spacing) that land on every output time, halving
only on Newton failure (`maxiter` default 80) with `minstep` default
`maxstep/2^20`; no predictor, residual-only Newton convergence.

Sources: constants, `SinusoidalSource`, `PulseSource` (also netlist PULSE),
`PWLSource`, `ExpSource`, `SFFMSource` and arbitrary callables `t -> value`
(rates by `ForwardDiff`). At a breakpoint the arriving step samples sources at
the left limit; samples stored at breakpoints are therefore left-sided for
discontinuous laws.

The corrector Newton uses one `LinearSolveCache` per run with one fixed sparse
pattern (one symbolic analysis; `sparse_jacobian=nothing` chooses sparse when
the evaluator is sparse or the circuit has ≥ 32 unknowns), residual-only
line-search trials (`max_backtracks`, default 8) and the `limit_step!` device
limiting hook. Adaptive convergence follows SPICE: every residual row within
`reltol` of its largest term plus `abstol`/`vntol`, and the next Newton update
`|δx_i| <= reltol*|x_i| + atol_i`; that last update is then applied without
re-evaluation (charges/currents linearized), so the stored charges satisfy the
discrete equations to round-off (exact discrete charge balance). Legacy mode
uses the scaled residual test `atol + rtol*max(1, |b|)` (row-scaled, as in DC)
plus each row's floating-point noise floor of its terms (`a*q`, history, `f`,
`b` cancel at small steps), and accepts a full Newton update negligible
against that tolerance (relative to `max(|x|, state scale)`) as converged.
`atol`/`rtol`/`maxiter` also control the DC/initialization Newton.

`jacobian_reuse` (adaptive mode): `:never` refactors the Newton matrix every
iteration (full Newton); `:always` uses modified Newton, keeping a factorization
across iterations and across steps with the same Newton-matrix coefficient
(same step size and formula) while the measured contraction
`‖δ_{k+1}‖/‖δ_k‖` (update-tolerance norm) is at most 0.3, refreshing it
otherwise; convergence with a stale factorization additionally requires
contraction ≤ 0.5, so the remaining Newton error stays within the update
tolerance, and stored charges keep exact discrete balance. `:auto` (default) is
`:always` from $(_TD_REUSE_MIN_UNKNOWNS) unknowns (where factorization cost
matters) and `:never` below. Results agree with full Newton to the requested
tolerances, not bitwise.

`threaded` (`:auto`, `true`, `false`): device kernels run on several tasks
through `ThreadedEvaluator` and output samples (states, rates, energies) are
computed on several tasks. Both are bitwise identical to the serial
computation for any thread count. `:auto` enables them only when Julia runs
with several threads, from 1024 devices (kernels, `_THREADED_MIN_DEVICES`) and
2048 unknowns (samples, `_TD_THREADED_MIN_UNKNOWNS`).
Latency (opt-in): `bypass=true` uses the evaluator's SPICE device bypass
(`NonlinearEvaluator(c; bypass=true)`; results agree to the bypass
tolerances); `partition`, `domain_size`, `latency_tol` are passed to the
Newton Jacobian's `LinearSolveCache` (block/domain partitioned, latency-aware
refactorization; `partition=false`, the default, is the monolithic path).
`initial=nothing` starts from the DC operating point at the first time;
storage dictionaries and complete states are checked as in
`initialize_nonlinear`. `derivative` is the consistent index-1 rate at each
reported state.

Storage on source-determined nodes (capacitance directly across an ideal
voltage source, e.g. junction or overlap capacitance on an ideal supply) makes
the index-1 rate system singular (`initialize_nonlinear` returns
`derivative === nothing`); the charge-form corrector integrates such circuits
like SPICE. Every method then (re)starts with a backward-Euler step at the
initial point and at breakpoints (no initial rate is needed), local error is
estimated from divided differences of the charges (rate-based defects of
storage unknowns only right after a restart, where the source currents jump
with the source slope), and `derivative` is the derivative of the method's
interpolating polynomial through the accepted points (dense output; at an
accepted point the backward polynomial since the last restart, left-sided at
breakpoints; at the initial point the forward one). These rates are accurate
to the integration error; trapezoidal source currents of such loops ring by
one step (as in SPICE), and so do their rates. Circuits whose time-stepping
matrix is singular as well still raise `CircuitSolveError`.

Event devices (e.g. `HystereticSwitch`, hotspots) and ideal `T` lines: events
are located on the dense output, stepped to exactly and restarted from (listed
in `events`, see `event_times`); lines use the method of characteristics with
steps at most the shortest delay and delay breakpoints. See
[Transient analysis](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/transient/#Events-and-event-devices).

Energy: `stored_energy` is the stored energy at the reported samples:
capacitors, inductors and couplings, constitutive branch models, N-terminal
devices with conservative charges (symmetric charge Jacobian: `∫ y⋅dq` by
quadrature, or a declared `stored_energy`; see `device_energy_class`),
state-space blocks with a storage function (`xᵀPx/2`) and the energy in flight
on ideal `T` lines (`Σ_k ∫_{t-TD}^{t} w_k² ds/(4Z0)` of the history waves
`w_k = v_k + Z0 i_k`). `energy_balance = stored - initial + nonconservative -
work`, where `work` integrates source power minus losses (resistors,
constitutive losses, device static power `y⋅f(y)`, block dissipation and the
port power of blocks without a storage function) and `nonconservative` is
`∫ y⋅dq` of device charges without a stored-energy function (e.g. Meyer gate
charges); both are integrated over every accepted step when `energy=true`
(trapezoidal/chord rule; default only in legacy mode for circuits without
N-terminal devices or lines) or over the reported samples when
`energy=false` (cheap diagnostic). [`energy_terms`](@ref) itemizes supplied,
dissipated, non-conservative and absorbed energy (also per component).
Terminal currents of N-terminal devices are reported in `currents` as
`"<instance>.<terminal>"` (into the device, including displacement current).
"""
function solve_transient(c::CompiledNonlinearCircuit,times;waveforms=Dict(),
        initial=nothing,guess=nothing,method=:trapezoidal,adaptive::Bool=true,
        reltol=1e-3,abstol=1e-12,vntol=1e-6,chgtol=1e-14,trtol=7,
        xtol_abs=nothing,residual_abstol=nothing,
        signal_magnitudes=Dict(),tolerance_fraction=1e-3,
        maxstep=nothing,minstep=nothing,maxsteps=1_000_000,breakpoints=Float64[],
        save_steps::Bool=false,force_output_steps::Bool=false,energy=nothing,
        atol=1e-10,rtol=1e-8,maxiter=nothing,max_backtracks=nothing,sparse_jacobian=nothing,
        jacobian_reuse::Symbol=:auto,threaded=:auto,maxorder::Integer=_GEAR_MAXORDER,
        bypass::Bool=false,partition=nothing,domain_size=nothing,latency_tol=nothing,
        derivative::Symbol=:consistent,projection=:all,save=:all,optimize::Symbol=:none,
        tolerance=nothing,bandwidth=nothing)
    _nl_capability(c,:td)
    derivative in (:consistent,:interpolated) ||
        throw(ArgumentError("derivative must be :consistent or :interpolated"))
    # Output-driven optimization: solve the circuit optimized for `save` and
    # return its result under the original names (`SelectedResult`).
    if optimize !== :none
        r = _optimized_transient(c,times,save,optimize,tolerance,bandwidth;waveforms,initial,guess,method,
            adaptive,reltol,abstol,vntol,chgtol,trtol,xtol_abs,residual_abstol,signal_magnitudes,
            tolerance_fraction,maxstep,minstep,maxsteps,breakpoints,save_steps,force_output_steps,energy,
            atol,rtol,maxiter,max_backtracks,sparse_jacobian,jacobian_reuse,threaded,maxorder,bypass,
            partition,domain_size,latency_tol,derivative,projection)
        r === nothing || return r
    end
    restrict,selected,save_mask = _td_save_selection(c,save)
    projected = _td_projection_mask(c,projection,save_mask)
    linear_options = NamedTuple(k => v for (k, v) in pairs((; partition, domain_size, latency_tol)) if v !== nothing)
    method === :bdf && (method = :gear)
    method in _TD_METHODS ||
        throw(ArgumentError("nonlinear TD method must be one of $(join(_TD_METHODS,", "))"))
    t = [_check_real(v,"sample time";minimum=0) for v in times]
    length(t)>=2 && all(>(0),diff(t)) || throw(ArgumentError("TD sample times must be strictly increasing"))
    span = t[end]-t[1]
    limit = maxstep===nothing ? (adaptive ? span/50 : minimum(diff(t))) :
        _check_real(maxstep,"maxstep";minimum=0,strict=true)
    # Ideal T lines: steps never exceed the shortest delay (the delayed waves
    # at a step end then come from accepted history; method of characteristics).
    lines = _tlines(c)
    isempty(lines) || (limit = min(limit, minimum(l.delay for l in lines)))
    floorstep = minstep===nothing ? (adaptive ? 1e-9limit : limit/2^20) :
        _check_real(minstep,"minstep";minimum=0,strict=true)
    floorstep<=limit || throw(ArgumentError("minstep exceeds maxstep"))
    1 <= maxorder <= _GEAR_MAXORDER || throw(ArgumentError("maxorder must lie in 1:$(_GEAR_MAXORDER)"))
    method === :gear && !adaptive && throw(ArgumentError("method=:gear needs adaptive=true (order selection uses the local-error estimates)"))
    budget = _hb_integer(maxsteps,"maxsteps";minimum=1)
    rel = _check_real(reltol,"reltol";minimum=0,strict=true)
    tr = _check_real(trtol,"trtol";minimum=0,strict=true)
    atols_by_unit = (_check_real(vntol,"vntol";minimum=0,strict=true),
        _check_real(abstol,"abstol";minimum=0,strict=true),
        _check_real(chgtol,"chgtol";minimum=0,strict=true))
    signal_magnitudes isa AbstractDict ||
        throw(ArgumentError("signal_magnitudes must be a name-to-value dictionary"))
    configured = xtol_abs !== nothing || !isempty(signal_magnitudes)
    !adaptive && (configured || residual_abstol !== nothing) &&
        throw(ArgumentError("named/vector tolerances and signal_magnitudes require adaptive=true"))
    default_atols = [_td_unit_tolerance(u,atols_by_unit...) for u in c.unknown_units]
    atols = _nl_tolerance_vector(default_atols,
        c.unknown_names,c.unknown_units,xtol_abs,"xtol_abs";
        signal_magnitudes,tolerance_fraction,strict=true)
    row_atols = _nl_tolerance_vector(
        [_td_unit_tolerance(u,atols_by_unit...) for u in c.row_units],
        c.row_names,c.row_units,residual_abstol,"residual_abstol";strict=true)
    # Default per-step tracking only in legacy mode for circuits without
    # N-terminal devices or ideal lines (device evaluations per step are opt-in).
    track = energy === nothing ? !adaptive && !_nl_has_terminal_devices(c) && !_has_tlines(c) : energy
    track isa Bool || throw(ArgumentError("energy must be true, false or nothing"))
    newton_limit = maxiter === nothing ? (adaptive ? 10 : 80) : _hb_integer(maxiter,"maxiter")
    init_limit = maxiter === nothing ? 80 : newton_limit
    backtracks = max_backtracks === nothing ? (adaptive ? 8 : 40) : _hb_integer(max_backtracks,"max_backtracks")
    points = collect(breakpoints)
    points isa AbstractVector || throw(ArgumentError("breakpoints must be one-dimensional"))
    user_breaks = [_check_real(v,"breakpoint";minimum=t[1]) for v in points]
    all(<=(t[end]),user_breaks) || throw(ArgumentError("breakpoints must lie within the output interval"))
    laws = _nl_laws(c,waveforms)
    # Event devices: modes live in the device parameters, so the run works on a
    # private copy of the circuit (the caller's circuit keeps its static modes).
    crun = _nl_has_event_devices(c) ? deepcopy(c) : c
    events = crun === c ? nothing : _TDEvents(crun)
    init_options = configured ? (;xtol_abs=atols,reltol=rel) : (;)
    init = events === nothing ?
        initialize_nonlinear(c;initial,t=t[1],waveforms,guess,atol,rtol,maxiter=init_limit,init_options...) :
        _td_events_initial!(events,crun;initial,t=t[1],waveforms,guess,atol,rtol,maxiter=init_limit,init_options...)

    n = length(init.state)
    ev = NonlinearEvaluator(crun; bypass)
    device_threads,output_threads = _td_thread_plan(threaded,ev,n)
    evaluator = device_threads ? ThreadedEvaluator(ev) : ev
    delays = isempty(lines) ? nothing : _TDDelays(lines,span,atols_by_unit[1];
        unknown_atols=configured ? atols : nothing,default_atols)
    delays === nothing || (evaluator = _DelayEvaluator(evaluator,lines))
    w = _TDCorrector(crun,evaluator;sparse_jacobian,xtol_abs=atols,rtol_abs=row_atols,xtol_rel=rel,
        spice=adaptive,maxiter=newton_limit,max_backtracks=backtracks,jacobian_reuse,linear_options)
    # Function barrier: the evaluator type depends on the circuit's device groups.
    return _td_integrate(crun,w,laws,t,init.state,user_breaks,
        (;adaptive,force_output_steps,save_steps,floorstep,limit,span,budget,track,method,rel,tr,atol,rtol,atols,
          output_threads,history_rates=init.derivative === nothing,events,delays,result_circuit=c,
          maxorder=Int(maxorder),interpolated_rates=derivative === :interpolated,projected,
          algebraic_check=projection !== :none,restrict,selected))
end

# Backward-Euler re-solve after an event: algebraic unknowns may jump far from
# the predictor (e.g. a switch node swinging onto a diode), so full Newton with
# SPICE-style acceptance of limited steps and up to 100 iterations is used.
function _td_relaxed_step!(S,w,c,laws,method,h,btime,adaptive,atol,rtol,delays)
    reuse,maxiter = w.reuse,w.maxiter
    w.relaxed,w.reuse,w.maxiter = true,false,max(maxiter,100)
    try
        return _td_step!(S,w,c,laws,method,1,h,btime,adaptive,atol,rtol,delays)
    finally
        w.relaxed,w.reuse,w.maxiter = false,reuse,maxiter
        w.fact_a = NaN   # the cached factorization is no longer the reuse matrix
        w.rho = Inf
    end
end

# Delay breakpoints: a discontinuity at `τ` reaches the far port one delay
# later. Inserted into the stop list as restarts (merged within minstep).
_td_schedule_delays!(stops,restart_set,::Nothing,τ,tend,floorstep) = nothing
function _td_schedule_delays!(stops,restart_set,delays,τ,tend,floorstep)
    for l in delays.lines
        v = τ+l.delay
        v < tend || continue
        delays.breakpoints < delays.max_breakpoints || continue
        k = searchsortedfirst(stops,v)
        if k <= length(stops) && abs(stops[k]-v) < floorstep
            push!(restart_set,stops[k])
        elseif k > 1 && abs(stops[k-1]-v) < floorstep && stops[k-1] > τ
            push!(restart_set,stops[k-1])
        else
            insert!(stops,k,v); push!(restart_set,v)
            delays.breakpoints += 1
        end
    end
    return nothing
end

# Initial modes of event devices: the initial point is solved with frozen
# modes, every device picks the mode consistent with it, and the solve repeats
# until no mode changes.
function _td_events_initial!(E,crun;kwargs...)
    for d in eachindex(E.devices)
        event_freeze!(E.devices[d],true)
    end
    for _ in 1:32
        init = initialize_nonlinear(crun;kwargs...)
        _td_events_initialize!(E,init.state,kwargs[:t]) || return init
    end
    throw(CircuitSolveError("event devices have no consistent initial mode (modes keep changing at the initial point)"))
end

# Samples are stored as consecutive columns of flat vectors (`n` values each).
_td_columns(v,n,m) = reshape(v,n,m)

function _td_merge_steps(out_t,out_x,out_work,out_rate,step_t,step_x,step_work,step_rate,rate_outputs::Bool,n)
    T = vcat(out_t,step_t); W = vcat(out_work,step_work)
    keep = Int[]
    for k in sortperm(T)
        (isempty(keep) || !_td_close(T[keep[end]],T[k])) && push!(keep,k)
    end
    no,ns = length(out_t),length(step_t)
    X = hcat(_td_columns(out_x,n,no),_td_columns(step_x,n,ns))[:,keep]
    R = rate_outputs ? hcat(_td_columns(out_rate,n,no),_td_columns(step_rate,n,ns))[:,keep] : zeros(n,0)
    return T[keep],X,W[keep],R
end

# Unknowns from which `threaded=:auto` computes output samples on several tasks.
const _TD_THREADED_MIN_UNKNOWNS = 2048
function _td_thread_plan(threaded,ev,n)
    threaded isa Bool && return (threaded,threaded)
    threaded === :auto || throw(ArgumentError("threaded must be true, false or :auto"))
    Threads.nthreads() > 1 || return (false,false)
    return (_threaded_devices(ev) >= _THREADED_MIN_DEVICES,n >= _TD_THREADED_MIN_UNKNOWNS)
end

function _td_integrate(c,w,laws,t,x_init,user_breaks,options)
    (;adaptive,force_output_steps,save_steps,floorstep,limit,span,budget,track,method,rel,tr,atol,rtol,atols,
      output_threads,history_rates,events,delays,result_circuit,maxorder,interpolated_rates,projected,
      algebraic_check,restrict,selected) = options
    # Rates of reported samples from the discrete history (interpolating
    # polynomials) also for event devices (modes change between samples) and
    # ideal lines (no index-1 rate system with delayed waves), and on request.
    exact_rates = !(history_rates || events !== nothing || delays !== nothing)
    rate_outputs = !exact_rates || interpolated_rates
    ev = w.ev
    n = length(x_init)
    branches = _transient_branches(c)
    ew = _NLEnergyWorkspace(c,branches)
    S = _TDState(n,length(laws),_GearHistory(n,maxorder,method === :gear))
    G = S.gear

    # Restart breakpoints (sources + user) and plain stops (outputs if forced).
    restarts = copy(user_breaks)
    for l in laws
        append!(restarts,source_breakpoints(l.law,t[1],t[end]))
    end
    # Waves launched at the start arrive one delay later (and so on, scheduled
    # dynamically from every restart; see `_td_schedule_delays!`).
    if delays !== nothing
        for l in delays.lines
            t[1]+l.delay < t[end] && push!(restarts,t[1]+l.delay)
        end
    end
    restarts = sort!(unique(_td_snap.(Ref(t),filter(v->t[1]<v<=t[end],restarts))))
    stops = adaptive && !force_output_steps ? vcat(restarts,t[end]) : vcat(restarts,t[2:end])
    stops = sort!(unique(stops))
    # Never schedule a sub-minstep sliver between nearly coincident stops.
    merged = Float64[]
    for v in stops
        if !isempty(merged) && v-merged[end] < floorstep
            merged[end] in restarts && push!(restarts,v)
            merged[end] = v
        else
            push!(merged,v)
        end
    end
    stops = merged
    restart_set = Set(restarts)

    # Initial accepted point.
    x0 = copy(x_init)
    copyto!(S.x,x0)
    delays === nothing || _td_delay_record!(delays,t[1],x0,true)
    start_events = events !== nothing && _td_events_start!(events,x0,t[1],rel)
    evaluate!(ev,x0;jacobian=false)
    _td_rhs!(S.b,S.values,laws,t[1],delays)
    copyto!(S.q,ev.q); copyto!(S.f,ev.f); _td_qdot!(S.qd,ev.f,S.b)
    S.xmax .= 0.0
    _td_accept!(S,t[1]); S.npts = 1
    S.bnorm = _td_norm(S.b,w.scales)

    # States (and rates) of the samples as consecutive columns of flat vectors.
    out_x = copy(x0); out_t = [t[1]]; out_work = [0.0]
    sizehint!(out_x,n*length(t)); sizehint!(out_t,length(t)); sizehint!(out_work,length(t))
    # Projection of dense outputs and algebraic error control (not with
    # history rates, events or delays; the check not with `:gear`, whose
    # order selection uses its own error estimates, nor `projection=:none`).
    algebraic_unknowns = algebraic_check && exact_rates && adaptive && method !== :gear ?
        [i for i in 1:n if !_nl_storage_unknown(c,i)] : Int[]
    workspace = exact_rates && (any(projected) || !isempty(algebraic_unknowns)) ?
        _TDProjection(c,n,length(laws),_td_inner(ev).limiting,projected) : nothing
    projection = any(projected) ? workspace : nothing
    algebraic = isempty(algebraic_unknowns) ? nothing :
        _TDAlgebraicCheck(workspace,algebraic_unknowns,n)
    step_t = save_steps ? [t[1]] : Float64[]
    step_x = save_steps ? copy(x0) : Float64[]
    # Rates from the discrete history when the index-1 rate system is singular
    # (`history_rates`); the first sample's rate is filled once later points exist.
    out_rate = rate_outputs ? sizehint!(zeros(n),n*length(t)) : Float64[]
    # Storage on source-determined nodes (`history_rates`): the source current
    # jumps with the source slope (initial point, breakpoints) and trapezoidal
    # rates ring on it, so q̇-based defects of exactly known charges land on
    # it without shrinking with h. Defects then come from divided differences
    # of the charges themselves (as SPICE does) once enough points exist since
    # the last restart; before that the q̇-based defect is checked on storage
    # unknowns only.
    lte_atols = history_rates ? [_nl_storage_unknown(c,i) ? atols[i] : Inf for i in 1:n] : atols
    step_rate = rate_outputs && save_steps ? zeros(n) : Float64[]
    initial_rate_pending = rate_outputs
    rbuf = zeros(n)
    step_work = save_steps ? [0.0] : Float64[]
    work = 0.0
    power = track ? _nl_power(ew,x0,S.values)::Float64 : 0.0
    track && _nl_nc_start!(ew,x0)
    next_out = 2
    accepted,rejected,attempts = 0,0,0
    # Adaptive TR/BDF2 restart with one first-order step (LTE needs history);
    # legacy TR is self-starting from the consistent initial rate. Without a
    # consistent rate (`history_rates`: source currents of capacitor-source
    # loops jump with the source slope) every method restarts with backward
    # Euler, which needs no rate (SPICE-like).
    order_of(m) = m === :gear ? _gear_order!(G,S) : m == :backward_euler ? 1 :
        (S.npts == 1 && (m == :bdf2 || ((adaptive || history_rates) && m == :trapezoidal) ||
            (history_rates && m == :trbdf2))) ? 1 : 2
    xbuf = zeros(n)

    # `work`/`power` are passed in (not captured) to keep the loop variables unboxed.
    record_output!(τ,x,partial,work,power,rate) = begin
        push!(out_t,τ); append!(out_x,x)
        rate_outputs && append!(out_rate,rate)
        if track
            if partial
                _nl_rhs!(S.b,S.values,laws,τ)
                p = _nl_power(ew,x,S.values)::Float64
                push!(out_work,work + (τ-S.ts[1])*(power+p)/2 - _nl_nc_work!(ew,x,false)::Float64)
            else
                push!(out_work,work)
            end
        else
            push!(out_work,0.0)
        end
    end

    # Event handling: after a located event a backward-Euler micro-step
    # (`post_event`) re-solves the algebraic unknowns in the new modes; the
    # integration then restarts (order 1, consistent rates) with the step size
    # used before the event.
    post_event = false
    h_saved = 0.0
    event_chain = 0
    max_ratio = adaptive ? 0.0 : NaN

    current = t[1]
    stop_index = 1
    previous_ratio = 1.0
    if adaptive
        first_gap = stops[1]-current
        h = min(limit,span/100,t[2]-t[1],0.1*first_gap)/10
    end
    if start_events
        # Events at the initial point: the reported first sample is the
        # left-sided state; integration starts with the post-event micro-step.
        post_event = true
        h_saved = adaptive ? h : min(limit,t[2]-t[1])
    end
    while current < t[end]
        while stop_index <= length(stops) && stops[stop_index] <= current
            stop_index += 1
        end
        stop = stops[stop_index]
        gap = stop-current
        if adaptive
            h = min(h,limit)
            if h >= gap*(1-1e-9)
                h = gap
            elseif h > gap/2
                h = gap/2
            end
        else
            interval = stop-(stop_index == 1 ? t[1] : stops[stop_index-1])
            # Same piece count as the linear engine (`_linear_pieces`: a ratio
            # within 1e-9 above an integer is that integer).
            nominal = interval/_linear_pieces(interval/limit)
            h = gap-nominal <= 1e-6*nominal ? gap : min(nominal,gap)
        end
        if post_event
            # Micro-step: negligible against the step size in use and against
            # the interval to the next stop (it has no error control).
            h = min(max(floorstep,min(1e-4*h_saved,1e-3*gap)),gap)
        end
        h_try = h
        h_ok = 0.0
        fire = false
        retried = false
        ratio = 0.0
        order = 1
        algebraic_rejects = 0
        while true
            attempts < budget || throw(NonlinearConvergenceError(:td,:maxsteps,accepted,Inf,"step budget exhausted"))
            attempts += 1
            landing = _td_close(current+h_try,stop) || h_try == gap
            tnew = landing ? stop : current+h_try
            btime = landing && stop in restart_set ? prevfloat(stop) : tnew
            order = post_event ? 1 : order_of(method)
            if post_event
                ok,reason = _td_relaxed_step!(S,w,c,laws,method,tnew-current,btime,adaptive,atol,rtol,delays)
            else
                ok,reason = _td_step!(S,w,c,laws,method,order,tnew-current,btime,adaptive,atol,rtol,delays)
            end
            if !ok
                rejected += 1
                retried = true
                h_try /= adaptive ? 8 : 2
                h_try >= floorstep && current+h_try > current ||
                    throw(NonlinearConvergenceError(:td,:minstep,accepted,Inf,
                        "Newton ($reason) failed after step refinement at t=$current s"))
                continue
            end
            if adaptive && !post_event
                ratio = method === :gear ?
                    _gear_errors!(S,G,w,order,tnew-current,rel,tr,atols,history_rates ? lte_atols : atols)[2] :
                    !history_rates ? _td_error_ratio!(S,w,method,order,tnew-current,rel,tr,atols) :
                    _td_charge_history(S,method,order) ?
                    _td_error_ratio!(S,w,method,order,tnew-current,rel,tr,atols;charge=true) :
                    _td_error_ratio!(S,w,method,order,tnew-current,rel,tr,lte_atols)
                delays === nothing || (ratio = max(ratio,_td_delay_ratio(delays,S.x,tnew,rel,tr)))
                if algebraic !== nothing && order == 2 && ratio <= 1 && algebraic_rejects < _TD_ALGEBRAIC_REJECTS
                    ra = _td_algebraic_ratio!(algebraic,S,w,method,order,laws,current,tnew,rel,atols)
                    ra > 1 && (algebraic_rejects += 1)
                    ratio = max(ratio,ra)
                end
                if ratio > 1
                    rejected += 1
                    retried = true
                    if method === :gear && G.r[1] < ratio
                        # The lower order has the smaller error: drop it.
                        G.order, G.steps_at_order = order-1, 0
                        h_try *= max(0.125,0.9*G.r[1]^(-1/order))
                    else
                        h_try *= max(0.125,0.9*ratio^(-1/(order+1)))
                    end
                    h_try >= floorstep ||
                        throw(NonlinearConvergenceError(:td,:minstep,accepted,ratio,
                            "local truncation error not controlled above minstep at t=$current s"))
                    continue
                end
            end
            h_ok = max(h_ok,tnew-current)
            if events !== nothing
                action,τe = _td_event_check!(events,S,method,order,current,tnew,rel,floorstep,S.x)
                if action === :redo
                    # Shorten the step to end just past the located crossing.
                    h_try = τe-current
                    continue
                end
                fire = action === :fire
            end
            h_try = tnew-current
            break
        end
        bnorm_new = _td_norm(S.b,w.scales)
        tnew = current+h_try
        landing = _td_close(tnew,stop) || h_try == gap
        landing && (tnew = stop)
        # Dense output strictly inside the step.
        last_out = next_out
        while last_out <= length(t) && t[last_out] < tnew && !_td_close(t[last_out],tnew)
            last_out += 1
        end
        last_out -= 1
        # Outputs keep the midpoint-corrected interpolant without projection
        # where the step's midpoint update already passes its test, or where
        # the step-level screen passes.
        project = projection !== nothing && !(algebraic !== nothing && next_out <= last_out &&
            _td_midpoint_within(algebraic,projection.mask,S,tr,rel,atols,current,tnew))
        project && _td_screen_step(projection,algebraic,w,S,method,order,laws,t,next_out,last_out,current,tnew,
            xbuf,tr,rel,atols) && (project = false)
        while next_out <= last_out
            _td_dense!(xbuf,S,method,order,t[next_out],tnew)
            rate_outputs && _td_dense!(rbuf,S,method,order,t[next_out],tnew;rate=true)
            algebraic === nothing ||
                _td_midpoint_correct!(xbuf,rate_outputs ? rbuf : nothing,algebraic,t[next_out],current,tnew)
            project && projection !== nothing &&
                _td_project_dense!(projection,w,S,method,order,laws,t[next_out],tnew,xbuf,tr,rel,atols)
            record_output!(t[next_out],xbuf,true,work,power,rbuf)
            next_out += 1
        end
        if track
            _nl_rhs!(S.b,S.values,laws,tnew)
            p = _nl_power(ew,S.x,S.values)::Float64
            work += (tnew-current)*(power+p)/2 - _nl_nc_work!(ew,S.x,true)::Float64
            power = p
        end
        _td_accept!(S,tnew)
        S.bnorm = bnorm_new
        adaptive && (max_ratio = max(max_ratio,ratio))
        accepted += 1
        current = tnew
        restarting = landing && stop in restart_set
        micro = post_event
        if rate_outputs
            _td_history_rate!(rbuf,S,current)
            if initial_rate_pending && (S.npts >= 3 || restarting || current >= t[end])
                _td_history_rate!(view(out_rate,1:n),S,t[1],S.npts)
                save_steps && copyto!(step_rate,1,out_rate,1,n)
                initial_rate_pending = false
            end
        end
        if restarting
            # Right-sided rate for the restart (sources may have kinks/jumps).
            _td_rhs!(S.b,S.values,laws,current,delays)
            _td_qdot!(S.QD[1],S.f,S.b)   # S.f holds f at the accepted state
            S.npts = 1
        end
        delays === nothing || _td_delay_record!(delays,current,S.X[1],restarting || fire || micro)
        (restarting || fire) && _td_schedule_delays!(stops,restart_set,delays,current,t[end],floorstep)
        if micro
            # Consistent post-event point: restart from it with the step size
            # in use before the event.
            S.npts = 1
            post_event = false
        end
        if restarting && events !== nothing && !fire && current < t[end]
            # Event circuits treat breakpoints like events: sources may jump
            # there and the algebraic unknowns of the (mode-dependent) devices
            # follow; the backward-Euler micro-step re-solves them so the
            # restart rates are consistent.
            h_saved = h_ok
            post_event = true
        end
        if next_out <= length(t) && _td_close(t[next_out],current)
            record_output!(t[next_out],S.X[1],false,work,power,rbuf)
            next_out += 1
        end
        if save_steps
            push!(step_t,current); append!(step_x,S.X[1]); push!(step_work,work)
            rate_outputs && append!(step_rate,rbuf)
        end
        if events !== nothing && !fire
            copyto!(events.g,events.gtrial); events.target = 0; events.redos = 0
        end
        if fire
            # Outputs at the event time are left-sided (recorded above).
            event_chain = micro ? event_chain+1 : 0
            event_chain > 64 && throw(CircuitSolveError(
                "event devices chatter: 64 consecutive events at t=$current s (zero-time switching)"))
            if _td_events_fire!(events,S.X[1],current,rel)
                evaluate!(ev,S.X[1];jacobian=false)
                copyto!(S.Q[1],ev.q); copyto!(S.f,ev.f)
            end
            if current < t[end]
                h_saved = micro ? h_saved : h_ok
                post_event = true
                S.npts = 1
                _td_rhs!(S.b,S.values,laws,current,delays)
                _td_qdot!(S.QD[1],S.f,S.b)
            end
        end
        if adaptive
            # PI step-size controller (Gustafsson): smoother than pure I control
            # on the strongly varying LTE of junction turn-on.
            e = max(ratio,1e-4)
            growth = 0.9*e^(-0.7/(order+1))*(previous_ratio/e)^(0.4/(order+1))
            growth = clamp(growth,0.2,2.0)
            retried && (growth = min(growth,1.0))   # no growth right after a rejection
            previous_ratio = e
            h = micro ? h_saved : h_try*growth
            if method === :gear && !micro
                _gear_watch!(G,S,w,rel,atols)
                h = h_try*_gear_select!(G,order,retried)
            end
            if landing && stop in restart_set && stop_index < length(stops)
                h = min(h,0.1*(stops[stop_index+1]-current))
            end
        end
    end
    while next_out <= length(t)   # final sample coincides with t[end]
        record_output!(t[next_out],S.X[1],false,work,power,rbuf)
        next_out += 1
    end

    # Merge saved steps with requested outputs (one assignment each: `T` and
    # `W` are captured by the lazy-output closures and must not be boxed).
    T,state,W,R = save_steps ?
        _td_merge_steps(out_t,out_x,out_work,out_rate,step_t,step_x,step_work,step_rate,rate_outputs,n) :
        (out_t,_td_columns(out_x,n,length(out_t)),out_work,_td_columns(out_rate,n,rate_outputs ? length(out_t) : 0))

    # States and sources now; rates, currents and energies on demand.
    nt = length(T)
    sources = zeros(length(laws),nt)
    rhs = zeros(n)
    values = zeros(length(laws))
    for k in 1:nt
        _nl_rhs!(rhs,values,laws,T[k])
        sources[:,k] .= values
    end
    source_values = Dict(l.name=>vec(sources[j,:]) for (j,l) in enumerate(laws))
    inner = _td_inner(ev)
    derivative_of = if rate_outputs
        R
    else
        () -> _td_output_rates(c,inner,laws,T,state,output_threads)
    end
    lazy = _TDLazy(derivative_of,() -> _td_output_energy(ew,T,state,sources,x0,track,W,events,delays),
        _TDEnergyTerms(components -> _td_energy_terms(ew,T,state,sources,laws,events,delays,components),nothing))
    currents = _td_lazy_currents(c,branches,state,() -> _td_lazy_get!(lazy,:derivative),source_values,events,T,
        restrict ? selected : nothing)
    return NonlinearTransientResult(result_circuit,T,state,zeros(0,0),currents,source_values,Float64[],Float64[],
        method,accepted,rejected,accepted,rejected,w.iterations,save_steps ? step_t : Float64[],
        adaptive,track,events === nothing ? TransientEvent[] : copy(events.log),max_ratio,lazy)
end
