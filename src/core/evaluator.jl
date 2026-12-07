export NonlinearEvaluator, evaluate!, jacobian_prototype, combine_jacobian!, limit_step!

"""
    NonlinearEvaluator(circuit::CompiledNonlinearCircuit)

Preallocated, *unchecked* hot-path evaluator of the assembled MNA DAE
`d q(x)/dt + f(x) = B u(t)`. Solvers (Newton, TD,
HB, AC) must use this instead of `nonlinear_values`, which remains the
validating public API. Fields `q`, `f`, `dq`, `df` are owned by the evaluator and
overwritten by every `evaluate!`.

`dq` and `df` are `SparseMatrixCSC{Float64,Int}` sharing one fixed structure,
the compile-time union pattern of `E`, `K`, every device footprint and the full
diagonal (`jacobian_prototype`). Stored entries may be numerically zero.
Constant `E`/`K` values are copied into `nonzeros` and device contributions are
added through precomputed stamp indices, so `evaluate!` allocates nothing for
kernels that return `StaticArrays`. Devices are grouped by concrete model type
(a `Tuple` of typed groups), so every kernel call is specialized.
"""
mutable struct NonlinearEvaluator{C,M<:AbstractMatrix{Float64},G<:Tuple,B<:Tuple}
    circuit::C
    q::Vector{Float64}
    f::Vector{Float64}
    dq::M
    df::M
    evaluations::Int
    E::SparseMatrixCSC{Float64,Int}
    K::SparseMatrixCSC{Float64,Int}
    dq0::Vector{Float64}
    df0::Vector{Float64}
    groups::G
    limiting::Bool
    bypass::B
    bypass_reltol::Float64
    device_evaluations::Int
    bypassed::Int
end

"""
Per-evaluator device-bypass cache of one `_TerminalGroup` (SPICE `BYPASS`):
the local coordinates and outputs (values and Jacobians) of each device at its
last Jacobian evaluation. `ytol`/`ftol`/`qtol` are absolute tolerances of the
local coordinates, static rows and charge rows.
"""
struct _TerminalBypass{L,LL}
    y::Vector{SVector{L,Float64}}
    q::Vector{SVector{L,Float64}}
    f::Vector{SVector{L,Float64}}
    dq::Vector{SMatrix{L,L,Float64,LL}}
    df::Vector{SMatrix{L,L,Float64,LL}}
    valid::Vector{Bool}
    ytol::SVector{L,Float64}
    ftol::SVector{L,Float64}
    qtol::SVector{L,Float64}
end

_nl_bypass_cache(::_DeviceGroup, tolerances) = nothing
function _nl_bypass_cache(g::_TerminalGroup{M,L}, tolerances) where {M,L}
    m = first(g.models)
    N = length(m.terminals)
    vntol, abstol, chgtol = tolerances
    current_state(j) = j > N && m.states[j-N].quantity == :current
    ytol = SVector{L,Float64}(ntuple(j -> current_state(j) ? abstol : vntol, L))
    ftol = SVector{L,Float64}(ntuple(j -> current_state(j) ? vntol : abstol, L))
    qtol = SVector{L,Float64}(ntuple(j -> current_state(j) ? vntol*1e-12 : chgtol, L))
    D = length(g.models)
    return _TerminalBypass{L,L*L}(fill(zero(SVector{L,Float64}), D), fill(zero(SVector{L,Float64}), D),
        fill(zero(SVector{L,Float64}), D), fill(zero(SMatrix{L,L,Float64,L*L}), D),
        fill(zero(SMatrix{L,L,Float64,L*L}), D), falses(D) |> Vector{Bool}, ytol, ftol, qtol)
end

"""
    NonlinearEvaluator(c; bypass=false, bypass_reltol=1e-3, bypass_vntol=1e-6,
                       bypass_abstol=1e-12, bypass_chgtol=1e-14)

`bypass=true` enables SPICE-style device bypass for `TerminalDevice`s: a device
whose local coordinates moved by at most `bypass_reltol*max(|y|,|y_old|)+vntol`
(`abstol` for current states) since its last Jacobian evaluation, *and* whose
linearly predicted current/charge change stays within
`bypass_reltol*|f|+abstol` / `bypass_reltol*|q|+chgtol`, is not re-evaluated:
its cached Jacobians are stamped and its values are the cached linearization
at the new coordinates (SPICE's Norton-equivalent update). Results then agree with the
unbypassed evaluator to these tolerances only (opt-in). `ev.device_evaluations`
and `ev.bypassed` count kernel evaluations and bypassed devices.
"""
NonlinearEvaluator(c::CompiledNonlinearCircuit; bypass::Bool=false, bypass_reltol::Real=1e-3,
                   bypass_vntol::Real=1e-6, bypass_abstol::Real=1e-12, bypass_chgtol::Real=1e-14) =
    _nonlinear_evaluator(c, c.assembly, bypass,
        _transient_real(bypass_reltol, "bypass_reltol"; minimum=0),
        (_transient_real(bypass_vntol, "bypass_vntol"; minimum=0),
         _transient_real(bypass_abstol, "bypass_abstol"; minimum=0),
         _transient_real(bypass_chgtol, "bypass_chgtol"; minimum=0)))

function _nonlinear_evaluator(c::CompiledNonlinearCircuit, a::_NonlinearAssembly{G},
                              bypass::Bool=false, reltol::Float64=1e-3,
                              tolerances=(1e-6, 1e-12, 1e-14)) where G
    n = length(c.unknown_names)
    p = a.pattern
    dq = SparseMatrixCSC(n, n, copy(p.colptr), copy(rowvals(p)), copy(a.dq0))
    df = SparseMatrixCSC(n, n, copy(p.colptr), copy(rowvals(p)), copy(a.df0))
    caches = bypass ? map(g -> _nl_bypass_cache(g, tolerances), a.groups) :
        map(_ -> nothing, a.groups)
    return NonlinearEvaluator{CompiledNonlinearCircuit,SparseMatrixCSC{Float64,Int},G,typeof(caches)}(
        c, zeros(n), zeros(n), dq, df, 0, c.E, c.K, a.dq0, a.df0, a.groups, a.limiting,
        caches, reltol, 0, 0)
end

@inline _nl_allfinite(a) = all(isfinite, a)

# Local coordinates y_j = sum(mapval[e]*x[mapcol[e]]) of device d as an SVector.
@inline function _nl_local(g::_DeviceGroup{M,N}, d::Int, x::AbstractVector) where {M,N}
    base = (d-1)*N
    return SVector{N,Float64}(ntuple(Val(N)) do j
        s = 0.0
        @inbounds for e in g.mapptr[base+j]:g.mapptr[base+j+1]-1
            s += g.mapval[e]*x[g.mapcol[e]]
        end
        s
    end)
end

@inline function _nl_kernel_outputs(out, ::Val{N}, ::Val{R}, y) where {N,R}
    q, f, dq, df = out
    size(q) == (R,) && size(f) == (R,) && size(dq) == (R, N) && size(df) == (R, N) ||
        throw(DimensionMismatch("constitutive kernel returned inconsistent q/f/Jacobian shapes"))
    q isa AbstractArray{<:Real} && f isa AbstractArray{<:Real} &&
        dq isa AbstractArray{<:Real} && df isa AbstractArray{<:Real} &&
        _nl_allfinite(q) && _nl_allfinite(f) && _nl_allfinite(dq) && _nl_allfinite(df) ||
        throw(DomainError(y, "constitutive q/f or analytic derivatives are nonfinite"))
    return q, f, dq, df
end

function _nl_evaluate_group!(ev::NonlinearEvaluator, g::_DeviceGroup{M,N,R},
                             x::AbstractVector, jacobian::Bool) where {M,N,R}
    q, f = ev.q, ev.f
    dqv, dfv = nonzeros(ev.dq), nonzeros(ev.df)
    @inbounds for d in eachindex(g.models)
        y = _nl_local(g, d, x)
        lq, lf, ldq, ldf = _nl_kernel_outputs(g.models[d].kernel(y), Val(N), Val(R), y)
        rb = (d-1)*R
        for i in 1:R
            row = g.rows[rb+i]
            q[row] += lq[i]
            f[row] += lf[i]
        end
        base = (d-1)*N
        e0 = g.mapptr[base+1]
        ne = g.mapptr[base+N+1]-e0
        sb = g.stampptr[d]
        for j in 1:N
            stored = g.storage[base+j]
            if !stored
                for i in 1:R
                    iszero(ldq[i, j]) ||
                        throw(ArgumentError("q depends on an undeclared storage coordinate"))
                end
            end
            jacobian || continue
            for e in g.mapptr[base+j]:g.mapptr[base+j+1]-1
                val = g.mapval[e]
                off = sb+(e-e0)
                for i in 1:R
                    k = g.stamp[off+(i-1)*ne]
                    dfv[k] += ldf[i, j]*val
                    stored && (dqv[k] += ldq[i, j]*val)
                end
            end
        end
    end
    return nothing
end

@inline _nl_evaluate_group!(ev, g::_DeviceGroup, ::Nothing, x, jacobian) =
    _nl_evaluate_group!(ev, g, x, jacobian)

# Local coordinates of terminal device d: bound node voltages / internal states.
@inline function _nl_terminal_local(g::_TerminalGroup{M,L}, d::Int, x::AbstractVector) where {M,L}
    base = (d-1)*L
    return SVector{L,Float64}(ntuple(Val(L)) do j
        @inbounds c = g.cols[base+j]
        c == 0 ? 0.0 : Float64(@inbounds x[c])
    end)
end

@inline function _nl_terminal_outputs(ev, ::Nothing, m::TerminalDevice{N,S,L}, d, y, jacobian) where {N,S,L}
    ev.device_evaluations += 1
    jacobian && return _terminal_jacobian(m, y)
    q, f = _terminal_values(m, y)
    return q, f, zero(SMatrix{L,L,Float64}), zero(SMatrix{L,L,Float64})
end

@inline function _nl_bypass_ok(ev, c::_TerminalBypass{L}, d::Int, y::SVector{L,Float64}) where L
    rel = ev.bypass_reltol
    @inbounds yc = c.y[d]
    dy = y-yc
    for j in 1:L
        abs(dy[j]) <= rel*max(abs(y[j]), abs(yc[j]))+c.ytol[j] || return false
    end
    @inbounds df, dq, f, q = c.df[d]*dy, c.dq[d]*dy, c.f[d], c.q[d]
    for i in 1:L
        abs(df[i]) <= rel*max(abs(f[i]), abs(f[i]+df[i]))+c.ftol[i] || return false
        abs(dq[i]) <= rel*max(abs(q[i]), abs(q[i]+dq[i]))+c.qtol[i] || return false
    end
    return true
end

@inline function _nl_terminal_outputs(ev, c::_TerminalBypass{L}, m::TerminalDevice{N,S,L},
                                      d, y, jacobian) where {N,S,L}
    if @inbounds(c.valid[d]) && _nl_bypass_ok(ev, c, d, y)
        # SPICE bypass: keep the cached linearization, evaluated at the new
        # coordinates (Norton-equivalent update), so residuals stay consistent
        # with the stamped Jacobian.
        ev.bypassed += 1
        @inbounds dy = y-c.y[d]
        return @inbounds (c.q[d]+c.dq[d]*dy, c.f[d]+c.df[d]*dy, c.dq[d], c.df[d])
    end
    ev.device_evaluations += 1
    if jacobian
        q, f, dq, df = _terminal_jacobian(m, y)
        if all(isfinite, q) && all(isfinite, f) && all(isfinite, dq) && all(isfinite, df)
            @inbounds c.y[d], c.q[d], c.f[d], c.dq[d], c.df[d] = y, q, f, dq, df
            @inbounds c.valid[d] = true
        end
        return q, f, dq, df
    end
    q, f = _terminal_values(m, y)
    return q, f, zero(SMatrix{L,L,Float64}), zero(SMatrix{L,L,Float64})
end

function _nl_evaluate_group!(ev::NonlinearEvaluator, g::_TerminalGroup{M,L}, cache,
                             x::AbstractVector, jacobian::Bool) where {M,L}
    q, f = ev.q, ev.f
    dqv, dfv = nonzeros(ev.dq), nonzeros(ev.df)
    @inbounds for d in eachindex(g.models)
        y = _nl_terminal_local(g, d, x)
        lq, lf, ldq, ldf = _nl_terminal_outputs(ev, cache, g.models[d], d, y, jacobian)
        base = (d-1)*L
        for i in 1:L
            row = g.rows[base+i]
            row == 0 && continue
            q[row] += lq[i]
            f[row] += lf[i]
        end
        jacobian || continue
        sb = (d-1)*L*L
        if g.charged[d]
            for k in 1:L*L
                s = g.stamp[sb+k]
                s == 0 && continue
                dfv[s] += ldf[k]
                dqv[s] += ldq[k]
            end
        else
            for k in 1:L*L
                s = g.stamp[sb+k]
                s == 0 && continue
                dfv[s] += ldf[k]
            end
        end
    end
    return nothing
end

@inline _nl_evaluate_groups!(ev, ::Tuple{}, ::Tuple{}, x, jacobian) = nothing
@inline function _nl_evaluate_groups!(ev, groups::Tuple, caches::Tuple, x, jacobian)
    _nl_evaluate_group!(ev, first(groups), first(caches), x, jacobian)
    _nl_evaluate_groups!(ev, Base.tail(groups), Base.tail(caches), x, jacobian)
end

"""
    evaluate!(ev::NonlinearEvaluator, x; jacobian=true) -> ev

Overwrite `ev.q`, `ev.f` (and `ev.dq`, `ev.df` when `jacobian=true`) at state
`x`. No argument validation; nonfinite device output raises `DomainError` so
Newton line searches can reject the trial. `jacobian=false` skips all Jacobian
stamping (residual-only trials). Allocation-free for static-array kernels.
"""
function evaluate!(ev::NonlinearEvaluator, x::AbstractVector; jacobian::Bool=true)
    mul!(ev.q, ev.E, x)
    mul!(ev.f, ev.K, x)
    if jacobian
        copyto!(nonzeros(ev.dq), ev.dq0)
        copyto!(nonzeros(ev.df), ev.df0)
    end
    _nl_evaluate_groups!(ev, ev.groups, ev.bypass, x, jacobian)
    _nl_allfinite(ev.q) && _nl_allfinite(ev.f) &&
        (!jacobian || (_nl_allfinite(nonzeros(ev.dq)) && _nl_allfinite(nonzeros(ev.df)))) ||
        throw(DomainError(x, "assembled constitutive overflow"))
    ev.evaluations += 1
    return ev
end

"""
    jacobian_prototype(ev) -> SparseMatrixCSC

A fresh zero matrix with the evaluator's fixed structure (the union of the `dq`
and `df` patterns, including the full diagonal), for `combine_jacobian!` and
`LinearSolveCache` symbolic reuse.
"""
function jacobian_prototype(ev::NonlinearEvaluator)
    p = ev.dq
    return SparseMatrixCSC(size(p)..., copy(p.colptr), copy(rowvals(p)), zeros(nnz(p)))
end

"""
    combine_jacobian!(J, ev, alpha, beta) -> J

`J .= alpha*ev.dq + beta*ev.df` without changing the structure of `J`
(`J` must come from `jacobian_prototype(ev)`; a dense `J` is also accepted).
"""
function combine_jacobian!(J::SparseMatrixCSC, ev::NonlinearEvaluator, alpha::Real, beta::Real)
    a, b = Float64(alpha), Float64(beta)
    Jv, dqv, dfv = nonzeros(J), nonzeros(ev.dq), nonzeros(ev.df)
    size(J) == size(ev.dq) && length(Jv) == length(dqv) ||
        throw(DimensionMismatch("J must come from jacobian_prototype(ev)"))
    @inbounds @simd for k in eachindex(Jv)
        Jv[k] = a*dqv[k]+b*dfv[k]
    end
    return J
end

function combine_jacobian!(J::AbstractMatrix, ev::NonlinearEvaluator, alpha::Real, beta::Real)
    size(J) == size(ev.dq) || throw(DimensionMismatch("Jacobian size mismatch"))
    fill!(J, 0)
    dq, dqv, dfv = ev.dq, nonzeros(ev.dq), nonzeros(ev.df)
    rv = rowvals(dq)
    @inbounds for j in axes(dq, 2), k in nzrange(dq, j)
        J[rv[k], j] += alpha*dqv[k]+beta*dfv[k]
    end
    return J
end

@inline _nl_limit_groups!(::Tuple{}, xt, xo) = false
@inline function _nl_limit_groups!(groups::Tuple, xt, xo)
    a = _nl_limit_group!(first(groups), xt, xo)
    b = _nl_limit_groups!(Base.tail(groups), xt, xo)
    return a | b
end

_nl_limit_group!(::_DeviceGroup{<:BranchConstitutive{<:Any,<:Any,<:Any,Nothing}},
                 ::AbstractVector, ::AbstractVector) = false
_nl_limit_group!(::_TerminalGroup{<:TerminalDevice{<:Any,<:Any,<:Any,<:Any,<:Any,<:Any,Nothing}},
                 ::AbstractVector, ::AbstractVector) = false

# Global entries (a, b) of limited difference k (x[a] - x[b]; 0 = ground).
@inline function _nl_limit_columns(g::_TerminalGroup{M,L}, base::Int, pair::Tuple{Int,Int}) where {M,L}
    @inbounds a = g.cols[base+pair[1]]
    @inbounds b = pair[2] == 0 ? 0 : g.cols[base+pair[2]]
    a == b && return (0, 0)
    return (a, b)
end
@inline _nl_cdot(a1, b1, a2, b2) =
    (a1 != 0 ? (a1 == a2) - (a1 == b2) : 0) + (b1 != 0 ? (b1 == b2) - (b1 == a2) : 0)

function _nl_limit_group!(g::_TerminalGroup{M,L}, xt::AbstractVector, xo::AbstractVector) where {M,L}
    changed = false
    @inbounds for d in eachindex(g.models)
        m = g.models[d]
        lim = m.limiter
        base = (d-1)*L
        ynew, yold = _nl_terminal_local(g, d, xt), _nl_terminal_local(g, d, xo)
        target = lim.f(ynew, yold, m.parameters)
        changed |= _nl_apply_limits!(xt, g, base, lim.pairs, ynew, target)
    end
    return changed
end

# Joint minimum-norm correction Δx = Cᵀ(CCᵀ)⁻¹δ that sets every limited
# difference to its target (unlimited differences of the device are kept);
# falls back to sequential corrections when the differences are dependent.
function _nl_apply_limits!(xt, g::_TerminalGroup, base, pairs::NTuple{K,Tuple{Int,Int}},
                           ynew, target) where K
    cols = ntuple(k -> _nl_limit_columns(g, base, pairs[k]), Val(K))
    delta = ntuple(Val(K)) do k
        p = pairs[k]
        cur = p[2] == 0 ? ynew[p[1]] : ynew[p[1]]-ynew[p[2]]
        cols[k] == (0, 0) ? 0.0 : Float64(target[k])-cur
    end
    any(!iszero, delta) || return false
    all(isfinite, delta) || throw(DomainError(target, "device limiter returned a nonfinite voltage"))
    G = SMatrix{K,K,Float64}(ntuple(Val(K*K)) do idx
        i, j = (idx-1)%K+1, (idx-1)÷K+1
        if cols[i] == (0, 0) || cols[j] == (0, 0)
            i == j ? 1.0 : 0.0
        else
            Float64(_nl_cdot(cols[i][1], cols[i][2], cols[j][1], cols[j][2]))
        end
    end)
    D = det(G)
    if abs(D) > 1e-9
        lambda = G\SVector{K,Float64}(delta)
        for k in 1:K
            a, b = cols[k]
            a == 0 || (xt[a] += lambda[k])
            b == 0 || (xt[b] -= lambda[k])
        end
    else
        for k in 1:K
            a, b = cols[k]
            (a, b) == (0, 0) && continue
            cur = (a == 0 ? 0.0 : xt[a])-(b == 0 ? 0.0 : xt[b])
            p = pairs[k]
            want = Float64(target[k])
            share = (a != 0) + (b != 0)
            step = (want-cur)/share
            a == 0 || (xt[a] += step)
            b == 0 || (xt[b] -= step)
        end
    end
    return true
end

function _nl_limit_group!(g::_DeviceGroup{M,N}, xt::AbstractVector, xo::AbstractVector) where {M,N}
    changed = false
    @inbounds for d in eachindex(g.models)
        limiter = g.models[d].limit_kernel
        limiter === nothing && continue
        ynew, yold = _nl_local(g, d, xt), _nl_local(g, d, xo)
        ylim = limiter(ynew, yold)
        length(ylim) == N ||
            throw(DimensionMismatch("limit kernel returned $(length(ylim)) coordinates, expected $N"))
        base = (d-1)*N
        for j in 1:N
            delta = Float64(ylim[j])-ynew[j]
            iszero(delta) && continue
            isfinite(delta) || throw(DomainError(ylim, "limit kernel returned a nonfinite coordinate"))
            entries = g.mapptr[base+j]:g.mapptr[base+j+1]-1
            norm2 = 0.0
            for e in entries
                norm2 += g.mapval[e]^2
            end
            norm2 > 0 || continue
            for e in entries
                xt[g.mapcol[e]] += delta*g.mapval[e]/norm2
            end
            changed = true
        end
    end
    return changed
end

"""
    limit_step!(ev, x_trial, x_old) -> Bool

Apply device-level Newton step limiting (e.g. SPICE `pnjlim` for junctions) to
`x_trial` in place, given the previous iterate `x_old`. Returns `true` when any
coordinate was limited (Newton must then not declare convergence on that
iteration). Devices without a `limit_kernel` are untouched.

Each device's `limit_kernel(y_trial, y_old)` returns limited local coordinates.
A change `δ` of local coordinate `y_j = a⋅x` is mapped back with the
minimum-norm correction `x += δ*a/‖a‖²`: a branch voltage `v_p − v_n` with both
terminals ungrounded moves `v_p` by `+δ/2` and `v_n` by `−δ/2`; with one
terminal grounded the other terminal moves by `±δ`; current/internal
coordinates move directly. Devices are processed sequentially, each seeing
corrections already applied by earlier devices.

N-terminal `TerminalDevice`s limit controlling voltage differences (e.g. `vbe`,
`vbc` of a BJT; `vgs`, `vds`, `vbs` of a MOSFET). All limited differences of one
device are imposed jointly with the minimum-norm correction
`Δx = Cᵀ(CCᵀ)⁻¹δ` (rows of `C` are the ±1 node patterns of the differences, so
unlimited differences of the device are kept); dependent differences fall back
to sequential corrections, and a difference whose terminals share a node is
skipped.
"""
function limit_step!(ev::NonlinearEvaluator, x_trial::AbstractVector, x_old::AbstractVector)
    ev.limiting || return false
    length(x_trial) == length(x_old) == length(ev.q) ||
        throw(DimensionMismatch("limit_step! state length mismatch"))
    return _nl_limit_groups!(ev.groups, x_trial, x_old)
end
