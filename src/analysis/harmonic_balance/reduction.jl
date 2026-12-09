# Exact unknown elimination for single-tone general-MNA harmonic balance.
#
# `solve_hb(...; reduce=:auto)` solves every Newton linear system of a
# `NonlinearHBProblem` in a reduced set of real Fourier coordinates; the circuit
# DAE, its full HB residual and the Newton iteration are unchanged:
#
# - Explicit branch currents. An unknown `u` whose own equation row reads
#   `dq(y)/dt + a·u + h(y) = 0` (`q`, `h` independent of `u`, constant `a ≠ 0`)
#   and that enters every other row only through constant current
#   coefficients `s` (KCL stamps, linear controlled sources) is eliminated at
#   all harmonics: each such row `k` is replaced by `row_k - (s_k/a)·row_u`, in
#   which `u` cancels, and `Δu` is recovered from row `u`.
# - Integral states. A group `G` of unknowns whose rows read
#   `C·dz/dt + F_GG·z + F·x = 0` with constant `C` (nonsingular), `F_GG`, `F`
#   and `x` the unknowns kept at every harmonic is solved per nonzero harmonic,
#   `z_k = -(jω_k C + F_GG)⁻¹ F x_k` (`δ_k = V_k/(jkωφ̄)` for a Josephson phase,
#   `I_k = V_k/(jkωL)` for an inductor, `L⁻¹` for coupled inductors). Only the
#   DC component of `z` (and its DC row) stays a reduced unknown.
#
# Both are linear maps per harmonic, full coordinates `Δx = Φ·y` (zero for the
# eliminated currents) and reduced rows `Ψ·b`, so the reduced Jacobian
# `J_r = Ψ·J·Φ` is the Schur complement of the full one with respect to
# nonsingular diagonal (currents) and per-harmonic (states) pivots: it is
# singular exactly when the full Jacobian is. Device evaluation, FFTs and linear
# terms stay on the full sample space; the assembled sparse Jacobian, its
# factorization and the GMRES operator and preconditioner blocks shrink.
#
# Eligibility is decided structurally: constant rows from `E`/`K`, and every
# evaluated device kernel traced once with dependency numbers (`_HBDep`) that
# carry exact affine coefficients and the set of coordinates entering
# non-affinely. Coordinates that control flow or numeric conversions depended
# on are treated as entering non-affinely; a plan that relies on the affine
# coefficients of such a device is not proven for other states (`strict` is
# false) and falls back to the full formulation if its solve fails.

# ---------------------------------------------------------------------------
# Dependency tracer

struct _HBDepTrace <: Exception
    message::String
end

# Coordinates on which control flow or numeric conversions depended during the
# current trace (bit j-1 for coordinate j). Tracing holds `_HB_DEP_LOCK`.
const _HB_DEP_LOCK = ReentrantLock()
const _HB_DEP_MASK = Ref(UInt64(0))

"""
Dependency number for structural kernel tracing: concrete value `v` at the
probe point, exact coefficients `c` of the separable affine part and the
bit mask `nl` of coordinates the remaining (non-affine) part depends on, i.e.
`x(y) = c·y + g(y[nl])`.
"""
struct _HBDep{L} <: Real
    v::Float64
    c::SVector{L,Float64}
    nl::UInt64
end

_HBDep{L}(x::_HBDep{L}) where {L} = x
_HBDep{L}(x::Real) where {L} = _HBDep{L}(Float64(x), zero(SVector{L,Float64}), UInt64(0))

@inline function _hbdep_bits(c::SVector{L,Float64}) where {L}
    m = UInt64(0)
    for j in 1:L
        iszero(c[j]) || (m |= UInt64(1) << (j - 1))
    end
    return m
end
@inline _hbdep_mask(a::_HBDep) = a.nl | _hbdep_bits(a.c)
@inline _hbdep_const(a::_HBDep) = a.nl == 0 && iszero(a.c)
@inline _hbdep_opaque(v, ::Type{_HBDep{L}}, mask) where {L} =
    _HBDep{L}(Float64(v), zero(SVector{L,Float64}), mask)
@inline _hbdep_record(mask::UInt64) = (_HB_DEP_MASK[] |= mask; nothing)

Base.promote_rule(::Type{_HBDep{L}}, ::Type{<:Real}) where {L} = _HBDep{L}
Base.convert(::Type{_HBDep{L}}, x::Real) where {L} = _HBDep{L}(x)
Base.convert(::Type{_HBDep{L}}, x::_HBDep{L}) where {L} = x
Base.zero(::Type{_HBDep{L}}) where {L} = _HBDep{L}(0.0)
Base.one(::Type{_HBDep{L}}) where {L} = _HBDep{L}(1.0)
Base.zero(::_HBDep{L}) where {L} = _HBDep{L}(0.0)
Base.one(::_HBDep{L}) where {L} = _HBDep{L}(1.0)
Base.float(a::_HBDep) = a
for f in (:eps, :floatmin, :floatmax, :typemin, :typemax)
    @eval Base.$f(::Type{<:_HBDep}) = Base.$f(Float64)
end

function _hbdep_value(a::_HBDep)
    _hbdep_record(_hbdep_mask(a))
    return a.v
end
(::Type{T})(a::_HBDep) where {T<:AbstractFloat} = T(_hbdep_value(a))
(::Type{T})(a::_HBDep) where {T<:Integer} = T(_hbdep_value(a))
Base.Float64(a::_HBDep) = _hbdep_value(a)
_dvalue(a::_HBDep) = _hbdep_value(a)

Base.:+(a::_HBDep) = a
Base.:-(a::_HBDep{L}) where {L} = _HBDep{L}(-a.v, -a.c, a.nl)
Base.:+(a::_HBDep{L}, b::_HBDep{L}) where {L} = _HBDep{L}(a.v + b.v, a.c + b.c, a.nl | b.nl)
Base.:-(a::_HBDep{L}, b::_HBDep{L}) where {L} = _HBDep{L}(a.v - b.v, a.c - b.c, a.nl | b.nl)
function Base.:*(a::_HBDep{L}, b::_HBDep{L}) where {L}
    _hbdep_const(a) && return _HBDep{L}(a.v * b.v, a.v * b.c, b.nl)
    _hbdep_const(b) && return _HBDep{L}(a.v * b.v, a.c * b.v, a.nl)
    return _hbdep_opaque(a.v * b.v, _HBDep{L}, _hbdep_mask(a) | _hbdep_mask(b))
end
function Base.:/(a::_HBDep{L}, b::_HBDep{L}) where {L}
    _hbdep_const(b) && return _HBDep{L}(a.v / b.v, a.c / b.v, a.nl)
    return _hbdep_opaque(a.v / b.v, _HBDep{L}, _hbdep_mask(a) | _hbdep_mask(b))
end
Base.inv(a::_HBDep{L}) where {L} = one(a) / a
Base.muladd(a::_HBDep{L}, b::_HBDep{L}, c::_HBDep{L}) where {L} = a * b + c
Base.fma(a::_HBDep{L}, b::_HBDep{L}, c::_HBDep{L}) where {L} = a * b + c
function Base.:^(a::_HBDep{L}, n::Integer) where {L}
    n == 1 && return a
    n == 0 && return one(a)
    return _hbdep_const(a) ? _HBDep{L}(a.v^n) : _hbdep_opaque(a.v^n, _HBDep{L}, _hbdep_mask(a))
end
Base.:^(a::_HBDep{L}, b::_HBDep{L}) where {L} = _hbdep_const(b) && isinteger(b.v) ?
    a^Int(b.v) : _hbdep_const(a) && _hbdep_const(b) ? _HBDep{L}(a.v^b.v) :
    _hbdep_opaque(a.v^b.v, _HBDep{L}, _hbdep_mask(a) | _hbdep_mask(b))
Base.:^(a::_HBDep{L}, b::Real) where {L} = a^_HBDep{L}(b)
Base.literal_pow(::typeof(^), a::_HBDep{L}, ::Val{n}) where {L,n} = a^n

for f in (:exp, :log, :sqrt, :sin, :cos, :tan, :tanh, :sinh, :cosh, :atan, :asin, :acos,
          :expm1, :log1p, :log10, :log2, :exp2, :exp10, :abs, :abs2, :sign, :cbrt,
          :floor, :ceil, :round, :trunc, :sec, :csc, :cot, :asinh, :acosh, :atanh,
          :sinpi, :cospi, :deg2rad, :rad2deg)
    @eval Base.$f(a::_HBDep{L}) where {L} = _hbdep_const(a) ? _HBDep{L}(Base.$f(a.v)) :
        _hbdep_opaque(Base.$f(a.v), _HBDep{L}, _hbdep_mask(a))
end
Base.sincos(a::_HBDep) = (sin(a), cos(a))
for f in (:atan, :hypot, :min, :max, :mod, :rem)
    @eval Base.$f(a::_HBDep{L}, b::_HBDep{L}) where {L} =
        _hbdep_const(a) && _hbdep_const(b) ? _HBDep{L}(Base.$f(a.v, b.v)) :
        _hbdep_opaque(Base.$f(a.v, b.v), _HBDep{L}, _hbdep_mask(a) | _hbdep_mask(b))
end
for f in (:<, :<=, :isless, :(==), :isequal)
    @eval function Base.$f(a::_HBDep{L}, b::_HBDep{L}) where {L}
        _hbdep_record(_hbdep_mask(a) | _hbdep_mask(b))
        return Base.$f(a.v, b.v)
    end
end
# Finiteness guards only select between continuing and throwing: they do not
# change the traced structure on the continuing path.
Base.isfinite(a::_HBDep) = isfinite(a.v)
Base.isnan(a::_HBDep) = isnan(a.v)
Base.isinf(a::_HBDep) = isinf(a.v)
for f in (:iszero, :isone, :signbit, :isinteger)
    @eval Base.$f(a::_HBDep) = (_hbdep_record(_hbdep_mask(a)); Base.$f(a.v))
end
Base.hash(a::_HBDep, h::UInt) = hash((a.v, a.c, a.nl), h)

"""
    _hb_trace_device(m::TerminalDevice) -> (q, f, mask) or nothing

Trace `m.kernel` once on dependency numbers at the first evaluable
deterministic probe state. `q`/`f` are per-local-row `_HBDep`s, `mask` the
coordinates control flow or conversions depended on. `nothing` when the kernel
is not generic in its number type (the device is then treated as opaque).
"""
function _hb_trace_device(m::TerminalDevice{N,S,L}) where {N,S,L}
    L <= 64 || return nothing
    for y0 in _terminal_samples(m; count=4)
        inputs = SVector{L}(ntuple(j -> _HBDep{L}(y0[j],
            SVector{L,Float64}(ntuple(k -> k == j ? 1.0 : 0.0, Val(L))), UInt64(0)), Val(L)))
        out = lock(_HB_DEP_LOCK) do
            _HB_DEP_MASK[] = UInt64(0)
            try
                q, f = m.kernel(inputs, m.parameters)
                (q, f, _HB_DEP_MASK[])
            catch err
                err isa InterruptException && rethrow()
                err
            end
        end
        out isa Tuple || (out isa DomainError ? continue : return nothing)
        q, f, mask = out
        length(q) == L && length(f) == L || return nothing
        all(x -> x isa Real, q) && all(x -> x isa Real, f) || return nothing
        qd, fd = Vector{_HBDep{L}}(undef, L), Vector{_HBDep{L}}(undef, L)
        for i in 1:L
            qd[i] = q[i] isa _HBDep{L} ? q[i] : _HBDep{L}(q[i])
            fd[i] = f[i] isa _HBDep{L} ? f[i] : _HBDep{L}(f[i])
        end
        return qd, fd, mask
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Row structure and elimination plan

"""
Structural dependence of every residual row on the unknowns: exact affine
coefficients of the charge (`QA`) and static (`FA`) parts, and the patterns
(`QN`, `FN`) of unknowns entering non-affinely. `masked` lists the
(rows, columns) of devices whose trace depended on control flow or
conversions of state-dependent values.
"""
struct _HBRowStructure
    QA::SparseMatrixCSC{Float64,Int}
    FA::SparseMatrixCSC{Float64,Int}
    QN::SparseMatrixCSC{Bool,Int}
    FN::SparseMatrixCSC{Bool,Int}
    masked::Vector{Tuple{Vector{Int},Vector{Int}}}
end

function _hb_row_structure(c::CompiledNonlinearCircuit)
    n = length(c.unknown_names)
    qa, fa, qn, fn = _NLTriplets(), _NLTriplets(), _NLTriplets(), _NLTriplets()
    for (A, T) in ((c.E, qa), (c.K, fa)), v in (T.I, T.J, T.V)
        sizehint!(v, nnz(A) + nnz(c.assembly.pattern))
    end
    for (A, T) in ((c.E, qa), (c.K, fa)), j in 1:n, k in nzrange(A, j)
        _nl_push!(T, rowvals(A)[k], j, nonzeros(A)[k])
    end
    masked = Tuple{Vector{Int},Vector{Int}}[]
    traces = Dict{Any,Any}()
    for g in c.assembly.groups
        _hb_trace_group!(qa, fa, qn, fn, masked, traces, g)
    end
    pattern(t) = sparse(t.I, t.J, trues(length(t.I)), n, n, |)
    return _HBRowStructure(sparse(qa.I, qa.J, qa.V, n, n), sparse(fa.I, fa.J, fa.V, n, n),
        pattern(qn), pattern(fn), masked)
end

# Devices of one group usually share kernel and parameters (one model, many
# instances): the trace depends only on those and the state layout.
function _hb_trace_group!(qa, fa, qn, fn, masked, traces, g::_TerminalGroup{M,L}) where {M,L}
    for d in eachindex(g.models)
        m = g.models[d]
        rows, cols = g.rows[(d-1)*L+1:d*L], g.cols[(d-1)*L+1:d*L]
        folded = _fold_charges(_linear_device_stamps(m))
        trace = get!(() -> _hb_trace_device(m), traces, (typeof(m), m.kernel, m.parameters, m.states))
        if trace === nothing
            for i in 1:L, j in 1:L
                rows[i] != 0 && cols[j] != 0 || continue
                folded || _nl_push!(qn, rows[i], cols[j], 1.0)
                _nl_push!(fn, rows[i], cols[j], 1.0)
            end
            continue
        end
        q, f, mask = trace
        mask == 0 || push!(masked, (filter(!iszero, rows), filter(!iszero, cols)))
        _hb_apply_trace!(qa, fa, qn, fn, rows, cols, q, f, mask, folded)
    end
    return nothing
end

function _hb_apply_trace!(qa, fa, qn, fn, rows, cols, q::Vector{_HBDep{L}}, f::Vector{_HBDep{L}},
                          mask::UInt64, folded::Bool) where {L}
    for i in 1:L
        r = rows[i]
        r == 0 && continue
        folded || _hb_apply_row!(qa, qn, r, cols, q[i], mask)
        _hb_apply_row!(fa, fn, r, cols, f[i], mask)
    end
    return nothing
end

@inline function _hb_apply_row!(A, P, r, cols, x::_HBDep{L}, mask::UInt64) where {L}
    for j in 1:L
        cj = cols[j]
        cj == 0 && continue
        iszero(x.c[j]) || _nl_push!(A, r, cj, x.c[j])
        (x.nl | mask) >> (j - 1) & 1 == 1 && _nl_push!(P, r, cj, 1.0)
    end
    return nothing
end

"""
Harmonic-independent elimination plan of a compiled circuit (see the file
header): eliminated branch currents `current` (each with its own row, pivot
`a` and the constant couplings `(row, s)` into the other rows) and integral
state groups `groups` with charge matrix `C`, self coupling `F_GG` and drive
`F` on columns `drive_cols`. `strict` is false when a traced device whose
structure depended on state-dependent control flow touches the plan.
"""
struct _HBReductionPlan
    n::Int
    current::Vector{Int}
    pivot::Vector{Float64}
    couplings::Vector{Vector{Tuple{Int,Float64}}}
    groups::Vector{Vector{Int}}
    charge::Vector{Matrix{Float64}}
    self::Vector{Matrix{Float64}}
    drive_cols::Vector{Vector{Int}}
    drive::Vector{Matrix{Float64}}
    strict::Bool
end

_hb_reduced_states(plan::_HBReductionPlan) = reduce(vcat, plan.groups; init=Int[])

# Unknowns that may be eliminated: branch-constitutive currents/states,
# terminal-device states and primitive branch currents (each owns the
# equation row with its own index). Node voltages and multiport waves never are.
function _hb_reduction_candidates(c::CompiledNonlinearCircuit)
    n = length(c.unknown_names)
    candidate = falses(n)
    for b in c.blocks
        candidate[b.rows] .= true
    end
    for d in c.devices
        candidate[d.states] .= true
    end
    nn, nb = length(c.nodes), length(c.branches)
    candidate[nn+1:nn+nb] .= true
    return candidate
end

"""
    _hb_reduction_plan(circuit, terms=_HBLinearTerm[]) -> _HBReductionPlan or nothing

Structural elimination plan for HB (`nothing` when nothing is eligible or the
circuit is outside the supported structure).
"""
function _hb_reduction_plan(c::CompiledNonlinearCircuit, terms=_HBLinearTerm[])
    n = length(c.unknown_names)
    s = _hb_row_structure(c)
    QA, FA, QN, FN = s.QA, s.FA, s.QN, s.FN
    candidate = _hb_reduction_candidates(c)
    sourced = falses(n)
    for stamp in values(c.source_stamps), i in eachindex(stamp)
        iszero(stamp[i]) || (sourced[i] = true)
    end
    termed = falses(n)
    for t in terms, k in eachindex(rowvals(t.A))
        iszero(nonzeros(t.A)[k]) || (termed[rowvals(t.A)[k]] = true)
    end
    QAt, FAt = sparse(transpose(QA)), sparse(transpose(FA))
    QNt, FNt = sparse(transpose(QN)), sparse(transpose(FN))
    rowentries(At, i) = (rowvals(At)[k] => nonzeros(At)[k] for k in nzrange(At, i) if !iszero(nonzeros(At)[k]))
    colentries(A, j) = (rowvals(A)[k] => nonzeros(A)[k] for k in nzrange(A, j) if !iszero(nonzeros(A)[k]))
    # Explicit branch currents.
    current = Int[]
    for u in 1:n
        candidate[u] && !termed[u] || continue
        a = FA[u, u]
        !iszero(a) && isfinite(a) && !QN[u, u] && !FN[u, u] || continue
        all(iszero, view(nonzeros(QA), nzrange(QA, u))) && isempty(nzrange(QN, u)) && isempty(nzrange(FN, u)) || continue
        push!(current, u)
    end
    # A defining row may not contain another eliminated current (diagonal pivots).
    changed = true
    while changed
        changed = false
        U = Set(current)
        for (k, u) in enumerate(current)
            if any(p -> first(p) != u && first(p) in U, rowentries(FAt, u))
                deleteat!(current, k)
                changed = true
                break
            end
        end
    end
    U = Set(current)
    pivot = [FA[u, u] for u in current]
    couplings = [Tuple{Int,Float64}[(k, v) for (k, v) in colentries(FA, u) if k != u] for u in current]
    # Integral-state groups: affine rows whose charge involves only group states.
    eligible = falses(n)
    for z in 1:n
        candidate[z] && z ∉ U && !sourced[z] && !termed[z] || continue
        isempty(nzrange(QNt, z)) && isempty(nzrange(FNt, z)) || continue
        qkeys = [first(p) for p in rowentries(QAt, z)]
        !isempty(qkeys) && z in qkeys && all(k -> candidate[k] && k ∉ U, qkeys) || continue
        eligible[z] = true
    end
    parent = collect(1:n)
    bad = falses(n)
    for z in 1:n
        eligible[z] || continue
        for (k, _) in rowentries(QAt, z)
            eligible[k] ? _uf_union!(parent, z, k) : (bad[z] = true)
        end
    end
    members = Dict{Int,Vector{Int}}()
    for z in 1:n
        eligible[z] && push!(get!(members, _uf_find!(parent, z), Int[]), z)
    end
    groups = Vector{Int}[]
    for root in sort!(collect(keys(members)))
        G = sort!(members[root])
        any(z -> bad[z], G) || push!(groups, G)
    end
    # Group drives must be unknowns kept at every harmonic.
    changed = true
    while changed
        changed = false
        Z = Set(reduce(vcat, groups; init=Int[]))
        for (k, G) in enumerate(groups)
            inG = Set(G)
            if any(z -> any(p -> first(p) ∉ inG && (first(p) in U || first(p) in Z), rowentries(FAt, z)), G)
                deleteat!(groups, k)
                changed = true
                break
            end
        end
    end
    charge, selfc, dcols, drive = Matrix{Float64}[], Matrix{Float64}[], Vector{Int}[], Matrix{Float64}[]
    keep = trues(length(groups))
    for (g, G) in enumerate(groups)
        local_index(list, k) = (i = searchsortedfirst(list, k); i <= length(list) && list[i] == k ? i : 0)
        cols = sort!(unique([first(p) for z in G for p in rowentries(FAt, z) if local_index(G, first(p)) == 0]))
        C, S, F = zeros(length(G), length(G)), zeros(length(G), length(G)), zeros(length(G), length(cols))
        for (gi, z) in enumerate(G)
            for (k, v) in rowentries(QAt, z)
                C[gi, local_index(G, k)] += v
            end
            for (k, v) in rowentries(FAt, z)
                j = local_index(G, k)
                j > 0 ? (S[gi, j] += v) : (F[gi, local_index(cols, k)] += v)
            end
        end
        nonsingular = length(G) == 1 ? !iszero(C[1, 1]) : rank(C) == length(G) && cond(C) < 1e12
        if !(all(isfinite, C) && nonsingular)
            keep[g] = false
            continue
        end
        push!(charge, C); push!(selfc, S); push!(dcols, cols); push!(drive, F)
    end
    groups = groups[keep]
    isempty(current) && isempty(groups) && return nothing
    # Affine coefficients traced on a path selected by state-dependent control
    # flow are not proven for other states (see `_hb_solve_reduced`).
    eliminated = union(U, Set(reduce(vcat, groups; init=Int[])))
    strict = !any(m -> any(in(eliminated), m[2]) || any(in(eliminated), m[1]), s.masked)
    return _HBReductionPlan(n, current, pivot, couplings, groups, charge, selfc, dcols, drive, strict)
end

# ---------------------------------------------------------------------------
# Coordinate maps

"""
Reduced real Fourier layout and the linear maps of one HB problem. Reduced
coordinates are `[DC(keep0); Re₁(keep1); Im₁(keep1); …]`; reduced rows pair
with the same unknowns. `Phit` (`N × n·d`, column = full coordinate) holds
`Φᵀ` (`x = Φ z`); `Psi` (`N × n·d`, column = full row coordinate) the row
combination `r = Ψ R`. `hcols`/`hweights` give the complex harmonic weight
of integral-state columns for the preconditioner (`hweights[w, j]`).
"""
struct _HBReduction
    plan::_HBReductionPlan
    n::Int
    m::Int
    n0::Int
    n1::Int
    N::Int
    keep0::Vector{Int}
    keep1::Vector{Int}
    pos0::Vector{Int}
    pos1::Vector{Int}
    Phit::SparseMatrixCSC{Float64,Int}
    Psi::SparseMatrixCSC{Float64,Int}
    hcols::Vector{Vector{Tuple{Int,Int}}}
    hweights::Matrix{ComplexF64}
end

function _HBReduction(plan::_HBReductionPlan, n::Int, omega::Vector{Float64})
    m = length(omega)
    d = 2m + 1
    current = zeros(Int, n)
    for (k, u) in enumerate(plan.current)
        current[u] = k
    end
    state = falses(n)
    for G in plan.groups
        state[G] .= true
    end
    keep0 = [u for u in 1:n if current[u] == 0]
    keep1 = [u for u in keep0 if !state[u]]
    n0, n1 = length(keep0), length(keep1)
    n1 > 0 || throw(ArgumentError("HB reduction leaves no harmonic unknowns"))
    pos0, pos1 = zeros(Int, n), zeros(Int, n)
    pos0[keep0] = 1:n0
    pos1[keep1] = 1:n1
    N = n0 + 2m * n1
    red(u, col) = col == 0 ? pos0[u] : n0 + (col - 1) * n1 + pos1[u]
    # Closed-form harmonic weights of the integral states: z_j = Σ_c W[w, j] x_c,j
    # (`w` indexes one (state, drive column) pair).
    hcols = [Tuple{Int,Int}[] for _ in 1:n]
    total = sum(length(G) * length(plan.drive_cols[g]) for (g, G) in enumerate(plan.groups); init=0)
    hweights = Matrix{ComplexF64}(undef, total, m)
    w0 = 0
    for (g, G) in enumerate(plan.groups)
        cols, C, S, F = plan.drive_cols[g], plan.charge[g], plan.self[g], plan.drive[g]
        all(c -> pos1[c] > 0, cols) || throw(ArgumentError("HB integral-state drive is not kept"))
        k = length(cols)
        for j in 1:m
            if length(G) == 1
                a = complex(S[1, 1], omega[j] * C[1, 1])
                for ci in 1:k
                    hweights[w0 + ci, j] = -F[1, ci] / a
                end
            else
                A = lu(complex.(S, omega[j] .* C); check=false)
                issuccess(A) || throw(ArgumentError("HB integral-state elimination is singular at harmonic $j"))
                W = -(A \ complex.(F))
                for gi in eachindex(G), ci in 1:k
                    hweights[w0 + (gi - 1) * k + ci, j] = W[gi, ci]
                end
            end
        end
        for (gi, z) in enumerate(G), (ci, c) in enumerate(cols)
            push!(hcols[z], (c, w0 + (gi - 1) * k + ci))
        end
        w0 += length(G) * k
    end
    all(isfinite, hweights) || throw(ArgumentError("HB integral-state elimination is singular"))
    # Φᵀ, one CSC column per full coordinate (rows sorted: drive columns ascend).
    colptr, rowval, nzval = Vector{Int}(undef, n * d + 1), Int[], Float64[]
    sizehint!(rowval, n0 + 2m * (n1 + 2total)); sizehint!(nzval, n0 + 2m * (n1 + 2total))
    colptr[1] = 1
    for col in 0:2m, u in 1:n
        if col == 0
            pos0[u] > 0 && (push!(rowval, pos0[u]); push!(nzval, 1.0))
        elseif pos1[u] > 0
            push!(rowval, red(u, col)); push!(nzval, 1.0)
        else
            j, re = (col + 1) ÷ 2, isodd(col)
            for (block, sign) in ((2j - 1, 1), (2j, 2))
                for (c, w) in hcols[u]
                    a, b = reim(hweights[w, j])
                    # Re z = a Re x - b Im x;  Im z = b Re x + a Im x.
                    v = re ? (sign == 1 ? a : -b) : (sign == 1 ? b : a)
                    iszero(v) || (push!(rowval, red(c, block)); push!(nzval, v))
                end
            end
        end
        colptr[col * n + u + 1] = length(rowval) + 1
    end
    Phit = SparseMatrixCSC(N, n * d, colptr, rowval, nzval)
    # Ψ, one CSC column per full row coordinate.
    order = [sort(plan.couplings[k]; by=first) for k in eachindex(plan.current)]
    colptr, rowval, nzval = Vector{Int}(undef, n * d + 1), Int[], Float64[]
    coupled = sum(length, order; init=0)
    sizehint!(rowval, n0 + 2m * n1 + d * coupled); sizehint!(nzval, n0 + 2m * n1 + d * coupled)
    colptr[1] = 1
    for col in 0:2m, k in 1:n
        pos = col == 0 ? pos0 : pos1
        if pos[k] > 0
            push!(rowval, red(k, col)); push!(nzval, 1.0)
        elseif current[k] > 0
            ci = current[k]
            for (r, s) in order[ci]
                pos[r] > 0 || throw(ArgumentError("HB current elimination couples into an eliminated row"))
                push!(rowval, red(r, col)); push!(nzval, -s / plan.pivot[ci])
            end
        end
        colptr[col * n + k + 1] = length(rowval) + 1
    end
    Psi = SparseMatrixCSC(N, n * d, colptr, rowval, nzval)
    for (z, list) in enumerate(hcols)
        hcols[z] = [(pos1[c], w) for (c, w) in list]
    end
    return _HBReduction(plan, n, m, n0, n1, N, keep0, keep1, pos0, pos1, Phit, Psi, hcols, hweights)
end

# Reduced coordinates of a full coordinate vector (kept coordinates only).
function _hb_restrict(red::_HBReduction, x::AbstractVector)
    n, n0, n1 = red.n, red.n0, red.n1
    z = zeros(red.N)
    for (k, u) in enumerate(red.keep0)
        z[k] = x[u]
    end
    for col in 1:2red.m, (k, u) in enumerate(red.keep1)
        z[n0 + (col - 1) * n1 + k] = x[col * n + u]
    end
    return z
end

# ---------------------------------------------------------------------------
# Reduced engine

"""
Reduced HB engine. Newton runs exactly as on the full `_HBEngine` it wraps
(full Fourier iterate, full residual, convergence and line search on the full
scaled norm; `n`, `d`, `rhs`, `row_scales` and `state_scales` are the full
engine's, shared); only the
linear systems are solved in the reduced coordinates. A full Newton system
`J·Δx = b` is solved by block elimination: `J_r·y = Ψ·b` with the reduced
Jacobian `J_r = Ψ·J·Φ` (sparse direct or preconditioned GMRES), `Δx = Φ·y`,
then each eliminated current from its own row,
`Δu = (b_u - (J·Δx)_u)/a`. Integral-state rows are linear and hold exactly
along the Newton path (iterates start consistent, `Δz = M·Δx` keeps them so),
so their right-hand side is not used. Without integral-state rows this is the
exact full Newton step; it differs from it only by roundoff otherwise.
"""
mutable struct _HBReducedEngine{E<:_HBEngine}
    full::E
    red::_HBReduction
    n::Int
    d::Int
    rhs::Vector{Float64}
    row_scales::Vector{Float64}
    state_scales::Vector{Float64}
    N::Int
    n0::Int
    n1::Int
    m::Int
    reduced_scales::Vector{Float64}
    br::Vector{Float64}
    yr::Vector{Float64}
    tfull::Vector{Float64}
    vfull::Vector{Float64}
    yfull::Vector{Float64}
    pre_real::SparseMatrixCSC{Float64,Int}
    pre_slots::Vector{SparseMatrixCSC{ComplexF64,Int}}
    pre_caches::Vector{LinearSolveCache}
    pre_ready::Bool
    dc_ptr::Vector{Int}
    dc_pos::Vector{Int}
    dc_w::Vector{Float64}
    h_ptr::Vector{Int}
    h_pos::Vector{Int}
    h_w::Vector{Float64}
    h_idx::Vector{Int}
    term_dc::Vector{Vector{Int}}
    term_h::Vector{Vector{Int}}
    rbuf::Vector{Float64}
    zbuf::Vector{Float64}
    cbuf::Vector{ComplexF64}
    zcbuf::Vector{ComplexF64}
    jac::SparseMatrixCSC{Float64,Int}
    jac_slot::Vector{Int}
    jac_first::BitVector
    jac_version::Int
    jac_evaluation::Int
end

_hb_jacobian_evaluations(e::_HBReducedEngine) = e.full.jacobian_evaluations
_hb_size(e::_HBReducedEngine) = e.N
_hb_operator_scales(e::_HBReducedEngine) = e.reduced_scales

# Row and column maps of one full coordinate block (DC or harmonic) for the
# preconditioner, flattened: unknown `i` owns `ptr[i]:ptr[i+1]-1` of
# `(index, weight)` (rows: row weight; columns: integral-state weight index,
# 0 for the identity).
function _hb_pre_maps(red::_HBReduction, harmonic::Bool)
    n, plan = red.n, red.plan
    pos = harmonic ? red.pos1 : red.pos0
    current = zeros(Int, n)
    for (k, u) in enumerate(plan.current)
        current[u] = k
    end
    rptr, ridx, rw = Vector{Int}(undef, n + 1), Int[], Float64[]
    cptr, cidx, cw = Vector{Int}(undef, n + 1), Int[], Int[]
    rptr[1] = cptr[1] = 1
    for i in 1:n
        if pos[i] > 0
            push!(ridx, pos[i]); push!(rw, 1.0)
            push!(cidx, pos[i]); push!(cw, 0)
        else
            k = current[i]
            if k > 0
                for (r, s) in plan.couplings[k]
                    push!(ridx, pos[r]); push!(rw, -s / plan.pivot[k])
                end
            elseif harmonic
                for (c, w) in red.hcols[i]
                    push!(cidx, c); push!(cw, w)
                end
            end
        end
        rptr[i + 1] = length(ridx) + 1
        cptr[i + 1] = length(cidx) + 1
    end
    return (; rptr, ridx, rw, cptr, cidx, cw)
end

function _HBReducedEngine(e::_HBEngine, plan::_HBReductionPlan)
    plan.n == e.n || throw(DimensionMismatch("HB reduction plan does not match the engine"))
    red = _HBReduction(plan, e.n, e.omega)
    n0, n1, m, N = red.n0, red.n1, red.m, red.N
    rows = e.row_scales[1:e.n]
    nd = e.n * e.d
    return _HBReducedEngine(e, red, e.n, e.d, e.rhs, e.row_scales, e.state_scales, N, n0, n1, m,
        vcat(rows[red.keep0], repeat(rows[red.keep1], 2m)),
        zeros(N), zeros(N), zeros(nd), zeros(nd), zeros(nd), spzeros(0, 0),
        SparseMatrixCSC{ComplexF64,Int}[], LinearSolveCache[], false, Int[], Int[], Float64[],
        Int[], Int[], Float64[], Int[], Vector{Int}[], Vector{Int}[], zeros(n0), zeros(n0),
        zeros(ComplexF64, n1), zeros(ComplexF64, n1), spzeros(0, 0), Int[], falses(0), -1, -1)
end

# Reduced harmonic block-diagonal preconditioner structure (built on first use:
# direct solves never need it). Per full pattern entry, the reduced DC and
# harmonic positions it contributes to, with row weights and (harmonic) the
# integral-state weight index.
function _hb_reduced_preconditioner!(re::_HBReducedEngine)
    isempty(re.pre_caches) || return re
    e, red = re.full, re.red
    n0, n1, m = red.n0, red.n1, red.m
    P = e.pattern
    pv = rowvals(P)
    patterns = Any[]
    for (harmonic, size) in ((false, n0), (true, n1))
        M = _hb_pre_maps(red, harmonic)
        I, J = Int[], Int[]
        for u in 1:e.n, p in nzrange(P, u), a in M.rptr[pv[p]]:(M.rptr[pv[p] + 1] - 1),
                b in M.cptr[u]:(M.cptr[u + 1] - 1)
            push!(I, M.ridx[a]); push!(J, M.cidx[b])
        end
        pos = harmonic ? red.pos1 : red.pos0
        for t in e.terms
            _hb_term_products(t) do i, j, _, _, _
                red.pos1[i] > 0 && red.pos1[j] > 0 ||
                    throw(ArgumentError("HB linear terms must act on unknowns kept at every harmonic"))
                push!(I, pos[i]); push!(J, pos[j])
            end
        end
        A = sparse(I, J, zeros(harmonic ? ComplexF64 : Float64, length(I)), size, size)
        fill!(nonzeros(A), 0)
        ptr, positions, weights, windex = [1], Int[], Float64[], Int[]
        for u in 1:e.n, p in nzrange(P, u)
            for a in M.rptr[pv[p]]:(M.rptr[pv[p] + 1] - 1), b in M.cptr[u]:(M.cptr[u + 1] - 1)
                push!(positions, _hb_pattern_position(A.colptr, A.rowval, M.ridx[a], M.cidx[b]))
                push!(weights, M.rw[a]); push!(windex, M.cw[b])
            end
            push!(ptr, length(positions) + 1)
        end
        terms = Vector{Int}[]
        for t in e.terms
            list = Int[]
            _hb_term_products(t) do i, j, _, _, _
                push!(list, _hb_pattern_position(A.colptr, A.rowval, pos[i], pos[j]))
            end
            push!(terms, list)
        end
        push!(patterns, (; A, ptr, positions, weights, windex, terms))
    end
    dc, h = patterns
    re.pre_real = dc.A
    append!(re.dc_ptr, dc.ptr); append!(re.dc_pos, dc.positions); append!(re.dc_w, dc.weights)
    append!(re.term_dc, dc.terms)
    append!(re.h_ptr, h.ptr); append!(re.h_pos, h.positions); append!(re.h_w, h.weights)
    append!(re.h_idx, h.windex); append!(re.term_h, h.terms)
    push!(re.pre_slots, h.A)
    for _ in 2:min(e.nthreads, max(m, 1))
        push!(re.pre_slots, SparseMatrixCSC{ComplexF64,Int}(n1, n1, h.A.colptr, h.A.rowval,
            zeros(ComplexF64, nnz(h.A))))
    end
    append!(re.pre_caches, [LinearSolveCache(; context="HB preconditioner block $j") for j in 0:m])
    return re
end

function _hb_residual!(r::AbstractVector, e::_HBReducedEngine, x::AbstractVector; jacobian::Bool=false)
    _hb_residual!(r, e.full, x; jacobian)
    jacobian && (e.pre_ready = false)
    return r
end

# Reduced Jacobian product `Ψ·J·Φ·v` (the operator of reduced GMRES).
function _hb_jvp!(y::AbstractVector, e::_HBReducedEngine, v::AbstractVector)
    mul!(e.vfull, transpose(e.red.Phit), v)
    _hb_jvp!(e.yfull, e.full, e.vfull)
    mul!(y, e.red.Psi, e.yfull)
    return y
end

function _hb_linear_solve!(x::AbstractVector, e::_HBReducedEngine, ls::_HBLinearSolver,
                           b::AbstractVector, η::Real)
    red = e.red
    mul!(e.br, red.Psi, b)
    _hb_operator_solve!(e.yr, e, ls, e.br, η)
    mul!(x, transpose(red.Phit), e.yr)
    plan = red.plan
    isempty(plan.current) && return x
    f = e.full
    n = f.n
    _hb_jvp!(e.tfull, f, x)
    @inbounds for (k, u) in enumerate(plan.current), col in 0:(f.d - 1)
        i = col * n + u
        x[i] = (b[i] - e.tfull[i]) / plan.pivot[k]
    end
    all(isfinite, x) || throw(CircuitSolveError("HB reduced back-substitution produced nonfinite values"))
    return x
end

# Integral-state harmonics consistent with the kept unknowns (`x ← Φ·restrict(x)`
# on those coordinates); other coordinates, including currents, are kept.
function _hb_consistent!(x::AbstractVector, e::_HBReducedEngine)
    red = e.red
    isempty(red.plan.groups) && return x
    full = transpose(red.Phit) * _hb_restrict(red, x)
    n = red.n
    for G in red.plan.groups, z in G, col in 1:2red.m
        x[col * n + z] = full[col * n + z]
    end
    return x
end

# Assembly sink mapping full coordinates through `Ψ` (rows) and `Φ` (columns).
struct _HBMapSink{S}
    inner::S
    rptr::Vector{Int}
    rrow::Vector{Int}
    rw::Vector{Float64}
    cptr::Vector{Int}
    ccol::Vector{Int}
    cw::Vector{Float64}
end
_HBMapSink(inner, red::_HBReduction) = _HBMapSink(inner, red.Psi.colptr, red.Psi.rowval,
    red.Psi.nzval, red.Phit.colptr, red.Phit.rowval, red.Phit.nzval)
@inline function _hb_emit!(s::_HBMapSink, i::Int, j::Int, v::Float64)
    @inbounds for a in s.rptr[i]:(s.rptr[i + 1] - 1)
        r, w = s.rrow[a], s.rw[a] * v
        for b in s.cptr[j]:(s.cptr[j + 1] - 1)
            _hb_emit!(s.inner, r, s.ccol[b], w * s.cw[b])
        end
    end
    return nothing
end

"""
    _hb_assemble!(engine::_HBReducedEngine) -> SparseMatrixCSC

Reduced sparse HB Jacobian `Ψ·J·Φ` at the last Jacobian evaluation, emitted
entry by entry from the full assembly order through the coordinate maps (the
full matrix is never formed). Same in-place pattern reuse as the full engine.
"""
function _hb_assemble!(e::_HBReducedEngine)
    f = e.full
    f.jacobian_ready || throw(ArgumentError("HB assembly requires a Jacobian evaluation"))
    current = e.jac_version == f.structure_version
    current && e.jac_evaluation == f.jacobian_evaluations && return e.jac
    inputs = _hb_jacobian_inputs(f)
    if current
        slot = _HBSlotSink(nonzeros(e.jac), e.jac_slot, e.jac_first, 0)
        _hb_assemble_into!(_HBMapSink(slot, e.red), inputs, f.conv_f, f.conv_q, f.conv_plan)
        slot.k == length(e.jac_slot) || error("HB Jacobian entry count changed within a structure version")
    else
        # Capacity hint: the previous structure's entry count, else the full
        # emission count (the maps rarely more than double it).
        nz, nv = length(f.varying), count(f.varying)
        hint = isempty(e.jac_slot) ? 2 * ((nz - nv) * (f.d + 2f.m) + nv * f.d * f.d) : length(e.jac_slot)
        triplets = _HBTripletSink(hint)
        _hb_assemble_into!(_HBMapSink(triplets, e.red), inputs, f.conv_f, f.conv_q, f.conv_plan)
        e.jac, e.jac_slot, e.jac_first = _hb_sparse_slots(_hb_trim!(triplets), e.N)
        e.jac_version = f.structure_version
    end
    e.jac_evaluation = f.jacobian_evaluations
    return e.jac
end

function _hb_precondition_factor!(e::_HBReducedEngine)
    e.pre_ready && return e
    _hb_reduced_preconditioner!(e)
    f = e.full
    ns = f.ns
    @inbounds for p in eachindex(f.gbar)
        g = 0.0; c = 0.0
        for s in 1:ns
            g += f.DF[p, s]; c += f.DQ[p, s]
        end
        f.gbar[p] = g / ns; f.cbar[p] = c / ns
    end
    values = nonzeros(e.pre_real)
    fill!(values, 0.0)
    @inbounds for p in eachindex(f.gbar)
        g = f.gbar[p]
        for k in e.dc_ptr[p]:(e.dc_ptr[p + 1] - 1)
            values[e.dc_pos[k]] += e.dc_w[k] * g
        end
    end
    for (t, positions) in zip(f.terms, e.term_dc)
        Y, k = t.Y[1], 0
        _hb_term_products(t) do _, _, a, b, w
            k += 1
            values[positions[k]] += w * real(Y[a, b])
        end
    end
    factorize!(e.pre_caches[1], e.pre_real; context="HB DC preconditioner block")
    slots = length(e.pre_slots)
    if slots == 1 || e.m < 2
        for j in 1:e.m
            _hb_reduced_factor_harmonic!(e, e.pre_slots[1], j)
        end
    else
        _hb_foreach_slot(slots) do t
            for j in t:slots:e.m
                _hb_reduced_factor_harmonic!(e, e.pre_slots[t], j)
            end
        end
    end
    e.pre_ready = true
    return e
end

function _hb_reduced_factor_harmonic!(e::_HBReducedEngine, M::SparseMatrixCSC{ComplexF64,Int}, j::Int)
    f = e.full
    values = nonzeros(M)
    fill!(values, zero(ComplexF64))
    ω, hw = f.omega[j], e.red.hweights
    @inbounds for p in eachindex(f.gbar)
        v = complex(f.gbar[p], ω * f.cbar[p])
        for k in e.h_ptr[p]:(e.h_ptr[p + 1] - 1)
            w = e.h_idx[k] == 0 ? complex(e.h_w[k]) : e.h_w[k] * hw[e.h_idx[k], j]
            values[e.h_pos[k]] += w * v
        end
    end
    for (t, positions) in zip(f.terms, e.term_h)
        Y, k = t.Y[j + 1], 0
        _hb_term_products(t) do _, _, a, b, w
            k += 1
            values[positions[k]] += w * Y[a, b]
        end
    end
    factorize!(e.pre_caches[j + 1], M; context="HB harmonic $j preconditioner block")
    return nothing
end

function LinearAlgebra.mul!(z::AbstractVector, P::_HBPreconditioner{<:_HBReducedEngine}, u::AbstractVector)
    e = P.e
    n0, n1, scales = e.n0, e.n1, e.reduced_scales
    @inbounds for i in 1:n0
        e.rbuf[i] = u[i] * scales[i]
    end
    solve!(e.zbuf, e.pre_caches[1], e.rbuf)
    @inbounds for i in 1:n0
        z[i] = e.zbuf[i]
    end
    for j in 1:e.m
        ro = n0 + (2j - 2) * n1
        io = ro + n1
        @inbounds for i in 1:n1
            e.cbuf[i] = complex(u[ro + i] * scales[ro + i], u[io + i] * scales[io + i])
        end
        solve!(e.zcbuf, e.pre_caches[j + 1], e.cbuf)
        @inbounds for i in 1:n1
            z[ro + i] = real(e.zcbuf[i]); z[io + i] = imag(e.zcbuf[i])
        end
    end
    return z
end

# ---------------------------------------------------------------------------
# Problem-level entry points

"""
    _hb_reduced_engine(problem::NonlinearHBProblem; threads=:auto) -> engine or nothing

Reduced HB engine of a single-tone general-MNA problem, or `nothing` when no
unknown is eligible for exact elimination.
"""
function _hb_reduced_engine(p::NonlinearHBProblem; threads=:auto)
    plan = _hb_reduction_plan(p.circuit, p.terms)
    plan === nothing && return nothing
    return _HBReducedEngine(_hb_engine(p; threads, preconditioner=false), plan)
end
