# Linear state-space (descriptor) blocks in the nonlinear MNA DAE.
#
# A block is stamped as constant entries of `E`/`K` with its own state
# unknowns/rows, so every analysis on the evaluator contract (DC, AC, adaptive
# TD, HB, sweeps, SciML) sees it with a fixed sparse pattern and no per-call
# work beyond the existing `mul!`/`copyto!` of the constant stamps.

export LinearStateSpaceBlock, state_space_instance, port_block

"""
    LinearStateSpaceBlock(E, A, B, C, D; energy=nothing, passive=nothing,
                          terminals=nothing, name="", check_stability=:auto, storage=:auto)

Generic linear N-port: the one representation of linear
multiport components in the nonlinear DAE (vector-fitted data, PRIMA
reductions, RF catalog multiports, hand-written realizations). Port voltages
`v` (one per terminal pair, `v_k = V(p_k) - V(n_k)`) are inputs and port
currents `i` (entering the block at `p_k`, leaving at `n_k`) outputs:

    E ẋ = A x + B v,    i = C x + D v

`E`, `A` are `n × n` (`n ≥ 0` states; `E = I` is accepted), `B` is `n × p`, `C`
`p × n` and `D` `p × p` (`p ≥ 1` ports); entries must be real and finite. `E`
may be singular (algebraic states). Implicit port relations without an
admittance (an ideal thru `v1 = v2, i1 = -i2`, ideal transformers) are
descriptor blocks whose pencil `sE - A` is singular (`regular == false`): they
are valid in circuits whose overall MNA is regular, like ideal sources in MNA.
For regular blocks the port admittance is `Y(s) = C (sE - A)⁻¹ B + D`
(`block_admittance`).

Metadata:

- `regular`: whether `sE - A` is a regular pencil (checked at three points);
- `stable`: computed from the finite generalized eigenvalues of `(A, E)` for
  regular pencils (`true` when none lies in the open right half plane beyond
  round-off; marginal poles, e.g. a series capacitor, count as stable);
  `nothing` for singular pencils, `check_stability=false`, or `:auto` above
  1500 states;
- `energy`: the energy contract `:passive`, `:lossless`, `:external` (active,
  needs a reservoir) or `:unverified` (default; `passive=true` means
  `:passive`); `passive` is `true` for `:passive`/`:lossless`, otherwise the
  declared value (`nothing` = unknown);
- `storage`: a storage function `S(x) = xᵀ P x / 2` (`P`, `n × n` symmetric
  positive semidefinite) used by TD energy bookkeeping, or `nothing`. With
  `storage=:auto` (default) it is computed for certified (`:passive`,
  `:lossless`) regular blocks of at most 64 states: `P = E` when `E` is
  symmetric and certifies the dissipation inequality (physical
  realizations, e.g. PRIMA congruence or `E = diag(L, C)`), otherwise the
  stabilizing solution of the positive-real (KYP) Riccati equation of
  `(E⁻¹A, E⁻¹B, C, D)` (regularized by a small `D + Dᵀ` shift when singular),
  accepted only when `P ⪰ 0` and the dissipation form below is positive
  semidefinite to 1e-6 relative. A matrix gives `P` explicitly (it must
  depend on `x` only through `E x`: `P = EᵀQE`); `storage=nothing` disables it.
  The block's stored energy is `S(x)` and its dissipated power
  `vᵀ(Cx + Dv) - xᵀEᵀQ(Ax + Bv)` (port power minus the storage rate; `≥ 0`
  for a certified `P`). Blocks without a storage function report the energy
  absorbed at their ports (`absorbed` in [`energy_terms`](@ref)) instead of
  splitting it into stored and dissipated energy;
- `terminals`: optional default port bindings for `state_space_instance`.

Producers: `LinearStateSpaceBlock(::RationalModel)` (also
`state_space(model; block=true)`), `LinearStateSpaceBlock(::RealMultiport)`
(RF catalog realizations in power waves), `state_space_instance(::ModelInstance)`
(instantiated catalog multiports) and `port_block(::ReducedLinearCircuit)`.
"""
struct LinearStateSpaceBlock
    E::Matrix{Float64}
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    regular::Bool
    stable::Union{Nothing,Bool}
    passive::Union{Nothing,Bool}
    energy::Symbol
    terminals::Vector{Tuple{String,String}}
    name::String
    storage::Union{Nothing,Matrix{Float64}}
end
LinearStateSpaceBlock(E, A, B, C, D, regular, stable, passive, energy, terminals, name) =
    LinearStateSpaceBlock(E, A, B, C, D, regular, stable, passive, energy, terminals, name, nothing)

nports(b::LinearStateSpaceBlock) = size(b.D, 1)
_ss_states(b::LinearStateSpaceBlock) = size(b.A, 1)

function Base.show(io::IO, b::LinearStateSpaceBlock)
    print(io, "LinearStateSpaceBlock(", isempty(b.name) ? "" : "\"$(b.name)\", ", nports(b), " ports, ",
        _ss_states(b), " states, ", b.regular ? "" : "singular pencil, ", "stable=", b.stable,
        ", energy=", b.energy, ")")
end

function _ss_matrix(M, rows, cols, label)
    if M isa UniformScaling
        rows == cols || throw(DimensionMismatch("$label = I needs a square block"))
        λ = M.λ
        λ isa Real || throw(ArgumentError("$label must be real"))
        isfinite(λ) || throw(ArgumentError("$label must be finite"))
        return Matrix{Float64}(Float64(λ)*I, rows, cols)
    end
    M isa AbstractMatrix || throw(ArgumentError("$label must be a matrix"))
    all(x -> x isa Real && !(x isa Bool), M) ||
        throw(ArgumentError("$label must have real entries (complex realizations are not state-space blocks)"))
    size(M) == (rows, cols) || throw(DimensionMismatch("$label must be $rows × $cols, got $(size(M))"))
    X = Matrix{Float64}(M)
    all(isfinite, X) || throw(ArgumentError("$label must be finite"))
    return X
end

function _ss_port_pairs(terminals, p, label)
    terminals isa Union{AbstractVector,Tuple} && !(terminals isa AbstractString) ||
        throw(ArgumentError("$label: ports must list one node or (positive, negative) pair per port"))
    length(terminals) == p ||
        throw(DimensionMismatch("$label: $p ports need $p terminal pairs, got $(length(terminals))"))
    pairs = Tuple{String,String}[]
    for t in terminals
        a, b = if t isa Pair
            (t.first, t.second)
        elseif t isa Tuple || t isa AbstractVector
            length(t) == 2 || throw(ArgumentError("$label: terminal pairs are (positive, negative)"))
            (t[1], t[2])
        else
            (t, "0")
        end
        pn = (_node_name(_netlist_name(a, "block terminal")), _node_name(_netlist_name(b, "block terminal")))
        pn[1] != pn[2] || throw(ArgumentError("$label: port terminals must be distinct nodes"))
        any(x -> startswith(x, "#"), pn) && throw(ArgumentError("$label: '#' nodes are reserved"))
        push!(pairs, pn)
    end
    return pairs
end

function _ss_check_regular(E, A)
    n = size(A, 1)
    nE = opnorm(E, 1)
    ρ = nE > 0 ? opnorm(A, 1)/nE : 1.0
    (isfinite(ρ) && ρ > 0) || (ρ = 1.0)
    for z in (0.31+1.13im, -0.57+0.71im, 1.7-0.2im)
        F = lu((ρ*z) .* E .- A; check=false)
        issuccess(F) || continue
        d = abs.(diag(F.U))
        minimum(d) > 16*n*eps()*maximum(d) && return true
    end
    return false
end

function _ss_stability(E, A, check, regular)
    check === true || check === :auto || check === false ||
        throw(ArgumentError("check_stability must be true, false or :auto"))
    (check === false || !regular) && return nothing
    n = size(A, 1)
    n == 0 && return true
    check === :auto && n > 1500 && return nothing
    F = schur(A, E)
    tolβ = 64*n*eps()*max(opnorm(E, 1), floatmin())
    finite = ComplexF64[α/β for (α, β) in zip(F.α, F.β) if abs(β) > tolβ]
    isempty(finite) && return true
    scale = maximum(abs, finite)
    return all(λ -> real(λ) <= 1e-10*max(abs(λ), 1e-6*scale), finite)
end

const _SS_ENERGY = (:passive, :lossless, :external, :unverified)

function _ss_energy(energy, passive)
    if energy === nothing
        return passive === true ? :passive : :unverified, passive
    end
    energy isa Symbol && energy in _SS_ENERGY ||
        throw(ArgumentError("block energy must be one of $(_SS_ENERGY)"))
    certified = energy in (:passive, :lossless)
    certified && passive === false && throw(ArgumentError("passive=false contradicts energy=$energy"))
    !certified && passive === true && throw(ArgumentError("passive=true contradicts energy=$energy"))
    return energy, certified ? true : passive
end

# ---------------------------------------------------------------------------
# Storage functions (TD energy bookkeeping)

const _SS_STORAGE_MAX_STATES = 64

# `storage` keyword: `nothing`, `:auto` or an explicit `P`.
function _ss_storage_option(storage, E, A, B, C, D, contract, regular)
    storage === nothing && return nothing
    n = size(A, 1)
    if storage === :auto
        n == 0 && return zeros(0, 0)
        contract in (:passive, :lossless) && regular && n <= _SS_STORAGE_MAX_STATES || return nothing
        return _ss_auto_storage(E, A, B, C, D)
    end
    storage isa AbstractMatrix ||
        throw(ArgumentError("storage must be :auto, nothing or an n × n symmetric matrix"))
    P = _ss_matrix(storage, n, n, "storage")
    scale = maximum(abs, P; init=0.0)
    maximum(abs, P - P'; init=0.0) <= 1e-10*scale ||
        throw(ArgumentError("storage P must be symmetric"))
    P = (P + P')/2
    n == 0 || eigmin(Symmetric(P)) >= -1e-10*scale ||
        throw(ArgumentError("storage P must be positive semidefinite"))
    _ss_storage_gain(E, P) === nothing &&
        throw(ArgumentError("storage P must depend on the state only through E x (P = EᵀQE for some Q)"))
    return P
end

# `G = EᵀQ` with `EᵀQE = P` (`xᵀPẋ = xᵀG(Ax + Bv)` along `Eẋ = Ax + Bv`), or
# `nothing` when `P` is not of that form.
function _ss_storage_gain(E, P)
    n = size(P, 1)
    n == 0 && return zeros(0, 0)
    Ep = pinv(E)
    Q = Ep'*P*Ep
    G = E'*Q
    maximum(abs, G*E - P) <= 1e-8*max(maximum(abs, P), floatmin()) || return nothing
    return G
end

# Symmetric dissipation form `M` with `d(x, v) = [x; v]ᵀ M [x; v]` for storage gain `G`.
function _ss_dissipation_form(A, B, C, D, G)
    X = -(G*A + A'*G')/2
    Y = (C' - G*B)/2
    return [X Y; Y' (D + D')/2]
end

# Positive semidefinite to a relative tolerance, scale-free (rows normalized).
function _ss_psd(M, tol)
    isempty(M) && return true
    all(isfinite, M) || return false
    s = [r > 0 ? 1/sqrt(r) : 1.0 for r in (norm(view(M, i, :)) for i in axes(M, 1))]
    Ms = Symmetric((M .* s) .* s')
    return eigmin(Ms) >= -tol
end

function _ss_certifies(E, A, B, C, D, P)
    _ss_psd(P, 1e-8) || return false
    G = _ss_storage_gain(E, P)
    G === nothing && return false
    return _ss_psd(_ss_dissipation_form(A, B, C, D, G), 1e-6)
end

function _ss_auto_storage(E, A, B, C, D)
    # Physical realizations: the descriptor matrix itself is the storage.
    if maximum(abs, E - E') <= 1e-12*maximum(abs, E)
        P = Matrix((E + E')/2)
        _ss_certifies(E, A, B, C, D, P) && return P
    end
    F = lu(E; check=false)
    issuccess(F) && cond(E, 1) < 1e10 || return nothing
    At, Bt = F\A, F\B
    R = D + D'
    p = size(D, 1)
    σ = max(opnorm(R, 1), opnorm(C, 1)*opnorm(Bt, 1)/max(opnorm(At, 1), floatmin()), floatmin())
    shifts = isposdef(Symmetric(R)) ? (0.0, 1e-10σ, 1e-8σ, 1e-6σ) : (1e-10σ, 1e-8σ, 1e-6σ)
    for ε in shifts
        Pt = _ss_kyp_riccati(At, Bt, C, R + ε*I(p))
        Pt === nothing && continue
        _ss_certifies(E, A, B, C, D, Pt) && return Pt
    end
    return nothing
end

# Stabilizing solution of the positive-real Riccati equation
# `ÃᵀP + PÃ + (PB̃ - Cᵀ)R⁻¹(B̃ᵀP - C) = 0` (Hamiltonian Schur method), or `nothing`.
function _ss_kyp_riccati(A, B, C, R)
    n = size(A, 1)
    Rf = cholesky(Symmetric(R); check=false)
    issuccess(Rf) || return nothing
    # State scaling x = Tz balancing input and output gains (|B_z| ≈ |C_z| per
    # state) keeps the Hamiltonian's quadratic terms comparable.
    t = map(1:n) do i
        b, c = norm(view(B, i, :)), norm(view(C, :, i))
        b > 0 && c > 0 ? sqrt(b/c) : 1.0
    end
    Az, Bz, Cz = (A .* t') ./ t, B ./ t, C .* t'
    F = Az - Bz*(Rf\Cz)
    H = [F Bz*(Rf\Bz'); -Cz'*(Rf\Cz) -F']
    all(isfinite, H) || return nothing
    S = schur(H)
    scale = max(maximum(abs, S.values), floatmin())
    any(λ -> abs(real(λ)) <= 1e-9*scale, S.values) && return nothing
    select = real.(S.values) .< 0
    count(select) == n || return nothing
    S = ordschur(S, select)
    U11, U21 = S.Z[1:n, 1:n], S.Z[n+1:2n, 1:n]
    issuccess(lu(U11; check=false)) || return nothing
    Pz = U21/U11
    P = (Pz ./ t) ./ t'
    all(isfinite, P) || return nothing
    return (P + P')/2
end

function LinearStateSpaceBlock(E, A, B, C, D; energy=nothing, passive::Union{Nothing,Bool}=nothing,
                               terminals=nothing, name="", check_stability=:auto, storage=:auto)
    D isa AbstractMatrix || throw(ArgumentError("D must be a p × p matrix"))
    A isa AbstractMatrix || throw(ArgumentError("A must be an n × n matrix"))
    p, n = size(D, 1), size(A, 1)
    p >= 1 || throw(ArgumentError("a state-space block needs at least one port"))
    Dm = _ss_matrix(D, p, p, "D")
    Am = _ss_matrix(A, n, n, "A")
    Em = _ss_matrix(E, n, n, "E")
    Bm = _ss_matrix(B, n, p, "B")
    Cm = _ss_matrix(C, p, n, "C")
    pairs = terminals === nothing ? Tuple{String,String}[] :
        _ss_port_pairs(terminals, p, "LinearStateSpaceBlock")
    contract, certified = _ss_energy(energy, passive)
    regular = n == 0 || _ss_check_regular(Em, Am)
    stable = _ss_stability(Em, Am, check_stability, regular)
    P = _ss_storage_option(storage, Em, Am, Bm, Cm, Dm, contract, regular)
    return LinearStateSpaceBlock(Em, Am, Bm, Cm, Dm, regular, stable, certified, contract, pairs, String(name), P)
end

"""
    block_admittance(block::LinearStateSpaceBlock, f) -> Matrix{ComplexF64}

Exact port admittance `Y(2πif) = C (2πif E - A)⁻¹ B + D` of a state-space block
(`f ≥ 0` Hz). A pole on the imaginary axis at `f` is an `ArgumentError`.
"""
function block_admittance(b::LinearStateSpaceBlock, f::Real)
    x = _check_real(f, "state-space block frequency"; minimum=0, bool=true)
    _ss_states(b) == 0 && return ComplexF64.(b.D)
    b.regular || throw(ArgumentError("state-space block has a singular pencil (e.g. an ideal thru): no port admittance"))
    F = lu((2π*im*x) .* b.E .- b.A; check=false)
    issuccess(F) || throw(ArgumentError("state-space block has a pole at $x Hz"))
    Y = b.C*(F\complex.(b.B)) .+ b.D
    all(isfinite, Y) || throw(ArgumentError("state-space block admittance is not finite at $x Hz"))
    return Y
end

# Frequency-domain use of the same block (`LinearBlock` in HB/AC/DC).
_linear_block_ports(m::LinearStateSpaceBlock, ::Int) = nports(m)
_block_source_admittance(::LinearBlock, m::LinearStateSpaceBlock, f) = block_admittance(m, f)

# ---------------------------------------------------------------------------
# Producers

"""
    LinearStateSpaceBlock(model::RationalModel; terminals=nothing, name="")

Time-domain realization of a vector-fitted model (also `state_space(model;
block=true)`). `:y` models use the Gilbert realization of `state_space(model)`
directly (`E = I`). `:s` models go through the exact power-wave conversion of
`LinearStateSpaceBlock(::RealMultiport)` (port currents eliminated through
`(I + D) W R` when `σmin(I + D) ≥ 0.1`, otherwise kept as `p` algebraic states
of a descriptor realization `E = [I 0; 0 0]`, e.g. for shunt capacitance at a
port, `S(∞) ≈ -1`). Models with a nonzero `s·E` term are rejected. The energy
contract is `:passive` when the model's passivity was certified.
"""
function LinearStateSpaceBlock(m::RationalModel; terminals=nothing, name="")
    all(iszero, m.E) || throw(ArgumentError("model has a nonzero s·E term; no proper state-space realization"))
    A, B, C = _vf_realization(m.poles, m.residues)
    n = size(A, 1)
    energy = m.passive === true ? :passive : :unverified
    m.parameter === :y && return LinearStateSpaceBlock(Matrix{Float64}(I, n, n), A, B, C, copy(m.D);
        energy, passive=m.passive, terminals, name)
    m.parameter === :s || throw(ArgumentError("unsupported rational model parameter $(m.parameter)"))
    return _ss_from_scattering(Matrix{Float64}(I, n, n), A, B, C, m.D, m.z0; energy, passive=m.passive,
        terminals, name)
end

"""
    LinearStateSpaceBlock(m::RealMultiport; terminals=nothing, name="")

Admittance-form block of a power-wave multiport realization `E ż = A z + B a`,
`b = C z + D a` on real positive references `z0` (RF catalog models
`rf.attenuator`, `rf.amplifier.lowpass`, `rf.circulator`,
`rf.circulator.lowpass`, and `RealMultiport(::RationalModel)`). Exact
conversion (power, pseudo and traveling waves coincide on real references):
with `a = W(v + R i)`, `b = W(v - R i)`, `W = diag(1/(2√z0))`, `R = diag(z0)`,
the port currents are eliminated through `(I + D) W R` when
`σmin(I + D) ≥ 0.1` (same states), otherwise they become `p` algebraic states
(`E = [E 0; 0 0]`), which avoids huge feedthroughs and very fast poles and
represents an exact thru (`D` = swap, no admittance) as a singular-pencil
block. The energy contract is carried over (`:external` amplifiers need a
reservoir).
"""
LinearStateSpaceBlock(m::RealMultiport; terminals=nothing, name="") =
    _ss_from_scattering(m.E, m.A, m.B, m.C, m.D, m.references; energy=m.energy, passive=nothing,
        terminals, name)

function _ss_from_scattering(E, A, B, C, D, z0; energy, passive, terminals, name)
    p, n = size(D, 1), size(A, 1)
    length(z0) == p && all(z -> isfinite(z) && z > 0, z0) ||
        throw(ArgumentError("S-parameter blocks need real positive port references"))
    Ip = Matrix{Float64}(I, p, p)
    W = Diagonal(1 ./ (2 .* sqrt.(Float64.(z0))))
    R = Diagonal(Float64.(z0))
    M = (Ip + D)*W*R
    kw = (; energy, passive, terminals, name)
    if minimum(svdvals(Ip + D)) >= 0.1
        Cy = -(M\C)
        Dy = M\((Ip - D)*W)
        return LinearStateSpaceBlock(E, A + B*W*R*Cy, B*W + B*W*R*Dy, Cy, Dy; kw...)
    end
    Ed = [E zeros(n, p); zeros(p, n + p)]
    Ad = [A B*W*R; -C -M]
    Bd = [B*W; (Ip - D)*W]
    Cd = [zeros(p, n) Ip]
    return LinearStateSpaceBlock(Ed, Ad, Bd, Cd, zeros(p, p); kw...)
end

"""
    port_block(reduced::ReducedLinearCircuit; name="") -> LinearStateSpaceBlock

Port realization of a PRIMA/SPRIM reduced network (`reduce_linear`) for use in
nonlinear circuits (`state_space_instance`). Every independent source of the
reduced netlist is a port, bound to its `(positive, negative)` nodes (stored as
the block's default `terminals`):

- a `V` source port needs the probe `("current", name)`: the block is in
  admittance form (`i = -I(V)`, the current entering the network at the
  positive node);
- an `I` source port needs a voltage probe across it (`("voltage", p, n)` or
  reversed): the port current (`i = -I`, entering the network at `p`) becomes
  an algebraic state and the probed voltage an algebraic constraint.

Ports may be mixed. Other probes are ignored. Only the public fields `G`, `C`,
`B`, `L`, `D`, `sources`, `probes` and `metadata.passivity_status` are used:
`Cr ż + Gr z = Br u`, `y = Lr z + Dr u`. A `:passive` reduction gives
`passive = true`, otherwise `nothing`.
"""
function port_block(r::ReducedLinearCircuit; name="")
    sources = r.sources
    p = length(sources)
    p >= 1 || throw(ArgumentError("port_block needs at least one source port"))
    out, sign = zeros(Int, p), ones(p)
    for (k, e) in enumerate(sources)
        if e.kind == :V
            j = findfirst(==(("current", e.name, "")), r.probes)
            j === nothing && throw(ArgumentError("port_block: voltage-source port $(e.name) needs the probe " *
                "(\"current\", \"$(e.name)\") in reduce_linear"))
            out[k] = j
        elseif e.kind == :I
            j = findfirst(==(("voltage", e.positive, e.negative)), r.probes)
            if j === nothing
                j = findfirst(==(("voltage", e.negative, e.positive)), r.probes)
                sign[k] = -1
            end
            j === nothing && throw(ArgumentError("port_block: current-source port $(e.name) needs the probe " *
                "(\"voltage\", \"$(e.positive)\", \"$(e.negative)\") in reduce_linear"))
            out[k] = j
        else
            throw(ArgumentError("port_block: source $(e.name) of kind $(e.kind) cannot be a port"))
        end
    end
    vp = [k for k in 1:p if sources[k].kind == :V]
    ip = [k for k in 1:p if sources[k].kind == :I]
    G, Cr, Br = r.G, r.C, r.B
    Ly, Dy = r.L[out, :], r.D[out, :]
    nz, ni = size(G, 1), length(ip)
    n = nz + ni
    E, A, B = zeros(n, n), zeros(n, n), zeros(n, p)
    C, D = zeros(p, n), zeros(p, p)
    zr, ir = 1:nz, nz .+ (1:ni)
    E[zr, zr] .= Cr
    A[zr, zr] .= .-G
    A[zr, ir] .= .-Br[:, ip]
    B[zr, vp] .= Br[:, vp]
    for (a, k) in enumerate(ip)
        row = nz + a
        s = sign[k]
        A[row, zr] .= .-s .* Ly[k, :]
        A[row, ir] .= s .* Dy[k, ip]
        B[row, vp] .= .-s .* Dy[k, vp]
        B[row, k] = 1.0
        C[k, row] = 1.0
    end
    for k in vp
        C[k, zr] .= .-Ly[k, :]
        C[k, ir] .= Dy[k, ip]
        D[k, vp] .= .-Dy[k, vp]
    end
    status = get(r.metadata, :passivity_status, nothing)
    return LinearStateSpaceBlock(E, A, B, C, D; energy=status === :passive ? :passive : :unverified,
        terminals=[(e.positive, e.negative) for e in sources], name)
end

# ---------------------------------------------------------------------------
# Device realization (constant stamps)

"""
Linear kernel of a state-space block as a `TerminalDevice`: local coordinates
`y = [v(p1), v(n1), …, v(pp), v(np), x̂…]`, constant local charge and current
Jacobians `dq`, `df` (`q = dq*y`, `f = df*y`). The device states `x̂` are a
diagonalized and scaled realization (`x = transform*x̂`): a non-diagonal `E` is
reduced to a diagonal by an SVD (singular values below `16n·eps·σmax` are
algebraic), each state is divided by its largest response to a unit port
voltage (`|(sE - A)⁻¹B|` at DC and three fractions of the pencil scale), so
states are port-voltage-like (volts), and state rows are scaled so that their
`A` entries are at most one in magnitude. `energy` is the block's storage
function in original coordinates (`nothing` without one, see
`LinearStateSpaceBlock`): `P` (stored `xᵀPx/2`), the storage gain `G = EᵀQ`
and `A`, `B` (storage rate `xᵀG(Ax + Bv)`).
"""
struct _StateSpaceKernel
    ports::Int
    states::Int
    dq::SparseMatrixCSC{Float64,Int}
    df::SparseMatrixCSC{Float64,Int}
    transform::Matrix{Float64}
    energy::Any
end
_StateSpaceKernel(ports, states, dq, df, transform) = _StateSpaceKernel(ports, states, dq, df, transform, nothing)

function (k::_StateSpaceKernel)(y::SVector{L,T}, p) where {L,T}
    yv = Vector(y)
    return SVector{L,T}(k.dq*yv), SVector{L,T}(k.df*yv)
end

const _StateSpaceDevice = TerminalDevice{N,S,L,P,<:_StateSpaceKernel} where {N,S,L,P}

_is_linear_device(::_StateSpaceDevice) = true
_device_state_row(::_StateSpaceDevice, st) = :voltage   # volt-scaled realization states
_linear_device_stamps(m::_StateSpaceDevice) = (; dq=m.kernel.dq, df=m.kernel.df)

@inline function _terminal_values(m::TerminalDevice{N,S,L,P,<:_StateSpaceKernel},
                                  y::SVector{L,Float64}) where {N,S,L,P}
    yv = Vector(y)
    return SVector{L,Float64}(m.kernel.dq*yv), SVector{L,Float64}(m.kernel.df*yv)
end
@inline function _terminal_jacobian(m::TerminalDevice{N,S,L,P,<:_StateSpaceKernel,Nothing},
                                    y::SVector{L,Float64}) where {N,S,L,P}
    q, f = _terminal_values(m, y)
    return q, f, SMatrix{L,L,Float64}(Matrix(m.kernel.dq)), SMatrix{L,L,Float64}(Matrix(m.kernel.df))
end

"""
`device_values` of a state-space device: exact linear values; the Jacobians are
returned as sparse matrices (their size grows with the state count).
"""
function device_values(m::TerminalDevice{N,S,L,P,<:_StateSpaceKernel}, y) where {N,S,L,P}
    length(y) == L || throw(DimensionMismatch("device $(m.name) has $L local coordinates"))
    ys = Float64[_check_real(v, "device coordinate") for v in y]
    k = m.kernel
    return (; q=k.dq*ys, f=k.df*ys, dq=copy(k.dq), df=copy(k.df))
end

# Per-state response magnitude to unit port voltages, `max |(sE - A)⁻¹B|` over
# a few frequencies (DC and fractions of the pencil scale).
function _ss_magnitudes(E, A, B)
    n = size(A, 1)
    nE = opnorm(E, 1)
    ρ = nE > 0 ? opnorm(A, 1)/nE : 1.0
    (isfinite(ρ) && ρ > 0) || (ρ = 1.0)
    m = zeros(n)
    for s in (0.0im, 1e-2im*ρ, 1e-1im*ρ, 1im*ρ)
        F = lu(s .* E .- A; check=false)
        issuccess(F) || continue
        X = F\complex.(B)
        all(isfinite, X) || continue
        for j in 1:n
            m[j] = max(m[j], maximum(abs, view(X, j, :); init=0.0))
        end
    end
    top = maximum(m; init=0.0)
    top > 0 || return ones(n)
    return max.(m, 1e-12*top)
end

function _ss_realization(b::LinearStateSpaceBlock)
    E, A, B, C = b.E, b.A, b.B, b.C
    n = size(A, 1)
    T = Matrix{Float64}(I, n, n)
    if n > 0 && !isdiag(E)
        F = svd(E)
        σ = copy(F.S)
        σ[σ .<= 16*n*eps()*maximum(σ; init=0.0)] .= 0
        U, V = F.U, F.V
        E, A, B, C, T = Matrix(Diagonal(σ)), U'*A*V, U'*B, C*V, V
    end
    s = _ss_magnitudes(E, A, B)
    A, E, C, T = A .* s', E .* s', C .* s', T .* s'
    r = map(1:n) do i
        a = maximum(abs, view(A, i, :); init=0.0)
        a > 0 && return a
        bmax = maximum(abs, view(B, i, :); init=0.0)
        bmax > 0 && return bmax
        e = maximum(abs, view(E, i, :); init=0.0)
        e > 0 ? e : 1.0
    end
    return E ./ r, A ./ r, B ./ r, C, T
end

function _ss_local(E, A, B, C, D, p)
    n = size(A, 1)
    QI, QJ, QV, FI, FJ, FV = Int[], Int[], Float64[], Int[], Int[], Float64[]
    q!(i, j, v) = iszero(v) || (push!(QI, i); push!(QJ, j); push!(QV, v))
    f!(i, j, v) = iszero(v) || (push!(FI, i); push!(FJ, j); push!(FV, v))
    o = 2p
    for j in 1:n, i in 1:n
        q!(o+i, o+j, E[i, j])
        f!(o+i, o+j, -A[i, j])
    end
    for k in 1:p, j in 1:p
        d = D[k, j]
        f!(2k-1, 2j-1, d); f!(2k-1, 2j, -d); f!(2k, 2j-1, -d); f!(2k, 2j, d)
    end
    for k in 1:p, j in 1:n
        f!(2k-1, o+j, C[k, j]); f!(2k, o+j, -C[k, j])
    end
    for i in 1:n, j in 1:p
        f!(o+i, 2j-1, -B[i, j]); f!(o+i, 2j, B[i, j])
    end
    L = 2p+n
    return sparse(QI, QJ, QV, L, L), sparse(FI, FJ, FV, L, L)
end

function _state_space_device(b::LinearStateSpaceBlock)
    p, n = nports(b), _ss_states(b)
    E, A, B, C, T = _ss_realization(b)
    dq, df = _ss_local(E, A, B, C, b.D, p)
    G = b.storage === nothing ? nothing : _ss_storage_gain(b.E, b.storage)
    ssenergy = G === nothing ? nothing : (; P=b.storage, G, A=b.A, B=b.B)
    kernel = _StateSpaceKernel(p, n, dq, df, T, ssenergy)
    L = 2p+n
    keep = [j for j in 1:n if !iszero(E[j, j])]
    storage = zeros(length(keep), L)
    range = zeros(L, length(keep))
    for (k, j) in enumerate(keep)
        storage[k, 2p+j] = 1.0
        range[2p+j, k] = 1.0
    end
    labels = ["x$j" for j in keep]
    units = fill(:volt, length(keep))
    terms = Tuple(vcat([["p$k", "n$k"] for k in 1:p]...))
    states = Tuple(ConstitutiveQuantity("x$j", :voltage, :volt) for j in 1:n)
    params = NamedTuple()
    energy = b.energy
    label = isempty(b.name) ? "LSS" : b.name
    Device = TerminalDevice{2p,n,L,typeof(params),_StateSpaceKernel,Nothing,Nothing}
    return Device(label, terms, states, params, kernel, nothing, nothing, storage, labels, units, range, energy)
end

"""
    state_space_instance(name, block; ports=block.terminals, reservoir=nothing,
                         allow_unstable=false, capabilities=[:dc, :ac, :td, :hb])
        -> ModelInstance

Bind a `LinearStateSpaceBlock` into a `ModelAssembly` (add the result to its
`instances`). `ports` lists one entry per block port: a node (port to ground)
or a `(positive, negative)` pair / `positive => negative`. `compile_nonlinear`
(and `compile_models`/`compile_dae`) stamp the block into the constant `E`/`K`
of the MNA with its `n` states as extra unknowns `"<name>.x<k>"` and extra
rows, so it works in DC, AC, adaptive TD, HB, sweeps and the SciML extension
through the standard evaluator, with a fixed sparse pattern and
allocation-free evaluation.

The device states are a diagonalized, scaled realization of the block's
(`x = transform*x̂`, see `_StateSpaceKernel`): each state is normalized to its
response to a unit port voltage (labelled volts), which gives the TD error
control (`vntol`, `reltol`) and Newton tests port-voltage-like tolerances;
port currents are exact. Terminal currents are reported (TD `currents`, `device_currents`) as
`"<name>.p<k>"`/`"<name>.n<k>"`. TD energy bookkeeping uses the block's
`storage` function (stored `xᵀPx/2`, dissipated port power minus storage
rate) or, without one, reports the energy absorbed at its ports
([`energy_terms`](@ref)). Blocks that are not certified passive are
`:unverified` and default their energy `reservoir` to the instance name.
Blocks with right-half-plane poles (`block.stable == false`) are rejected
unless `allow_unstable=true`.
"""
function state_space_instance(name, block::LinearStateSpaceBlock; ports=block.terminals,
                              reservoir=nothing, allow_unstable::Bool=false,
                              capabilities=[:dc, :ac, :td, :hb])
    p = nports(block)
    ports isa Union{AbstractVector,Tuple} && isempty(ports) &&
        throw(ArgumentError("bind the block ports with ports=[(positive, negative), ...]"))
    pairs = _ss_port_pairs(ports, p, "state_space_instance")
    block.stable === false && !allow_unstable &&
        throw(ArgumentError("state-space block has right-half-plane poles; pass allow_unstable=true to embed it"))
    device = _state_space_device(block)
    res = reservoir === nothing && device.energy in (:external, :unverified) ? _device_instance_name(name) : reservoir
    return device_instance(device, name; terminals=[x for pair in pairs for x in pair], reservoir=res,
        capabilities)
end

"""
    state_space_instance(instance::ModelInstance; reservoir=instance.reservoir,
                         allow_unstable=false, capabilities=[:dc, :ac, :td, :hb])

Block instance of an instantiated linear multiport model (a catalog
`RealMultiport` realization such as `rf.attenuator`, `rf.amplifier.lowpass` or
`rf.circulator`), keeping its name, bound oriented ports and energy contract:
the path by which RF catalog models enter nonlinear circuits. The block is
exact at every frequency including DC. Other implementations are
`ArgumentError`s.
"""
function state_space_instance(instance::ModelInstance; reservoir=instance.reservoir,
                              allow_unstable::Bool=false, capabilities=[:dc, :ac, :td, :hb])
    m = instance.implementation
    m isa RealMultiport || throw(ArgumentError("model instance $(instance.name) is not a linear multiport " *
        "realization ($(typeof(m)))"))
    block = LinearStateSpaceBlock(m; name=instance.definition.id)
    ports = [(p.positive, p.negative) for p in instance.ports]
    return state_space_instance(instance.name, block; ports, reservoir, allow_unstable, capabilities)
end
