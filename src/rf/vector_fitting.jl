# Vector fitting (relaxed, with pole relocation), stable-pole enforcement and
# passivity enforcement by residue perturbation.

export RationalModel, vector_fit, state_space, rational_response, passivity_violations

"""
Pole-residue rational model of an N-port response (`:s` scattering or `:y`
admittance), in the Laplace variable `s = 2πif`:

    H(s) = Σₖ Rₖ/(s - pₖ) + conj(Rₖ)/(s - conj(pₖ))  (complex pₖ, Im pₖ > 0)
         + Σₖ Rₖ/(s - pₖ)                             (real pₖ)
         + D + s·E

`poles` holds the real poles and one upper-half-plane representative per
complex-conjugate pair (rad/s, all strictly stable); `residues[:, :, k]` the
matching `p × p` residue. `z0`/`s_def` are the wave references of `:s` models.
`rms_error` is the root-mean-square fit error over the fitted samples,
`passive` whether passivity was certified (`nothing` when not checked) and
`perturbation` the relative RMS change of the response caused by passivity
enforcement on the fitted samples.
"""
struct RationalModel
    poles::Vector{ComplexF64}
    residues::Array{ComplexF64,3}
    D::Matrix{Float64}
    E::Matrix{Float64}
    parameter::Symbol
    z0::Vector{Float64}
    s_def::Symbol
    rms_error::Float64
    passive::Union{Nothing,Bool}
    perturbation::Float64
end

nports(m::RationalModel) = size(m.D, 1)

"""
    rational_response(model, f) -> Matrix{ComplexF64}
    rational_response(model, frequency::Frequency) -> Array{ComplexF64,3}

Evaluate the model exactly at `f` Hz (`model(f)` is equivalent).
"""
function rational_response(m::RationalModel, f::Real)
    x = _check_real(f, "frequency"; minimum=0, bool=true)
    return _vf_eval(m.poles, m.residues, m.D, m.E, 2π * im * x)
end
rational_response(m::RationalModel, frequency::Frequency) =
    cat((rational_response(m, f) for f in frequency.hz)...; dims=3)
(m::RationalModel)(f::Real) = rational_response(m, f)

function _vf_eval(poles, residues, D, E, s)
    H = complex.(D) .+ s .* E
    for (k, a) in enumerate(poles)
        R = view(residues, :, :, k)
        if isreal(a)
            H .+= R ./ (s - a)
        else
            H .+= R ./ (s - a) .+ conj.(R) ./ (s - conj(a))
        end
    end
    return H
end

"""Model response on a frequency grid as a `Network` (`:y` models need `z0`)."""
function Network(m::RationalModel, frequency::Frequency; z0=nothing, name="")
    H = rational_response(m, frequency)
    if m.parameter === :s
        z0 === nothing || throw(ArgumentError("an :s model carries its own references"))
        return Network(frequency, H; z0=m.z0, s_def=m.s_def, name)
    end
    reference = z0 === nothing ? 50.0 : z0
    return Network(frequency, y2s(H, reference); z0=reference, name)
end

"""
    state_space(model) -> (; A, B, C, D)
    state_space(model; block=true) -> LinearStateSpaceBlock

Real minimal-per-pole (Gilbert) realization `H(s) = C(sI-A)⁻¹B + D` with
`p` states per real pole and `2p` per complex pair (`A` block
`[σ ω; -ω σ] ⊗ I`, `B` block `[2I; 0]`, `C` block `[Re R  Im R]`).
Models with a nonzero `E` (improper) have no such realization.

With `block=true` the result is the port-admittance `LinearStateSpaceBlock`
(`:s` models converted on their references) for time-domain embedding with
`state_space_instance`.
"""
function state_space(m::RationalModel; block::Bool=false)
    block && return LinearStateSpaceBlock(m)
    all(iszero, m.E) || throw(ArgumentError("model has a nonzero s·E term; no proper state-space realization"))
    A, B, C = _vf_realization(m.poles, m.residues)
    return (; A, B, C, D=copy(m.D))
end

function _vf_realization(poles, residues)
    p = size(residues, 1)
    blocks = [isreal(a) ? 1 : 2 for a in poles]
    ns = p * sum(blocks; init=0)
    A, B, C = zeros(ns, ns), zeros(ns, p), zeros(p, ns)
    Ip = Matrix{Float64}(I, p, p)
    offset = 0
    for (k, a) in enumerate(poles)
        R = residues[:, :, k]
        if isreal(a)
            r = (offset + 1):(offset + p)
            A[r, r] .= real(a) .* Ip
            B[r, :] .= Ip
            C[:, r] .= real.(R)
            offset += p
        else
            r1, r2 = (offset + 1):(offset + p), (offset + p + 1):(offset + 2p)
            σ, ω = real(a), imag(a)
            A[r1, r1] .= σ .* Ip; A[r1, r2] .= ω .* Ip
            A[r2, r1] .= -ω .* Ip; A[r2, r2] .= σ .* Ip
            B[r1, :] .= 2 .* Ip
            C[:, r1] .= real.(R); C[:, r2] .= imag.(R)
            offset += 2p
        end
    end
    return A, B, C
end

# Residues from a realization `C` produced by `_vf_realization` (same layout).
function _vf_residues_from_C(poles, C, p)
    residues = zeros(ComplexF64, p, p, length(poles))
    offset = 0
    for (k, a) in enumerate(poles)
        if isreal(a)
            residues[:, :, k] .= C[:, (offset + 1):(offset + p)]
            offset += p
        else
            residues[:, :, k] .= complex.(C[:, (offset + 1):(offset + p)], C[:, (offset + p + 1):(offset + 2p)])
            offset += 2p
        end
    end
    return residues
end

"""
    RealMultiport(model::RationalModel; energy=:unverified)

Causal state-space multiport (`E = I`) of a power-wave `:s` model with real
references, for TD/AC embedding (`state_space` realization).
"""
function RealMultiport(m::RationalModel; energy=:unverified)
    m.parameter === :s && m.s_def === :power ||
        throw(ArgumentError("RealMultiport requires a power-wave :s rational model"))
    ss = state_space(m)
    n = size(ss.A, 1)
    return RealMultiport(Matrix{Float64}(I, n, n), ss.A, ss.B, ss.C, ss.D, m.z0; energy)
end

_linear_block_ports(m::RationalModel, ::Int) = nports(m)
function _block_source_admittance(b::LinearBlock, m::RationalModel, f)
    H = rational_response(m, f)
    m.parameter === :y && return H
    return _block_s2y(b, reshape(H, size(H)..., 1), m.z0, m.s_def, f)
end

# Real-coefficient basis columns for the pole list at Laplace points `s`.
function _vf_basis(s::AbstractVector{ComplexF64}, poles)
    N = sum(a -> isreal(a) ? 1 : 2, poles; init=0)
    Φ = zeros(ComplexF64, length(s), N)
    col = 0
    for a in poles
        if isreal(a)
            col += 1
            @. Φ[:, col] = 1 / (s - a)
        else
            @. Φ[:, col + 1] = 1 / (s - a) + 1 / (s - conj(a))
            @. Φ[:, col + 2] = im / (s - a) - im / (s - conj(a))
            col += 2
        end
    end
    return Φ
end

# Least squares with column normalization (QR); returns the minimizer.
function _vf_lsq(A::AbstractMatrix{Float64}, b::AbstractVecOrMat{Float64})
    scale = [max(norm(view(A, :, j)), floatmin()) for j in axes(A, 2)]
    x = qr(A ./ transpose(scale), ColumnNorm()) \ b
    return x ./ scale
end

_vf_realify(A::AbstractMatrix{ComplexF64}) = vcat(real.(A), imag.(A))

# Group eigenvalues into stable representatives (real, or Im > 0 of a pair).
function _vf_stable_poles(values)
    poles = ComplexF64[]
    for λ in values
        a = real(λ) > 0 ? complex(-real(λ), imag(λ)) : complex(λ)
        real(a) == 0 && (a = complex(-1e-6 * max(abs(a), 1.0), imag(a)))
        if abs(imag(a)) <= 1e-10 * abs(a)
            push!(poles, complex(real(a)))
        elseif imag(a) > 0
            push!(poles, a)
        end
    end
    return sort!(poles; by=a -> (abs(imag(a)), real(a)))
end

function _vf_initial_poles(count::Int, ω::AbstractVector{Float64})
    wmin = minimum(x -> x > 0 ? x : Inf, ω; init=Inf)
    wmax = maximum(ω)
    wmax > 0 || throw(ArgumentError("vector fitting needs at least one positive frequency"))
    isfinite(wmin) || (wmin = wmax)
    wmin = max(wmin, wmax / 1e4)
    pairs = count ÷ 2
    logarithmic = wmax / wmin > 100
    # One pair sits at the band centre (a length-1 range needs equal endpoints).
    β = pairs == 0 ? Float64[] :
        pairs == 1 ? [logarithmic ? sqrt(wmin * wmax) : (wmin + wmax) / 2] :
        logarithmic ? exp.(range(log(wmin), log(wmax); length=pairs)) :
        collect(range(wmin, wmax; length=pairs))
    poles = [complex(-b / 100, b) for b in β]
    isodd(count) && pushfirst!(poles, complex(-(wmin + wmax) / 2))
    return poles
end

"""
    vector_fit(network::Network; poles=10, parameter=:s, iterations=10,
               asymptote=:D, passivity=true, passivity_iterations=50,
               passivity_margin=1e-6)
    vector_fit(frequency::Frequency, data::AbstractArray{<:Number,3}; parameter=:y, ...)

Relaxed vector fitting (Gustavsen 1999/2006) of all `p²` responses with a
common pole set: `iterations` pole-relocation steps (the relaxed `σ(s)`
normalization `Re Σₖ σ(sₖ) = K`, zeros of `σ` as new poles) starting from
`poles` (a count, or an initial pole vector in rad/s), then a residue
least-squares solve with fixed poles. Unstable relocated poles are reflected
into the left half plane, so every returned pole is strictly stable.
`asymptote` is `:none`, `:D` or `:DE` (constant and `s`-proportional terms).
Frequencies are normalized internally by the largest angular frequency.

`parameter=:s` fits the network's S-parameters as stored (references `z0`,
`s_def`); `:y` fits `s2y(network)`. With `passivity=true` the model is made
passive: scattering models need power waves with frequency-independent real
references and satisfy `σmax(S(iω)) ≤ 1`; admittance models satisfy
`λmin(Y + Yᴴ) ≥ 0`. Violations are located from the imaginary eigenvalues of
the Hamiltonian matrix (crossing frequencies) plus a dense sampled check, and
removed by iterated least-change residue (`C`) perturbation with linearized
singular-/eigenvalue constraints (target `1 - passivity_margin`, resp.
`passivity_margin` times the data magnitude) weighted by the response change on
the fitted samples (asymptotic violations first scale/shift `D`). A fit that
is already passive is returned unchanged. When the Hamiltonian is unavailable
(`σmax(D) ≈ 1`, or singular `D + Dᵀ`) the dense sampled check (linear and
logarithmic grids up to 1000× the band) decides alone. Failure to certify
passivity within `passivity_iterations` raises an `ArgumentError`; the
resulting `perturbation` is reported, never hidden.
"""
function vector_fit(network::Network; parameter=:s, kwargs...)
    parameter in (:s, :y) || throw(ArgumentError("parameter must be :s or :y"))
    if parameter === :s
        z = network.z0
        constant = all(k -> view(z, :, k) == view(z, :, 1), axes(z, 2)) && all(isreal, z)
        return _vector_fit(network.frequency.hz, network.s, :s,
            constant ? real.(z[:, 1]) : Float64[], network.s_def; kwargs...)
    end
    return _vector_fit(network.frequency.hz, s2y(network), :y, Float64[], :power; kwargs...)
end

function vector_fit(frequency::Frequency, data::AbstractArray{<:Number,3}; parameter=:y, z0=50.0,
                    s_def=:power, kwargs...)
    parameter in (:s, :y) || throw(ArgumentError("parameter must be :s or :y"))
    size(data, 3) == length(frequency) && size(data, 1) == size(data, 2) ||
        throw(DimensionMismatch("data must be ports × ports × frequency"))
    references = parameter === :s ? Float64.(z0 isa Number ? fill(z0, size(data, 1)) : z0) : Float64[]
    return _vector_fit(frequency.hz, Array{ComplexF64,3}(data), parameter, references, s_def; kwargs...)
end

function _vector_fit(f::Vector{Float64}, data::Array{ComplexF64,3}, parameter, z0, s_def;
                     poles=10, iterations=10, asymptote=:D, passivity=true,
                     passivity_iterations=50, passivity_margin=1e-6)
    asymptote in (:none, :D, :DE) || throw(ArgumentError("asymptote must be :none, :D or :DE"))
    all(isfinite, data) || throw(ArgumentError("fitted data must be finite"))
    iterations = _hb_integer(iterations, "iterations")
    p, K = size(data, 1), length(f)
    ω = 2π .* f
    ω0 = maximum(ω)
    ω0 > 0 || throw(ArgumentError("vector fitting needs at least one positive frequency"))
    ŝ = complex.(0.0, ω ./ ω0)
    current = if poles isa Integer
        poles >= 1 || throw(ArgumentError("pole count must be positive"))
        _vf_initial_poles(Int(poles), ω) ./ ω0
    elseif poles isa AbstractVector{<:Number}
        all(a -> isfinite(a) && real(a) < 0, poles) ||
            throw(ArgumentError("initial poles must be finite and strictly stable"))
        _vf_stable_poles(ComplexF64.(poles)) ./ ω0
    else
        throw(ArgumentError("poles must be a count or a vector of initial poles (rad/s)"))
    end
    N = sum(a -> isreal(a) ? 1 : 2, current; init=0)
    2K >= N + 2 || throw(ArgumentError("too few frequency samples for $N real pole coefficients"))
    H = reshape(permutedims(data, (3, 1, 2)), K, p * p)
    nd = asymptote === :none ? 0 : asymptote === :D ? 1 : 2
    for _ in 1:iterations
        current = _vf_relocate(ŝ, H, current, nd)
    end
    Φ = _vf_basis(ŝ, current)
    A = hcat(Φ, [ones(ComplexF64, K, 1), ŝ][1:nd]...)
    X = _vf_lsq(_vf_realify(A), _vf_realify(H))
    Nb = size(Φ, 2)
    residues = zeros(ComplexF64, p, p, length(current))
    D, E = zeros(p, p), zeros(p, p)
    for e in 1:(p * p)
        i, j = (e - 1) % p + 1, (e - 1) ÷ p + 1
        col = 0
        for (k, a) in enumerate(current)
            if isreal(a)
                residues[i, j, k] = X[col + 1, e]; col += 1
            else
                residues[i, j, k] = complex(X[col + 1, e], X[col + 2, e]); col += 2
            end
        end
        nd >= 1 && (D[i, j] = X[Nb + 1, e])
        nd == 2 && (E[i, j] = X[Nb + 2, e])
    end
    fitted = [_vf_eval(current, residues, D, E, z) for z in ŝ]
    rms = sqrt(sum(k -> sum(abs2, fitted[k] .- view(data, :, :, k)), 1:K) / (K * p * p))
    passive, change = nothing, 0.0
    if passivity
        parameter === :s && (s_def === :power && length(z0) == p ||
            throw(ArgumentError("S passivity enforcement needs power waves with frequency-independent real references; renormalize first")))
        iszero(E) || throw(ArgumentError("passivity enforcement requires asymptote :none or :D"))
        level = parameter === :s ? 1.0 : max(maximum(abs, data), floatmin())
        D, residues = _vf_enforce_passivity(parameter, current, residues, D, ŝ;
            maxiter=_hb_integer(passivity_iterations, "passivity_iterations"),
            margin=_check_real(passivity_margin, "passivity_margin"; minimum=0, strict=true, bool=true) * level)
        new = [_vf_eval(current, residues, D, E, z) for z in ŝ]
        change = sqrt(sum(k -> sum(abs2, new[k] .- fitted[k]), 1:K) /
                      max(sum(k -> sum(abs2, fitted[k]), 1:K), floatmin()))
        rms = sqrt(sum(k -> sum(abs2, new[k] .- view(data, :, :, k)), 1:K) / (K * p * p))
        passive = true
    end
    return RationalModel(current .* ω0, residues .* ω0, D, E ./ ω0, parameter,
        Vector{Float64}(z0), s_def, rms, passive, change)
end

# One relaxed pole-relocation step (fast QR formulation).
function _vf_relocate(s, H, poles, nd)
    K, Nc = size(H)
    Φ = _vf_basis(s, poles)
    N = size(Φ, 2)
    common = hcat(Φ, [ones(ComplexF64, K, 1), s][1:nd]...)
    n1 = N + nd
    rows = Matrix{Float64}[]
    for e in 1:Nc
        h = view(H, :, e)
        Ae = hcat(common, -h .* Φ, -h)
        R = qr(_vf_realify(Ae)).R
        push!(rows, R[(n1 + 1):end, (n1 + 1):end])
    end
    scale = norm(H) / K
    constraint = scale .* hcat(transpose(real.(vec(sum(Φ; dims=1)))), K)
    M = vcat(rows..., constraint)
    rhs = zeros(size(M, 1)); rhs[end] = scale * K
    x = _vf_lsq(M, rhs)
    c, d = x[1:N], x[end]
    if abs(d) < 1e-8
        d = d == 0 ? 1e-8 : 1e-8 * sign(d)
        R = vcat(rows...)
        c = _vf_lsq(R[:, 1:N], -R[:, end] .* d)
    end
    A, b, _ = _vf_realization(poles, ones(ComplexF64, 1, 1, length(poles)))
    return _vf_stable_poles(eigvals(A - b * transpose(c) ./ d))
end

# Passivity measure at Laplace point s: S → max singular value − 1,
# Y → −min eigenvalue of the Hermitian part (positive = violation).
function _vf_violation(parameter, H)
    parameter === :s && return opnorm(H) - 1
    return -eigmin(Hermitian((H + H') / 2))
end

function _vf_crossings(parameter, A, B, C, D)
    p = size(D, 1)
    M = if parameter === :s
        opnorm(D) < 1 - 1e-10 || return nothing
        R = D' * D - I
        S = D * D' - I
        Ri, Si = inv(R), inv(S)
        [A-B*Ri*D'*C -B*Ri*B'; C'*Si*C -A'+C'*D*Ri*B']
    else
        Q = D + D'
        eigmin(Symmetric(Q)) > 1e-10 * max(1, opnorm(Q)) || return nothing
        Qi = inv(Q)
        [A-B*Qi*C B*Qi*B'; -C'*Qi*C -A'+C'*Qi*B']
    end
    # Near-tangential crossings make the Hamiltonian eigenproblem ill conditioned,
    # so candidates are accepted generously: they only add band edges and
    # sample points to the sampled check, which decides violations.
    λ = eigvals(M)
    return sort!([imag(x) for x in λ if imag(x) > 0 && abs(real(x)) <= 0.05 * abs(x)])
end

# Violation frequencies (normalized ω): Hamiltonian crossing bands + dense samples.
function _vf_violation_points(parameter, poles, residues, D, A, B, C, ŝ)
    E = zeros(size(D))
    viol(w) = _vf_violation(parameter, _vf_eval(poles, residues, D, E, complex(0.0, w)))
    crossings = _vf_crossings(parameter, A, B, C, D)
    wmax = max(maximum(imag, ŝ), maximum(a -> abs(a), poles; init=0.0)) * 2
    crossings === nothing || isempty(crossings) || (wmax = max(wmax, 1.25 * last(crossings)))
    grid = sort!(unique(vcat(0.0, imag.(ŝ), collect(range(0, wmax; length=400)),
        exp.(range(log(1e-4), log(1e3 * wmax); length=300)))))
    if crossings !== nothing
        edges = vcat(0.0, crossings, max(wmax, 2 * (isempty(crossings) ? 0.0 : last(crossings))))
        for k in 1:(length(edges) - 1)
            append!(grid, range(edges[k], edges[k + 1]; length=12))
        end
        sort!(unique!(grid))
    end
    values = viol.(grid)
    points = Float64[]
    for k in eachindex(grid)
        values[k] > 0 || continue
        left = k == 1 ? -Inf : values[k - 1]
        right = k == length(grid) ? -Inf : values[k + 1]
        values[k] >= left && values[k] >= right && push!(points, grid[k])
    end
    return points, maximum(values; init=-Inf), crossings
end

function _vf_enforce_passivity(parameter, poles, residues, D, ŝ; maxiter=50, margin=1e-6)
    p = size(D, 1)
    A, B, C = _vf_realization(poles, residues)
    points, worst, _ = _vf_violation_points(parameter, poles, residues, D, A, B, C, ŝ)
    isempty(points) && worst <= 0 && return D, residues
    D = copy(D)
    if parameter === :s
        σ = opnorm(D)
        σ >= 1 - margin && (D .*= (1 - margin) / σ)
    else
        Q = Symmetric((D + D') / 2)
        λ, V = eigen(Q)
        any(<(margin), λ) && (D .+= V * Diagonal(max.(margin .- λ, 0.0)) * V')
    end
    Ns = size(A, 1)
    X(w) = (complex(0.0, w) * I - A) \ complex.(B)
    M = zeros(Ns, Ns)
    for z in ŝ
        x = X(imag(z))
        M .+= real.(x * x')
    end
    M += (1e-12 * max(tr(M), floatmin()) / Ns) * I
    Mf = cholesky(Symmetric(M))
    for iteration in 0:maxiter
        residues = _vf_residues_from_C(poles, C, p)
        points, worst, _ = _vf_violation_points(parameter, poles, residues, D, A, B, C, ŝ)
        isempty(points) && worst <= 0 && return D, residues
        iteration == maxiter && break
        G, h = Vector{Float64}[], Float64[]
        for w in points
            x = X(w)
            Hw = C * x + D
            if parameter === :s
                F = svd(Hw)
                for j in eachindex(F.S)
                    F.S[j] > 1 - margin || continue
                    u, v = F.U[:, j], F.V[:, j]
                    xv = x * v
                    push!(G, vec(transpose(real.(conj.(u) * transpose(xv)))))
                    push!(h, (1 - margin) - F.S[j])
                end
            else
                F = eigen(Hermitian((Hw + Hw') / 2))
                for j in eachindex(F.values)
                    F.values[j] < margin || continue
                    u = F.vectors[:, j]
                    xu = x * u
                    push!(G, vec(transpose(real.(conj.(u) * transpose(xu)))))
                    push!(h, margin - F.values[j])
                end
            end
        end
        isempty(G) && break
        Gm = reduce(vcat, transpose.(G))
        # Least-change ΔC under W = I_p ⊗ M (row-wise vec of ΔC).
        WiGt = similar(Gm')
        for c in axes(Gm, 1)
            g = reshape(Gm[c, :], Ns, p)
            WiGt[:, c] .= vec(Mf \ g)
        end
        λ = pinv(Gm * WiGt) * h
        Δ = reshape(WiGt * λ, Ns, p)
        C .+= transpose(Δ)
    end
    throw(ArgumentError("passivity enforcement did not converge within $maxiter iterations; increase passivity_iterations or refit with different poles"))
end

"""
    passivity_violations(model) -> (; crossings, worst, frequencies)

Passivity diagnostics of a `RationalModel` (Hamiltonian crossing frequencies in
Hz where the passivity measure is within `1e-6` of the boundary — `nothing`
for admittance models whose `D + Dᵀ` is singular — the largest sampled violation measure — `σmax − 1` for `:s`, `−λmin(Y+Yᴴ)/2`
for `:y` — and the frequencies of local violation maxima in Hz).
"""
function passivity_violations(m::RationalModel)
    all(iszero, m.E) || throw(ArgumentError("passivity check requires E = 0"))
    ω0 = max(maximum(abs, m.poles; init=0.0), 1.0)
    poles, residues = m.poles ./ ω0, m.residues ./ ω0
    A, B, C = _vf_realization(poles, residues)
    points, worst, candidates = _vf_violation_points(m.parameter, poles, residues, m.D, A, B, C,
        ComplexF64[complex(0.0, 1.0)])
    E = zeros(size(m.D))
    crossings = candidates === nothing ? nothing : filter(w -> abs(_vf_violation(m.parameter,
        _vf_eval(poles, residues, m.D, E, complex(0.0, w)))) <= 1e-6, candidates)
    hz(w) = w .* ω0 ./ 2π
    return (; crossings=crossings === nothing ? nothing : hz(crossings), worst, frequencies=hz(points))
end
