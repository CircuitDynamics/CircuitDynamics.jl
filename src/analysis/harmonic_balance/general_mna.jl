export NonlinearHBProblem, NonlinearHBResult

"""
Frequency-domain linear term of the HB engine: an `n × p` incidence `A` and one
`p × p` admittance per engine column (`Y[1]` at DC, `Y[j+1]` at `omega[j]`).
It contributes `A*Y(ωⱼ)*Aᵀ*Xⱼ` to every retained column (residual, `J*v`,
preconditioner and assembly). Only the real part of the DC admittance is used;
frontends validate that it is real (`block_admittance`, `HBProblem`). Nonlinear
AC reuses the type with one admittance per analysis frequency.
"""
struct _HBLinearTerm
    A::SparseMatrixCSC{Float64,Int}
    Y::Vector{Matrix{ComplexF64}}
    entries::Vector{NTuple{2,Int}}
    function _HBLinearTerm(A::SparseMatrixCSC{Float64,Int}, Y::Vector{Matrix{ComplexF64}})
        p = size(A, 2)
        all(y -> size(y) == (p, p), Y) || throw(DimensionMismatch("linear term admittance must be ports × ports"))
        entries = [(a, b) for b in 1:p for a in 1:p if any(y -> !iszero(y[a, b]), Y)]
        new(A, Y, entries)
    end
end


"""General MNA periodic HB; positive coefficients are half-peak, DC exactly real."""
struct NonlinearHBProblem
    circuit::CompiledNonlinearCircuit
    f0::Float64
    harmonics::Int
    source::Matrix{ComplexF64}
    sources::Dict{String,Vector{ComplexF64}}
    samples::Int
    synthesis::Matrix{Float64}
    analysis::Matrix{Float64}
    spectral_derivative::Matrix{Float64}
    linear_blocks::Vector{Any}
    terms::Vector{_HBLinearTerm}
end
"""
    NonlinearHBProblem(circuit, f0, harmonics; source_spectra=Dict(),
                       samples=nothing, oversample=2, winding=0, linear_blocks=[])

Construct periodic general-MNA HB from the circuit's original storage/static
laws. `f0` is in Hz; DC coefficients are real and positive-frequency source
coefficients are half-peak. By default the collocation grid has the smallest
FFT-friendly (2·3·5-smooth) size `N ≥ oversample*(2harmonics+1)`; `oversample=2`
(default) projects cubic products of retained harmonics without aliasing and
`oversample=1` selects minimal `N ≥ 2harmonics+1` sampling (aliasing is then
the caller's responsibility). An explicit `samples` must be at least
`4harmonics+1`. The supported phase representation is libration without
winding. Refine harmonics and samples separately from the Newton tolerance.

`linear_blocks` embeds frequency-domain `LinearBlock`s (S-parameter
`Network`s, `RealMultiport`s, `RationalModel`s or `Y(f)` callables) between
circuit nodes; each contributes `A·Y(k f0)·Aᵀ` exactly at every retained
harmonic (DC included, see `LinearBlock` for the DC policy). Their admittances
are evaluated once at construction.
"""
function NonlinearHBProblem(c::CompiledNonlinearCircuit,f0,harmonics;
        source_spectra=Dict(),samples=nothing,oversample=2,winding=0,linear_blocks=[])
    _nl_capability(c,:hb)
    winding == 0 || throw(ArgumentError("periodic phase HB supports librating states only; winding is unsupported"))
    f = _check_real(f0,"fundamental frequency";minimum=0,strict=true)
    h = _hb_integer(harmonics,"harmonics")
    ns = if samples === nothing
        factor = _check_real(oversample,"HB oversample";minimum=1)
        _hb_fft_size(ceil(Int,factor*(2h+1)))
    else
        _hb_integer(samples,"collocation samples";minimum=max(1,4h+1))
    end
    isfinite(2π*f*max(h,1)) || throw(ArgumentError("harmonic angular frequency overflow"))
    values = _circuit_spectra(c,h,source_spectra)
    rhs = hcat([_circuit_rhs(c,values,k) for k in 1:h+1]...)
    source = Matrix{ComplexF64}(rhs)
    _hb_validate_spectrum(source,"HB source")
    d = 2h+1
    B,A,T = zeros(ns,d),zeros(d,ns),zeros(d,d)
    for s in 1:ns
        phase = 2π*(s-1)/ns
        B[s,1]=1; A[1,s]=1/ns
        for k in 1:h
            sn,cs = sincos(k*phase)
            B[s,2k]=2cs; B[s,2k+1]=-2sn
            A[2k,s]=cs/ns; A[2k+1,s]=-sn/ns
            T[2k,2k+1]=-2π*f*k; T[2k+1,2k]=2π*f*k
        end
    end
    for b in c.blocks
        _branch_hb_problem_check(b.instance.implementation, c, b, values)
    end
    blocks = _circuit_linear_blocks(c,linear_blocks)
    terms = _linear_block_terms(c,blocks,[k*f for k in 0:h])
    return NonlinearHBProblem(c,f,h,source,values,ns,B,A,T,Vector{Any}(blocks),terms)
end

function _nl_hb_evaluate(p::NonlinearHBProblem,x; jacobian=true)
    c = p.circuit
    n,d = length(c.unknown_names),2p.harmonics+1
    length(x)==n*d || throw(DimensionMismatch("HB coordinate count mismatch"))
    X = reshape(x,n,d)
    samples = X*p.synthesis'
    q,f = zeros(n,p.samples),zeros(n,p.samples)
    J = jacobian ? zeros(n*d,n*d) : nothing
    Aq = p.spectral_derivative*p.analysis
    for s in 1:p.samples
        v = nonlinear_values(c,view(samples,:,s))
        q[:,s] .= v.q; f[:,s] .= v.f
        if jacobian
            for b in 1:d, a in 1:d
                row_offset, column_offset = (a-1)*n, (b-1)*n
                synthesis = p.synthesis[s,b]
                charge_weight, static_weight = Aq[a,s], p.analysis[a,s]
                for column in 1:n, row in 1:n
                    J[row_offset+row,column_offset+column] += synthesis*(
                        charge_weight*v.dq[row,column]+static_weight*v.df[row,column])
                end
            end
        end
    end
    R = q*Aq'+f*p.analysis'-reshape(hb_coordinates(p.source),n,d)
    if !isempty(p.terms)
        L = _hb_terms_matrix(p.terms,n,p.harmonics)
        R .+= reshape(L*x,n,d)
        J === nothing || (J .+= L)
    end
    all(isfinite,R) && (J === nothing || all(isfinite,J)) ||
        throw(DomainError(x,"harmonic-balance assembly overflow"))
    return vec(R),J
end
hb_residual(p::NonlinearHBProblem,X) =
    hb_coefficients(first(_nl_hb_evaluate(p,hb_coordinates(X);jacobian=false)),length(p.circuit.unknown_names),p.harmonics)
hb_jacobian(p::NonlinearHBProblem,X) = last(_nl_hb_evaluate(p,hb_coordinates(X)))

"""
Converged general-MNA HB solution. `jacobian` is a lazy real-coordinate HB
matrix at the solution by default (see `hb_coordinates`). Request
`store_jacobian=:auto`, `:dense` or `:sparse` for eager storage.
`hb_jacobian(result)` returns an owned materialized matrix, dense when
`n·(2H+1) ≤ dense_jacobian_limit` (default 2000), sparse above.
"""
struct NonlinearHBResult{J<:AbstractMatrix{Float64}}
    circuit::CompiledNonlinearCircuit
    problem::NonlinearHBProblem
    f0::Float64
    state::Matrix{ComplexF64}
    residual::Matrix{ComplexF64}
    residual_norm::Float64
    iterations::Int
    converged::Bool
    tolerance::Float64
    samples::Int
    jacobian::J
    solver::Symbol
    linear_iterations::Int
    continuation_steps::Int
end

_hb_engine(p::NonlinearHBProblem; kwargs...) = _HBEngine(p.circuit, [p.samples],
    [[k] for k in 1:p.harmonics], [2π*p.f0*k for k in 1:p.harmonics], hb_coordinates(p.source);
    terms=p.terms, kwargs...)

# Initial Fourier matrix (n × columns) from `initial` or the DC operating point.
# With `pad=true` (single tone) an initial spectrum with fewer harmonics is
# zero-extended (harmonic-count warm start).
function _hb_initial(c, columns, initial, operating_point, sources, result_type;
                     terms=_HBLinearTerm[], pad=false)
    n = length(c.unknown_names)
    X = zeros(ComplexF64, n, columns)
    if initial !== nothing
        initial isa result_type && (initial=initial.state)
        if pad && initial isa AbstractMatrix && size(initial,1)==n && 1<=size(initial,2)<columns
            X[:,1:size(initial,2)] .= initial
        else
            size(initial)==size(X) || throw(DimensionMismatch("HB initial spectrum mismatch"))
            X .= initial
        end
    elseif operating_point === :auto
        dc = Dict(name=>real(values[1]) for (name,values) in sources)
        X[:,1] .= isempty(terms) ? solve_dc(c; sources=dc).state :
            _nl_dc_with_terms(c,[_HBLinearTerm(t.A,[t.Y[1]]) for t in terms],
                _nl_static_sources(c,dc,:dc),zeros(n)).state
    elseif operating_point !== nothing
        operating_point isa NonlinearOperatingPoint && operating_point.circuit === c ||
            throw(ArgumentError("HB operating point must belong to this circuit"))
        X[:,1] .= operating_point.state
    else
        throw(ArgumentError("HB requires explicit operating_point (or :auto) or Fourier initial guess"))
    end
    return X
end

function _hb_jacobian_options(mode, dense_limit)
    mode in (:lazy, :auto, :dense, :sparse) ||
        throw(ArgumentError("store_jacobian must be :lazy, :auto, :dense or :sparse"))
    return _hb_integer(dense_limit, "dense_jacobian_limit")
end

function _hb_store_jacobian(e, mode, dense_limit; assembled=nothing)
    limit = _hb_jacobian_options(mode, dense_limit)
    dense = mode === :dense || (mode in (:auto, :lazy) && e.n*e.d <= limit)
    if mode === :lazy
        # A required direct-sized singularity check may already own the matrix.
        # Otherwise retain only derivative samples, not the mutable solve engine.
        build = if assembled === nothing
            snapshot = _hb_jacobian_snapshot(e)
            () -> _hb_assemble_snapshot(snapshot)
        else
            () -> assembled
        end
        return _HBLazyJacobian(e.n*e.d, () -> dense ? Matrix(build()) : build())
    end
    J = assembled === nothing ? _hb_assemble(e) : assembled
    return dense ? Matrix(J) : J
end

"""
    _hb_result_jacobian(problem::NonlinearHBProblem, state; mode=:lazy, dense_limit=2000)

Build the full native MNA real-coordinate Jacobian at a Fourier state, including
nonlinear storage and frequency-domain linear blocks. Derivative samples are
captured immediately; lazy construction does not assemble the full matrix and
subsequent mutations of `state` or the problem's arrays cannot change it.
"""
function _hb_result_jacobian(p::NonlinearHBProblem, state; mode=:lazy, dense_limit=2000)
    _hb_jacobian_options(mode, dense_limit)
    size(state) == size(p.source) || throw(DimensionMismatch("HB state spectrum mismatch"))
    x = hb_coordinates(state)
    e = _hb_engine(p)
    _hb_residual!(similar(x), e, x; jacobian=true)
    return _hb_store_jacobian(e, mode, dense_limit)
end

_hb_singular_error(run, message) =
    NonlinearConvergenceError(:hb, :singular, run.iterations, run.residual_norm, message)

# Exact check: numeric factorization of the in-place assembled converged
# Jacobian in the Newton direct cache (its symbolic analysis is reused). Returns
# the engine-owned matrix (the result reuses it; callers discard the engine),
# or `nothing` when Newton already factored this Jacobian.
function _hb_factor_converged!(e, run)
    ls = run.linear
    ls.factored == _hb_jacobian_evaluations(e) && return nothing
    J = _hb_assemble!(e)
    try
        factorize!(ls.direct, J; context="hb converged Jacobian")
    catch err
        err isa CircuitSolveError || rethrow()
        throw(_hb_singular_error(run, err.message))
    end
    ls.factored = _hb_jacobian_evaluations(e)
    return J
end

# Converged-Jacobian nonsingularity check. Direct runs: exact factorization
# (`_hb_factor_converged!`). Krylov runs: the cheap preconditioner + GMRES
# certificate; when it fails on a direct-sized problem (`n·d ≤ fallback_limit`)
# the exact factorization decides. Returns the assembled matrix, if any.
function _hb_check_converged!(e, run)
    run.solver === :direct && return _hb_factor_converged!(e, run)
    try
        _hb_krylov_singularity_check!(e, run)
    catch err
        err isa NonlinearConvergenceError && err.reason === :singular &&
            _hb_size(e) <= run.linear.fallback_limit || rethrow()
        return _hb_factor_converged!(e, run)
    end
    return nothing
end

"""
Cheap singularity check of the converged Krylov-sized HB Jacobian: every
harmonic preconditioner block must factor without a singular pivot, and a
preconditioned GMRES solve of `J z = b` (fixed deterministic `b`) must reach
`rtol=1e-8` without stagnation or breakdown and give a finite `z`.
"""
function _hb_krylov_singularity_check!(e, run)
    fail(message) = throw(_hb_singular_error(run,
        "converged HB Jacobian is singular or numerically rank deficient: "*message))
    try
        _hb_precondition_factor!(e)
    catch err
        err isa CircuitSolveError || rethrow()
        fail("harmonic preconditioner block ("*err.message*")")
    end
    N = _hb_size(e)
    b = [isodd(i) ? 1.0 : -0.5 for i in 1:N]
    ws = _hb_gmres_workspace!(run.linear, N)
    Krylov.gmres!(ws, _HBScaledJacobian(e), b; N=_HBPreconditioner(e), restart=true,
        rtol=1e-8, atol=0.0, itmax=run.linear.itmax)
    z, stats = ws.x, ws.stats
    check = similar(b)
    mul!(check, _HBScaledJacobian(e), z)
    relative = norm(check .- b)/norm(b)
    all(isfinite, z) && relative <= 1e-6 ||
        fail("GMRES probe stagnated (relative residual $(relative), status: $(stats.status))")
    return nothing
end

# Harmonic counts of the continuation stages (strictly increasing, below `h`).
function _hb_harmonic_stages(steps, h)
    stages = if steps === :auto
        unique(filter(k -> 1 <= k < h, [cld(h,4), cld(h,2)]))
    else
        steps isa AbstractVector || throw(ArgumentError("harmonic_steps must be :auto or a vector of harmonic counts"))
        [_hb_integer(k,"harmonic_steps entry";minimum=0) for k in steps]
    end
    issorted(stages; lt=<=) && all(<(h), stages) ||
        throw(ArgumentError("harmonic_steps must be strictly increasing and below the problem's harmonics"))
    return stages
end

# Same circuit, sources, blocks and oversampling with fewer harmonics.
function _hb_truncated_problem(p::NonlinearHBProblem, hs::Int)
    spectra = Dict(name => values[1:(hs+1)] for (name,values) in p.sources)
    return NonlinearHBProblem(p.circuit, p.f0, hs; source_spectra=spectra,
        oversample=p.samples/(2p.harmonics+1), linear_blocks=p.linear_blocks)
end

function _hb_newton_options(atol, rtol, maxiter, max_backtracks, reference)
    a = _check_real(atol,"Newton atol";minimum=0)
    r = _check_real(rtol,"Newton rtol";minimum=0)
    tolerance = a+r*max(1.0,reference)
    tolerance>0 && isfinite(tolerance) || throw(ArgumentError("Newton tolerance must be finite and positive"))
    return (; tolerance, maxiter=_hb_integer(maxiter,"maxiter"),
        max_backtracks=_hb_integer(max_backtracks,"max_backtracks"))
end

"""
    solve_hb(problem::NonlinearHBProblem; initial=nothing, operating_point=nothing,
             atol=1e-10, rtol=1e-8, maxiter=80, max_backtracks=40,
             solver=:auto, continuation=:auto, direct_limit=2000,
             gmres_memory=50, gmres_itmax=500, continuation_steps=200,
             store_jacobian=:lazy, dense_jacobian_limit=2000,
             harmonic_steps=nothing, threads=:auto, reduce=:auto,
             backend=:native, backend_options=NamedTuple())

Solve the retained real Fourier equations with damped Newton on an FFT
residual (FFTW plans built once per solve). Supply a full Fourier initial
guess, this circuit's explicit nonlinear operating point, or
`operating_point=:auto` (computes `solve_dc` with the spectra's DC values first).

`solver=:direct` factors the sparse HB Jacobian (`LinearSolveCache`; values
refilled in place on a fixed pattern, numeric refactorization per iteration);
`solver=:krylov` uses matrix-free Jacobian products with restarted GMRES,
right-preconditioned by the harmonic block-diagonal time-averaged Jacobian, and
Eisenstat–Walker inexact-Newton tolerances. `:auto` picks direct when
`n·(2H+1) ≤ direct_limit`. `continuation=:auto` retries a failed Newton solve by
ramping the AC source amplitude (adaptive steps, pseudo-arclength fallback on
folds); `:always` starts with continuation and `:none` disables it. Only a
solution converged at full amplitude is returned.

Harmonic-count continuation: `harmonic_steps` (increasing harmonic counts
below `harmonics`, or `:auto` for `[⌈H/4⌉, ⌈H/2⌉]`) solves truncated problems
first and warm-starts each larger stage with the zero-extended previous
spectrum (`initial` may itself be a result or spectrum with fewer harmonics).
`threads` (`:auto`, `true`, `false` or a count) enables deterministic threaded
per-sample device evaluation and per-harmonic preconditioner factorization;
`:auto` threads when Julia has several threads and `n·samples ≥ 4096`.

The converged Jacobian is checked for singularity (raising
`NonlinearConvergenceError(:hb, :singular, …)`): direct solves refactor it
numerically, reusing the Newton factorization's symbolic analysis; Krylov
solves use the preconditioner pivots and a preconditioned GMRES probe
(stagnation/breakdown fails it), confirmed by a sparse factorization when the
problem is direct-sized (`n·(2H+1) ≤ 4·direct_limit`).
A direct check assembles the converged sparse Jacobian; the lazy result reuses
it and defers dense conversion. Krylov solves do not assemble a full Jacobian
until it is accessed. `hb_jacobian(result)`
returns an owned materialized matrix; `store_jacobian=:auto|:dense|:sparse`
selects eager storage instead of the default `:lazy`.

Exact unknown elimination (`reduce=:auto`, the default): the Newton linear
systems are solved in a reduced set of Fourier unknowns when the circuit
structure allows it. Branch currents that are explicit functions of their
controlling quantities (a branch row `dq(y)/dt + a·i + h(y) = 0` with constant
`a`, `i` entering other rows only through constant coefficients, e.g.
Josephson junctions, diodes and current–charge laws) are eliminated at every
harmonic: their rows are added into the KCL rows they couple to and the
current is recovered from its own row. States defined by a linear integral
relation (Josephson phase `φ̄ dδ/dt = v`, inductor and coupled-inductor
currents, linear `@device` flux or charge states) keep only their DC component
as an unknown; their other harmonics follow in closed form
(`δₖ = Vₖ/(jkωφ̄)`, `Iₖ = Vₖ/(jkωL)`). Eligibility is detected structurally from
the constant stamps and a trace of every device kernel. The factored or
preconditioned reduced Jacobian is the exact Schur complement of the full one
(singular exactly when it is), so Josephson and inductive circuits are solved
with close to node-voltage problem sizes. Newton itself is unchanged: iterates,
residuals, line search and convergence are those of the full formulation, and
`state`, `residual`, `residual_norm` and the (lazy) `jacobian` have the same
layout and meaning as with `reduce=:none`, which solves every linear system in
the full formulation. Voltage-defined and current-controlled branches (V, E,
H, nonlinear inductors) keep their unknowns. The integral-state harmonics of
an initial guess are first made consistent with its node voltages.
`solver=:auto` compares `direct_limit` with the full size `n·(2H+1)`, so
reduction does not change the selected solver. Multi-tone HB and the nodal
`HBProblem` are not reduced.

`backend=:native` uses this solver and accepts no nonempty `backend_options`.
Other backends are dispatched through the optional backend interface.

Residual tolerances use the declared row scales, not waveform error bounds.
Convergence does not certify dynamical stability or harmonic truncation error.
Unsupported phase trajectories and convergence failures are explicit errors.
"""
function solve_hb(p::NonlinearHBProblem;initial=nothing,operating_point=nothing,
        atol=1e-10,rtol=1e-8,maxiter=80,max_backtracks=40,solver=:auto,
        continuation=:auto,direct_limit=2000,gmres_memory=50,gmres_itmax=500,
        continuation_steps=200,store_jacobian=:lazy,dense_jacobian_limit=2000,
        harmonic_steps=nothing,threads=:auto,reduce=:auto,backend=:native,backend_options=NamedTuple())
    backend isa Symbol || throw(ArgumentError("HB backend must be a Symbol"))
    reduce in (:auto, :none) || throw(ArgumentError("HB reduce must be :auto or :none"))
    if backend !== :native
        return CircuitDynamics._solve_hb_backend(Val(backend), p; initial, operating_point,
            atol, rtol, maxiter, max_backtracks, solver, continuation, direct_limit,
            gmres_memory, gmres_itmax, continuation_steps, store_jacobian,
            dense_jacobian_limit, harmonic_steps, threads, backend_options)
    end
    isempty(backend_options) || throw(ArgumentError("backend=:native does not accept backend_options"))
    limit = _hb_jacobian_options(store_jacobian, dense_jacobian_limit)
    c=p.circuit
    n,h = length(c.unknown_names),p.harmonics
    if harmonic_steps !== nothing
        initial === nothing ||
            throw(ArgumentError("harmonic_steps builds its own warm starts; do not also pass initial"))
        for hs in _hb_harmonic_stages(harmonic_steps,h)
            stage = solve_hb(_hb_truncated_problem(p,hs);initial,operating_point,atol,rtol,
                maxiter,max_backtracks,solver,continuation,direct_limit,gmres_memory,gmres_itmax,
                continuation_steps,store_jacobian=:lazy,threads,reduce)
            initial = stage.state
        end
    end
    X = _hb_initial(c,h+1,initial,operating_point,p.sources,NonlinearHBResult;terms=p.terms,pad=true)
    scales = repeat(c.row_scales,2h+1)
    options = _hb_newton_options(atol,rtol,maxiter,max_backtracks,
        norm(hb_coordinates(p.source)./scales,Inf))
    if reduce === :auto
        reduced = _hb_solve_reduced(p,X;options,solver,continuation,direct_limit,gmres_memory,
            gmres_itmax,continuation_steps,store_jacobian,limit,threads)
        reduced === nothing || return reduced
    end
    e = _hb_engine(p;threads)
    run = _hb_drive!(e,hb_coordinates(X);solver,continuation,options...,direct_limit,
        gmres_memory,gmres_itmax,continuation_steps)
    assembled = _hb_check_converged!(e,run)
    J = _hb_store_jacobian(e,store_jacobian,limit; assembled)
    state = hb_coefficients(run.x,n,h)
    samples = reshape(run.x,n,2h+1)*p.synthesis'
    for b in c.blocks
        _branch_hb_solution_check(b.instance.implementation, b, state, samples)
    end
    residual = hb_coefficients(run.residual,n,h)
    return NonlinearHBResult(c,p,p.f0,state,residual,run.residual_norm,run.iterations,
        true,run.tolerance,p.samples,J,run.solver,run.linear.linear_iterations,
        run.continuation_steps)
end
# Reduced-formulation solve (see `solve_hb`): a result, or `nothing` when no
# unknown is eligible (or a non-proven plan failed; the caller then solves the
# full formulation).
function _hb_solve_reduced(p::NonlinearHBProblem,X;options,solver,continuation,direct_limit,
        gmres_memory,gmres_itmax,continuation_steps,store_jacobian,limit,threads)
    c,h = p.circuit,p.harmonics
    n = length(c.unknown_names)
    plan = _hb_reduction_plan(c,p.terms)
    plan === nothing && return nothing
    e = try
        _HBReducedEngine(_hb_engine(p;threads,preconditioner=false),plan)
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
    run = try
        _hb_drive!(e,_hb_consistent!(hb_coordinates(X),e);solver,continuation,options...,
            direct_limit,gmres_memory,gmres_itmax,continuation_steps)
    catch err
        # A structure traced along control flow that depends on the state is
        # proven only on that path: retry such plans in the full formulation.
        err isa NonlinearConvergenceError && !plan.strict || rethrow()
        return nothing
    end
    _hb_check_converged!(e,run)
    J = _hb_store_jacobian(e.full,store_jacobian,limit)
    state = hb_coefficients(run.x,n,h)
    samples = reshape(run.x,n,2h+1)*p.synthesis'
    for b in c.blocks
        _branch_hb_solution_check(b.instance.implementation, b, state, samples)
    end
    residual = hb_coefficients(run.residual,n,h)
    return NonlinearHBResult(c,p,p.f0,state,residual,run.residual_norm,run.iterations,
        true,run.tolerance,p.samples,J,run.solver,run.linear.linear_iterations,
        run.continuation_steps)
end
hb_jacobian(r::NonlinearHBResult) = copy(r.jacobian)
function hb_waveform(r::NonlinearHBResult,times)
    t = [_check_real(v,"HB reconstruction time") for v in times]
    x = repeat(real.(r.state[:,1]),1,length(t))
    for k in 1:r.problem.harmonics
        x .+= 2real.(r.state[:,k+1]*transpose(exp.(2π*im*k*r.f0.*t)))
    end
    return x
end
