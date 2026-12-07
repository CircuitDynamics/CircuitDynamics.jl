export NonlinearOperatingPoint

"""
Stationary operating point of a `CompiledNonlinearCircuit`.

`strategy` records how it was found: `:newton` (plain damped Newton), `:gmin`
(gmin stepping), `:source` (source stepping) or `:pseudo_transient`; `stages`
counts the homotopy stages before the final, unperturbed Newton solve (0 for
`:newton`). `state` always solves the true circuit: `residual` is `f(x)-rhs`
without any homotopy term and `residual_norm <= tolerance`.
"""
struct NonlinearOperatingPoint
    circuit::CompiledNonlinearCircuit
    state::Vector{Float64}
    sources::Dict{String,Float64}
    residual::Vector{Float64}
    residual_norm::Float64
    iterations::Int
    tolerance::Float64
    strategy::Symbol
    stages::Int
end
NonlinearOperatingPoint(circuit,state,sources,residual,residual_norm,iterations,tolerance) =
    NonlinearOperatingPoint(circuit,state,sources,residual,residual_norm,iterations,tolerance,:newton,0)

# Mutable DC system on the NonlinearEvaluator:
#   r(x) = f(x) - lambda*rhs + gmin*D*x + (q(x)-q_prev)/tau + (c_ptc/tau)*D*(x-x_prev)
# with D the diagonal of node-voltage unknowns on KCL rows. Homotopy stages only
# change `lambda`, `gmin` and `inv_tau`; the Jacobian pattern stays fixed.
mutable struct _DCSystem{E<:NonlinearEvaluator,M<:AbstractMatrix{Float64}}
    ev::E
    base_rhs::Vector{Float64}
    rhs::Vector{Float64}
    lambda::Float64
    gmin::Float64
    gmin_rows::Vector{Int}
    inv_tau::Float64
    ptc_capacitance::Float64
    xprev::Vector{Float64}
    qprev::Vector{Float64}
    jacobian::M
    df_map::Vector{Int}
    dq_map::Vector{Int}
    diag_map::Vector{Int}
end

_dc_gmin_rows(c) = [i for i in eachindex(c.unknown_quantities)
    if c.unknown_quantities[i] == :voltage && i <= length(c.row_quantities) && c.row_quantities[i] == :current]

function _dc_index(J::SparseMatrixCSC, i, j)
    range = nzrange(J, j)
    rv = rowvals(J)
    k = searchsortedfirst(view(rv, range), i)
    k <= length(range) && rv[range[k]] == i || error("DC Jacobian pattern is missing ($i,$j)")
    return range[k]
end

# Superset pattern of df, dq and the gmin diagonal, with nonzero index maps.
function _dc_jacobian(df::SparseMatrixCSC, dq::SparseMatrixCSC, rows, n)
    I, J = Int[], Int[]
    for A in (df, dq), j in 1:n, p in nzrange(A, j)
        push!(I, rowvals(A)[p]); push!(J, j)
    end
    append!(I, rows); append!(J, rows)
    S = sparse(I, J, ones(length(I)), n, n)
    fill!(nonzeros(S), 0.0)
    maps = map((df, dq)) do A
        out = Vector{Int}(undef, nnz(A))
        for j in 1:n, p in nzrange(A, j)
            out[p] = _dc_index(S, rowvals(A)[p], j)
        end
        out
    end
    return S, maps[1], maps[2], [_dc_index(S, i, i) for i in rows]
end
_dc_jacobian(df, dq, rows, n) = (Matrix{Float64}(undef, n, n), Int[], Int[], Int[])

_DCSystem(c::CompiledNonlinearCircuit, rhs::Vector{Float64}) = _DCSystem(NonlinearEvaluator(c), rhs)
function _DCSystem(ev::NonlinearEvaluator, rhs::Vector{Float64})
    c = ev.circuit
    n = length(c.unknown_names)
    rows = _dc_gmin_rows(c)
    J, dfm, dqm, dm = _dc_jacobian(ev.df, ev.dq, rows, n)
    return _DCSystem(ev, copy(rhs), copy(rhs), 1.0, 0.0, rows, 0.0, 0.0, zeros(n), zeros(n),
        J, dfm, dqm, dm)
end

function _dc_set_lambda!(s::_DCSystem, lambda)
    s.lambda = lambda
    if lambda == 1
        copyto!(s.rhs, s.base_rhs)
    else
        s.rhs .= lambda .* s.base_rhs
    end
    return s
end
function _dc_reset!(s::_DCSystem)
    _dc_set_lambda!(s, 1.0)
    s.gmin = 0.0; s.inv_tau = 0.0
    return s
end
_dc_reference(s::_DCSystem, scales) = norm(s.rhs ./ scales, Inf)

function _dc_residual!(r, s::_DCSystem, x)
    ev = s.ev
    r .= ev.f .- s.rhs
    if s.inv_tau != 0
        r .+= s.inv_tau .* (ev.q .- s.qprev)
    end
    g, gp = s.gmin, s.inv_tau * s.ptc_capacitance
    if g != 0 || gp != 0
        @inbounds for i in s.gmin_rows
            r[i] += g * x[i] + gp * (x[i] - s.xprev[i])
        end
    end
    return r
end

function _dc_fill_jacobian!(J::SparseMatrixCSC, s::_DCSystem)
    nz = nonzeros(J)
    fill!(nz, 0.0)
    dfz, dfm = nonzeros(s.ev.df), s.df_map
    @inbounds for p in eachindex(dfm)
        nz[dfm[p]] += dfz[p]
    end
    if s.inv_tau != 0
        dqz, dqm, a = nonzeros(s.ev.dq), s.dq_map, s.inv_tau
        @inbounds for p in eachindex(dqm)
            nz[dqm[p]] += a * dqz[p]
        end
    end
    g = s.gmin + s.inv_tau * s.ptc_capacitance
    if g != 0
        @inbounds for k in s.diag_map
            nz[k] += g
        end
    end
    return J
end
function _dc_fill_jacobian!(J::AbstractMatrix, s::_DCSystem)
    copyto!(J, s.ev.df)
    s.inv_tau != 0 && (J .+= s.inv_tau .* s.ev.dq)
    g = s.gmin + s.inv_tau * s.ptc_capacitance
    if g != 0
        @inbounds for i in s.gmin_rows
            J[i, i] += g
        end
    end
    return J
end

function _dc_problem(s::_DCSystem, scales)
    evaluate = (r, J, x) -> begin
        evaluate!(s.ev, x; jacobian=true)
        _dc_residual!(r, s, x)
        _dc_fill_jacobian!(J, s)
        nothing
    end
    residual = (r, x) -> begin
        evaluate!(s.ev, x; jacobian=false)
        _dc_residual!(r, s, x)
        nothing
    end
    limit = (xt, xo) -> limit_step!(s.ev, xt, xo)
    return NewtonProblem(evaluate, residual, s.jacobian, scales; limit, trial_jacobian=true)
end

# SPICE-style per-unknown absolute update tolerances from unknown units.
function _dc_xtol_abs(c, vntol, abstol)
    v = _transient_real(vntol, "vntol"; minimum=0)
    a = _transient_real(abstol, "abstol"; minimum=0)
    return [u == :volt ? v : u == :ampere ? a : v * c.state_scales[i]
            for (i, u) in enumerate(c.unknown_units)]
end

function _nl_tolerance_value(value, unit, description; strict=false)
    if value isa SIValue
        value.unit == unit || throw(ArgumentError("$description must use SI unit $unit"))
        value = value.value
    end
    return _transient_real(value, description; minimum=0, strict)
end

function _nl_tolerance_vector(defaults, names, units, overrides, description;
        signal_magnitudes=Dict(), tolerance_fraction=1e-3, strict=false)
    fraction = _transient_real(tolerance_fraction, "tolerance_fraction"; minimum=0, strict=true)
    fraction <= 1 || throw(ArgumentError("tolerance_fraction must not exceed 1"))
    normalized = lowercase.(names)
    magnitudes = _transient_overrides(signal_magnitudes, normalized, "signal_magnitudes")
    result = copy(defaults)
    for (i, name) in enumerate(normalized)
        haskey(magnitudes, name) || continue
        magnitude = _nl_tolerance_value(magnitudes[name], units[i], "signal_magnitudes[$name]"; strict=true)
        result[i] = _transient_real(fraction*magnitude, "derived tolerance for $name"; minimum=0, strict=true)
    end
    if overrides isa AbstractDict
        values = _transient_overrides(overrides, normalized, description)
        for (i, name) in enumerate(normalized)
            haskey(values, name) || continue
            result[i] = _nl_tolerance_value(values[name], units[i], "$description[$name]"; strict)
        end
    elseif overrides isa AbstractVector
        length(overrides) == length(names) ||
            throw(DimensionMismatch("$description must have one entry per $(description == "xtol_abs" ? "unknown" : "equation")"))
        for i in eachindex(result)
            result[i] = _nl_tolerance_value(overrides[i], units[i], "$description[$(names[i])]"; strict)
        end
    elseif overrides !== nothing
        throw(ArgumentError("$description must be a name-to-value dictionary or vector"))
    end
    return result
end

# One Newton solve of the current DC system configuration; `x` is updated.
mutable struct _DCSolver{S<:_DCSystem,P<:NewtonProblem}
    system::S
    problem::P
    scales::Vector{Float64}
    workspace::NewtonWorkspace
    cache::LinearSolveCache
    atol::Float64
    rtol::Float64
    maxiter::Int
    max_backtracks::Int
    xtol_abs::Union{Nothing,Vector{Float64}}
    xtol_rel::Float64
    jacobian_reuse::Bool
    iterations::Int
    stage_maxiter::Int
end

function _dc_newton!(d::_DCSolver, x; maxiter=d.maxiter)
    result = _nl_newton!(d.problem, x; analysis=:dc, atol=d.atol, rtol=d.rtol,
        reference=_dc_reference(d.system, d.scales), maxiter,
        max_backtracks=d.max_backtracks, xtol_abs=d.xtol_abs, xtol_rel=d.xtol_rel,
        linear_cache=d.cache, jacobian_reuse=d.jacobian_reuse, workspace=d.workspace)
    d.iterations += result.iterations
    return result
end

"""
    solve_dc(c::CompiledNonlinearCircuit; sources=Dict(), initial=nothing,
             homotopy=:auto, atol=1e-10, rtol=1e-8, maxiter=80, max_backtracks=40,
             reltol=1e-3, vntol=1e-6, abstol=1e-12, xtol_abs=nothing,
             signal_magnitudes=Dict(), tolerance_fraction=1e-3,
             jacobian_reuse=false, linear_cache=nothing, gmin_start=1e-2,
             gmin_min=1e-12, ptc_tau=1e-9, ptc_capacitance=1e-11, ptc_steps=200,
             stage_maxiter=nothing, evaluator=nothing)

Explicit stationary operating point. AC never infers a bias or pump.

Newton runs on the `NonlinearEvaluator` with one fixed-pattern Jacobian and one
`LinearSolveCache`, residual-only line-search trials and the device
`limit_step!` hook. Convergence requires the scaled residual test
(`atol + rtol*max(1, |rhs|)`) *and* the SPICE update test
`|dx_i| <= reltol*|x_i| + xtol_i` with `xtol_i = vntol` for volts, `abstol` for
amperes and `vntol*state_scale` otherwise. `xtol_abs` accepts a full vector in
`c.unknown_names` order or a partial name-to-tolerance dictionary (case-insensitive).
`signal_magnitudes` declares positive expected magnitudes by unknown name;
their absolute tolerances are `tolerance_fraction*magnitude` (default fraction
`1e-3`, in `(0,1]`). Explicit `xtol_abs` entries take precedence, unspecified
unknowns retain unit defaults. Values are in base SI, optionally tagged with
`SIValue`. These are update tolerances, not a global error guarantee; the
scaled residual `atol`/`rtol` test is unchanged.

If plain Newton fails, `homotopy` selects the continuation chain: `:auto`
(`[:gmin, :source, :pseudo_transient]`), `:none`, one strategy symbol or a vector
of them. Homotopy stages after the first use at most `stage_maxiter` Newton
iterations (default `clamp(maxiter, 1, 40)`) (`gmin_start`/`gmin_min`: gmin stepping range in siemens;
`ptc_tau`/`ptc_capacitance`/`ptc_steps`: initial pseudo-time step, artificial
node capacitance and step budget of pseudo-transient continuation). Every strategy ends with a Newton solve of the *unperturbed* circuit;
perturbed solutions are never returned. The result records `strategy` and
`stages`. `linear_cache` and `evaluator` (a `NonlinearEvaluator` of `c`) may be
shared with later analyses; every stage keeps one Jacobian pattern, so one
symbolic factorization serves the whole solve. If every strategy fails, `NonlinearConvergenceError(:dc, :homotopy, ...)`
lists each failure; with `homotopy=:none` the plain Newton error is rethrown.
"""
function solve_dc(c::CompiledNonlinearCircuit; sources=Dict(),initial=nothing,homotopy=:auto,
        atol=1e-10,rtol=1e-8,maxiter=80,max_backtracks=40,reltol=1e-3,vntol=1e-6,abstol=1e-12,
        xtol_abs=nothing,signal_magnitudes=Dict(),tolerance_fraction=1e-3,
        jacobian_reuse::Bool=false,linear_cache=nothing,
        gmin_start=1e-2,gmin_min=1e-12,ptc_tau=1e-9,ptc_capacitance=1e-11,ptc_steps=200,
        stage_maxiter=nothing,evaluator=nothing)
    _nl_capability(c,:dc)
    # Circuit-owned frequency-domain blocks: DC through their real Y(0).
    isempty(c.linear_blocks) || return solve_dc(c, LinearBlock[]; sources, initial, atol, rtol,
        maxiter, max_backtracks)
    evaluator === nothing || (evaluator isa NonlinearEvaluator && evaluator.circuit === c) ||
        throw(ArgumentError("evaluator must be a NonlinearEvaluator of this circuit"))
    maxiter = _hb_integer(maxiter,"maxiter")
    stage_maxiter = stage_maxiter === nothing ? clamp(maxiter,1,40) : stage_maxiter
    strategies = _dc_strategies(homotopy)
    options = _dc_homotopy_options(;gmin_start,gmin_min,ptc_tau,ptc_capacitance,ptc_steps)
    values = _nl_static_sources(c,sources,:dc)
    rhs = _nl_rhs(c,values)
    guess = _nl_guess(c,initial)
    n = length(c.unknown_names)
    xtol = _nl_tolerance_vector(_dc_xtol_abs(c,vntol,abstol), c.unknown_names,
        c.unknown_units, xtol_abs, "xtol_abs"; signal_magnitudes, tolerance_fraction)
    system = _DCSystem(evaluator === nothing ? NonlinearEvaluator(c) : evaluator,rhs)
    scales = copy(c.row_scales)
    cache = linear_cache === nothing ? LinearSolveCache(context="dc Newton Jacobian") :
        linear_cache::LinearSolveCache
    solver = _DCSolver(system,_dc_problem(system,scales),scales,NewtonWorkspace(n),cache,
        _transient_real(atol,"Newton atol";minimum=0),_transient_real(rtol,"Newton rtol";minimum=0),
        _hb_integer(maxiter,"maxiter"),_hb_integer(max_backtracks,"max_backtracks"),xtol,
        _transient_real(reltol,"reltol";minimum=0),jacobian_reuse,0,
        _hb_integer(stage_maxiter,"stage_maxiter";minimum=1))
    x = copy(guess)
    result,strategy,stages = try
        _dc_newton!(solver,x),:newton,0
    catch e
        e isa NonlinearConvergenceError && !isempty(strategies) || rethrow()
        _dc_homotopy!(solver,x,guess,strategies,e;options...)
    end
    _nl_stationary_branch(c,x)
    return NonlinearOperatingPoint(c,copy(x),values,copy(solver.workspace.r),
        result.residual_norm,result.iterations,result.tolerance,strategy,stages)
end
