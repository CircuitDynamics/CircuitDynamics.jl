module CircuitDynamicsSciMLBaseExt

using CircuitDynamics
using SciMLBase
using LinearAlgebra
using SparseArrays

function sciml_circuit(input, tspan; sources=Dict(), initial=nothing,
                       initial_atol=0, initial_rtol=1e-10, kwargs...)
    isempty(kwargs) || throw(ArgumentError(
        "unsupported SciML circuit options $(keys(kwargs)); only constant sources and storage initialization are supported"))
    circuit = CircuitDynamics._linear_snapshot(input)
    tspan isa Tuple || tspan isa AbstractVector || throw(ArgumentError("tspan must contain two times"))
    length(tspan) == 2 || throw(ArgumentError("tspan must contain two times"))
    start, stop = (CircuitDynamics._transient_real(t, "tspan time"; minimum=0) for t in tspan)
    stop > start || throw(ArgumentError("tspan must be strictly increasing"))
    atol = CircuitDynamics._transient_real(initial_atol, "initial_atol"; minimum=0)
    rtol = CircuitDynamics._transient_real(initial_rtol, "initial_rtol"; minimum=0)
    elements = filter(e -> e.kind in (:V, :I), circuit.netlist.elements)
    any(e -> e.waveform !== nothing, elements) && throw(ArgumentError(
        "SciML linear backend supports constant sources only; PULSE waveforms are unsupported"))
    overrides = CircuitDynamics._transient_overrides(sources, [e.name for e in elements], "source")
    values = Dict{String,Float64}(e.name => CircuitDynamics._transient_real(get(overrides, e.name, e.dc),
        "constant source $(e.name) (callables and callbacks are unsupported)") for e in elements)
    m = size(circuit.K, 1)
    rhs = zeros(m)
    for (name, value) in values
        rhs .+= circuit.source_stamps[name] .* value
    end
    all(isfinite, rhs) || throw(CircuitDynamics.CircuitSolveError("constant sources overflowed"))
    branches = CircuitDynamics._transient_branches(circuit)
    descriptor = CircuitDynamics._transient_descriptor(circuit, branches)
    state = CircuitDynamics._transient_initial(circuit, descriptor, branches, initial, rhs, atol, rtol)
    # Dense ODE/DAE coordinates (SciML backend); large descriptors keep sparse bases internally.
    Q, N = Matrix{Float64}(descriptor.dynamic), Matrix{Float64}(descriptor.algebraic)
    r = size(Q, 2)
    offset = CircuitDynamics._transient_state(circuit, descriptor, zeros(r), rhs)
    dynamics = CircuitDynamics._descriptor_dynamics(circuit, descriptor)
    reconstruction, A = dynamics.reconstruction, dynamics.A
    b = zeros(r)
    if r > 0
        b .= CircuitDynamics._transient_solve(descriptor.differential_factor,
            transpose(Q) * (rhs - circuit.K * offset))
    end
    basis = hcat(Q, N)
    return SciMLCircuit(circuit, descriptor, A, b, reconstruction, offset,
        transpose(Q) * state, basis, transpose(basis) * circuit.E * basis,
        transpose(basis) * circuit.K * basis, transpose(basis) * rhs,
        rhs, values, (start, stop))
end

function ode_rhs!(du, u, model, t)
    mul!(du, model.A, u)
    du .+= model.b
    return nothing
end

function ode_jac!(J, u, model, t)
    copyto!(J, model.A)
    return nothing
end

function dae_residual!(residual, du, u, model, t)
    mul!(residual, model.dae_K, u)
    mul!(residual, model.dae_E, du, 1, 1)
    residual .-= model.dae_rhs
    return nothing
end

function dae_jac!(J, du, u, model, gamma, t)
    J .= model.dae_K .+ gamma .* model.dae_E
    return nothing
end

function sciml_problem(model; form=:ode, kwargs...)
    isempty(kwargs) || throw(ArgumentError(
        "sciml_problem accepts only form=:ode or :dae; callbacks are unsupported and solver options belong in solve"))
    r = length(model.initial)
    if form == :ode
        r > 0 || throw(ArgumentError("pure algebraic circuits require sciml_problem(model; form=:dae)"))
        function_ = SciMLBase.ODEFunction{true}(ode_rhs!;
            jac=ode_jac!, jac_prototype=copy(model.A))
        return SciMLBase.ODEProblem(function_, copy(model.initial), model.tspan, model)
    elseif form == :dae
        physical = model.reconstruction * model.initial + model.offset
        initial = transpose(model.basis) * physical
        physical_rate = model.reconstruction * (model.A * model.initial + model.b)
        rate = transpose(model.basis) * physical_rate
        function_ = SciMLBase.DAEFunction{true}(dae_residual!;
            jac=dae_jac!, jac_prototype=copy(model.dae_K))
        return SciMLBase.DAEProblem(function_, rate, initial, model.tspan, model;
            differential_vars=vcat(trues(r), falses(length(initial) - r)))
    end
    throw(ArgumentError("form must be :ode or :dae"))
end

function _physical_result(model, values, times, form)
    form in (:ode, :dae) || throw(ArgumentError("form must be :ode or :dae"))
    expected = form == :ode ? length(model.initial) : size(model.basis, 2)
    size(values, 1) == expected || throw(DimensionMismatch("coordinate count does not match $form model"))
    length(times) == size(values, 2) || throw(DimensionMismatch("time/sample count mismatch"))
    all(isfinite, values) || throw(ArgumentError("coordinates must be finite"))
    z = form == :ode ? values : values[1:length(model.initial), :]
    physical = form == :ode ?
        model.reconstruction * z .+ model.offset : model.basis * values
    if form == :dae
        compatible = model.reconstruction * z .+ model.offset
        scale = maximum(abs, compatible; init=0.0)
        maximum(abs, physical - compatible; init=0.0) <= 1e-8 * max(1, scale) ||
            throw(CircuitDynamics.CircuitSolveError("DAE samples violate algebraic constraints"))
    end
    derivative = model.reconstruction * (model.A * z .+ model.b)
    branches = CircuitDynamics._transient_branches(model.circuit)
    currents = Dict{String,Vector{Float64}}()
    for branch in branches
        e = branch.element
        currents[e.name] = if e.kind in (:L, :V)
            vec(copy(physical[branch.row, :]))
        elseif e.kind == :R
            vec(transpose(branch.incidence) * physical) ./ e.value
        elseif e.kind == :C
            e.value .* vec(transpose(branch.incidence) * derivative)
        else
            fill(model.sources[e.name], length(times))
        end
    end
    all(x -> all(isfinite, x), Base.values(currents)) ||
        throw(CircuitDynamics.CircuitSolveError("reconstructed currents overflowed"))
    energy = [CircuitDynamics._transient_energy(branches, physical[:, j]) for j in axes(physical, 2)]
    return SciMLCircuitResult(model, model.circuit, Float64.(times), physical, derivative,
        currents, Dict(name => fill(value, length(times)) for (name, value) in model.sources), energy)
end

function sciml_state(model, state::AbstractVector{<:Real}; form=:ode)
    return _physical_result(model, reshape(Float64.(state), :, 1), [first(model.tspan)], form)
end

function sciml_state(model, state::AbstractMatrix{<:Real}; form=:ode)
    size(state, 2) == 1 || throw(ArgumentError("multiple samples require a SciML solution with sample times"))
    return _physical_result(model, Float64.(state), [first(model.tspan)], form)
end

function sciml_state(model, solution::SciMLBase.AbstractODESolution; form=nothing)
    solution.prob.p === model || throw(ArgumentError("solution was not produced by this SciML circuit model"))
    SciMLBase.successful_retcode(solution) || throw(CircuitDynamics.CircuitSolveError(
        "cannot reconstruct unsuccessful SciML solution: $(solution.retcode)"))
    actual_form = solution.prob isa SciMLBase.AbstractDAEProblem ? :dae : :ode
    form === nothing || form == actual_form || throw(ArgumentError(
        "requested form does not match the solution's $actual_form problem"))
    coordinates = reduce(hcat, solution.u)
    return _physical_result(model, coordinates, solution.t, actual_form)
end

sciml_state(model, state; kwargs...) =
    throw(ArgumentError("state must be a real coordinate vector, one-column matrix, or a SciML solution"))

# ---------------------------------------------------------------------------
# Compiled nonlinear circuits (charge-augmented mass-matrix ODE / implicit DAE)

function sciml_nonlinear_circuit(c::CircuitDynamics.CompiledNonlinearCircuit, tspan; waveforms=Dict(),
                                 initial=nothing, initial_atol=1e-9, kwargs...)
    isempty(kwargs) || throw(ArgumentError(
        "unsupported SciML nonlinear circuit options $(keys(kwargs)); use waveforms for sources"))
    CircuitDynamics._nl_capability(c, :td)
    tspan isa Tuple || tspan isa AbstractVector || throw(ArgumentError("tspan must contain two times"))
    length(tspan) == 2 || throw(ArgumentError("tspan must contain two times"))
    start, stop = (CircuitDynamics._transient_real(t, "tspan time"; minimum=0) for t in tspan)
    stop > start || throw(ArgumentError("tspan must be strictly increasing"))
    atol = CircuitDynamics._transient_real(initial_atol, "initial_atol"; minimum=0)
    n = length(c.unknown_names)
    D, A = c.differential, c.algebraic
    r = size(D, 1)
    size(D, 2) == n && size(A) == (n - r, n) ||
        throw(DimensionMismatch("inconsistent differential/algebraic split"))
    laws = CircuitDynamics._nl_laws(c, waveforms)
    values, rhs = zeros(length(laws)), zeros(n)
    CircuitDynamics._nl_rhs!(rhs, values, laws, start)
    x0 = if initial === nothing
        sources = Dict(l.name => values[k] for (k, l) in enumerate(laws))
        CircuitDynamics.solve_dc(c; sources).state
    else
        CircuitDynamics._nl_guess(c, initial)
    end
    ev = CircuitDynamics.NonlinearEvaluator(c)
    CircuitDynamics.evaluate!(ev, x0; jacobian=false)
    w = rhs .- ev.f
    algebraic = A * w
    scale = maximum(abs, rhs ./ c.row_scales; init=0.0)
    maximum(abs, algebraic; init=0.0) <= atol * max(1.0, scale) || throw(ArgumentError(
        "initial state violates the algebraic equations at t0 (residual $(maximum(abs, algebraic))); supply a consistent initial state"))
    u0 = vcat(x0, D * ev.q)
    du0 = vcat(zeros(n), D * w)
    prototype = _nonlinear_jac_prototype(ev, D, A, n, r)
    return CircuitDynamics.SciMLNonlinearCircuit(c, ev, SparseMatrixCSC{Float64,Int}(D),
        SparseMatrixCSC{Float64,Int}(A), laws, values, rhs, zeros(n), u0, du0, prototype,
        vcat(zeros(n), ones(r)), (start, stop))
end

# Structural union of `[-A·df 0; -D·dq I; -D·df γI]` (positive weights: no cancellation).
function _nonlinear_jac_prototype(ev, D, A, n, r)
    P = CircuitDynamics.jacobian_prototype(ev)
    fill!(nonzeros(P), 1.0)
    pattern(M) = (S = SparseMatrixCSC{Float64,Int}(M); fill!(nonzeros(S), 1.0); S)
    I_r = sparse(1.0LinearAlgebra.I, r, r)
    J = [pattern(A)*P spzeros(n - r, r); pattern(D)*P I_r; pattern(D)*P I_r]
    fill!(nonzeros(J), 0.0)
    return J
end

function _nonlinear_split!(model, u, t, jacobian)
    c = model.circuit
    n, r = length(c.unknown_names), size(model.differential, 1)
    x = view(u, 1:n)
    CircuitDynamics.evaluate!(model.evaluator, x; jacobian)
    CircuitDynamics._nl_rhs!(model.rhs, model.values, model.laws, t)
    model.work .= model.rhs .- model.evaluator.f
    return n, r
end

function nonlinear_rhs!(out, u, model, t)
    n, r = _nonlinear_split!(model, u, t, false)
    ev = model.evaluator
    mul!(view(out, 1:(n - r)), model.algebraic, model.work)
    mul!(view(out, (n - r + 1):n), model.differential, ev.q)
    @views out[(n - r + 1):n] .= u[(n + 1):(n + r)] .- out[(n - r + 1):n]
    mul!(view(out, (n + 1):(n + r)), model.differential, model.work)
    return nothing
end

function _scatter!(J, M, row_offset, sign)
    rv, nz = rowvals(M), nonzeros(M)
    for j in axes(M, 2), p in nzrange(M, j)
        k = CircuitDynamics._hb_pattern_position(J.colptr, J.rowval, rv[p] + row_offset, j)
        k == 0 && throw(ArgumentError("SciML Jacobian entry outside the prototype pattern"))
        nonzeros(J)[k] += sign * nz[p]
    end
    return J
end

function nonlinear_jac!(J, u, model, t)
    n, r = _nonlinear_split!(model, u, t, true)
    ev = model.evaluator
    fill!(nonzeros(J), 0.0)
    _scatter!(J, model.algebraic * ev.df, 0, -1.0)
    _scatter!(J, model.differential * ev.dq, n - r, -1.0)
    _scatter!(J, model.differential * ev.df, n, -1.0)
    for i in 1:r
        k = CircuitDynamics._hb_pattern_position(J.colptr, J.rowval, n - r + i, n + i)
        nonzeros(J)[k] += 1.0
    end
    return nothing
end

# ∂g/∂t = [A·ḃ; 0; D·ḃ] with ḃ = Σ stamp·rate(law, t) (Rosenbrock time gradient).
function nonlinear_tgrad!(dT, u, model, t)
    n, r = length(model.circuit.unknown_names), size(model.differential, 1)
    rate = model.work
    fill!(rate, 0.0)
    for l in model.laws
        rate .+= l.stamp .* CircuitDynamics._model_source_rate(l.law, t)
    end
    all(isfinite, rate) || throw(CircuitDynamics.CircuitSolveError("source rates overflowed at t=$t s"))
    mul!(view(dT, 1:(n - r)), model.algebraic, rate)
    fill!(view(dT, (n - r + 1):n), 0.0)
    mul!(view(dT, (n + 1):(n + r)), model.differential, rate)
    return nothing
end

function nonlinear_dae_residual!(residual, du, u, model, t)
    nonlinear_rhs!(residual, u, model, t)
    residual .= model.mass .* du .- residual
    return nothing
end

function nonlinear_dae_jac!(J, du, u, model, gamma, t)
    nonlinear_jac!(J, u, model, t)
    nonzeros(J) .*= -1
    n = length(model.circuit.unknown_names)
    for i in (n + 1):length(model.mass)
        k = CircuitDynamics._hb_pattern_position(J.colptr, J.rowval, i, i)
        nonzeros(J)[k] += gamma
    end
    return nothing
end

function sciml_nonlinear_problem(model; form=:mass_matrix, kwargs...)
    isempty(kwargs) || throw(ArgumentError(
        "sciml_problem accepts only form=:mass_matrix or :dae for nonlinear circuits"))
    if form in (:mass_matrix, :ode)
        f = SciMLBase.ODEFunction{true}(nonlinear_rhs!; mass_matrix=Diagonal(model.mass),
            jac=nonlinear_jac!, tgrad=nonlinear_tgrad!, jac_prototype=copy(model.jac_prototype))
        return SciMLBase.ODEProblem(f, copy(model.initial), model.tspan, model)
    elseif form == :dae
        f = SciMLBase.DAEFunction{true}(nonlinear_dae_residual!; jac=nonlinear_dae_jac!,
            jac_prototype=copy(model.jac_prototype))
        return SciMLBase.DAEProblem(f, copy(model.initial_rate), copy(model.initial), model.tspan, model;
            differential_vars=model.mass .== 1)
    end
    throw(ArgumentError("form must be :mass_matrix or :dae"))
end

function _nonlinear_result(model, U::AbstractMatrix, times)
    n = length(model.circuit.unknown_names)
    size(U, 1) == length(model.mass) || throw(DimensionMismatch("coordinate count does not match the model"))
    length(times) == size(U, 2) || throw(DimensionMismatch("time/sample count mismatch"))
    all(isfinite, U) || throw(ArgumentError("coordinates must be finite"))
    return CircuitDynamics.SciMLNonlinearResult(model, model.circuit, Float64.(times),
        Matrix(U[1:n, :]), Matrix(U[(n + 1):end, :]))
end

sciml_nonlinear_state(model, state::AbstractVector{<:Real}) =
    _nonlinear_result(model, reshape(Float64.(state), :, 1), [first(model.tspan)])

function sciml_nonlinear_state(model, solution::SciMLBase.AbstractODESolution)
    solution.prob.p === model || throw(ArgumentError("solution was not produced by this SciML circuit model"))
    SciMLBase.successful_retcode(solution) || throw(CircuitDynamics.CircuitSolveError(
        "cannot reconstruct unsuccessful SciML solution: $(solution.retcode)"))
    return _nonlinear_result(model, reduce(hcat, solution.u), solution.t)
end

sciml_nonlinear_state(model, state; kwargs...) =
    throw(ArgumentError("state must be a real coordinate vector or a SciML solution of this model"))

end
