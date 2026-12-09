# Stage breakdown of a warm CircuitDynamics HB solve with `backend=:josephson`
# on the benchmark fixtures: lowering, the JosephsonCircuits solve, reconstruction
# and the CircuitDynamics acceptance checks. Run in the backend environment:
#
#   julia --project=benchmark/josephson_circuits/josephson_backend_env \
#       benchmark/josephson_circuits/profile_josephson_backend_hb.jl jj_ladder_n16_h15
#
# The stage timer calls the same extension internals, in the same order, as
# `solve_hb(problem; backend=:josephson)`; internal names may change between
# revisions. For comparison it also times the upstream solve with
# `JosephsonCircuits.Newton()` instead of the backend's default `NewtonKrylov`, and
# on JosephsonCircuits' minimal time grid (2H + 1 samples) instead of the grid
# derived from `problem.samples`; the latter is diagnostic only, since the backend
# always evaluates on at least the problem's grid.
# Run with one thread and inside the benchmark lock when the times are quoted.
using LinearAlgebra, Printf, Statistics
include("models.jl")
using .JosephsonBenchmarkModels
const Models = JosephsonBenchmarkModels
const CD = load_backend!(:circuitdynamics_josephson)
const JC = Models.JosephsonCircuits
const Ext = Base.get_extension(CD, :CircuitDynamicsJosephsonCircuitsExt)

const TOLERANCE = 1e-8  # harness level; the adapter passes 1e-2 times this to solve_hb

function stages(case; method=nothing, minimal_grid=false)
    control = TOLERANCE * 1e-2
    t = Float64[]
    mark(start) = push!(t, (time_ns() - start) / 1e6)
    s = time_ns()
    prepared = prepare_backend(:circuitdynamics_josephson, case)
    p = prepared.problem
    mark(s); s = time_ns()
    approximation = Ext._approximation_options(p, (approximate=false,))
    lowered = Ext._translation(p, approximation)
    c, h = p.circuit, p.harmonics
    scales = repeat(c.row_scales, 2h + 1)
    options = CD._hb_newton_options(control, control, 80, 40,
        norm(CD.hb_coordinates(p.source) ./ scales, Inf))
    initial = zeros(ComplexF64, length(c.unknown_names), h + 1)
    X = CD._hb_initial(c, h + 1, initial, nothing, p.sources, CD.NonlinearHBResult;
        terms=p.terms, pad=true)
    x0 = Ext._initial_flux(p, lowered, X; check_initial=true)
    mark(s); s = time_ns()
    upstream = something(method, JC.NewtonKrylov(; linesearch=JC.Backtracking(; maxbacktracks=40)))
    out = JC.hbnlsolve((2π * p.f0 * lowered.lambda,), (h,), lowered.sources, lowered.compiled;
        iterations=options.maxiter, atol=min(1e-12, options.tolerance * 1e-3), rtol=0.0,
        dc=true, odd=true, even=true, Nevaluationharmonics=(minimal_grid ? h : p.samples ÷ 2,),
        keyedarrays=false, warnnotconverged=false, assemblejacobian=false,
        method=upstream, x0)
    out.solverinfo.converged || error("upstream solve did not converge")
    mark(s); s = time_ns()
    state = Ext._state(p, lowered, out)
    mark(s); s = time_ns()
    e = CD._hb_engine(p; threads=false)
    residual = zeros(length(scales))
    CD._hb_residual!(residual, e, CD.hb_coordinates(state); jacobian=true)
    norm(residual ./ scales, Inf) <= options.tolerance || error("residual check failed")
    samples = reshape(CD.hb_coordinates(state), length(c.unknown_names), 2h + 1) * p.synthesis'
    for b in c.blocks
        CD._branch_hb_solution_check(b.instance.implementation, b, state, samples)
    end
    mark(s); s = time_ns()
    kind = length(residual) <= 2000 ? :direct : :krylov
    linear = CD._HBLinearSolver(kind; memory=50, itmax=500, fallback_limit=8000)
    assembled = CD._hb_check_converged!(e, (; solver=kind, linear,
        iterations=sum(st.iterations for st in out.solverinfo.stages; init=0),
        residual_norm=norm(residual ./ scales, Inf)))
    CD._hb_store_jacobian(e, :lazy, 2000; assembled)
    mark(s)
    return t, (; coordinates=length(residual), kind,
        jc_unknowns=length(out.nodeflux), iterations=sum(st.iterations for st in out.solverinfo.stages; init=0))
end

const LABELS = ["prepare (compile_models, NonlinearHBProblem)", "lowering (translation, JC compile, initial flux)",
    "JosephsonCircuits hbnlsolve", "state reconstruction", "CD residual + solution checks",
    "CD singularity check + lazy Jacobian"]

function report(name)
    case = case_by_name(name)
    solve() = solve_backend(:circuitdynamics_josephson,
        prepare_backend(:circuitdynamics_josephson, case); tolerance=TOLERANCE)
    for _ in 1:3
        solve(); stages(case); stages(case; method=JC.Newton()); stages(case; minimal_grid=true)
    end
    samples = [first(stages(case)) for _ in 1:15]
    _, info = stages(case)
    total = median([1e3 * @elapsed(solve()) for _ in 1:15])
    medians = [median(getindex.(samples, i)) for i in eachindex(LABELS)]
    newton = median([first(stages(case; method=JC.Newton()))[3] for _ in 1:15])
    minimal = median([first(stages(case; minimal_grid=true))[3] for _ in 1:15])
    @printf("\n%s: CD %d real coordinates (%s check), JC %d complex node-flux unknowns, %d upstream iterations\n",
        name, info.coordinates, info.kind, info.jc_unknowns, info.iterations)
    @printf("  adapter call (public solve_hb + extraction), median of 15: %.2f ms\n", total)
    for (label, value) in zip(LABELS, medians)
        @printf("  %-50s %8.2f ms %6.1f%%\n", label, value, 100value / sum(medians))
    end
    @printf("  %-50s %8.2f ms\n", "hbnlsolve with JosephsonCircuits.Newton() instead", newton)
    @printf("  %-50s %8.2f ms\n", "hbnlsolve on the minimal 2H + 1 grid (diagnostic)", minimal)
end

foreach(report, isempty(ARGS) ? ["jj_ladder_n16_h15", "jj_ladder_n64_h15"] : ARGS)
