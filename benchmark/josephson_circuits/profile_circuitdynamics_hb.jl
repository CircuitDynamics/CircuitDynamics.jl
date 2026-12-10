# Diagnostic breakdown of a warm CircuitDynamics HB solve on the benchmark fixtures:
# stage times, CPU-profile shares and allocation shares by solver phase.
#
#   julia --project=benchmark/josephson_circuits/circuitdynamics_env \
#       benchmark/josephson_circuits/profile_circuitdynamics_hb.jl \
#       jj_ladder_n16_h15 jj_ladder_n64_h15
#
# The stage timer calls the same internal functions, in the same order, as
# `solve_hb(::NonlinearHBProblem)`; internal names may change between revisions.
# Run with one thread and inside the benchmark lock when the times are quoted.
using LinearAlgebra, Printf, Profile, SparseArrays, Statistics
include("models.jl")
using .JosephsonBenchmarkModels
const Models = JosephsonBenchmarkModels
const CD = load_backend!(:circuitdynamics)

# Innermost listed phase found in a stack trace wins; order matters.
const PHASES = [
    "_hb_check_converged!" => "converged-Jacobian singularity check",
    "_hb_store_jacobian" => "result Jacobian (lazy by default)",
    "_hb_direct_solve!" => "Newton: sparse direct solves (assembly + KLU)",
    "_hb_linear_solve!" => "Newton: GMRES + preconditioner",
    "_hb_residual!" => "Newton: residual and device Jacobians (FFT, devices)",
    "_hb_drive!" => "Newton: other",
    "_hb_engine" => "HB engine setup",
    "solve_hb" => "solve_hb: other",
    "compile_models" => "compile_models",
    "NonlinearHBProblem" => "NonlinearHBProblem",
    "model_state" => "output extraction",
    "node_voltage" => "output extraction",
]

phase_of(names) = something(
    findfirst(p -> any(n -> n == p || startswith(n, p * "#") || occursin(p * "#", n), names),
        first.(PHASES)), 0)
label(i) = i == 0 ? "adapter and other" : last(PHASES[i])

function problem(case)
    circuit = Models._cd_junction_circuit(case)
    spectrum = zeros(ComplexF64, case.harmonics + 1)
    spectrum[1] = case.parameters["dc_current_a"]
    spectrum[2] = case.parameters["peak_current_a"] / 2
    return CD.NonlinearHBProblem(circuit, only(case.frequencies_hz), case.harmonics;
        source_spectra=Dict("iinput" => spectrum), oversample=2)
end

function stage_times(p; tolerance=1e-10)
    c, h = p.circuit, p.harmonics
    n = length(c.unknown_names)
    t0 = time_ns()
    X = CD._hb_initial(c, h + 1, zeros(ComplexF64, n, h + 1), nothing, p.sources,
        CD.NonlinearHBResult; terms=p.terms, pad=true)
    scales = repeat(c.row_scales, 2h + 1)
    options = CD._hb_newton_options(tolerance, tolerance, 80, 40,
        norm(CD.hb_coordinates(p.source) ./ scales, Inf))
    engine = CD._hb_engine(p; threads=false)
    t1 = time_ns()
    run = CD._hb_drive!(engine, CD.hb_coordinates(X); solver=:auto, continuation=:none,
        options..., direct_limit=2000, gmres_memory=50, gmres_itmax=500, continuation_steps=200)
    t2 = time_ns()
    assembled = CD._hb_check_converged!(engine, run)
    t3 = time_ns()
    CD._hb_store_jacobian(engine, :lazy, 2000; assembled)
    t4 = time_ns()
    # Not part of a default solve: what eager `store_jacobian=:sparse` would add.
    J = CD._hb_store_jacobian(engine, :sparse, 2000; assembled)
    t5 = time_ns()
    return (setup=t1 - t0, newton=t2 - t1, check=t3 - t2, store=t4 - t3, sparse=t5 - t4,
        solver=run.solver, iterations=run.iterations, size=size(J, 1), nnz=nnz(J))
end

function cpu_shares(solve, repetitions)
    Profile.clear()
    Profile.init(n=10^7, delay=0.0005)
    @profile for _ in 1:repetitions
        solve()
    end
    data = Profile.fetch(include_meta=false)
    lookup = Dict{UInt64,Vector{String}}()
    counts = zeros(Int, length(PHASES) + 1)
    names = String[]
    for ip in data
        if ip == 0
            # Skip samples of idle threads (GC workers, the profiler loop).
            any(n -> n in ("prepare_backend", "solve_backend"), names) &&
                (counts[phase_of(names) + 1] += 1)
            empty!(names)
            continue
        end
        append!(names, get!(() -> [string(f.func) for f in Profile.lookup(ip)], lookup, ip))
    end
    return counts
end

function allocation_shares(solve)
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate=1.0 solve()
    bytes = zeros(Int, length(PHASES) + 1)
    for a in Profile.Allocs.fetch().allocs
        bytes[phase_of([string(f.func) for f in a.stacktrace]) + 1] += a.size
    end
    return bytes
end

function report(name)
    case = case_by_name(name)
    solve() = solve_backend(:circuitdynamics, prepare_backend(:circuitdynamics, case); tolerance=1e-8)
    p = problem(case)
    for _ in 1:3
        solve(); stage_times(p)
    end
    stages = [stage_times(p) for _ in 1:15]
    s = first(stages)
    @printf("\n%s: %d unknowns x %d real harmonic coordinates = %d, Jacobian nnz %d, %s solver, %d Newton iterations\n",
        name, length(p.circuit.unknown_names), 2p.harmonics + 1, s.size, s.nnz, s.solver, s.iterations)
    @printf("  stage medians (ms): setup %.2f, Newton %.2f, singularity check %.2f, lazy result Jacobian %.2f; eager sparse Jacobian (not in default solve) %.2f\n",
        (1e-6median(getfield.(stages, k)) for k in (:setup, :newton, :check, :store, :sparse))...)
    total = @allocated solve()
    cpu = cpu_shares(solve, case.cells >= 64 ? 60 : 200)
    memory = allocation_shares(solve)
    @printf("  adapter call allocates %.2f MB\n  %-55s %7s %7s\n", total / 1e6, "phase", "CPU", "alloc")
    merged = Dict{String,Tuple{Int,Int}}()
    for i in 0:length(PHASES)
        a, b = get(merged, label(i), (0, 0))
        merged[label(i)] = (a + cpu[i + 1], b + memory[i + 1])
    end
    for (key, (c, m)) in sort(collect(merged); by=x -> -x[2][1])
        (c > 0 || m > 0) && @printf("  %-55s %6.1f%% %6.1f%%\n", key, 100c / sum(cpu), 100m / sum(memory))
    end
end

foreach(report, isempty(ARGS) ? ["jj_ladder_n16_h15", "jj_ladder_n64_h15"] : ARGS)
