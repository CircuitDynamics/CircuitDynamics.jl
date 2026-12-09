using LinearAlgebra
using Logging
using Pkg

struct WarningRecorder <: AbstractLogger
    warnings::Vector{String}
    delegate::AbstractLogger
end

Logging.min_enabled_level(logger::WarningRecorder) = min(Warn, Logging.min_enabled_level(logger.delegate))
Logging.shouldlog(::WarningRecorder, level, _module, group, id) = level >= Warn
Logging.catch_exceptions(::WarningRecorder) = false
function Logging.handle_message(logger::WarningRecorder, level, message, _module, group, id,
                                file, line; kwargs...)
    push!(logger.warnings, string(message))
    Logging.handle_message(logger.delegate, level, message, _module, group, id, file, line; kwargs...)
end

function measured_analysis(backend, case, tolerance)
    preparation = @timed JosephsonBenchmarkModels.prepare_backend(backend, case)
    solve = @timed JosephsonBenchmarkModels.solve_backend(backend, preparation.value; tolerance)
    validate_solution(solve.value)
    return solve.value, Dict(
        "preparation_seconds" => preparation.time,
        "solve_seconds" => solve.time,
        "end_to_end_seconds" => preparation.time + solve.time,
        "allocated_bytes" => preparation.bytes + solve.bytes,
        "gc_seconds" => preparation.gctime + solve.gctime,
    )
end

function observe_analyses(backend, case, tolerance, mode, repetitions)
    mode in ("validate", "cold", "warm") || throw(ArgumentError("unsupported observation mode"))
    positive_integer(repetitions, "repetitions")
    mode != "warm" && repetitions != 1 &&
        throw(ArgumentError("cold/validation observations must run once"))
    audits = Dict{String,Any}[]
    record = Dict{String,Any}()
    if mode == "validate"
        prepared = Base.invokelatest(JosephsonBenchmarkModels.prepare_backend, backend, case)
        solution = Base.invokelatest(JosephsonBenchmarkModels.solve_backend,
            backend, prepared; tolerance)
        validate_solution(solution)
        push!(audits, Base.invokelatest(JosephsonBenchmarkModels.audit_solution, case, solution))
        return solution, record, audits, 1
    end
    # Imports can create backend methods after the worker's current world age.
    solution, first = Base.invokelatest(measured_analysis, backend, case, tolerance)
    push!(audits, Base.invokelatest(JosephsonBenchmarkModels.audit_solution, case, solution))
    if mode == "cold"
        merge!(record, first)
        return solution, record, audits, 1
    end
    mode == "warm" || throw(ArgumentError("unsupported observation mode"))
    warmup, _ = Base.invokelatest(measured_analysis, backend, case, tolerance)
    push!(audits, Base.invokelatest(JosephsonBenchmarkModels.audit_solution, case, warmup))
    samples = Dict{String,Any}[]
    for _ in 1:repetitions
        solution, sample = Base.invokelatest(measured_analysis, backend, case, tolerance)
        push!(audits, Base.invokelatest(JosephsonBenchmarkModels.audit_solution, case, solution))
        push!(samples, sample)
    end
    record["warm_samples"] = samples
    record["warm_seconds"] = median([s["end_to_end_seconds"] for s in samples])
    record["warm_min_seconds"] = minimum(s["end_to_end_seconds"] for s in samples)
    record["warm_max_seconds"] = maximum(s["end_to_end_seconds"] for s in samples)
    record["warm_bytes"] = median([s["allocated_bytes"] for s in samples])
    record["warm_gc_seconds"] = median([s["gc_seconds"] for s in samples])
    for key in ("preparation_seconds", "solve_seconds")
        record[key] = median([s[key] for s in samples])
    end
    return solution, record, audits, repetitions + 2
end

function validate_request(request)
    allowed = Set(["protocol_version", "backend", "case", "harmonics", "tolerance",
                   "threads", "mode", "repetitions", "output"])
    isempty(setdiff(Set(keys(request)), allowed)) ||
        throw(ArgumentError("unknown worker request keys"))
    positive_integer(request["protocol_version"], "protocol version") == PROTOCOL_VERSION ||
        throw(ArgumentError("unsupported worker request version"))
    backend = Symbol(request["backend"])
    backend in ENGINES || throw(ArgumentError("unsupported backend"))
    safe_name(request["case"])
    positive_number(request["tolerance"], "solver tolerance")
    threads = positive_integer(request["threads"], "thread count")
    threads == Threads.nthreads() || throw(ArgumentError("worker Julia thread count differs from request"))
    repetitions = positive_integer(request["repetitions"], "repetitions")
    mode = request["mode"]
    mode in ("validate", "cold", "warm") || throw(ArgumentError("unsupported measurement mode"))
    mode != "warm" && repetitions != 1 &&
        throw(ArgumentError("cold/validation workers require one repetition"))
    harmonics = request["harmonics"]
    harmonics isa Integer && !(harmonics isa Bool) && harmonics >= 0 ||
        throw(ArgumentError("harmonics must be a nonnegative integer"))
    isabspath(request["output"]) || throw(ArgumentError("worker output must be an absolute path"))
    return backend
end

function requested_case(request)
    case = JosephsonBenchmarkModels.case_by_name(request["case"])
    metadata = JosephsonBenchmarkModels.case_metadata(case)
    if metadata["analysis"] == "hb"
        return JosephsonBenchmarkModels.with_harmonics(case, request["harmonics"])
    end
    request["harmonics"] == metadata["harmonics"] ||
        throw(ArgumentError("AC/DC requests cannot change the harmonic count"))
    return case
end

function worker_main(request_path)
    request = TOML.parsefile(request_path)
    backend = validate_request(request)
    output = request["output"]
    record = Dict{String,Any}(
        "protocol_version" => PROTOCOL_VERSION, "backend" => string(backend),
        "case" => request["case"], "mode" => request["mode"], "status" => "failed",
    )
    warnings = String[]
    logger = WarningRecorder(warnings, ConsoleLogger(stderr))
    try
        with_logger(logger) do
            case = requested_case(request)
            load_seconds = @elapsed JosephsonBenchmarkModels.load_backend!(backend)
            packages = Dict(string(info.name) => string(info.version)
                for info in values(Pkg.dependencies()) if !isnothing(info.version))
            if backend == :josephson
                packages["JosephsonCircuits"] == "0.5.4" ||
                    error("this adapter requires the pinned JosephsonCircuits 0.5.4 release")
            else
                package = Base.loaded_modules[Base.PkgId(
                    Base.UUID("f4d8e93b-706e-4e50-a216-845ac83d7f13"), "CircuitDynamics")]
                abspath(pathof(package)) == joinpath(ROOT, "src", "CircuitDynamics.jl") ||
                    error("CircuitDynamics was loaded from a different checkout")
            end
            if backend == :circuitdynamics_josephson
                jc = only(info for info in values(Pkg.dependencies()) if info.name == "JosephsonCircuits")
                jc.git_revision == JosephsonBenchmarkModels.JC_BACKEND_REVISION ||
                    error("the JosephsonCircuits backend requires upstream revision " *
                        JosephsonBenchmarkModels.JC_BACKEND_REVISION)
                packages["JosephsonCircuits_git_revision"] = jc.git_revision
            end
            BLAS.set_num_threads(request["threads"])
            # Both backends depend on FFTW; set its independent thread pool explicitly.
            fftw = Base.loaded_modules[Base.PkgId(Base.UUID("7a1cc6ca-52ef-59f5-83cd-3a7055c09341"), "FFTW")]
            Base.invokelatest(fftw.set_num_threads, request["threads"])
            tolerance = Float64(request["tolerance"])
            mode = request["mode"]
            solution, measurements, audits, observations = Base.invokelatest(
                observe_analyses, backend, case, tolerance, mode, request["repetitions"])
            merge!(record, measurements)
            mode != "validate" && (record["package_load_seconds"] = load_seconds)
            record["solution"] = solution_dict(solution)
            record["audit"] = Dict("passed" => all(a -> get(a, "passed", false) === true, audits),
                "observations" => audits)
            record["analysis_invocations"] = observations
            record["warnings"] = warnings
            record["status"] = isempty(warnings) && get(record["audit"], "passed", false) === true ?
                "ok" : "warning_or_failed_physical_audit"
            record["case_metadata"] = JosephsonBenchmarkModels.case_metadata(case)
            record["julia_version"] = string(VERSION)
            record["julia_threads"] = Threads.nthreads()
            record["blas_threads"] = BLAS.get_num_threads()
            record["blas_configuration"] = sprint(show, BLAS.get_config())
            record["active_project"] = Base.active_project()
            record["packages"] = packages
        end
    catch exception
        record["status"] = "failed"
        record["error"] = sprint(showerror, exception)
        record["warnings"] = warnings
        showerror(stderr, exception, catch_backtrace())
        println(stderr)
    end
    write_toml(output, record)
    return record["status"] == "ok" ? 0 : 1
end
