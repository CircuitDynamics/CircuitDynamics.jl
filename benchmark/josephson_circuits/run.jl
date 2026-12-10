module JosephsonComparison

using Dates
using SHA
include("protocol.jl")
include("report.jl")
include("models.jl")
include("worker.jl")

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
# CircuitDynamics and SuperconductingDevices (this checkout).
const CD_ENV = joinpath(@__DIR__, "circuitdynamics_env")
const JC_ENV = joinpath(@__DIR__, "josephson_env")
# CircuitDynamics and SuperconductingDevices (this checkout) plus the upstream
# JosephsonCircuits revision required by `solve_hb(...; backend=:josephson)`.
const JC_BACKEND_ENV = joinpath(@__DIR__, "josephson_backend_env")
const ENGINE_PROJECTS = Dict("circuitdynamics" => CD_ENV, "josephson" => JC_ENV,
    "circuitdynamics_josephson" => JC_BACKEND_ENV)
# Everything that can change what `using CircuitDynamics` (and
# `using SuperconductingDevices`) loads or computes.
const SOLVER_PATHS = ["src", "ext", "models", "helpers", "lib/SuperconductingDevices", "Project.toml"]

Base.@kwdef struct Options
    mode::String = "list"
    cases::Vector{String} = String[]
    output::String = ""
    revision::String = ""
    julia::String = joinpath(Sys.BINDIR, Base.julia_exename())
    threads::Int = 1
    repetitions::Int = 5
    timeout::Float64 = 180.0
    output_reltol::Float64 = 1e-4
    tolerances::Vector{Float64} = [1e-8, 1e-10, 1e-12]
    allow_large::Bool = false
end

function parse_options(args)
    values = Dict{Symbol,Any}()
    options = Dict("--cases" => :cases, "--output" => :output,
        "--expected-revision" => :revision, "--julia" => :julia, "--threads" => :threads,
        "--repetitions" => :repetitions, "--timeout" => :timeout,
        "--output-reltol" => :output_reltol, "--tolerances" => :tolerances)
    i = 1
    while i <= length(args)
        option = args[i]
        if option in ("--list", "--smoke", "--benchmark")
            haskey(values, :mode) && throw(ArgumentError("choose exactly one execution mode"))
            values[:mode] = Dict("--list" => "list", "--smoke" => "smoke", "--benchmark" => "benchmark")[option]
        elseif option == "--allow-large"
            values[:allow_large] = true
        elseif haskey(options, option)
            i < length(args) || throw(ArgumentError("$option needs a value"))
            key = options[option]
            haskey(values, key) && throw(ArgumentError("duplicate option: $option"))
            i += 1
            raw = args[i]
            values[key] = if key == :cases
                safe_name.(split(raw, ','))
            elseif key == :tolerances
                positive_number.(parse.(Float64, split(raw, ',')), "solver tolerance")
            elseif key in (:threads, :repetitions)
                positive_integer(parse(Int, raw), string(key))
            elseif key in (:timeout, :output_reltol)
                positive_number(parse(Float64, raw), string(key))
            else
                String(raw)
            end
        else
            throw(ArgumentError("unknown option: $option"))
        end
        i += 1
    end
    config = Options(; values...)
    config.mode == "benchmark" && isempty(config.revision) &&
        throw(ArgumentError("--benchmark requires --expected-revision after the solver integration handoff"))
    return config
end

git_output(args...) = strip(read(`git -C $ROOT $args`, String))

function assert_source_revision(revision)
    occursin(r"^[0-9a-fA-F]{7,40}$", revision) ||
        throw(ArgumentError("expected revision must be a hexadecimal commit ID"))
    resolved = git_output("rev-parse", "--verify", "$revision^{commit}")
    for path in SOLVER_PATHS
        success(`git -C $ROOT cat-file -e $resolved:$path`) ||
            error("solver path $path is missing from revision $resolved; update SOLVER_PATHS")
    end
    success(`git -C $ROOT diff --quiet $resolved -- $SOLVER_PATHS`) ||
        error("solver/model sources differ from expected revision $resolved")
    isempty(git_output("ls-files", "--others", "--exclude-standard", "--", SOLVER_PATHS...)) ||
        error("untracked solver/model files prevent a reproducible comparison")
    return resolved
end

solver_tree_ids(revision) =
    Dict(path => git_output("rev-parse", "$revision:$path") for path in SOLVER_PATHS)

function harness_hashes()
    files = filter(path -> endswith(path, ".jl"), readdir(@__DIR__; join=true))
    push!(files, joinpath(CD_ENV, "Project.toml"), joinpath(JC_ENV, "Project.toml"),
        joinpath(JC_BACKEND_ENV, "Project.toml"))
    return Dict(relpath(path, ROOT) => bytes2hex(sha256(read(path))) for path in files)
end

function prepare_output(config)
    if isempty(config.output)
        base = joinpath(ROOT, "benchmark", "results", "josephson_circuits")
        mkpath(base)
        return mktempdir(base; prefix=config.mode * "-", cleanup=false)
    end

    output = abspath(config.output)
    ispath(output) && (!isdir(output) || !isempty(readdir(output))) &&
        throw(ArgumentError("output must be a new or empty directory; existing results are not overwritten"))
    mkpath(output)
    return output
end

function wait_with_timeout(process, timeout)
    try
        state = timedwait(() -> process_exited(process), timeout; pollint=0.1)
        if state == :timed_out
            kill(process, Base.SIGTERM)
            timedwait(() -> process_exited(process), 2.0; pollint=0.1) == :timed_out &&
                kill(process, Base.SIGKILL)
        end
        wait(process)
        return state
    finally
        if !process_exited(process)
            kill(process, Base.SIGKILL)
            wait(process)
        end
    end
end

function launch_worker(config, request, directory, tag)
    safe_name(tag)
    request_path = joinpath(directory, "$tag-request.toml")
    result_path = joinpath(directory, "$tag-result.toml")
    any(ispath, [request_path, result_path, joinpath(directory, "$tag-stdout.log"),
        joinpath(directory, "$tag-stderr.log")]) &&
        throw(ArgumentError("worker artifacts already exist for $tag"))
    request["output"] = result_path
    write_toml(request_path, request)
    project = ENGINE_PROJECTS[request["backend"]]
    command = `$(config.julia) --startup-file=no --threads=$(config.threads) --project=$project $(@__FILE__) --worker $request_path`
    command = addenv(command, "JULIA_NUM_THREADS" => string(config.threads),
        "OPENBLAS_NUM_THREADS" => string(config.threads), "OMP_NUM_THREADS" => string(config.threads),
        "JULIA_LOAD_PATH" => "@:@stdlib")
    stdout_path, stderr_path = joinpath(directory, "$tag-stdout.log"), joinpath(directory, "$tag-stderr.log")
    started = time_ns()
    result = Dict{String,Any}("status" => "spawn_failed", "request" => relpath(request_path, directory))
    try
        open(stdout_path, "w") do out
            open(stderr_path, "w") do err
                process = run(pipeline(ignorestatus(command), stdout=out, stderr=err); wait=false)
                state = wait_with_timeout(process, config.timeout)
                if state == :timed_out
                    result["status"] = "timeout"
                else
                    if isfile(result_path)
                        merge!(result, TOML.parsefile(result_path))
                        result["backend"] == request["backend"] && result["case"] == request["case"] ||
                            throw(ArgumentError("worker returned a different backend or case"))
                        valid = valid_worker_result(result; mode=request["mode"])
                        if !success(process) || !valid
                            result["status"] = get(result, "status", "") == "ok" ?
                                "invalid_worker_result" : result["status"]
                        end
                    else
                        result["status"] = "missing_worker_result"
                    end
                end
                result["exit_code"] = process.exitcode
            end
        end
    catch exception
        result["status"] = "worker_or_protocol_error"
        result["error"] = sprint(showerror, exception)
        @error "Worker launch or result validation failed" tag exception
    end
    result["process_wall_seconds"] = (time_ns() - started) / 1e9
    result["stdout"] = relpath(stdout_path, directory)
    result["stderr"] = relpath(stderr_path, directory)
    return result
end

function make_request(config, case, backend, mode, tolerance; harmonics=nothing)
    metadata = JosephsonBenchmarkModels.case_metadata(case)
    return Dict{String,Any}(
        "protocol_version" => PROTOCOL_VERSION, "backend" => string(backend),
        "case" => metadata["name"],
        "harmonics" => isnothing(harmonics) ? metadata["harmonics"] : harmonics,
        "tolerance" => tolerance, "threads" => config.threads, "mode" => mode,
        "repetitions" => mode == "warm" ? config.repetitions : 1,
    )
end

function references(config, case, directory)
    metadata = JosephsonBenchmarkModels.case_metadata(case)
    analysis, name, H = metadata["analysis"], metadata["name"], metadata["harmonics"]
    analytic = JosephsonBenchmarkModels.reference_solution(case)
    if !isnothing(analytic)
        solution = read_solution(solution_dict(analytic))
        write_toml(joinpath(directory, "analytic-reference.toml"), solution_dict(analytic))
        return solution, Dict("kind" => "independent_analytic", "passed" => true)
    end
    analysis == "hb" || error("no reference implementation for $name")
    records = Dict{String,Any}()
    for backend in BACKENDS, (label, harmonics, tolerance) in
        (("coarse", 2H + 1, 1e-12), ("fine", 2H + 3, 1e-13))
        records["$(backend)_$label"] = launch_worker(config,
            make_request(config, case, backend, "validate", tolerance; harmonics),
            directory, "$(backend)-reference-$label")
    end
    confidence = Dict{String,Any}("kind" => "empirical_two_backend_harmonic_convergence", "passed" => false)
    if all(record -> record["status"] == "ok", values(records))
        solutions = Dict(key => read_solution(value["solution"]) for (key, value) in records)
        checks = [reference_confidence(solutions["$(backend)_coarse"],
            solutions["$(backend)_fine"],
            solutions["$(backend == :circuitdynamics ? :josephson : :circuitdynamics)_fine"],
            analysis; reltol=config.output_reltol) for backend in BACKENDS]
        confidence["passed"] = all(check -> check["passed"], checks)
        confidence["checks"] = checks
        write_toml(joinpath(directory, "reference-confidence.toml"), confidence)
        return solutions["josephson_fine"], confidence
    end
    confidence["failures"] = Dict(key => value["status"] for (key, value) in records)
    write_toml(joinpath(directory, "reference-confidence.toml"), confidence)
    return nothing, confidence
end

function benchmark_case(config, case, directory)
    metadata = JosephsonBenchmarkModels.case_metadata(case)
    mkpath(directory)
    write_toml(joinpath(directory, "case.toml"), metadata)
    reference, confidence = references(config, case, directory)
    candidates = Dict{String,Any}[]
    tolerances = config.mode == "smoke" || metadata["analysis"] == "ac" ?
        [minimum(config.tolerances)] : config.tolerances
    engines = engines_for(metadata["analysis"])
    for backend in engines, (index, tolerance) in enumerate(tolerances)
        mode = config.mode == "smoke" ? "validate" : "warm"
        result = launch_worker(config, make_request(config, case, backend, mode, tolerance),
            directory, "$(backend)-candidate-$index")
        candidate = Dict{String,Any}(
            "case" => metadata["name"], "backend" => string(backend), "tolerance" => tolerance,
            "status" => result["status"], "passed" => false,
            "result" => joinpath(metadata["name"], "$(backend)-candidate-$index-result.toml"),
            "stderr" => joinpath(metadata["name"], result["stderr"]),
        )
        haskey(result, "error") && (candidate["error"] = result["error"])
        if result["status"] == "ok" && !isnothing(reference)
            candidate["normalized_error"] = solution_error(read_solution(result["solution"]),
                reference, metadata["analysis"]; reltol=config.output_reltol)
            candidate["passed"] = confidence["passed"] && candidate["normalized_error"] <= 1
            for key in ("warm_seconds", "warm_min_seconds", "warm_max_seconds", "warm_bytes",
                        "warm_gc_seconds", "preparation_seconds", "solve_seconds")
                haskey(result, key) && (candidate[key] = result[key])
            end
        end
        push!(candidates, candidate)
    end
    if config.mode != "smoke" && confidence["passed"]
        for backend in engines
            selected = fastest_accepted(filter(c -> c["backend"] == string(backend), candidates))
            isnothing(selected) && continue
            cold = launch_worker(config, make_request(config, case, backend, "cold", selected["tolerance"]),
                directory, "$(backend)-selected-cold")
            if cold["status"] == "ok" && solution_error(read_solution(cold["solution"]), reference,
                metadata["analysis"]; reltol=config.output_reltol) <= 1
                selected["cold_wall_seconds"] = cold["process_wall_seconds"]
                # In-process first analysis (compilation included) and package import time.
                selected["cold_first_call_seconds"] = cold["end_to_end_seconds"]
                selected["cold_package_load_seconds"] = cold["package_load_seconds"]
            else
                selected["status"] = "cold_accuracy_or_execution_failure"
                for candidate in candidates
                    if candidate["backend"] == string(backend)
                        candidate["passed"] = false
                        candidate["rejection_reason"] = "selected cold analysis failed validation"
                    end
                end
            end
        end
    end
    row = comparison_row(metadata["name"], metadata["analysis"], candidates, confidence;
        smoke=config.mode == "smoke")
    row["validation_passed"] = confidence["passed"] &&
        all(backend -> any(c -> c["backend"] == string(backend) && c["passed"], candidates), engines)
    config.mode == "smoke" &&
        (row["status"] = row["validation_passed"] ? "validation_passed" : "validation_failed")
    return row, candidates
end

function main(args=ARGS)
    if !isempty(args) && first(args) == "--worker"
        length(args) == 2 || throw(ArgumentError("--worker requires one request path"))
        return worker_main(args[2])
    end
    config = parse_options(args)
    cases = isempty(config.cases) ? JosephsonBenchmarkModels.case_registry(; smoke=config.mode == "smoke") :
        JosephsonBenchmarkModels.case_by_name.(config.cases)
    if config.mode == "list"
        for case in cases
            metadata = JosephsonBenchmarkModels.case_metadata(case)
            println(metadata["name"], '\t', metadata["analysis"], '\t', "cells=", metadata["cells"],
                '\t', "H=", metadata["harmonics"])
        end
        return 0
    end
    !config.allow_large && any(c -> JosephsonBenchmarkModels.case_metadata(c)["cells"] > 32, cases) &&
        throw(ArgumentError("cases above 32 cells require --allow-large or a smaller --cases selection"))
    source = assert_source_revision(isempty(config.revision) ? git_output("rev-parse", "HEAD") : config.revision)
    hashes = harness_hashes()
    output = prepare_output(config)
    manifest = Dict{String,Any}(
        "protocol_version" => PROTOCOL_VERSION, "mode" => config.mode,
        "source_revision" => source, "checkout_revision" => git_output("rev-parse", "HEAD"),
        "solver_paths" => SOLVER_PATHS, "solver_tree_ids" => solver_tree_ids(source),
        "harness_sha256" => hashes, "julia" => config.julia, "threads" => config.threads,
        "repetitions" => config.repetitions, "timeout_seconds" => config.timeout,
        "output_reltol" => config.output_reltol, "solver_tolerances" => config.tolerances,
        "josephson_version_pin" => "0.5.4", "generated_utc" => string(now(UTC)),
        "arguments" => String.(args),
        "host_kernel" => string(Sys.KERNEL), "host_architecture" => string(Sys.ARCH),
        "host_cpu_name" => Sys.CPU_NAME, "host_logical_cpus" => Sys.CPU_THREADS,
        "host_total_memory_bytes" => Sys.total_memory(),
        "cases" => [JosephsonBenchmarkModels.case_metadata(c) for c in cases],
        "timing_scope" => "fresh preparation + public analysis API + physical output extraction",
    )
    jc_manifest = joinpath(JC_ENV, "Manifest.toml")
    isfile(jc_manifest) || error("Josephson environment is missing; run benchmark/josephson_circuits/setup.jl")
    manifest["josephson_manifest_sha256"] = bytes2hex(sha256(read(jc_manifest)))
    if any(c -> JosephsonBenchmarkModels.case_metadata(c)["analysis"] == "hb", cases)
        backend_manifest = joinpath(JC_BACKEND_ENV, "Manifest.toml")
        isfile(backend_manifest) ||
            error("JosephsonCircuits backend environment is missing; run benchmark/josephson_circuits/setup.jl")
        manifest["josephson_backend_manifest_sha256"] = bytes2hex(sha256(read(backend_manifest)))
        manifest["josephson_backend_revision"] = JosephsonBenchmarkModels.JC_BACKEND_REVISION
    end
    cd_manifest = joinpath(CD_ENV, "Manifest.toml")
    isfile(cd_manifest) &&
        (manifest["circuitdynamics_manifest_sha256"] = bytes2hex(sha256(read(cd_manifest))))
    rows, candidates = Dict{String,Any}[], Dict{String,Any}[]
    for case in cases
        assert_source_revision(source)
        harness_hashes() == hashes || error("benchmark code changed during the run")
        name = safe_name(JosephsonBenchmarkModels.case_metadata(case)["name"])
        row, observations = benchmark_case(config, case, joinpath(output, name))
        push!(rows, row)
        append!(candidates, observations)
        println(name, ": ", row["status"], "; validation_passed=", row["validation_passed"])
    end
    assert_source_revision(source)
    harness_hashes() == hashes || error("benchmark code changed during the run")
    write_csv(joinpath(output, "candidates.csv"), candidates;
        columns=["case", "backend", "status", "passed", "tolerance", "normalized_error",
            "warm_seconds", "warm_min_seconds", "warm_max_seconds", "warm_bytes", "warm_gc_seconds",
            "preparation_seconds", "solve_seconds", "cold_wall_seconds",
            "cold_first_call_seconds", "cold_package_load_seconds", "result", "stderr", "error", "rejection_reason"])
    write_reports(output, rows, manifest)
    println("Report: ", joinpath(output, "report.html"))
    return all(row -> row["validation_passed"], rows) ? 0 : 1
end

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    exit(JosephsonComparison.main())
end
