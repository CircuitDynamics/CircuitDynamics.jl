using TOML
using Statistics

const PROTOCOL_VERSION = 1
# The two independent packages: they build the HB references and define the
# budget-matched pair. CircuitDynamics with its JosephsonCircuits HB backend is
# a third timed engine, judged against the same references (HB cases only).
const BACKENDS = (:circuitdynamics, :josephson)
const ENGINES = (BACKENDS..., :circuitdynamics_josephson)

engines_for(analysis) = analysis == "hb" ? ENGINES : BACKENDS

function positive_number(value, label)
    value isa Real && !(value isa Bool) && isfinite(value) && value > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return Float64(value)
end

function positive_integer(value, label)
    value isa Integer && !(value isa Bool) && value > 0 ||
        throw(ArgumentError("$label must be a positive integer"))
    return Int(value)
end

function safe_name(name)
    name isa AbstractString && occursin(r"^[A-Za-z0-9][A-Za-z0-9_-]*$", name) ||
        throw(ArgumentError("unsafe case name: $(repr(name))"))
    return String(name)
end

function write_toml(path, data)
    open(path, "w") do io
        TOML.print(io, data; sorted=true)
    end
    return path
end

function validate_solution(solution)
    axis, names, values, floors = solution.axis, solution.names, solution.values, solution.atol
    isempty(axis) && throw(ArgumentError("solution axis is empty"))
    all(isfinite, axis) && all(diff(axis) .> 0) ||
        throw(ArgumentError("solution axis must be finite and strictly increasing"))
    !isempty(names) && all(!isempty, names) && length(unique(names)) == length(names) ||
        throw(ArgumentError("probe names must be nonempty and unique"))
    size(values) == (length(names), length(axis)) ||
        throw(DimensionMismatch("solution probe/axis shape differs from its values"))
    all(isfinite, values) || throw(ArgumentError("solution contains nonfinite values"))
    length(floors) == length(names) && all(x -> isfinite(x) && x > 0, floors) ||
        throw(ArgumentError("each probe needs a finite positive absolute tolerance"))
    return solution
end

function solution_dict(solution)
    validate_solution(solution)
    return Dict(
        "axis" => solution.axis,
        "names" => solution.names,
        "real" => [real.(collect(row)) for row in eachrow(solution.values)],
        "imag" => [imag.(collect(row)) for row in eachrow(solution.values)],
        "atol" => solution.atol,
        "metadata" => solution.metadata,
    )
end

function read_solution(data)
    axis, names = Float64.(data["axis"]), String.(data["names"])
    rows = data["real"]
    imaginary = data["imag"]
    length(rows) == length(names) == length(imaginary) ||
        throw(DimensionMismatch("wire-format probe counts differ"))
    values = Matrix{ComplexF64}(undef, length(names), length(axis))
    for i in eachindex(names)
        length(rows[i]) == length(axis) == length(imaginary[i]) ||
            throw(DimensionMismatch("wire-format sample counts differ"))
        values[i, :] = complex.(Float64.(rows[i]), Float64.(imaginary[i]))
    end
    return validate_solution((
        axis=axis, names=names, values=values, atol=Float64.(data["atol"]),
        metadata=Dict{String,Any}(data["metadata"]),
    ))
end

function periodic_waveform(solution; samples=1024)
    validate_solution(solution)
    positive_integer(samples, "waveform sample count")
    all(x -> x >= 0 && isinteger(x), solution.axis) ||
        throw(ArgumentError("HB axes must be nonnegative integer harmonics"))
    samples > 2maximum(solution.axis) ||
        throw(ArgumentError("waveform grid cannot resolve the highest harmonic"))
    phases = (2π / samples) .* collect(0:samples-1)
    values = zeros(length(solution.names), samples)
    for (column, harmonic) in enumerate(solution.axis)
        factor = harmonic == 0 ? 1.0 : 2.0
        for j in eachindex(phases), i in eachindex(solution.names)
            values[i, j] += factor * real(solution.values[i, column] * cis(harmonic * phases[j]))
        end
    end
    return values
end

function normalized_error(actual, expected, floors, reltol)
    size(actual) == size(expected) || throw(DimensionMismatch("comparison shapes differ"))
    length(floors) == size(expected, 1) || throw(DimensionMismatch("tolerance shape differs"))
    return maximum(abs.(actual .- expected) ./ (reshape(floors, :, 1) .+ reltol .* abs.(expected)))
end

function solution_error(actual, reference, analysis; reltol=1e-4)
    validate_solution(actual)
    validate_solution(reference)
    positive_number(reltol, "output relative tolerance")
    actual.names == reference.names || throw(ArgumentError("comparison probes differ"))
    actual.atol == reference.atol || throw(ArgumentError("comparison absolute tolerances differ"))
    if analysis == "hb"
        all(x -> x >= 0 && isinteger(x), actual.axis) &&
            all(x -> x >= 0 && isinteger(x), reference.axis) ||
            throw(ArgumentError("HB axes must be nonnegative integer harmonics"))
        indices = [findfirst(==(h), reference.axis) for h in actual.axis]
        all(!isnothing, indices) || throw(ArgumentError("reference omits candidate harmonics"))
        coefficients = normalized_error(
            actual.values, reference.values[:, Int.(indices)], actual.atol, reltol)
        samples = max(1024, 4Int(maximum(reference.axis)) + 4)
        waveform = normalized_error(periodic_waveform(actual; samples),
            periodic_waveform(reference; samples), actual.atol, reltol)
        return max(coefficients, waveform)
    elseif analysis in ("ac", "dc")
        actual.axis == reference.axis || throw(ArgumentError("comparison grids differ"))
        return normalized_error(actual.values, reference.values, actual.atol, reltol)
    end
    throw(ArgumentError("unsupported analysis: $analysis"))
end

function reference_confidence(coarse, fine, peer_fine, analysis; reltol=1e-4)
    refinement = 4solution_error(coarse, fine, analysis; reltol)
    agreement = solution_error(peer_fine, fine, analysis; reltol)
    return Dict(
        "kind" => "empirical_two_backend_harmonic_convergence",
        "refinement_uncertainty" => refinement,
        "cross_backend_error" => agreement,
        "passed" => refinement <= 0.1 && agreement <= 0.1,
        "rigorous_bound" => false,
    )
end

function valid_worker_result(data; mode)
    positive_integer(get(data, "protocol_version", 0), "protocol version") == PROTOCOL_VERSION ||
        throw(ArgumentError("worker protocol version mismatch"))
    get(data, "status", "") == "ok" || return false
    get(data, "mode", "") == mode || throw(ArgumentError("worker mode mismatch"))
    observations = get(data, "analysis_invocations", 0)
    positive_integer(observations, "analysis invocation count")
    if mode in ("cold", "validate")
        observations == 1 || throw(ArgumentError("cold/validation workers must solve exactly once"))
        any(haskey(data, key) for key in ("warm_seconds", "warm_samples")) &&
            throw(ArgumentError("cold/validation result contains warm measurements"))
        if mode == "cold"
            for key in ("preparation_seconds", "solve_seconds", "end_to_end_seconds")
                positive_number(data[key], key)
            end
        end
    elseif mode == "warm"
        samples = data["warm_samples"]
        isempty(samples) && throw(ArgumentError("warm result has no observations"))
        observations == length(samples) + 2 ||
            throw(ArgumentError("warm result invocation count differs from first call, warmup and samples"))
        for sample in samples, key in ("preparation_seconds", "solve_seconds", "end_to_end_seconds")
            positive_number(sample[key], key)
        end
    else
        throw(ArgumentError("unknown worker mode"))
    end
    get(data["audit"], "passed", false) === true || return false
    isempty(get(data, "warnings", [])) || return false
    read_solution(data["solution"])
    return true
end

function fastest_accepted(candidates)
    eligible = filter(c -> get(c, "passed", false) === true, candidates)
    isempty(eligible) && return nothing
    return eligible[argmin([c["warm_seconds"] for c in eligible])]
end

function comparison_row(name, analysis, candidates, confidence; smoke=false)
    row = Dict{String,Any}(
        "case" => name, "analysis" => analysis,
        "status" => smoke ? "validation_only" : "unverified",
        "reference_kind" => confidence["kind"],
        "reference_confident" => confidence["passed"],
    )
    if smoke
        for backend in engines_for(analysis)
            eligible = filter(c -> c["backend"] == string(backend) && c["passed"], candidates)
            isempty(eligible) || (row["$(backend)_normalized_error"] =
                minimum(c["normalized_error"] for c in eligible))
        end
        return row
    end
    for backend in engines_for(analysis)
        chosen = fastest_accepted(filter(c -> c["backend"] == string(backend), candidates))
        isnothing(chosen) && continue
        prefix = string(backend)
        for key in ("warm_seconds", "warm_min_seconds", "warm_max_seconds", "warm_bytes",
                    "warm_gc_seconds", "preparation_seconds", "solve_seconds",
                    "normalized_error", "tolerance", "cold_wall_seconds",
                    "cold_first_call_seconds", "cold_package_load_seconds")
            haskey(chosen, key) && (row["$(prefix)_$key"] = chosen[key])
        end
    end
    if !smoke && confidence["passed"] &&
       haskey(row, "circuitdynamics_warm_seconds") && haskey(row, "josephson_warm_seconds")
        row["status"] = "budget_matched"
        row["speed_ratio_josephson_over_circuitdynamics"] =
            row["josephson_warm_seconds"] / row["circuitdynamics_warm_seconds"]
        # Warm-time ratios against the third engine, when it has an accepted candidate.
        if haskey(row, "circuitdynamics_josephson_warm_seconds")
            row["speed_ratio_josephson_over_circuitdynamics_josephson"] =
                row["josephson_warm_seconds"] / row["circuitdynamics_josephson_warm_seconds"]
            row["speed_ratio_circuitdynamics_josephson_over_circuitdynamics"] =
                row["circuitdynamics_josephson_warm_seconds"] / row["circuitdynamics_warm_seconds"]
        end
    elseif !smoke && confidence["passed"]
        row["status"] = "no_accepted_candidate"
    end
    return row
end
