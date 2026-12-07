if !isdefined(@__MODULE__, :LTspiceBenchmarkCases)
    include(joinpath(@__DIR__, "cases.jl"))
end

module LTspiceBenchmarkRunner

using CircuitDynamics
using TOML
using LinearAlgebra
using ..LTspiceBenchmarkCases

export write_catalog, export_catalog, solve_request, solve_requests, run_analysis, public_transient_keywords,
       write_waveform, sample_median

sample_median(samples) = begin
    isempty(samples) && throw(ArgumentError("median needs samples"))
    sorted = sort(collect(samples))
    n = length(sorted)
    isodd(n) ? sorted[(n+1)÷2] : (sorted[n÷2]+sorted[n÷2+1])/2
end

"""
Reflect the selected public method's displayed keyword signature. A `kwargs...`
forwarder does not establish support for adaptive keywords. Never probe by
calling a solve and swallowing its errors.
"""
function public_transient_keywords(type)
    method = which(solve_transient, Tuple{type,Vector{Float64}})
    signature = first(split(sprint(show, method), '\n'))
    portion = match(r";\s*([^)]*)\)", signature)
    portion === nothing && return Set{Symbol}()
    return Set(Symbol(strip(first(split(word,'=')))) for word in split(portion[1],',')
        if !occursin("...",word))
end

adaptive_transient_contract(keywords) = :adaptive in keywords && :reltol in keywords &&
    (:abstol in keywords || :atol in keywords)

function capabilities(case::BenchmarkCase; keyword_detector=public_transient_keywords)
    metadata = case_metadata(case)
    pulse = any(get(source,"kind","")=="pulse" for source in values(metadata["sources"]))
    nonlinear = metadata["nonlinear"]
    supported = Dict(string(analysis)=>"supported" for analysis in case.analyses)
    if nonlinear && pulse && :td in case.analyses
        keywords = keyword_detector(CompiledNonlinearCircuit)
        if !(:adaptive in keywords && :reltol in keywords)
            supported["td"] = "unsupported"
            supported["td_reason"] = "The public nonlinear TD contract supports constants/SinusoidalSource only; PULSE and equivalent opaque callbacks are unsupported."
        end
    end
    return supported
end

"""
Write physical cases and independent reference CSVs without invoking builders
or a package circuit solver. Both `analytic_waveforms` and the discretized
`independent_waveforms` paths are relative to `output`; the latter retain a
genuinely distinct coarse/finer pair, with the finer values preferred.
`initial_conditions` names physical LTspice C/L cards; `initial.storage` names
Julia storage coordinates and may differ for constitutive models.
"""
function write_catalog(output; cases=benchmark_cases(), keyword_detector=public_transient_keywords)
    mkpath(output)
    catalog = Dict{String,Any}[]
    for name in sort!(collect(keys(cases)))
        case = cases[name]
        metadata = merge(case_metadata(case),
            Dict("capabilities"=>capabilities(case; keyword_detector)))
        metadata["single_cold_supported"] = true
        circuit_type = metadata["nonlinear"] ? CompiledNonlinearCircuit : LinearCircuit
        adaptive_supported = adaptive_transient_contract(keyword_detector(circuit_type))
        metadata["controls"] = Dict{String,Any}(metadata["controls"])
        metadata["controls"]["adaptive_supported"] = adaptive_supported
        if :td in case.analyses && adaptive_supported
            metadata["candidate_strategy"]["td"] = "lte"
        end
        analytic = Dict{String,String}()
        if case.reference!==nothing
            for analysis in case.analyses
                grid = analysis==:dc ? [0.0] : Float64.(metadata[analysis==:ac ? "frequency_hz" : "time_s"])
                values = case.reference(analysis,grid)
                values===nothing && continue
                all(isfinite,values) || error("analytic reference returned nonfinite values")
                filename = name*"_"*string(analysis)*"_reference.csv"
                basename(filename)==filename ||
                    throw(ArgumentError("case name must be filename-safe to export analytic references"))
                write_waveform(joinpath(output,filename),grid,case.probes,values;analysis)
                analytic[string(analysis)] = filename
            end
        end
        metadata["analytic_waveforms"] = analytic
        independent = Dict{String,Any}()
        if case.independent_reference!==nothing
            for analysis in case.analyses
                grid = analysis==:dc ? [0.0] : Float64.(metadata[analysis==:ac ? "frequency_hz" : "time_s"])
                pair = case.independent_reference(analysis,grid,metadata["tolerances"])
                pair===nothing && continue
                coarse_file = name*"_"*string(analysis)*"_independent.csv"
                fine_file = name*"_"*string(analysis)*"_independent_finer.csv"
                all(filename->basename(filename)==filename,(coarse_file,fine_file)) ||
                    throw(ArgumentError("case name must be filename-safe to export independent references"))
                all(isfinite,pair.coarse) && all(isfinite,pair.fine) ||
                    error("independent reference returned nonfinite values")
                write_waveform(joinpath(output,coarse_file),grid,case.probes,pair.coarse;analysis)
                write_waveform(joinpath(output,fine_file),grid,case.probes,pair.fine;analysis)
                independent[string(analysis)] = Dict(
                    "waveform"=>coarse_file,"finer_waveform"=>fine_file,
                    "method"=>pair.method,"coarse_maxstep"=>pair.coarse_maxstep,
                    "fine_maxstep"=>pair.fine_maxstep,"settings"=>pair.settings)
            end
        end
        metadata["independent_waveforms"] = independent
        push!(catalog,metadata)
    end
    open(joinpath(output,"catalog.toml"),"w") do io
        TOML.print(io,Dict("protocol_version"=>1, "cases"=>catalog))
    end
    return catalog
end

export_catalog(output; kwargs...) = write_catalog(output; kwargs...)

function checked_positive(value, key)
    value isa Real && !(value isa Bool) && isfinite(value) && value > 0 ||
        throw(ArgumentError("$key must be a finite positive number"))
    return Float64(value)
end

function request_controls(request, case, analysis, circuit)
    defaults = case_metadata(case)["controls"]
    reference = request["profile"]=="reference"
    prefix = reference ? "reference_" : ""
    controls = Dict{String,Any}(key=>checked_positive(
        get(request,key,defaults[prefix*key]),key) for key in ("maxstep","reltol","atol"))
    keywords = public_transient_keywords(typeof(circuit))
    adaptive = analysis==:td && adaptive_transient_contract(keywords)
    nonlinear = circuit isa CompiledNonlinearCircuit
    controls["adaptive"] = adaptive
    controls["integration"] = analysis!=:td ? "not_applicable" :
        adaptive ? "adaptive" : "fixed_step"
    controls["tolerance_semantics"] = analysis==:td ?
        adaptive ? "adaptive local error tolerances" :
        nonlinear ? "Newton residual only; maxstep controls temporal error; failed Newton steps may halve" :
        "direct linear solve; reltol/atol unused; maxstep controls temporal error" :
        nonlinear ? "Newton DC residual (including AC operating point)" :
        "direct linear solve; reltol/atol unused"
    controls["maxstep_semantics"] = analysis==:td ? "upper bound, never output step count" : "unused"
    controls["observation_grid"] = analysis==:td && !adaptive ?
        "common grid subdivided to spacing <= maxstep, then resampled; avoids baseline roundoff sliver steps" :
        "common requested grid"
    solver_keywords = Dict{String,Any}()
    analysis==:td && (solver_keywords["maxstep"] = controls["maxstep"])
    if adaptive
        solver_keywords["adaptive"] = true
        solver_keywords["reltol"] = controls["reltol"]
        solver_keywords[:abstol in keywords ? "abstol" : "atol"] = controls["atol"]
        :vntol in keywords && (solver_keywords["vntol"] = controls["atol"])
    elseif nonlinear
        solver_keywords["rtol"],solver_keywords["atol"] = controls["reltol"],controls["atol"]
    end
    controls["solver_keywords"] = solver_keywords
    return controls
end

function observation_grid(grid, maxstep)
    output = Float64[first(grid)]
    for k in 2:length(grid)
        subdivisions = max(1,ceil(Int,(grid[k]-grid[k-1])/maxstep))
        length(output)+subdivisions<=1_000_000 ||
            throw(ArgumentError("fixed observation grid exceeds one million points; increase maxstep"))
        append!(output,range(grid[k-1],grid[k];length=subdivisions+1)[2:end])
    end
    return output
end

function run_analysis(built, analysis, grid, controls)
    circuit = built.circuit
    nonlinear = circuit isa CompiledNonlinearCircuit
    dc = () -> nonlinear ?
        solve_dc(circuit; rtol=controls["reltol"],atol=controls["atol"]) :
        solve_dc(circuit)
    if analysis==:dc
        return dc()
    elseif analysis==:ac
        return nonlinear ? solve_ac(circuit,Frequency(grid); operating_point=dc()) :
            solve_ac(circuit,Frequency(grid))
    elseif analysis==:td
        kwargs = Dict{Symbol,Any}(:waveforms=>built.waveforms, :initial=>built.initial,
            :maxstep=>controls["maxstep"])
        if controls["adaptive"]
            keywords = public_transient_keywords(typeof(circuit))
            kwargs[:adaptive] = true
            kwargs[:reltol] = controls["reltol"]
            kwargs[:abstol in keywords ? :abstol : :atol] = controls["atol"]
            :vntol in keywords && (kwargs[:vntol] = controls["atol"])
        elseif nonlinear
            kwargs[:rtol], kwargs[:atol] = controls["reltol"],controls["atol"]
        end
        observations = controls["adaptive"] ? grid : observation_grid(grid,controls["maxstep"])
        return solve_transient(circuit,observations; kwargs...)
    end
    throw(ArgumentError("unsupported analysis $analysis"))
end

function interpolate_rows(oldgrid, values, grid)
    length(oldgrid)==size(values,2) || throw(DimensionMismatch("waveform grid differs from samples"))
    all(>(0),diff(oldgrid)) || throw(ArgumentError("solver grid must be increasing"))
    first(oldgrid)<=first(grid) && last(oldgrid)>=last(grid) ||
        throw(ArgumentError("solver trajectory does not cover the common grid"))
    result = Matrix{eltype(values)}(undef,size(values,1),length(grid))
    for (k,x) in enumerate(grid)
        j = clamp(searchsortedlast(oldgrid,x),1,length(oldgrid)-1)
        fraction = (x-oldgrid[j])/(oldgrid[j+1]-oldgrid[j])
        result[:,k] .= (1-fraction).*values[:,j] .+ fraction.*values[:,j+1]
    end
    return result
end

function probe_values(result, probes, analysis, grid)
    values = reduce(vcat,[reshape(collect(node_voltage(result,probe)),1,:) for probe in probes])
    if analysis==:td && collect(result.time)!=grid
        values = interpolate_rows(collect(result.time),values,grid)
    end
    size(values)==(length(probes),length(grid)) ||
        throw(DimensionMismatch("returned waveform must cover every requested grid point"))
    all(isfinite,values) || error("solver returned nonfinite probe samples")
    hasproperty(result,:converged) && !result.converged && error("solver did not converge")
    return values
end

function write_waveform(path, grid, probes, values; analysis=:td)
    size(values)==(length(probes),length(grid)) || throw(DimensionMismatch("probe/grid dimensions differ"))
    open(path,"w") do io
        grid_name = analysis==:ac ? "frequency_hz" : analysis==:dc ? "grid" : "time_s"
        columns = analysis==:ac ? vcat([[probe*"_real",probe*"_imag"] for probe in probes]...) : probes
        println(io,join(vcat([grid_name],columns),','))
        for k in eachindex(grid)
            row = analysis==:ac ? vcat([[real(value),imag(value)] for value in values[:,k]]...) :
                real.(values[:,k])
            println(io,join(vcat([grid[k]],row),','))
        end
    end
    return path
end

function method_name(result, analysis, controls)
    actual = hasproperty(result,:method) ? string(result.method) :
        analysis==:dc ? "dc" : analysis==:ac ? "peak_phasor_ac" : "implicit_transient"
    return analysis==:td ? controls["integration"]*"_"*actual : actual
end

function write_result(output, metadata)
    mkpath(output)
    open(joinpath(output,"result.toml"),"w") do io
        TOML.print(io,metadata)
    end
    return metadata
end

"""
Solve an external driver's request entirely inside this process. The first
observed solve excludes package loading/registry/build (reported separately);
the driver measures cold fresh-process wall time. Every warmed observation is
validated outside timing and exported on the identical full common trajectory.
No subprocesses, matrix representation assumptions or step-count comparisons.

Large cases require explicit `allow_large=true`; otherwise a `cost_guard`
result is written before the builder runs. This avoids accidental 10k dense
baseline compilation, without silently replacing it with a smaller workload.
"""
function solve_request(request::AbstractDict; cases=benchmark_cases(), measurement_scope=Dict())
    required = ("case","analysis","output","repetitions")
    all(key->haskey(request,key),required) || throw(ArgumentError("request requires $(join(required,", "))"))
    repetitions = request["repetitions"]
    repetitions isa Integer && !(repetitions isa Bool) && repetitions>0 ||
        throw(ArgumentError("repetitions must be a positive integer"))
    profile = get(request,"profile","candidate")
    profile in ("reference","candidate") || throw(ArgumentError("profile must be reference/candidate"))
    measurement_mode = get(request,"measurement_mode","warm")
    measurement_mode in ("warm","cold") ||
        throw(ArgumentError("measurement_mode must be warm/cold"))
    if measurement_mode=="cold"
        repetitions==1 || throw(ArgumentError("cold mode requires exactly one observation"))
        !get(measurement_scope,"shared_process",false) ||
            throw(ArgumentError("cold mode cannot run in a shared-process batch"))
    end
    request = merge(request,Dict("profile"=>profile))
    name, analysis, output = String(request["case"]), Symbol(request["analysis"]), String(request["output"])
    haskey(cases,name) || throw(ArgumentError("unknown benchmark case $name"))
    case = cases[name]
    analysis in case.analyses || throw(ArgumentError("case $name does not declare $analysis"))
    metadata = case_metadata(case)
    base = Dict{String,Any}("case"=>name,"analysis"=>string(analysis),"profile"=>profile,
        "repetitions"=>repetitions, "julia_version"=>string(VERSION),
        "grid_kind"=>analysis==:ac ? "frequency_hz" : analysis==:dc ? "dc" : "time_s",
        "first_observed_scope"=>"Process-internal first solve; package loading/build excluded",
        "warm_scope"=>"Median of validated solves after one untimed warmup",
        "cold_scope"=>"External driver fresh-process wall time; never a nested Julia process",
        "source_convention"=>metadata["source_convention"], "initial"=>metadata["initial"],
        "estimated_unknowns"=>metadata["estimated_unknowns"])
    base["measurement_mode"] = measurement_mode
    merge!(base,measurement_scope)
    for key in ("maxstep","reltol","atol")
        haskey(request,key) && checked_positive(request[key],key)
    end
    available = capabilities(case)
    if get(available,string(analysis),"unsupported")=="unsupported"
        return write_result(output,merge(base,Dict("status"=>"unsupported",
            "reason"=>available[string(analysis)*"_reason"])))
    end
    allow_large = get(request,"allow_large",false)
    allow_large isa Bool || throw(ArgumentError("allow_large must be boolean"))
    if metadata["estimated_unknowns"]>256 && !allow_large
        return write_result(output,merge(base,Dict("status"=>"cost_guard",
            "reason"=>"Estimated $(metadata["estimated_unknowns"]) unknowns exceeds automatic full-order budget 256; explicitly set allow_large=true to run unchanged at your own memory/time cost.")))
    end
    compile_sample = @timed build_case(case)
    built = compile_sample.value
    controls = request_controls(request,case,analysis,built.circuit)
    grid = analysis==:dc ? [0.0] : Float64.(metadata[analysis==:ac ? "frequency_hz" : "time_s"])
    operation = () -> run_analysis(built,analysis,grid,controls)
    GC.gc()
    first_observed = @timed operation()
    first_values = probe_values(first_observed.value,case.probes,analysis,grid)
    if measurement_mode=="cold"
        mkpath(output)
        write_waveform(joinpath(output,"waveform.csv"),grid,case.probes,first_values;analysis)
        return write_result(output,merge(base,Dict(
            "status"=>"ok","waveform"=>"waveform.csv","observations"=>1,
            "first_seconds"=>first_observed.time,"build_seconds"=>compile_sample.time,
            "method"=>method_name(first_observed.value,analysis,controls),
            "effectivecontrols"=>controls,"grid_points"=>length(grid),"probes"=>case.probes,
            "blas_threads"=>BLAS.get_num_threads(),"warm_scope"=>"not measured",
            "cold_scope"=>"External fresh-process wall time for exactly one analysis; no warmup or repetitions")))
    end
    probe_values(operation(),case.probes,analysis,grid)
    samples = Float64[]
    latest = first_observed.value
    for _ in 1:repetitions
        GC.gc()
        sample = @timed operation()
        probe_values(sample.value,case.probes,analysis,grid)
        push!(samples,sample.time)
        latest = sample.value
    end
    values = probe_values(latest,case.probes,analysis,grid)
    mkpath(output)
    write_waveform(joinpath(output,"waveform.csv"),grid,case.probes,values; analysis)
    merge!(base,Dict("status"=>"ok","waveform"=>"waveform.csv",
        "observations"=>repetitions+2,
        "warm_seconds"=>sample_median(samples), "first_seconds"=>first_observed.time,
        "samples_seconds"=>samples, "build_seconds"=>compile_sample.time,
        "method"=>method_name(latest,analysis,controls), "controls"=>controls,
        "effective_controls"=>controls, "effectivecontrols"=>controls,
        "grid_points"=>length(grid), "probes"=>case.probes,
        "blas_threads"=>BLAS.get_num_threads()))
    analytic = case.reference===nothing ? nothing : case.reference(analysis,grid)
    if analytic===nothing
        base["reference"] = Dict("kind"=>case.independent_reference===nothing ?
            "julia_step_refinement_required" : "catalog_independent_pair",
            "convergence_checked"=>false,
            "note"=>case.independent_reference===nothing ?
                "The external driver must compare reference-profile trajectories at maxstep and maxstep/2; Newton residual tolerance is not a temporal error estimate." :
                "Use catalog independent_waveforms coarse/finer files; the external driver must independently verify their pointwise uncertainty.")
    else
        all(isfinite,analytic) || error("analytic reference returned nonfinite values")
        write_waveform(joinpath(output,"reference.csv"),grid,case.probes,analytic; analysis)
        base["reference"] = Dict("kind"=>"analytic","waveform"=>"reference.csv",
            "independent"=>true,"max_absolute_error"=>maximum(abs,values-analytic))
        base["reference_waveform"] = "reference.csv"
    end
    return write_result(output,base)
end

"""
    solve_requests(request; cases=benchmark_cases())

Accept the original single request, or an additive TOML `[[requests]]` array
whose entries each follow the single-request contract and use distinct output
directories. Requests execute serially in one process and may share JIT. Each
result explicitly marks its first-observed time as request-local, not cold.
The external driver measures fresh-process wall time once for the whole batch;
it must not assign that time to individual tolerance levels.

An optional top-level `output` writes `batch.toml` with per-request statuses and
process-internal batch time (which excludes process/package startup). Direct
linear DC/AC tolerances are unused: callers should measure them once, not sweep
Newton residual controls and invent a tolerance-dependent accuracy effect.
"""
function solve_requests(request::AbstractDict; cases=benchmark_cases())
    haskey(request,"requests") || return solve_request(request;cases)
    requests = request["requests"]
    requests isa AbstractVector && !isempty(requests) &&
        all(entry->entry isa AbstractDict,requests) ||
        throw(ArgumentError("requests must be a nonempty array of request tables"))
    all(entry->haskey(entry,"output") && !haskey(entry,"requests"),requests) ||
        throw(ArgumentError("each batch request needs its own output; nested batches are unsupported"))
    outputs = abspath.(String[entry["output"] for entry in requests])
    allunique(outputs) || throw(ArgumentError("batch request output directories must be distinct"))
    rows = Dict{String,Any}[]
    started = time_ns()
    for (index,entry) in enumerate(requests)
        scope = Dict{String,Any}(
            "batch_index"=>index,"batch_size"=>length(requests),"shared_process"=>true,
            "per_request_cold_available"=>false,
            "first_observed_scope"=>"First observed solve for this request in a shared process; may reuse JIT from prior requests; package loading/build excluded",
            "cold_scope"=>"External driver measures one fresh-process wall time for the entire batch; not per-request or per-tolerance-level cold")
        result = solve_request(entry;cases,measurement_scope=scope)
        push!(rows,Dict("index"=>index,"case"=>result["case"],
            "analysis"=>result["analysis"],"output"=>outputs[index],"status"=>result["status"]))
    end
    summary = Dict{String,Any}("status"=>"completed","requests"=>rows,
        "process_internal_seconds"=>(time_ns()-started)/1e9,
        "process_internal_scope"=>"Serial request execution including builds/validation; package loading and process startup excluded",
        "cold_scope"=>"External driver wall time once for the entire batch; never per request",
        "shared_process"=>true)
    if haskey(request,"output")
        mkpath(request["output"])
        open(joinpath(request["output"],"batch.toml"),"w") do io
            TOML.print(io,summary)
        end
    end
    return summary
end

end

module LTspiceBenchmarks

using ..LTspiceBenchmarkRunner: write_catalog
export export_catalog

"""Include-safe catalog entry point for the legacy exporter's `--catalog` route."""
export_catalog(output; kwargs...) = write_catalog(output; kwargs...)

end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || throw(ArgumentError("usage: run.jl catalog OUTPUT_DIR | run.jl solve REQUEST.toml"))
    if ARGS[1]=="catalog"
        LTspiceBenchmarkRunner.write_catalog(abspath(ARGS[2]))
    elseif ARGS[1]=="solve"
        LTspiceBenchmarkRunner.solve_requests(LTspiceBenchmarkRunner.TOML.parsefile(ARGS[2]))
    else
        throw(ArgumentError("unknown command $(ARGS[1])"))
    end
end
