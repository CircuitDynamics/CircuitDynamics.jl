if !isdefined(@__MODULE__, :CircuitBenchmarkFixtures)
    include(joinpath(@__DIR__, "circuit_fixtures.jl"))
end

module CircuitBenchmarks

using CircuitDynamics
using LinearAlgebra
using Printf
using TOML

using ..CircuitBenchmarkFixtures

export measure_operation, run_circuit_benchmarks

"""Median of a nonempty collection, averaging the two central values for even counts."""
function sample_median(values)
    isempty(values) && throw(ArgumentError("median needs at least one sample"))
    ordered = sort(collect(values))
    middle = length(ordered) ÷ 2
    return isodd(length(ordered)) ? ordered[middle+1] :
        (ordered[middle]+ordered[middle+1])/2
end

function observation(sample)
    return (; seconds=sample.time, bytes=sample.bytes, gc_seconds=sample.gctime,
        jit_seconds=sample.compile_time, recompile_seconds=sample.recompile_time)
end

"""
Measure a supplied operation and validate every result outside the timed region.
Record its first observed wall time, allocations, GC and Julia-reported JIT
separately; after one unmeasured warmup, retain every warmed @timed sample.
GC.gc() occurs outside each timed region. This is not a cold-package estimate.
No circuit types, case names or numerical-library thread settings are inspected.
"""
function measure_operation(operation::CircuitOperation; repetitions=5)
    VERSION >= v"1.11" || throw(ArgumentError("JIT/allocation reporting requires Julia 1.11 or newer"))
    repetitions isa Integer && !(repetitions isa Bool) && repetitions > 0 ||
        throw(ArgumentError("repetitions must be a positive integer"))
    GC.gc()
    first_call = @timed operation.run()
    operation.validate(first_call.value)
    warmup = operation.run()
    operation.validate(warmup)
    samples = NamedTuple[]
    for _ in 1:repetitions
        GC.gc()
        sample = @timed operation.run()
        operation.validate(sample.value)
        push!(samples, observation(sample))
    end
    medians = (; (key=>sample_median(getproperty.(samples,key))
                   for key in keys(first(samples)))...)
    return (; first=observation(first_call), samples, medians, value=first_call.value)
end

function environment_metadata(repetitions)
    return Dict(
        "julia_version"=>string(VERSION),
        "julia_threads"=>Threads.nthreads(),
        "blas_threads"=>BLAS.get_num_threads(),
        "blas_configuration"=>string(BLAS.get_config()),
        "cpu_model"=>first(Sys.cpu_info()).model,
        "machine"=>Sys.MACHINE,
        "kernel"=>string(Sys.KERNEL),
        "word_size"=>Sys.WORD_SIZE,
        "active_project"=>Base.active_project(),
        "package_version"=>string(Base.pkgversion(CircuitDynamics)),
        "compiled_modules_mode"=>Int(Base.JLOptions().use_compiled_modules),
        "repetitions"=>repetitions,
        "warmup_calls"=>1,
        "source_convention"=>"AC peak phasor; TD cosine peak; positive Fourier coefficient half peak",
        "compile_scope"=>"parse/author fixture, instantiate and compile descriptor; package loading excluded",
        "first_observed_scope"=>"First observed call per operation in this process; prior cases can share JIT",
        "validation_scope"=>"Validation executes outside timing; nonlinear refinement solves are untimed",
        "solver_statistics_scope"=>"Reported properties of each operation's first-observed validated result; missing fields are explicit",
    )
end

csv(value) = "\"" * replace(string(value), "\""=>"\"\"") * "\""

function write_results(directory, fixtures, measurements, checks, metadata;
        statistics=NamedTuple[])
    mkpath(directory)
    open(joinpath(directory,"environment.toml"),"w") do io
        TOML.print(io,metadata)
    end
    open(joinpath(directory,"samples.csv"),"w") do io
        println(io,"case,backend,analysis,method,kind,index,seconds,bytes,gc_seconds,jit_seconds,recompile_seconds")
        for row in measurements
            for (kind,index,sample) in vcat(
                    [("first_observed",0,row.measurement.first)],
                    [("warmed",k,s) for (k,s) in enumerate(row.measurement.samples)])
                println(io,join((csv(row.case),csv(row.backend),csv(row.analysis),
                    csv(row.method),csv(kind),index,sample.seconds,sample.bytes,
                    sample.gc_seconds,sample.jit_seconds,sample.recompile_seconds),','))
            end
        end
    end
    open(joinpath(directory,"summary.csv"),"w") do io
        println(io,"case,backend,analysis,method,first_seconds,first_bytes,first_jit_seconds,first_recompile_seconds,warm_median_seconds,warm_median_bytes,warm_median_gc_seconds,warm_median_jit_seconds,repetitions")
        for row in measurements
            m = row.measurement
            println(io,join((csv(row.case),csv(row.backend),csv(row.analysis),csv(row.method),
                m.first.seconds,m.first.bytes,m.first.jit_seconds,m.first.recompile_seconds,
                m.medians.seconds,m.medians.bytes,m.medians.gc_seconds,m.medians.jit_seconds,
                length(m.samples)),','))
        end
    end
    open(joinpath(directory,"validation.csv"),"w") do io
        println(io,"case,check,error,tolerance,units")
        for (name,check) in checks
            println(io,join((csv(name),csv(check.name),check.error,check.tolerance,csv(check.units)),','))
        end
    end
    open(joinpath(directory,"workloads.toml"),"w") do io
        cases = [Dict("name"=>f.name,"description"=>f.description,
            "parameters"=>Dict(string(k)=>v for (k,v) in pairs(f.parameters)),
            "frequency_hz"=>f.frequency.hz,"output_time_s"=>f.times,
            "variants"=>[Dict("name"=>v.name,"unavailable"=>v.unavailable)
                         for v in f.variants]) for f in fixtures]
        TOML.print(io,Dict("cases"=>cases))
    end
    open(joinpath(directory,"solver_statistics.csv"),"w") do io
        if !isempty(statistics)
            fields = keys(first(statistics))
            println(io,join(string.(fields),','))
            for row in statistics
                keys(row) == fields || throw(ArgumentError("solver statistic fields differ between variants"))
                println(io,join((ismissing(value) ? "missing" : csv(value)
                                for value in values(row)),','))
            end
        else
            println(io,"case,backend,unavailable_fields")
        end
    end
    return nothing
end

"""
Measure supplied fixture/variant closures, then enforce their independent checks.
Defaults to five warmed samples and benchmark/results/circuits; a caller may
choose another directory or provide different fixtures following the same
contract. DC is measured before the AC/HB closures that reuse its operating point.
TD includes initialization; periodic timings include problem construction.
Failure propagates without substituting a reference result or partial success.
This function does not modify BLAS or Julia thread settings.
"""
function run_circuit_benchmarks(; output=joinpath(@__DIR__,"results","circuits"),
        repetitions=5, fixtures=circuit_fixtures())
    VERSION >= v"1.11" || throw(ArgumentError("JIT/allocation reporting requires Julia 1.11 or newer"))
    repetitions isa Integer && !(repetitions isa Bool) && repetitions > 0 ||
        throw(ArgumentError("repetitions must be a positive integer"))
    isempty(fixtures) && throw(ArgumentError("provide at least one circuit fixture"))
    metadata = environment_metadata(repetitions)
    measurements = NamedTuple[]
    statistics = NamedTuple[]
    checks = Tuple{String,ValidationCheck}[]
    for fixture in fixtures
        runs = NamedTuple[]
        for variant in fixture.variants
            compilation = CircuitOperation(:compile,"descriptor_build_compile",
                variant.compile,variant.validate_compilation)
            compilation_measurement = measure_operation(compilation;repetitions)
            circuit = compilation_measurement.value
            push!(measurements,(;case=fixture.name,backend=variant.name,
                analysis=compilation.analysis,method=compilation.method,
                measurement=compilation_measurement))
            results = Dict{Symbol,Any}()
            operations = fixture_operations(variant,circuit)
            for operation in operations
                measurement = measure_operation(operation;repetitions)
                results[operation.analysis] = measurement.value
                push!(measurements,(;case=fixture.name,backend=variant.name,
                    analysis=operation.analysis,method=operation.method,measurement))
            end
            run = (;circuit,results,operations)
            push!(runs,run)
            push!(statistics,solver_statistics(fixture,variant,run))
        end
        append!(checks,[(fixture.name,c) for c in fixture.validate(runs)])
    end
    write_results(output,fixtures,measurements,checks,metadata;statistics)
    for row in measurements
        @printf("%-22s %-22s %-24s first %.6g s, warm median %.6g s, %.0f B\n",
            row.case,row.backend,row.method,row.measurement.first.seconds,
            row.measurement.medians.seconds,row.measurement.medians.bytes)
    end
    println("Validated results: ",abspath(output))
    return (; measurements, checks, statistics, metadata, output=abspath(output))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 2 || throw(ArgumentError("usage: circuits.jl [output-directory] [repetitions]"))
    output = isempty(ARGS) ? joinpath(@__DIR__,"results","circuits") : ARGS[1]
    repetitions = length(ARGS) < 2 ? 5 : parse(Int,ARGS[2])
    CircuitBenchmarks.run_circuit_benchmarks(;output,repetitions)
end
