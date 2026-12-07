using CircuitDynamics
using LinearAlgebra
using Printf
using TOML

const LTSPICE_CATALOG_MODE = abspath(PROGRAM_FILE) == (@__FILE__) &&
    !isempty(ARGS) && first(ARGS) == "--catalog"

if LTSPICE_CATALOG_MODE
    include(joinpath(@__DIR__, "ltspice", "run.jl"))
else
    include(joinpath(@__DIR__, "circuits.jl"))
    include(joinpath(@__DIR__, "..", "examples", "experiments", "reduced_transmission_line.jl"))
end

function write_voltage_csv(path, grid, voltage; grid_name="time_s", names=["a"])
    size(voltage) == (length(names), length(grid)) ||
        throw(DimensionMismatch("voltage export must have one row per probe"))
    open(path, "w") do io
        println(io, join(vcat([grid_name], names), ","))
        for k in eachindex(grid)
            println(io, join(vcat([grid[k]], voltage[:, k]), ","))
        end
    end
end

function export_ltspice_references(output; repetitions=3, sections=1000)
    BLAS.set_num_threads(1)
    mkpath(output)
    fixtures = CircuitBenchmarks.CircuitBenchmarkFixtures.circuit_fixtures()
    measured = CircuitBenchmarks.run_circuit_benchmarks(;
        output=joinpath(output, "julia_circuits"), repetitions, fixtures)
    cases = Dict{String,Any}[]
    for fixture in fixtures
        backend = first(fixture.variants).name
        rows = filter(row -> row.case == fixture.name && row.backend == backend,
            measured.measurements)
        results = Dict(row.analysis => row.measurement.value for row in rows)
        dc = real(only(node_voltage(results[:dc], "a")))
        ac = vec(node_voltage(results[:ac], "a"))
        td = vec(node_voltage(results[:td], "a"))
        periodic = results[:periodic]
        periodic_voltage = vec(hb_waveform(reshape(node_voltage(periodic, "a"), 1, :),
            fixture.parameters.f0, fixture.times))
        write_voltage_csv(joinpath(output, fixture.name * "_td.csv"),
            fixture.times, reshape(td, 1, :))
        write_voltage_csv(joinpath(output, fixture.name * "_periodic.csv"),
            fixture.times, reshape(periodic_voltage, 1, :))
        push!(cases, Dict(
            "name" => fixture.name, "backend" => backend,
            "parameters" => Dict(string(k) => v for (k,v) in pairs(fixture.parameters)),
            "frequency_hz" => fixture.frequency.hz, "output_time_s" => fixture.times,
            "dc_voltage" => dc, "ac_real" => real.(ac), "ac_imag" => imag.(ac),
            "julia_methods" => Dict(string(row.analysis) => row.method for row in rows),
            "julia_warm_seconds" => Dict(string(row.analysis) =>
                row.measurement.medians.seconds for row in rows)))
    end
    line = ReducedTransmissionLineExample.run_benchmark(; sections, repeats=repetitions)
    baseline = line.baseline
    probes = ["n0", "n$(sections÷2)", "n$sections"]
    write(joinpath(output, "line_base.cir"), baseline.fixture.text)
    write_voltage_csv(joinpath(output, "line_td.csv"), baseline.time,
        baseline.full.result.voltage; names=probes)
    candidates = Dict{String,Any}[]
    for (index, candidate) in enumerate(line.candidates)
        write_voltage_csv(joinpath(output, "line_krylov_$index.csv"), baseline.time,
            candidate.voltage; names=probes)
        push!(candidates, Dict("label" => candidate.label, "states" => candidate.states,
            "seconds" => candidate.seconds, "compile_seconds" => candidate.compile_seconds,
            "relative_error" => candidate.relative_error))
    end
    line_metadata = Dict(
        "name" => "transmission_line", "sections" => sections, "probes" => probes,
        "states" => baseline.full.result.state_count, "output_time_s" => baseline.time,
        "maxstep" => ldexp(1.0, -36), "stop" => last(baseline.time),
        "pulse_amplitude" => baseline.pulse.amplitude, "pulse_delay" => baseline.pulse.delay,
        "pulse_width" => baseline.pulse.width, "julia_full_seconds" => baseline.full.seconds,
        "julia_full_compile_seconds" => baseline.full_compile_seconds,
        "rtol" => last(line.candidates).rtol, "atol" => last(line.candidates).atol,
        "candidates" => candidates)
    open(joinpath(output, "references.toml"), "w") do io
        TOML.print(io, Dict("cases" => cases, "line" => line_metadata,
            "julia_environment" => measured.metadata))
    end
    println("LTspice reference export: ", abspath(output))
end

if abspath(PROGRAM_FILE) == @__FILE__
    if LTSPICE_CATALOG_MODE
        length(ARGS) <= 2 ||
            throw(ArgumentError("usage: ltspice_export.jl --catalog [output]"))
        output = length(ARGS) == 2 ? abspath(ARGS[2]) :
            joinpath(@__DIR__, "results", "ltspice", "catalog")
        LTspiceBenchmarks.export_catalog(output)
        println("LTspice case catalog: ", abspath(output))
    else
        length(ARGS) <= 3 ||
            throw(ArgumentError("usage: ltspice_export.jl [output] [repetitions] [sections]"))
        output = isempty(ARGS) ? joinpath(@__DIR__, "results", "ltspice") : abspath(ARGS[1])
        repetitions = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 3
        sections = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 1000
        export_ltspice_references(output; repetitions, sections)
    end
end
