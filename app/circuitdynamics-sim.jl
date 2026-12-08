#!/usr/bin/env julia
# circuitdynamics-sim: command-line circuit simulation with CircuitDynamics.
#
#   julia --project=<CircuitDynamics checkout> app/circuitdynamics-sim.jl circuit.cir [options]
#   julia -J app/build/circuitdynamics.so --project=<checkout> app/circuitdynamics-sim.jl circuit.cir [options]
#     (system image from app/build_sysimage.jl, see app/README.md)
#
# With `run_netlist` available the netlist's own
# directives (.op/.dc/.ac/.tran/.step/...) are executed. Otherwise the netlist
# is read with `read_netlist` and the analysis is chosen on the command line:
#
#   (default)                  DC operating point: node voltages
#   --tran=STOP[,POINTS]       linear transient, POINTS samples (default 101)
#   --ac=START,STOP[,POINTS]   linear AC sweep, magnitude/phase of node voltages
#   --output=FILE.csv          write the table to FILE instead of stdout
#   --time                     report load/parse/solve times on stderr
#   --help
#
# Exit status: 0 on success, 1 on a usage error, 2 on a simulation error.

using CircuitDynamics
using Printf

# A system image built by app/build_sysimage.jl contains these definitions,
# compiled; they are kept (redefining them would compile them again).
if !isdefined(Main, :CIRCUITDYNAMICS_SIM)
const CIRCUITDYNAMICS_SIM = true

const USAGE = """
usage: circuitdynamics-sim circuit.cir [--tran=STOP[,POINTS]] [--ac=START,STOP[,POINTS]] [--output=FILE] [--time]
"""

function parse_cli(args)
    options = Dict{String,String}()
    files = String[]
    for arg in args
        if startswith(arg, "--")
            key, value = occursin('=', arg) ? split(arg[3:end], '='; limit=2) : (arg[3:end], "")
            options[String(key)] = String(value)
        else
            push!(files, arg)
        end
    end
    return files, options
end

numbers(text) = [parse(Float64, strip(s)) for s in split(text, ',')]

function write_table(io, header, columns)
    println(io, join(header, ','))
    for k in eachindex(first(columns))
        println(io, join((@sprintf("%.12g", c[k]) for c in columns), ','))
    end
end

function simulate(io, path, options)
    if isdefined(CircuitDynamics, :run_netlist) && !haskey(options, "tran") && !haskey(options, "ac")
        result = getfield(CircuitDynamics, :run_netlist)(path)
        show(io, MIME"text/plain"(), result)
        println(io)
        return nothing
    end
    circuit = compile_netlist(read_netlist(path))
    nodes = circuit.nodes
    if haskey(options, "tran")
        spec = numbers(options["tran"])
        points = length(spec) >= 2 ? round(Int, spec[2]) : 101
        result = solve_transient(circuit, range(0, spec[1]; length=points))
        write_table(io, vcat("time", ["v($n)" for n in nodes]),
            vcat([result.time], [node_voltage(result, n) for n in nodes]))
    elseif haskey(options, "ac")
        spec = numbers(options["ac"])
        points = length(spec) >= 3 ? round(Int, spec[3]) : 101
        frequency = Frequency(collect(range(spec[1], spec[2]; length=points)))
        result = solve_ac(circuit, frequency)
        voltages = [node_voltage(result, n) for n in nodes]
        write_table(io, vcat("frequency", vcat((["mag(v($n))", "phase_deg(v($n))"] for n in nodes)...)),
            vcat([frequency.hz], vcat(([abs.(v), rad2deg.(angle.(v))] for v in voltages)...)))
    else
        result = solve_dc(circuit)
        println(io, "node,voltage")
        for n in nodes
            println(io, n, ',', @sprintf("%.12g", real(only(node_voltage(result, n)))))
        end
    end
    return nothing
end

function main(args=ARGS)
    files, options = parse_cli(args)
    if haskey(options, "help") || length(files) != 1
        print(stderr, USAGE)
        return haskey(options, "help") ? 0 : 1
    end
    path = only(files)
    isfile(path) || (println(stderr, "circuitdynamics-sim: no such file: $path"); return 1)
    start = time()
    try
        if haskey(options, "output")
            open(io -> simulate(io, path, options), options["output"], "w")
        else
            simulate(stdout, path, options)
        end
    catch e
        e isa InterruptException && rethrow()
        println(stderr, "circuitdynamics-sim: ", sprint(showerror, e))
        return 2
    end
    haskey(options, "time") && @printf(stderr, "circuitdynamics-sim: simulated in %.3f s (after loading)\n", time() - start)
    return 0
end

end # !isdefined(Main, :CIRCUITDYNAMICS_SIM)

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
