using CircuitDynamics
using SuperconductingDevices
using CircuitDynamicsGPU

function kinetic_line(cells)
    cells isa Integer && cells >= 2 || throw(ArgumentError("cells must be at least two"))
    registry = load_nonlinear_catalog()
    elements = parse_netlist("Vdrive source 0 DC 0\nRsource source n0 50\nRload n$cells 0 50").elements
    for j in 0:cells
        push!(elements, NetlistElement("c$j", :C, "n$j", "0";
            value=j in (0, cells) ? 0.2e-12 : 0.4e-12))
    end
    instances = [instantiate_model(registry, "nonlinear.kinetic_inductor", "x$j";
        parameters=Dict("geometric_inductance" => 0.2e-9,
            "kinetic_inductance" => 0.8e-9, "current_scale" => 1e-3),
        ports=Dict("branch" => ("n$(j-1)", "n$j"))) for j in 1:cells]
    return ModelAssembly(registry, Netlist(elements); instances)
end

function main(args)
    length(args) <= 2 || throw(ArgumentError("usage: kinetic_line.jl [cells] [cpu|metal|cuda]"))
    cells = isempty(args) ? 128 : parse(Int, args[1])
    backend = length(args) < 2 ? :cpu : Symbol(args[2])
    if !(backend in (:cpu, :metal, :cuda))
        throw(ArgumentError("backend must be cpu, metal or cuda"))
    end
    input = kinetic_line(cells)
    compiled = compile_gpu(input; backend, precision=backend == :metal ? Float32 : Float64)
    println(compilation_report(compiled))
    delay = cells*20e-12
    times = range(0, 4delay; length=201)
    source = SinusoidalSource(0.01, 1e9; phase=-pi/2)
    trace = simulate_gpu(compiled, times; waveforms=Dict("vdrive" => source),
        maxstep=2e-12, probes=(nodes=["n0", "n$cells"], branches=["x1"]))
    println("Backend: ", trace.backend, "; steps: ", trace.steps,
        "; peak load voltage: ", maximum(abs, node_voltage(trace, "n$cells")),
        "; peak energy: ", maximum(trace.stored_energy))
    return trace
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) >= 2 && ARGS[2] == "metal"
        using Metal
    elseif length(ARGS) >= 2 && ARGS[2] == "cuda"
        using CUDA
    end
    main(ARGS)
end
