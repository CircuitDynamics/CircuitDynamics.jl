# Warm Float64 regression benchmark for scalar-generic circuit execution.
# julia --project=. benchmark/generic_forward_ad.jl output.toml [sections...]
using CircuitDynamics, LinearAlgebra, SparseArrays, Statistics, TOML

@device ADGateLCSection(a, b, g; L=1e-9, C=1e-12) energy=:lossless begin
    i = state(:i, :current)
    Q(i) <= L*i
    I(i) <= -V(a, b)
    I(a, b) <= i
    Q(b, g) <= C*V(b, g)
end

function ladder(n; devices=false)
    z = sqrt(1e-9 / 1e-12)
    elements = NetlistElement[
        NetlistElement("v1", :V, "s", "0"; ac=1),
        NetlistElement("rs", :R, "s", "n1"; value=z),
        NetlistElement("rl", :R, "n$(n+1)", "0"; value=z),
    ]
    if !devices
        for k in 1:n
            push!(elements, NetlistElement("l$k", :L, "n$k", "n$(k+1)"; value=1e-9))
            push!(elements, NetlistElement("c$k", :C, "n$(k+1)", "0"; value=1e-12))
        end
    end
    netlist = Netlist(elements)
    instances = devices ? [device_instance(ADGateLCSection(), "xs$k";
        terminals=["n$k", "n$(k+1)", "0"]) for k in 1:n] : []
    return netlist, compile_nonlinear(ModelAssembly(load_model_catalog(), netlist; instances))
end

function measure(f; samples=31)
    for _ in 1:5
        f()
    end
    bytes = @allocated f()
    times = Float64[]
    for _ in 1:samples
        GC.gc()
        t = time_ns()
        f()
        push!(times, (time_ns() - t) / 1e9)
    end
    return Dict("median_s" => median(times), "p10_s" => quantile(times, 0.1),
        "p90_s" => quantile(times, 0.9), "allocated_bytes" => bytes, "samples_s" => times)
end

function repeat_evaluate!(ev, x, count)
    for _ in 1:count
        evaluate!(ev, x)
    end
end

function repeat_solve!(cache, J, x, b, count)
    for _ in 1:count
        factorize!(cache, J)
        solve!(x, cache, b)
    end
end

function run_gate(sizes)
    results = Dict{String,Any}()
    times = range(0, 5e-9; length=51)
    waveforms = Dict("v1" => SinusoidalSource(1.0, 1e8))
    frequency = Frequency(collect(range(1e7, 1e9; length=64)))
    for n in sizes
        for devices in (false, true)
            netlist, circuit = ladder(n; devices)
            kind = devices ? "device" : "primitive"
            ev = NonlinearEvaluator(circuit)
            x = 1e-3 .* sin.(collect(1:length(circuit.unknown_names)))
            evaluate!(ev, x)
            J = combine_jacobian!(jacobian_prototype(ev), ev, 1e10, 1.0)
            b, y = copy(x), zero(x)
            key = "$(kind)_$(n)"
            results["$(key)_evaluate_100"] = measure(() -> repeat_evaluate!(ev, x, 100))
            for partition in (false, :domains)
                cache = LinearSolveCache(; partition, domain_size=256)
                factorize!(cache, J)
                mode = partition === false ? "monolithic" : "partitioned"
                results["$(key)_$(mode)_factor_solve_10"] =
                    measure(() -> repeat_solve!(cache, J, y, b, 10))
                results["$(key)_$(mode)_residual"] = maximum(abs, J*y-b)
            end
            td() = solve_transient(circuit, times; waveforms, adaptive=false, maxstep=1e-10)
            reference = td()
            results["$(key)_transient"] = measure(td; samples=21)
            results["$(key)_output"] = node_voltage(reference, "n$(n+1)")
            if !devices
                linear = compile_netlist(netlist)
                results["linear_$(n)_ac_chain"] = measure(() -> solve_ac(linear, frequency))
                old = CircuitDynamics._CHAIN_AC[]
                try
                    CircuitDynamics._CHAIN_AC[] = false
                    results["linear_$(n)_ac_sparse"] = measure(() -> solve_ac(linear, frequency))
                finally
                    CircuitDynamics._CHAIN_AC[] = old
                end
                results["linear_$(n)_dc"] = measure(() -> solve_dc(linear))
            end
            println("Measured $key")
        end
    end
    return Dict("julia" => string(VERSION), "threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(), "sizes" => sizes, "results" => results)
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("provide an output TOML path")
    sizes = length(ARGS) == 1 ? [500, 2000] : parse.(Int, ARGS[2:end])
    output = run_gate(sizes)
    open(ARGS[1], "w") do io
        TOML.print(io, output)
    end
end
