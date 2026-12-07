# Interleaved ABBA comparison of two warmed implementations in one process.
# julia --project=. benchmark/compare_generic_forward_ad.jl BASELINE_DIR OUTPUT [sections...]
using LinearAlgebra, Statistics, Random, TOML

length(ARGS) >= 2 || error("provide baseline source directory and output TOML path")

module BaselineLadder
    include(joinpath(ARGS[1], "src", "CircuitDynamics.jl"))
    path = joinpath(@__DIR__, "generic_forward_ad.jl")
    include_string(@__MODULE__, replace(read(path, String),
        "using CircuitDynamics," => "using .CircuitDynamics,"), path)
end

module CandidateLadder
    include("generic_forward_ad.jl")
end

function paired_measure(f, g; samples=31)
    for _ in 1:5
        f()
        g()
    end
    before_bytes, after_bytes = @allocated(f()), @allocated(g())
    before, after, ratios = Float64[], Float64[], Float64[]
    for k in 1:samples
        GC.gc()
        if isodd(k)
            a1 = @elapsed f()
            b1 = @elapsed g()
            b2 = @elapsed g()
            a2 = @elapsed f()
        else
            b1 = @elapsed g()
            a1 = @elapsed f()
            a2 = @elapsed f()
            b2 = @elapsed g()
        end
        push!(before, (a1+a2)/2)
        push!(after, (b1+b2)/2)
        push!(ratios, (b1+b2)/(a1+a2))
    end
    rng = Xoshiro(2026)
    bootstrap = [median(rand(rng, ratios, samples)) for _ in 1:4000]
    return Dict("before_median_s" => median(before), "after_median_s" => median(after),
        "median_ratio" => median(ratios), "ratio_ci95" => quantile(bootstrap, [0.025, 0.975]),
        "before_bytes" => before_bytes, "after_bytes" => after_bytes,
        "before_samples_s" => before, "after_samples_s" => after, "ratios" => ratios)
end

function prepared_ladder(M, n, devices)
    netlist, circuit = M.ladder(n; devices)
    ev = M.NonlinearEvaluator(circuit)
    x = 1e-3 .* sin.(collect(1:length(circuit.unknown_names)))
    M.evaluate!(ev, x)
    J = M.combine_jacobian!(M.jacobian_prototype(ev), ev, 1e10, 1.0)
    return (; netlist, circuit, ev, x, J)
end

function compare_ladders(sizes)
    results = Dict{String,Any}()
    times = range(0, 5e-9; length=51)
    for n in sizes, devices in (false, true)
        B, C = BaselineLadder, CandidateLadder
        b, c = prepared_ladder(B, n, devices), prepared_ladder(C, n, devices)
        key = "$(devices ? "device" : "primitive")_$n"
        results["$(key)_evaluate_100"] = paired_measure(
            () -> B.repeat_evaluate!(b.ev, b.x, 100), () -> C.repeat_evaluate!(c.ev, c.x, 100))
        for partition in (false, :domains)
            bc, cc = B.LinearSolveCache(; partition, domain_size=256),
                C.LinearSolveCache(; partition, domain_size=256)
            by, cy = zero(b.x), zero(c.x)
            B.factorize!(bc, b.J)
            C.factorize!(cc, c.J)
            mode = partition === false ? "monolithic" : "partitioned"
            results["$(key)_$(mode)_factor_solve_10"] = paired_measure(
                () -> B.repeat_solve!(bc, b.J, by, b.x, 10),
                () -> C.repeat_solve!(cc, c.J, cy, c.x, 10))
            isapprox(by, cy; rtol=1e-12, atol=1e-14) || error("$key $mode solve changed")
        end
        bw = Dict("v1" => B.SinusoidalSource(1.0, 1e8))
        cw = Dict("v1" => C.SinusoidalSource(1.0, 1e8))
        bf() = B.solve_transient(b.circuit, times; waveforms=bw, adaptive=false, maxstep=1e-10)
        cf() = C.solve_transient(c.circuit, times; waveforms=cw, adaptive=false, maxstep=1e-10)
        results["$(key)_transient"] = paired_measure(bf, cf)
        br, cr = bf(), cf()
        isapprox(br.state, cr.state; rtol=1e-12, atol=1e-14) || error("$key transient state changed")
        driven = B.node_voltage(br, "n1")
        maximum(abs, driven .- first(driven)) > 1e-3 || error("$key stimulus did not exercise dynamics")
        results["$(key)_max_state_difference"] = maximum(abs, br.state-cr.state)
        if !devices
            bl, cl = B.compile_netlist(b.netlist), C.compile_netlist(c.netlist)
            hz = collect(range(1e7, 1e9; length=64))
            bfreq, cfreq = B.Frequency(hz), C.Frequency(hz)
            results["linear_$(n)_ac_chain"] = paired_measure(
                () -> B.solve_ac(bl, bfreq), () -> C.solve_ac(cl, cfreq))
            B.CircuitDynamics._CHAIN_AC[] = false
            C.CircuitDynamics._CHAIN_AC[] = false
            try
                results["linear_$(n)_ac_sparse"] = paired_measure(
                    () -> B.solve_ac(bl, bfreq), () -> C.solve_ac(cl, cfreq))
            finally
                B.CircuitDynamics._CHAIN_AC[] = true
                C.CircuitDynamics._CHAIN_AC[] = true
            end
            results["linear_$(n)_dc"] = paired_measure(() -> B.solve_dc(bl), () -> C.solve_dc(cl))
        end
        println("Compared $key")
    end
    return Dict("julia" => string(VERSION), "threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(), "sizes" => sizes, "results" => results)
end

function compare_matched_kernels(sizes)
    results = Dict{String,Any}()
    B, C = BaselineLadder, CandidateLadder
    for n in sizes, devices in (false, true)
        b, c = prepared_ladder(B, n, devices), prepared_ladder(C, n, devices)
        isempty(b.ev.groups) && isempty(c.ev.groups) ||
            error("matched numeric storage requires fully folded LC sections")
        # Control cache-placement effects with identical numeric storage. The
        # independent, complete solver comparison remains in compare_ladders.
        for field in (:q, :f, :dq, :df, :E, :K, :dq0, :df0)
            setproperty!(c.ev, field, getproperty(b.ev, field))
        end
        key = "$(devices ? "device" : "primitive")_$(n)_evaluate_100"
        results[key] = paired_measure(() -> B.repeat_evaluate!(b.ev, b.x, 100),
            () -> C.repeat_evaluate!(c.ev, b.x, 100); samples=101)
        results[key]["before_groups"] = length(b.ev.groups)
        results[key]["after_groups"] = length(c.ev.groups)
    end
    return Dict("julia" => string(VERSION), "threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(), "sizes" => sizes,
        "matched_numeric_storage" => true, "results" => results)
end

control = "--kernel-control" in ARGS[3:end]
size_args = filter(!=("--kernel-control"), ARGS[3:end])
sizes = isempty(size_args) ? [500, 2000] : parse.(Int, size_args)
results = control ? compare_matched_kernels(sizes) : compare_ladders(sizes)
open(ARGS[2], "w") do io
    TOML.print(io, results)
end
