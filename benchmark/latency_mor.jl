# Wave-3 latency / reduction measurements (TODO/15). Run:
#
#     OPENBLAS_NUM_THREADS=1 julia --project=. benchmark/latency_mor.jl
#
# Prints (1) partitioned vs monolithic refactorization with localized value
# changes, (2) full sparse TD of an RC mesh with one active (diode) corner with
# device bypass and partitioned corrector, (3) nonlinear TD of a diode ladder
# inside `with_linear_solve_options`, (4) POD + ECSW reduction of a repeated
# varactor-line subcircuit (training, held-out error, speed) and (5) ReducedTD
# local error control. Timings are minima of warmed runs on one thread.

using CircuitDynamics, SparseArrays, LinearAlgebra, Printf, Random

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "scaling_circuits.jl"))
end

best(f; n=3) = (f(); minimum(@elapsed(f()) for _ in 1:n))

function grid(m)
    id(i, j) = (j - 1) * m + i
    I, J, V = Int[], Int[], Float64[]
    for j in 1:m, i in 1:m
        k = id(i, j)
        push!(I, k); push!(J, k); push!(V, 1e-3)
        for (a, b) in ((i + 1, j), (i, j + 1))
            (a <= m && b <= m) || continue
            l = id(a, b)
            append!(I, [k, l, k, l]); append!(J, [k, l, l, k]); append!(V, [1.0, 1.0, -1.0, -1.0])
        end
    end
    return sparse(I, J, V, m * m, m * m)
end
line(n) = spdiagm(-1 => -ones(n - 1), 0 => fill(2.001, n), 1 => -ones(n - 1))
function perturb(A, unknowns)
    B = copy(A)
    for k in unknowns
        r = nzrange(B, k)
        B.nzval[r[searchsortedfirst(rowvals(B)[r], k)]] *= 1.01
    end
    return B
end

println("== 1. Refactorization with localized changes (alternating A, A')")
for (label, A, corner, ds) in (("line n=20000", line(20_000), 1:50, 1000),
                               ("line n=200000", line(200_000), 1:50, 1000),
                               ("mesh 100x100", grid(100), [1, 2, 101], 1024),
                               ("mesh 200x200", grid(200), [1, 2, 201], 1024))
    A2 = perturb(A, corner)
    mono = LinearSolveCache()
    part = LinearSolveCache(partition=:domains, domain_size=ds)
    t0 = best(() -> (factorize!(mono, A); factorize!(mono, A2))) / 2
    t1 = best(() -> (factorize!(part, A); factorize!(part, A2))) / 2
    b = randn(MersenneTwister(1), size(A, 1))
    x0, x1 = solve!(mono, b), solve!(part, b)
    s = partition_statistics(part)
    @printf("  %-14s mono %8.1f us  partitioned %8.1f us  (%.2fx)  blocks %d border %d  rel.diff %.1e\n",
        label, 1e6t0, 1e6t1, t0 / t1, s.blocks, s.border, norm(x1 - x0) / norm(x0))
end

println("== 2. Full sparse TD, RC mesh with an active diode corner (compile_td TD())")
function mesh_assembly(m; corner=4)
    registry = load_nonlinear_catalog()
    node(i, j) = "n$(i)_$(j)"
    el = NetlistElement[NetlistElement("v1", :V, "s", "0"; dc=0.0),
        NetlistElement("rs", :R, "s", node(1, 1); value=10)]
    for j in 1:m, i in 1:m
        push!(el, NetlistElement("c$(i)_$(j)", :C, node(i, j), "0"; value=1e-12))
        i < m && push!(el, NetlistElement("rx$(i)_$(j)", :R, node(i, j), node(i + 1, j); value=10))
        j < m && push!(el, NetlistElement("ry$(i)_$(j)", :R, node(i, j), node(i, j + 1); value=10))
    end
    push!(el, NetlistElement("rl", :R, node(m, m), "0"; value=100))
    devices = [instantiate_model(registry, "nonlinear.diode", "xd$(i)_$(j)";
        parameters=Dict("saturation_current" => 1e-14, "thermal_voltage" => 0.025,
            "capacitance" => 1e-13, "transit_time" => 0.0),
        ports=Dict("branch" => (node(i, j), "0"))) for i in 1:corner, j in 1:corner]
    return ModelAssembly(registry, Netlist(el); instances=vec(devices))
end
let m = 60
    full = compile_td(mesh_assembly(m); probes=[("voltage", "n1_1", "0"), ("voltage", "n$(m)_$(m)", "0")], mode=TD())
    times = range(0, 2e-9; length=101)
    laws = Dict("v1" => PulseSource(0, 1.0, 1e-10, 5e-11, 5e-11, 5e-10, 2e-9))
    reference = solve_transient(full, times; waveforms=laws)
    for (label, kw) in (("default", (;)), ("bypass", (; bypass=true)),
                        ("domains", (; partition=:domains, domain_size=256)),
                        ("bypass+domains", (; bypass=true, partition=:domains, domain_size=256)))
        r = solve_transient(full, times; waveforms=laws, kw...)
        t = best(() -> solve_transient(full, times; waveforms=laws, kw...); n=2)
        p = r.metadata.partition
        @printf("  %-15s %7.1f ms  max|Δ| %.1e  kernels %6d  bypassed %6d  blocks refactored %5d skipped %5d\n",
            label, 1e3t, maximum(abs.(r.outputs - reference.outputs)), r.metadata.device_kernel_evaluations,
            r.metadata.device_bypassed, p.block_factorizations, p.blocks_skipped)
    end
end

println("== 3. Nonlinear TD (diode ladder) inside with_linear_solve_options")
let S = ScalingCircuits, sc = S.diode_ladder(4000)
    c = S.compile_scaling(sc)
    times = collect(range(0, 1e-7; length=101))
    drive = S.stimulus(sc)
    reference = solve_transient(c, times; waveforms=drive)
    t0 = best(() -> solve_transient(c, times; waveforms=drive); n=2)
    run() = with_linear_solve_options(partition=:domains, domain_size=512) do
        solve_transient(c, times; waveforms=drive)
    end
    r = run()
    t1 = best(run; n=2)
    @printf("  monolithic %.1f ms  partitioned %.1f ms  max|Δ| %.1e\n", 1e3t0, 1e3t1,
        maximum(abs.(r.state - reference.state)))
end

println("== 4. POD + ECSW of a repeated varactor-line subcircuit")
function nltl(cells; stages=32)
    io = IOBuffer()
    println(io, "* nltl\n.subckt cell a b")
    prev = "a"
    for k in 1:stages
        node = k == stages ? "b" : "n$k"
        println(io, "R$k $prev m$k 0.5\nL$k m$k $node 2n\nD$k 0 $node dvar\nC$k $node 0 0.2p")
        prev = node
    end
    println(io, ".ends cell\n.model dvar D(IS=1e-15 N=1 CJO=1p VJ=0.7 M=0.5)")
    println(io, "V1 in 0 SIN(1 0.6 200e6)\nRS in p0 50")
    for k in 1:cells
        println(io, "X$k p$(k-1) p$k cell")
    end
    println(io, "RL p$cells 0 50\n.end")
    return spice_compile(spice_circuit(parse_spice(String(take!(io)))))
end
let cells = 16
    train = nltl(2)
    times = collect(range(0, 20e-9; length=401))
    training = [solve_transient(train, times; waveforms=Dict("v1" => SinusoidalSource(0.6, 200e6; offset=1.0))),
        solve_transient(train, times; waveforms=Dict("v1" => SinusoidalSource(0.8, 330e6; offset=1.2)))]
    options = SubcircuitReductionOptions(pod_rtol=1e-4, sampling_rtol=1e-3)
    ttrain = @elapsed model = train_subcircuit_reduction(train, training; instances=["x1", "x2"], options)
    pod = train_subcircuit_reduction(train, training; instances=["x1", "x2"],
        options=SubcircuitReductionOptions(pod_rtol=1e-4, hyperreduce=false))
    println("  ", model, "  training $(round(ttrain, digits=2)) s")
    target = nltl(cells)
    heldout = collect(range(0, 30e-9; length=601))
    drive = Dict("v1" => SinusoidalSource(0.7, 260e6; offset=1.1))
    instances = ["x$k" for k in 1:cells]
    nodes = ["p$k" for k in 0:4:cells]
    ident = reduce_subcircuits(target, nothing)
    reference = solve_transient(ident, heldout; waveforms=drive, maxstep=2.5e-11)
    tid = best(() -> solve_transient(ident, heldout; waveforms=drive, maxstep=2.5e-11); n=2)
    tk = best(() -> solve_transient(target, heldout; waveforms=drive); n=2)
    @printf("  full order %d unknowns: same integrator %.3f s (%d device evals); adaptive nonlinear TD %.3f s\n",
        length(target.unknown_names), tid, reference.metadata.device_evaluations, tk)
    for (label, m) in (("POD", pod), ("POD+ECSW", model))
        rc = reduce_subcircuits(target, m; instances)
        r = solve_transient(rc, heldout; waveforms=drive, maxstep=2.5e-11)
        t = best(() -> solve_transient(rc, heldout; waveforms=drive, maxstep=2.5e-11); n=2)
        v = validate_subcircuit_reduction(reference, r; nodes, rtol=0.005)
        @printf("  %-9s %4d unknowns  %.3f s (%.2fx)  device evals %d  max rel. error %.3f%%  passed %s\n",
            label, rc.metadata.dimension, t, tid / t, r.metadata.device_evaluations,
            100maximum(v.relative_error), v.passed)
    end
end

println("== 5. ReducedTD local error control")
let
    el = NetlistElement[NetlistElement("v1", :V, "s", "0"; dc=0, ac=1), NetlistElement("rs", :R, "s", "a0"; value=100)]
    for j in 1:200
        push!(el, NetlistElement("r$j", :R, "a$(j-1)", "a$j"; value=100), NetlistElement("c$j", :C, "a$j", "0"; value=1e-6))
    end
    push!(el, NetlistElement("rl", :R, "a200", "0"; value=1000))
    probes = [("voltage", "a2", "0"), ("voltage", "a200", "0")]
    reduced = compile_reduced_td(Netlist(el); probes,
        options=ReductionOptions(rtol=1e-4, atol=1e-8, max_order=60, bandwidth=2e4))
    times = range(0, 0.2; length=41)
    laws = Dict("v1" => PulseSource(0, 1, 0.005, 1e-4, 1e-4, 0.05, 0.2))
    reference = solve_transient(reduced, times; waveforms=laws, maxstep=2e-6)
    err(r) = maximum(abs.(r.outputs - reference.outputs))
    println("  reduced order ", reduced.metadata.chosen_order, ", 41 samples 5 ms apart, 0.1 ms pulse edges")
    for (label, kw) in (("fixed (samples)", (;)), ("fixed maxstep 0.5ms", (; maxstep=5e-4)),
                        ("fixed maxstep 50us", (; maxstep=5e-5)),
                        ("adaptive 1e-3", (; adaptive=true, reltol=1e-3)),
                        ("adaptive 1e-4", (; adaptive=true, reltol=1e-4)))
        r = solve_transient(reduced, times; waveforms=laws, kw...)
        @printf("  %-20s steps %5d rejected %4d  max error %.2e\n", label, r.steps,
            get(r.metadata, :rejected_steps, 0), err(r))
    end
end
