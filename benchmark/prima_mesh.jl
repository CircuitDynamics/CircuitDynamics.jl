# PRIMA reduction benchmark on a 2-D RC mesh with four driven ports.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/prima_mesh.jl [side]
#
# Default side 316 (99 856 mesh nodes, ~3e5 elements). Reports compile/reduction
# cost, AC error of the reduced model at frequencies off the validation grid,
# and full vs reduced transient time with the same trapezoidal step grid.
using CircuitDynamics
using LinearAlgebra
using Printf

function prima_mesh(side; r=1.0, c=1e-13, rs=10.0, leak=1e4)
    node(i, j) = "g$(i)_$(j)"
    elements = NetlistElement[]
    for i in 1:side, j in 1:side
        i < side && push!(elements, NetlistElement("rx$(i)_$(j)", :R, node(i, j), node(i + 1, j); value=r))
        j < side && push!(elements, NetlistElement("ry$(i)_$(j)", :R, node(i, j), node(i, j + 1); value=r))
        push!(elements, NetlistElement("c$(i)_$(j)", :C, node(i, j), "0"; value=c))
    end
    q = max(1, side ÷ 4)
    ports = [(q, q), (q, side - q + 1), (side - q + 1, q), (side - q + 1, side - q + 1)]
    for (k, (i, j)) in enumerate(ports)
        pulse = PulseSource(0, 0.5 * k, 0.2e-9 * k, 0.5e-9, 0.5e-9, 2e-9, 20e-9)
        push!(elements, NetlistElement("v$k", :V, "s$k", "0"; dc=0, ac=1, waveform=pulse))
        push!(elements, NetlistElement("rs$k", :R, "s$k", node(i, j); value=rs))
    end
    push!(elements, NetlistElement("rleak", :R, node(side ÷ 2, side ÷ 2), "0"; value=leak))
    probes = vcat([("voltage", node(i, j), "0") for (i, j) in ports],
        [("voltage", node(side ÷ 2, side ÷ 2), "0"), ("current", "rs1")])
    return Netlist(elements; title="prima_mesh_$side"), probes
end

function timed(f; samples=3)
    f()
    times = Float64[]
    value = nothing
    for _ in 1:samples
        GC.gc()
        stats = @timed f()
        value = stats.value
        push!(times, stats.time)
    end
    return sort(times)[cld(samples, 2)], value
end

function run_prima_mesh(side=316; bandwidth=2e9, rtol=1e-3, validation_points=16, samples=3)
    @printf("Julia %s, %s, CPU %s, Julia threads %d, BLAS threads %d\n", string(VERSION),
        string(Sys.MACHINE), Sys.CPU_NAME, Threads.nthreads(), BLAS.get_num_threads())
    netlist, probes = prima_mesh(side)
    t_compile = @elapsed circuit = compile_netlist(netlist)
    @printf("mesh %d×%d: %d unknowns, %d elements, compile %.3f s\n", side, side,
        size(circuit.K, 1), length(netlist.elements), t_compile)
    options = ReductionOptions(rtol=rtol, atol=1e-9, bandwidth=bandwidth, max_order=96,
        validation_points=validation_points)
    t_reduce = @elapsed reduced = reduce_linear(circuit; probes, options)
    m = reduced.metadata
    @printf("PRIMA: order %d (rounds %d, snapshots %s), reduction %.2f s, validation ratio %.3g, passivity %s\n",
        m.order, m.rounds, string(m.snapshot_frequencies), t_reduce, m.validation_ratio, m.passivity_status)
    # AC accuracy away from the validation grid.
    fresh = Frequency(collect(range(bandwidth / 37, bandwidth; length=11)))
    exact = solve_ac(circuit, fresh)
    approx = solve_ac(reduced, fresh)
    worst = 0.0
    for p in probes
        a = p[1] == "voltage" ? node_voltage(exact, p[2], p[3]) : branch_current(exact, p[2])
        b = p[1] == "voltage" ? node_voltage(approx, p[2], p[3]) : branch_current(approx, p[2])
        worst = max(worst, maximum(abs.(a - b)) / maximum(abs.(a)))
    end
    @printf("AC (11 off-grid frequencies, all probes, unit AC on every port): max relative error %.3g (target rtol %.3g)\n",
        worst, rtol)
    times = range(0, 10e-9; length=201)
    full_model = compile_td(netlist; probes, mode=TD())
    t_full, full = timed(() -> solve_transient(full_model, times; save_state=false); samples)
    t_red, red = timed(() -> solve_transient(reduced, times; save_state=false); samples=max(samples, 5))
    scale = maximum(abs, full.outputs; dims=2)
    mismatch = maximum(maximum(abs, full.outputs .- red.outputs; dims=2) ./ scale)
    @printf("TD %d steps: full sparse descriptor %.3f s, reduced %.5f s, speedup %.0f×, max waveform mismatch %.3g (per-probe relative)\n",
        full.steps, t_full, t_red, t_full / t_red, mismatch)
    t_mna = @elapsed mna = solve_transient(circuit, times)
    vfull = node_voltage(mna, probes[5][2])
    @printf("TD reference: linear MNA solver (KLU, all currents) %.3f s; speedup %.0f×, center-probe mismatch %.3g\n",
        t_mna, t_mna / t_red, maximum(abs.(vfull - node_voltage(red, probes[5][2]))) / maximum(abs.(vfull)))
    return (; t_compile, t_reduce, order=m.order, ac_error=worst, t_full, t_red, t_mna, mismatch)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_prima_mesh(isempty(ARGS) ? 316 : parse(Int, ARGS[1]))
end
