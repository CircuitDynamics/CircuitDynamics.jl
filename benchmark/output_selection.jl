# Output-selection optimization benchmark (save a selection, optimize=:exact/:reduced).
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/output_selection.jl
#
# 1. 1000-stage buffered diode chain (VCVS buffer + RC + diode per stage),
#    observing stage 10: influence-cone pruning (exact).
# 2. Resistive grid with a few capacitive taps, observing two nodes: exact
#    resistive Schur condensation.
# 3. 2-D RC mesh observing two nodes: PRIMA port block (optimize=:reduced).
using CircuitDynamics
using LinearAlgebra
using Printf

"""Buffered nonlinear chain: stage k = VCVS buffer (gain 1) → R → node `o<k>` with C and a diode to ground."""
function buffered_diode_chain(stages; registry=load_model_catalog())
    elements = NetlistElement[NetlistElement("v1", :V, "o0", "0"; ac=1,
        waveform=SinusoidalSource(0.8, 1e6; offset=0.2))]
    instances = ModelInstance[]
    for k in 1:stages
        push!(elements,
            NetlistElement("e$k", :E, "s$k", "0"; value=1.0, control_positive="o$(k-1)", control_negative="0"),
            NetlistElement("r$k", :R, "s$k", "o$k"; value=1e3),
            NetlistElement("c$k", :C, "o$k", "0"; value=1e-12))
        push!(instances, instantiate_model(registry, "spice.diode", "xd$k"; terminals=["o$k", "0"],
            parameters=Dict("is" => 1e-14)))
    end
    return ModelAssembly(registry, Netlist(elements); instances)
end

"""Resistive grid driven at a corner with capacitive taps on the diagonal."""
function resistive_grid(side; seed_resistance=1.0)
    node(i, j) = "n$(i)_$(j)"
    elements = NetlistElement[
        NetlistElement("v1", :V, "s", "0"; ac=1, waveform=PulseSource(0, 1, 1e-9, 1e-9, 1e-9, 5e-9, 20e-9)),
        NetlistElement("rs", :R, "s", node(1, 1); value=5)]
    for i in 1:side, j in 1:side
        r = seed_resistance * (1 + 0.5 * sin(i + 2j))
        i < side && push!(elements, NetlistElement("rx$(i)_$j", :R, node(i, j), node(i + 1, j); value=r))
        j < side && push!(elements, NetlistElement("ry$(i)_$j", :R, node(i, j), node(i, j + 1); value=r))
        i == j && push!(elements, NetlistElement("c$i", :C, node(i, j), "0"; value=1e-12))
    end
    push!(elements, NetlistElement("rl", :R, node(side, side), "0"; value=50))
    return Netlist(elements)
end

"""2-D RC mesh driven at one corner through 10 Ω."""
function selection_rc_mesh(side; r=1.0, c=1e-13)
    node(i, j) = "g$(i)_$(j)"
    elements = NetlistElement[
        NetlistElement("v1", :V, "s", "0"; ac=1, waveform=PulseSource(0, 1, 0.2e-9, 0.5e-9, 0.5e-9, 2e-9, 20e-9)),
        NetlistElement("rs", :R, "s", node(1, 1); value=10.0)]
    for i in 1:side, j in 1:side
        i < side && push!(elements, NetlistElement("rx$(i)_$j", :R, node(i, j), node(i + 1, j); value=r))
        j < side && push!(elements, NetlistElement("ry$(i)_$j", :R, node(i, j), node(i, j + 1); value=r))
        push!(elements, NetlistElement("c$(i)_$j", :C, node(i, j), "0"; value=c))
    end
    push!(elements, NetlistElement("rleak", :R, node(side, side), "0"; value=1e3))
    return Netlist(elements), [node(side ÷ 2, side ÷ 2), node(side, side)]
end

function _best(f; samples=3)
    f()
    return minimum(@elapsed(f()) for _ in 1:samples)
end

_relative(a, b) = maximum(abs.(a .- b)) / maximum(abs.(a))

function run_output_selection(; stages=1000, grid=60, mesh=150, samples=3)
    @printf("Julia %s, %s, Julia threads %d, BLAS threads %d\n", string(VERSION), Sys.CPU_NAME,
        Threads.nthreads(), BLAS.get_num_threads())
    # 1. Buffered diode chain, observe stage 10.
    assembly = buffered_diode_chain(stages)
    t_opt = @elapsed optimized, rec = optimize_for_selection(assembly, ["o10"], String[])
    full, small = compile_nonlinear(assembly), compile_nonlinear(optimized)
    times = range(0, 3e-6; length=301)
    run(c) = solve_transient(c, times; adaptive=false, maxstep=5e-9)
    t_full, t_small = _best(() -> run(full); samples), _best(() -> run(small); samples)
    err = _relative(node_voltage(run(full), "o10"), node_voltage(run(small), "o10"))
    ta_full, ta_small = _best(() -> solve_transient(full, times); samples),
        _best(() -> solve_transient(small, times); samples)
    td_full = _best(() -> solve_dc(full); samples)
    td_small = _best(() -> solve_dc(small); samples)
    @printf("chain %d stages, observe o10: %d → %d unknowns (optimize %.3f s)\n", stages,
        rec.report.original_unknowns, rec.report.optimized_unknowns, t_opt)
    @printf("  fixed-step TD %.3f s → %.4f s (%.0f×), max rel. difference %.2e\n", t_full, t_small, t_full / t_small, err)
    @printf("  adaptive TD   %.3f s → %.4f s (%.0f×)\n", ta_full, ta_small, ta_full / ta_small)
    @printf("  DC            %.4f s → %.5f s (%.0f×)\n", td_full, td_small, td_full / td_small)
    # End to end through the analysis keywords (optimization cost included).
    e2e_full = _best(() -> solve_transient(full, times; save=["V(o10)"]); samples)
    e2e_opt = _best(() -> solve_transient(full, times; save=["V(o10)"], optimize=:exact); samples)
    @printf("  solve_transient(save=[\"V(o10)\"], optimize=:exact), adaptive, end to end: %.3f s → %.4f s (%.0f×)\n",
        e2e_full, e2e_opt, e2e_full / e2e_opt)
    flush(stdout)
    # 2. Resistive grid, exact condensation (default fill budget).
    netlist = resistive_grid(grid)
    observe = ["n$(grid ÷ 2)_$(grid ÷ 2)", "n$(grid)_$(grid)"]
    t_opt = @elapsed condensed, rec = optimize_for_selection(netlist, observe, String[])
    tgrid = range(0, 20e-9; length=201)
    full, small = compile_netlist(netlist), compile_netlist(condensed)
    t_full = _best(() -> solve_transient(full, tgrid); samples)
    t_small = _best(() -> solve_transient(small, tgrid); samples)
    err = maximum(o -> _relative(node_voltage(solve_transient(full, tgrid), o),
        node_voltage(solve_transient(small, tgrid), o)), observe)
    nl_full = compile_nonlinear(ModelAssembly(ModelRegistry(), netlist))
    nl_small = compile_nonlinear(ModelAssembly(ModelRegistry(), condensed))
    tn_full = _best(() -> solve_transient(nl_full, tgrid); samples=1)
    tn_small = _best(() -> solve_transient(nl_small, tgrid); samples)
    @printf("resistive grid %d×%d, observe 2 nodes: %d → %d unknowns, %d condensed nodes (optimize %.3f s)\n",
        grid, grid, rec.report.original_unknowns, rec.report.optimized_unknowns,
        rec.report.simplification.condensed_nodes, t_opt)
    @printf("  linear engine TD %.3f s → %.3f s (%.2f×, output-recording bound), max rel. difference %.2e\n",
        t_full, t_small, t_full / t_small, err)
    @printf("  general engine adaptive TD %.3f s → %.3f s (%.1f×)\n", tn_full, tn_small, tn_full / tn_small)
    flush(stdout)
    # 3. RC mesh, PRIMA port block.
    netlist, observe = selection_rc_mesh(mesh)
    t_opt = @elapsed reduced, rec = optimize_for_selection(netlist, observe, String[];
        level=:reduced, tolerance=1e-3, bandwidth=2e9)
    block = only(rec.report.blocks)
    tmesh = range(0, 10e-9; length=201)
    full_linear = compile_netlist(netlist)
    small = compile_nonlinear(reduced)
    t_lin = _best(() -> solve_transient(full_linear, tmesh); samples)
    t_red = _best(() -> solve_transient(small, tmesh; adaptive=false); samples)
    t_ada = _best(() -> solve_transient(small, tmesh); samples)
    a = solve_transient(full_linear, tmesh)
    b = solve_transient(small, tmesh; adaptive=false)
    err = maximum(o -> _relative(node_voltage(a, o), node_voltage(b, o)), observe)
    f = Frequency(collect(range(2e7, 2e9; length=9)))
    ac_full, ac_small = solve_ac(full_linear, f), solve_ac(small, f; operating_point=solve_dc(small))
    ac_err = maximum(o -> _relative(node_voltage(ac_full, o), node_voltage(ac_small, o)), observe)
    @printf("RC mesh %d×%d, observe 2 nodes, optimize=:reduced: %d → %d unknowns, block order %d, ports %d, validation ratio %.2e, %s (optimize %.2f s)\n",
        mesh, mesh, rec.report.original_unknowns, rec.report.optimized_unknowns, block.order,
        length(block.ports), block.validation_ratio, block.passivity, t_opt)
    @printf("  AC max rel. error (9 frequencies to 2 GHz) %.2e\n", ac_err)
    @printf("  TD: full (linear engine) %.3f s → reduced fixed-step %.4f s (%.0f×), adaptive %.4f s (%.0f×); waveform difference %.2e (includes integrator difference)\n",
        t_lin, t_red, t_lin / t_red, t_ada, t_lin / t_ada, err)
    long = range(0, 100e-9; length=4001)
    msave = ["V($(observe[1]))", "V($(observe[2]))"]
    e2e_full = _best(() -> solve_transient(full_linear, long; save=msave); samples=1)
    e2e_red = _best(() -> solve_transient(full_linear, long; save=msave, optimize=:reduced, bandwidth=2e9); samples=1)
    @printf("  solve_transient(save=2 nodes, optimize=:reduced), 4001 samples, end to end (reduction included): %.2f s → %.2f s (%.1f×)\n",
        e2e_full, e2e_red, e2e_full / e2e_red)
    flush(stdout)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_output_selection()
end
