# PRIMA reduction of a 2-D RC mesh (on-chip power-grid style).
#
#   julia --project=. examples/prima_rc_mesh.jl [side]
#
# A side × side resistor mesh with a capacitor at every node, four pulsed
# voltage-driven ports and a DC load current at the center. `reduce_linear`
# builds a passive PRIMA model whose order is chosen adaptively against exact
# sampled transfer functions; it is then compared with the full sparse MNA in
# AC (off the validation grid) and TD, and timed.
using CircuitDynamics

function rc_mesh(side; r=1.0, c=1e-13, rs=10.0)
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
        pulse = PulseSource(0, 0.5k, 0.2e-9k, 0.5e-9, 0.5e-9, 2e-9, 20e-9)
        push!(elements, NetlistElement("v$k", :V, "s$k", "0"; dc=0.1k, ac=1, waveform=pulse),
            NetlistElement("rs$k", :R, "s$k", node(i, j); value=rs))
    end
    center = node(side ÷ 2, side ÷ 2)
    push!(elements, NetlistElement("i1", :I, center, "0"; dc=1e-3, ac=0.01),
        NetlistElement("rleak", :R, center, "0"; value=1e4))
    probes = vcat([("voltage", node(i, j), "0") for (i, j) in ports], [("voltage", center, "0")])
    return Netlist(elements), probes, center
end

function best_time(f; samples=3)
    f()
    return minimum(@elapsed(f()) for _ in 1:samples)
end

function prima_rc_mesh(; side=40, rtol=1e-3, steps=101, timing=true)
    netlist, probes, center = rc_mesh(side)
    circuit = compile_netlist(netlist)
    options = ReductionOptions(; rtol, atol=1e-9, bandwidth=2e9, max_order=64, validation_points=10)
    reduction_time = @elapsed reduced = reduce_linear(circuit; probes, options)
    m = reduced.metadata
    fresh = Frequency(collect(range(2e9 / 37, 2e9; length=9)))   # off the validation grid
    ac_error = maximum(probes) do p
        exact = node_voltage(solve_ac(circuit, fresh), p[2])
        approx = node_voltage(solve_ac(reduced, fresh), p[2])
        maximum(abs, exact - approx) / maximum(abs, exact)
    end
    times = range(0, 10e-9; length=steps)
    full = solve_transient(circuit, times)
    red = solve_transient(reduced, times)
    td_error = maximum(abs, node_voltage(full, center) - node_voltage(red, center)) /
        maximum(abs, node_voltage(full, center))
    t_full = timing ? best_time(() -> solve_transient(circuit, times)) : NaN
    t_reduced = timing ? best_time(() -> solve_transient(reduced, times)) : NaN
    return (; reduced, steps, unknowns=m.full_dimension, order=m.order, passivity=m.passivity_status,
        validation=m.validation_status, reduction_time, ac_error, td_error, t_full, t_reduced)
end

if abspath(PROGRAM_FILE) == @__FILE__
    side = isempty(ARGS) ? 40 : parse(Int, ARGS[1])
    r = prima_rc_mesh(; side)
    println("$(side)×$(side) RC mesh: $(r.unknowns) MNA unknowns → PRIMA order $(r.order) ",
        "($(r.passivity), validation $(r.validation)), reduction $(round(r.reduction_time; digits=2)) s")
    println("max relative error: AC (off-grid) $(round(r.ac_error; sigdigits=2)), TD center node $(round(r.td_error; sigdigits=2))")
    println("TD $(r.steps) output points: full sparse MNA $(round(r.t_full * 1e3; digits=2)) ms, reduced ",
        "$(round(r.t_reduced * 1e3; digits=3)) ms ($(round(r.t_full / r.t_reduced; digits=1))×)")
end
