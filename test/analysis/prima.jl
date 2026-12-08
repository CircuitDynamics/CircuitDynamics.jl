using SparseArrays
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

function _prima_test_mesh(side; r=1.0, c=1e-13, rs=10.0)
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
        push!(elements, NetlistElement("v$k", :V, "s$k", "0"; dc=0.1 * k, ac=1, waveform=pulse),
            NetlistElement("rs$k", :R, "s$k", node(i, j); value=rs))
    end
    push!(elements, NetlistElement("i1", :I, node(side ÷ 2, side ÷ 2), "0"; dc=1e-3, ac=0.01),
        NetlistElement("rleak", :R, node(side ÷ 2, side ÷ 2), "0"; value=1e4))
    probes = vcat([("voltage", node(i, j), "0") for (i, j) in ports],
        [("voltage", node(side ÷ 2, side ÷ 2), "0"), ("current", "rs1"), ("current", "v2")])
    return Netlist(elements), probes
end

_prima_probe(result, p) = p[1] == "voltage" ? node_voltage(result, p[2], p[3]) : branch_current(result, p[2])

function _prima_best_time(f; samples=3)
    f()
    return minimum(@elapsed(f()) for _ in 1:samples)
end

@testset "PRIMA/SPRIM linear reduction" begin
    @testset "RC mesh with four driven ports: AC, DC, passivity" begin
        netlist, probes = _prima_test_mesh(30)
        circuit = compile_netlist(netlist)
        options = ReductionOptions(rtol=1e-4, atol=1e-10, bandwidth=2e9, max_order=80, validation_points=12)
        reduced = reduce_linear(circuit; probes, options)
        m = reduced.metadata
        @test m.validation_status == :passed
        @test m.validation_ratio <= 1
        @test m.order <= 80 && m.order < m.full_dimension / 10
        @test m.inputs == 5 && m.outputs == length(probes)
        @test m.passivity_status == :passive
        @test 0.0 in m.expansion_points
        @test reduced.basis === nothing
        @test occursin("order", sprint(show, reduced))
        check = passivity_check(reduced)
        @test check.passive && check.structure && check.sampled
        @test passivity_check(reduced; frequencies=[1e3, 3.3e8, 5e9, 1e11]).passive
        @test minimum(eigvals(Symmetric(reduced.C))) >= -1e-9 * opnorm(reduced.C, 1)
        # Off-grid AC accuracy, every probe, all sources active.
        fresh = Frequency(collect(range(2e9 / 37, 2e9; length=9)))
        exact, approx = solve_ac(circuit, fresh), solve_ac(reduced, fresh)
        for p in probes
            a, b = _prima_probe(exact, p), _prima_probe(approx, p)
            @test maximum(abs.(a - b)) <= 10 * options.rtol * maximum(abs.(a)) + options.atol
        end
        # Transfer entries on the validation grid satisfy the stated criterion.
        H = reduced_transfer(reduced, m.frequencies)
        @test size(H) == (length(probes), 5, length(m.frequencies))
        @test td_transfer(reduced, m.frequencies) == H
        # DC is an expansion point (moment matched): exact to roundoff.
        dc_full, dc_red = solve_dc(circuit), solve_dc(reduced)
        for p in probes
            @test _prima_probe(dc_red, p) ≈ _prima_probe(dc_full, p) rtol=1e-8
        end
        @test node_voltage(dc_red, "0", probes[1][2]) == -node_voltage(dc_red, probes[1][2])
        @test_throws ArgumentError node_voltage(dc_red, "g3_3")
        @test_throws ArgumentError branch_current(dc_red, "rx1_1")
        # SPRIM keeps the 2x2 MNA block structure (zero branch-branch G block).
        sprim = reduce_linear(netlist; probes, options, method=:sprim, keep_basis=true)
        k = sprim.metadata.node_block
        @test sprim.metadata.method == :sprim && k !== nothing && k < sprim.metadata.order
        @test norm(sprim.G[k+1:end, k+1:end]) == 0
        @test norm(sprim.C[1:k, k+1:end]) == 0
        @test sprim.basis isa Matrix && size(sprim.basis) == (m.full_dimension, sprim.metadata.order)
        @test passivity_check(sprim).passive
        @test maximum(abs.(_prima_probe(solve_ac(sprim, fresh), probes[5]) - _prima_probe(exact, probes[5]))) <=
            10 * options.rtol * maximum(abs.(_prima_probe(exact, probes[5])))
    end

    @testset "Transient waveforms and speed against the full sparse solver" begin
        netlist, probes = _prima_test_mesh(80)
        circuit = compile_netlist(netlist)
        options = ReductionOptions(rtol=1e-3, atol=1e-9, bandwidth=2e9, max_order=64, validation_points=10)
        reduced = reduce_linear(circuit; probes, options)
        times = range(0, 10e-9; length=101)
        full_model = compile_td(netlist; probes=probes[1:6], mode=TD())
        full = solve_transient(full_model, times; save_state=false)
        red = solve_transient(reduced, times; save_state=false)
        @test red isa ReducedTransientResult
        @test full.steps == red.steps
        for (j, p) in enumerate(probes[1:6])
            a, b = full.outputs[j, :], _prima_probe(red, p)
            @test maximum(abs.(a - b)) <= 2e-3 * maximum(abs.(a))
        end
        mna = solve_transient(circuit, times)
        center = probes[5][2]
        @test maximum(abs.(node_voltage(mna, center) - node_voltage(red, center))) <=
            2e-3 * maximum(abs.(node_voltage(mna, center)))
        @test branch_current(red, "v2") ≈ branch_current(mna, "v2") rtol=5e-3 atol=1e-6
        @test all(>=(0), red.stored_energy)
        if timing_tests_enabled()
            t_full = _prima_best_time(() -> solve_transient(full_model, times; save_state=false))
            t_red = _prima_best_time(() -> solve_transient(reduced, times; save_state=false))
            @test t_full / t_red >= 20
        end
        # Explicit initial state and source overrides follow the TD model rules.
        zero = solve_transient(reduced, times; initial=:zero, waveforms=Dict("i1" => 0.0, "v1" => 0.0,
            "v2" => 0.0, "v3" => 0.0, "v4" => 0.0))
        @test maximum(abs, zero.outputs) == 0
        @test_throws ArgumentError solve_transient(reduced, times; waveforms=Dict("vx" => 1.0))
    end

    @testset "RLC line with inductor branches" begin
        elements = NetlistElement[NetlistElement("v1", :V, "in", "0"; ac=1, waveform=PulseSource(0, 1, 0, 1e-10, 1e-10, 2e-9, 1e-8)),
            NetlistElement("rs", :R, "in", "n0"; value=50)]
        for j in 1:200
            push!(elements, NetlistElement("l$j", :L, "n$(j-1)", "n$j"; value=2.5e-10),
                NetlistElement("c$j", :C, "n$j", "0"; value=1e-13))
        end
        push!(elements, NetlistElement("rl", :R, "n200", "0"; value=50))
        netlist = Netlist(elements)
        probes = [("voltage", "n200", "0"), ("current", "l100"), ("current", "rl")]
        options = ReductionOptions(rtol=1e-3, atol=1e-8, bandwidth=2e9, max_order=96, validation_points=24)
        reduced = reduce_linear(netlist; probes, options)
        @test reduced.metadata.passivity_status == :passive
        @test reduced.metadata.order < 96
        frequency = Frequency(collect(range(1e7, 2e9; length=13)))
        exact = solve_ac(compile_netlist(netlist), frequency)
        approx = solve_ac(reduced, frequency)
        @test maximum(abs.(node_voltage(exact, "n200") - node_voltage(approx, "n200"))) <=
            1e-2 * maximum(abs.(node_voltage(exact, "n200")))
        @test branch_current(approx, "rl") ≈ node_voltage(approx, "n200") ./ 50 rtol=1e-6
        sprim = reduce_linear(netlist; probes, options, method=:sprim)
        k = sprim.metadata.node_block
        @test norm(sprim.G[k+1:end, k+1:end]) == 0
        @test passivity_check(sprim).passive
    end

    @testset "Validation, errors and policy" begin
        netlist, probes = _prima_test_mesh(12)
        @test_throws ReductionToleranceError reduce_linear(netlist; probes,
            options=ReductionOptions(rtol=1e-10, atol=1e-16, bandwidth=1e10, max_order=4))
        @test_throws ArgumentError reduce_linear(netlist; probes, method=:balanced)
        @test_throws ArgumentError reduce_linear(netlist; probes=[("current", "c1_1")])
        @test_throws ArgumentError reduce_linear(netlist; probes=[("voltage", "nowhere", "0")])
        @test_throws ArgumentError reduce_linear(netlist; probes, expansion_points=Float64[])
        @test_throws ArgumentError reduce_linear(netlist; probes, expansion_points=[-1.0])
        @test_throws ArgumentError reduce_linear(netlist; probes, expansion_points=[1e9, 1e9])
        @test_throws ArgumentError reduce_linear(parse_netlist("R1 a 0 10\nC1 a 0 1p"); probes=[("voltage", "a", "0")])
        @test_throws ArgumentError reduce_linear(42; probes)
        # Explicit expansion points and text input.
        text = "V1 s 0 DC 1 AC 1\nR1 s a 10\nC1 a 0 1p\nR2 a b 10\nC2 b 0 1p\nR3 b 0 100"
        small = reduce_linear(text; probes=[("voltage", "b", "0")], expansion_points=[0.0, 1e10],
            options=ReductionOptions(rtol=1e-6, atol=1e-12, bandwidth=1e10, max_order=4))
        @test small.metadata.expansion_points == [0.0, 1e10]
        @test only(solve_dc(small).outputs) ≈ 100 / 120 rtol=1e-12
        # A capacitor-only node makes K singular at s0 = 0: a small shift is used.
        floating = "I1 0 a DC 0 AC 1\nC1 a 0 1p\nR1 a b 10\nC2 b 0 1p"
        shifted = reduce_linear(floating; probes=[("voltage", "b", "0")],
            options=ReductionOptions(rtol=1e-6, atol=1e-12, bandwidth=1e10, max_order=4))
        @test !(0.0 in shifted.metadata.expansion_points)
        @test shifted.metadata.validation_status == :passed
        error = PassivityError("example", -1.0)
        @test occursin("example", sprint(showerror, error))
    end

    @testset "Sparse ReducedTD corrector beyond the former 512-coordinate limit" begin
        registry = load_nonlinear_catalog()
        elements = NetlistElement[NetlistElement("v1", :V, "s", "0"; dc=0.2),
            NetlistElement("rs", :R, "s", "a0"; value=100)]
        for j in 1:600
            push!(elements, NetlistElement("r$j", :R, "a$(j-1)", "a$j"; value=1),
                NetlistElement("c$j", :C, "a$j", "0"; value=1e-9))
        end
        push!(elements, NetlistElement("rl", :R, "a600", "0"; value=1000))
        base = Netlist(filter(e -> e.name != "c300", elements))
        diode = instantiate_model(registry, "nonlinear.diode", "xd";
            parameters=Dict("saturation_current" => 1e-6, "thermal_voltage" => 0.1,
                "capacitance" => 1e-9, "transit_time" => 1e-6),
            ports=Dict("branch" => ("a300", "0")))
        assembly = ModelAssembly(registry, base; instances=[diode])
        probes = [("voltage", "a300", "0"), ("voltage", "a600", "0"), ("current", "xd")]
        full = compile_td(assembly; probes)
        @test full.metadata.dimension > 512
        @test full.K isa SparseMatrixCSC && full.M isa SparseMatrixCSC
        @test only(full.devices).map isa SparseMatrixCSC
        reduced = compile_reduced_td(assembly; probes,
            options=ReductionOptions(bandwidth=1e6, max_order=48, rtol=1e-3, atol=1e-8))
        @test reduced.metadata.reduced_state_count < full.metadata.full_state_count
        times = range(0, 2e-5; length=41)
        laws = Dict("v1" => SinusoidalSource(0.1, 1e5; offset=0.2))
        f = solve_transient(full, times; waveforms=laws, maxstep=2.5e-7)
        r = solve_transient(reduced, times; waveforms=laws, maxstep=2.5e-7)
        @test f.metadata.corrector == :sparse_newton_klu
        @test f.metadata.jacobian_factorizations > 0
        @test f.metadata.device_evaluations > f.steps
        @test maximum(abs.(node_voltage(f, "a300") - node_voltage(r, "a300"))) < 1e-4
        reference = solve_transient(compile_models(assembly), times; waveforms=laws, maxstep=2.5e-7,
            adaptive=false)
        @test maximum(abs.(node_voltage(reference, "a300") - node_voltage(f, "a300"))) < 1e-6
        @test maximum(abs.(branch_current(reference, "xd") - branch_current(f, "xd"))) < 1e-8
        linear = solve_transient(compile_td(base; probes=probes[1:2]), times; waveforms=laws)
        @test linear.metadata.corrector == :linear_factor_reuse
    end
end
