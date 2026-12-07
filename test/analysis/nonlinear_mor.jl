using SparseArrays

# Varactor-loaded LC line cell (`stages` R-L-C/D stages) repeated `cells` times.
function _mor_deck(cells; stages=6, model="dvar", varactor=true)
    io = IOBuffer()
    println(io, "* repeated nonlinear cells")
    println(io, ".subckt cell a b")
    prev = "a"
    for k in 1:stages
        node = k == stages ? "b" : "n$k"
        println(io, "R$k $prev m$k 0.5")
        println(io, "L$k m$k $node 2n")
        varactor && println(io, "D$k 0 $node $model")
        println(io, "C$k $node 0 0.2p")
        prev = node
    end
    println(io, ".ends cell")
    println(io, ".subckt other a b")
    println(io, "R1 a b 10")
    println(io, "D1 0 b $model")
    println(io, ".ends other")
    println(io, ".model dvar D(IS=1e-15 N=1 CJO=1p VJ=0.7 M=0.5)")
    println(io, "V1 in 0 SIN(1 0.6 200e6)")
    println(io, "RS in p0 50")
    for k in 1:cells
        println(io, "X$k p$(k-1) p$k cell")
    end
    println(io, "XO p$cells q other")
    println(io, "RL q 0 50")
    println(io, ".end")
    return String(take!(io))
end
_mor_compile(cells; kwargs...) = spice_compile(spice_circuit(parse_spice(_mor_deck(cells; kwargs...))))

@testset "Nonlinear MOR of repeated subcircuits (POD + ECSW)" begin
    train = _mor_compile(2)
    times = collect(range(0, 12e-9; length=241))
    training = [solve_transient(train, times; waveforms=Dict("v1" => SinusoidalSource(0.6, 200e6; offset=1.0))),
        solve_transient(train, times; waveforms=Dict("v1" => SinusoidalSource(0.8, 330e6; offset=1.2)))]

    @testset "options and instance discovery" begin
        @test_throws ArgumentError SubcircuitReductionOptions(pod_rtol=0)
        @test_throws ArgumentError SubcircuitReductionOptions(sampling_rtol=1)
        @test_throws ArgumentError SubcircuitReductionOptions(max_order=0)
        @test_throws ArgumentError SubcircuitReductionOptions(max_samples=0)
        @test_throws ArgumentError SubcircuitReductionOptions(snapshot_stride=0)
        data = subcircuit_snapshots(train, training, ["x1", "x2"]; stride=2)
        @test length(data.keys) == size(data.snapshots, 1) == 17      # 5 n + 6 m nodes + 6 L currents
        @test all(k -> occursin("•", k), data.keys)
        @test length(data.device_keys) == 5                           # D6 sits on the port node
        @test size(data.snapshots, 2) == 2 * 2 * length(1:2:length(times))
        @test_throws ArgumentError subcircuit_snapshots(train, training, ["x7"])
        @test_throws ArgumentError subcircuit_snapshots(train, training, ["x1", "xo"])
        @test_throws ArgumentError subcircuit_snapshots(train, training, ["x1", "x1"])
    end

    @testset "identity projection is the full-order DAE" begin
        ident = reduce_subcircuits(train, nothing)
        @test ident.T == I
        @test ident.metadata.dimension == length(train.unknown_names)
        ev = CircuitDynamics._mor_evaluator(ident)
        reference = NonlinearEvaluator(train)
        rng = MersenneTwister(3)
        for _ in 1:3
            x = 0.5 .+ 0.3 .* randn(rng, length(train.unknown_names))
            CircuitDynamics._mor_evaluate!(ev, x)
            evaluate!(reference, x)
            # Branch-current rows are negated (passive Galerkin form).
            s = CircuitDynamics._mor_row_signs(train)
            @test ev.q ≈ s .* reference.q rtol = 1e-14 atol = 1e-30
            @test ev.f ≈ s .* reference.f rtol = 1e-14 atol = 1e-30
            @test Matrix(ev.df) ≈ Diagonal(s) * Matrix(reference.df) rtol = 1e-14 atol = 1e-30
            @test Matrix(ev.dq) ≈ Diagonal(s) * Matrix(reference.dq) rtol = 1e-14 atol = 1e-30
        end
        @test_throws ArgumentError reduce_subcircuits(train, nothing; instances=["x1"])
        # Same integrator vs the adaptive full-order TD at tight tolerances.
        drive = Dict("v1" => SinusoidalSource(0.6, 200e6; offset=1.0))
        full = solve_transient(train, times; waveforms=drive, reltol=1e-6, maxstep=1e-11)
        run = solve_transient(ident, times; waveforms=drive, maxstep=1e-11)
        check = validate_subcircuit_reduction(full, run; nodes=["p0", "p1", "p2", "x1:n3"], rtol=2e-3)
        @test check.passed
        @test run.metadata.jacobian_factorizations < run.steps
    end

    options = SubcircuitReductionOptions(pod_rtol=1e-4, sampling_rtol=1e-3)
    model = train_subcircuit_reduction(train, training; instances=["x1", "x2"], options)
    pod = train_subcircuit_reduction(train, training; instances=["x1", "x2"],
        options=SubcircuitReductionOptions(pod_rtol=1e-4, hyperreduce=false))

    @testset "training reports" begin
        m = model.metadata
        @test 1 <= m.order < m.interior_unknowns
        @test m.pod_error <= 1e-4
        @test m.projection_error <= 1e-3
        @test m.sampling_error <= 1e-3
        @test 1 <= m.sampled_devices < m.devices
        @test all(>(0), model.weights)
        @test length(model.sampled) == length(model.weights) == m.sampled_devices
        @test model.basis * model.projector * model.basis ≈ model.basis rtol = 1e-10
        @test m.training_instances == ["x1", "x2"]
        @test pod.metadata.sampled_devices == pod.metadata.devices && all(==(1), pod.weights)
        @test size(pod.basis) == size(model.basis)
        @test occursin("order", sprint(show, model))
        small = train_subcircuit_reduction(train, training; instances=["x1"],
            options=SubcircuitReductionOptions(max_order=2, max_samples=2))
        @test size(small.basis, 2) == 2
        @test length(small.sampled) <= 2
    end

    @testset "held-out validation on a longer chain" begin
        target = _mor_compile(6)
        heldout = collect(range(0, 16e-9; length=321))
        drive = Dict("v1" => SinusoidalSource(0.7, 260e6; offset=1.1))
        instances = ["x$k" for k in 1:6]
        ident = reduce_subcircuits(target, nothing)
        reduced = reduce_subcircuits(target, model; instances)
        podonly = reduce_subcircuits(target, pod; instances)
        @test reduced.metadata.dimension == length(reduced.exterior) + 6 * size(model.basis, 2)
        @test reduced.metadata.dimension < ident.metadata.dimension / 2
        @test reduced.metadata.devices_evaluated < ident.metadata.devices_evaluated
        @test occursin("reduced instances", sprint(show, reduced))
        reference = solve_transient(ident, heldout; waveforms=drive, maxstep=2.5e-11)
        candidate = solve_transient(reduced, heldout; waveforms=drive, maxstep=2.5e-11)
        candidate_pod = solve_transient(podonly, heldout; waveforms=drive, maxstep=2.5e-11)
        nodes = ["p$k" for k in 0:6]
        report = validate_subcircuit_reduction(reference, candidate; nodes, rtol=0.005, atol=1e-6)
        @test report.passed
        @test all(<=(0.005), report.relative_error)
        @test validate_subcircuit_reduction(reference, candidate_pod; nodes, rtol=0.005).passed
        @test candidate.metadata.device_evaluations < reference.metadata.device_evaluations
        # Interior observables are reconstructed from the basis.
        @test maximum(abs.(node_voltage(candidate, "x3:n2") - node_voltage(reference, "x3:n2"))) <=
            0.01 * maximum(abs, node_voltage(reference, "x3:n2"))
        X = full_state(candidate)
        @test size(X) == (length(target.unknown_names), length(heldout))
        i = findfirst(==("v:p3"), target.unknown_names)
        @test X[i, :] ≈ node_voltage(candidate, "p3")
        @test node_voltage(candidate, "p2", "p3") ≈ node_voltage(candidate, "p2") - node_voltage(candidate, "p3")
        # A failing check is reported, and raised on request.
        strict = validate_subcircuit_reduction(reference, candidate; nodes, rtol=1e-9, atol=0)
        @test !strict.passed
        @test_throws ReductionToleranceError validate_subcircuit_reduction(reference, candidate;
            nodes, rtol=1e-9, atol=0, throw_on_failure=true)
        @test_throws ArgumentError validate_subcircuit_reduction(reference,
            solve_transient(reduced, heldout[1:10]; waveforms=drive); nodes)
        # Mixed chain: only some instances reduced; initial full state projected.
        mixed = reduce_subcircuits(target, model; instances=["x2", "x5"])
        x0 = reference.reduced_state[:, 1]
        run = solve_transient(mixed, heldout; waveforms=drive, maxstep=2.5e-11, initial=x0)
        @test validate_subcircuit_reduction(reference, run; nodes, rtol=0.005).passed
        # Layout checks.
        @test_throws ArgumentError reduce_subcircuits(target, model; instances=["xo"])
        @test_throws ArgumentError reduce_subcircuits(target, model; instances=["x1", "x1"])
        wrong = _mor_compile(2; stages=5)
        @test_throws ArgumentError reduce_subcircuits(wrong, model; instances=["x1"])
        @test_throws ArgumentError solve_transient(reduced, heldout; method=:gear)
        @test_throws DimensionMismatch solve_transient(reduced, heldout; initial=zeros(3))
    end
end

@testset "MetaComponent instances with attached constitutive devices" begin
    registry = load_nonlinear_catalog()
    body = join(["R$k $(k == 1 ? "a" : "n$(k-1)") n$k 20\nC$k n$k 0 1n" for k in 1:12], "\n") * "\nR13 n12 b 20"
    cell = MetaComponent("rccell", ["a", "b"], body)
    function build(cells)
        cards = Any[NetlistElement("v1", :V, "s", "0"; dc=0.5), NetlistElement("rs", :R, "s", "p0"; value=50)]
        devices = ModelInstance[]
        for k in 1:cells
            push!(cards, ComponentInstance("x$k", cell, ["p$(k-1)", "p$k"]))
            for node in ("n3", "n6", "n9")
                push!(devices, instantiate_model(registry, "nonlinear.diode", "xd$(k)$(node)";
                    parameters=Dict("saturation_current" => 1e-12, "thermal_voltage" => 0.025,
                        "capacitance" => 1e-12, "transit_time" => 0.0),
                    ports=Dict("branch" => ("x$k:$node", "0"))))
            end
        end
        push!(cards, NetlistElement("rl", :R, "p$cells", "0"; value=100))
        flat = flatten_netlist(HierarchicalNetlist(cards; components=ComponentLibrary([cell])))
        return compile_nonlinear(ModelAssembly(registry, flat; instances=devices))
    end
    train = build(2)
    times = collect(range(0, 4e-6; length=201))
    training = [solve_transient(train, times; waveforms=Dict("v1" => SinusoidalSource(0.4, 1e6; offset=0.5))),
        solve_transient(train, times; waveforms=Dict("v1" => SinusoidalSource(0.3, 2.5e6; offset=0.6)))]
    # Constitutive-branch current unknowns are projected too; truncating their
    # directions costs accuracy quickly (order 9: 0.5 %), hence the tight POD.
    model = train_subcircuit_reduction(train, training; instances=["x1", "x2"],
        options=SubcircuitReductionOptions(pod_rtol=1e-6, sampling_rtol=1e-3))
    # Device currents (`i:xd…`) are keyed by their device, devices by connectivity.
    @test length(model.keys) == 15 && count(k -> startswith(k, "@"), model.keys) == 3
    @test all(k -> startswith(k, "@v:•:n"), model.device_keys)
    @test size(model.basis, 2) < length(model.keys)
    target = build(4)
    drive = Dict("v1" => SinusoidalSource(0.35, 1.7e6; offset=0.55))
    reference = solve_transient(reduce_subcircuits(target, nothing), times; waveforms=drive)
    candidate = solve_transient(reduce_subcircuits(target, model; instances=["x$k" for k in 1:4]), times;
        waveforms=drive)
    report = validate_subcircuit_reduction(reference, candidate; nodes=["p$k" for k in 0:4], rtol=0.005)
    @test report.passed
end

@testset "PRIMA port blocks (W3-1 adapter)" begin
    # Two-port RC network with V-source ports; port currents probed so the
    # admittance entries are part of the sampled validation.
    function rc_two_port(n)
        elements = NetlistElement[NetlistElement("vp1", :V, "a0", "0"; dc=0, ac=1),
            NetlistElement("vp2", :V, "b", "0"; dc=0, ac=0)]
        for j in 1:n
            push!(elements, NetlistElement("r$j", :R, "a$(j-1)", "a$j"; value=10),
                NetlistElement("c$j", :C, "a$j", "0"; value=1e-12),
                NetlistElement("rg$j", :R, "a$j", "0"; value=1e4))
        end
        push!(elements, NetlistElement("rout", :R, "a$n", "b"; value=25))
        return Netlist(elements)
    end
    net = rc_two_port(60)
    probes = [("current", "vp1"), ("current", "vp2")]
    options = ReductionOptions(rtol=1e-5, atol=1e-12, max_order=40, bandwidth=5e9)
    r = reduce_linear(net; probes, options)
    m = port_block_matrices(r)
    @test m.ports == [("a0", "0"), ("b", "0")]
    @test m.sources == ["vp1", "vp2"]
    @test m.validated
    @test m.passivity == :passive
    @test size(m.E) == size(m.A) == (m.order, m.order)
    @test size(m.B) == (m.order, 2) && size(m.C) == (2, m.order) && m.D == zeros(2, 2)
    @test m.C == transpose(m.B)
    # Exact port admittance of the full network: column k = currents into the
    # network at the ports with port k driven by 1 V, the other shorted.
    Yblock(f) = m.C * ((2pi * im * f * m.E - m.A) \ m.B) + m.D
    for f in (0.0, 1e7, 1e8, 1e9, 5e9)
        Y = zeros(ComplexF64, 2, 2)
        for (k, (name, other)) in enumerate((("vp1", "vp2"), ("vp2", "vp1")))
            drive = Netlist([e.name == name ? NetlistElement(e.name, :V, e.positive, e.negative; dc=1, ac=1) :
                e.name == other ? NetlistElement(e.name, :V, e.positive, e.negative; dc=0, ac=0) : e
                for e in net.elements])
            result = f == 0 ? solve_dc(compile_netlist(drive)) : solve_ac(compile_netlist(drive), Frequency([f]))
            for (j, port) in enumerate(("vp1", "vp2"))
                # SPICE branch current flows into the source's positive terminal.
                Y[j, k] = -only(branch_current(result, port))
            end
        end
        @test Yblock(f) ≈ Y rtol = 1e-4
    end
    # Passive (positive-real) on samples: Hermitian part of Y is PSD.
    for f in (1e6, 1e8, 1e9, 1e10)
        Y = Yblock(f)
        @test eigmin(Hermitian((Y + Y') / 2)) >= -1e-9 * opnorm(Y)
    end
    # Unvalidated admittance (port currents not probed) is reported.
    @test !port_block_matrices(reduce_linear(net; probes=[("voltage", "a30", "0")], options)).validated
    # Current-source inputs are not ports.
    bad = Netlist(vcat(net.elements, [NetlistElement("ix", :I, "a10", "0"; dc=0)]))
    @test_throws ArgumentError port_block_matrices(reduce_linear(bad; probes, options))
    if isdefined(CircuitDynamics, :LinearStateSpaceBlock) && isdefined(CircuitDynamics, :state_space_instance) &&
            isdefined(CircuitDynamics, :port_block)
        block = CircuitDynamics.port_block(r)
        @test block isa CircuitDynamics.LinearStateSpaceBlock
        if isdefined(CircuitDynamics, :block_admittance)
            for f in (0.0, 1e8, 1e9)
                @test CircuitDynamics.block_admittance(block, f) ≈ Yblock(f) rtol = 1e-6
            end
        end
        # The reduced block inside a nonlinear circuit matches the full network.
        registry = load_nonlinear_catalog()
        diode = instantiate_model(registry, "nonlinear.diode", "xd";
            parameters=Dict("saturation_current" => 1e-12, "thermal_voltage" => 0.025),
            ports=Dict("branch" => ("a0", "0")))
        drive = [NetlistElement("v1", :V, "s", "0"; waveform=SinusoidalSource(1.0, 1e8)),
            NetlistElement("rs", :R, "s", "a0"; value=50), NetlistElement("rb", :R, "b", "0"; value=1e9)]
        inst = port_block_instance("xblk", r; ports=[("a0", "0"), ("b", "0")])
        reduced = compile_nonlinear(ModelAssembly(registry, Netlist(drive); instances=[inst, diode]))
        fullnet = Netlist(vcat(drive, filter(e -> e.kind != :V, net.elements)))
        fullc = compile_nonlinear(ModelAssembly(registry, fullnet; instances=[diode]))
        times = range(0, 2e-8; length=201)
        # Tight TD tolerances: at the default reltol the two adaptive runs differ
        # by their own integration error (~7 mV), not by the reduction.
        a = solve_transient(fullc, times; reltol=1e-5)
        b = solve_transient(reduced, times; reltol=1e-5)
        @test maximum(abs.(node_voltage(a, "a0") - node_voltage(b, "a0"))) <= 5e-4
    else
        @test_throws ArgumentError port_block_instance("xblk", r)
    end
end
