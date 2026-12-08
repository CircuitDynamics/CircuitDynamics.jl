using Test
using LinearAlgebra
using Random
using SparseArrays
using CircuitDynamics

# Linear state-space blocks stamped into the nonlinear DAE.

const _SSB_FIXTURE = joinpath(@__DIR__, "..", "fixtures", "lowpass_filter.s2p")

_ssb_diode(node; capacitance=1e-13, transit_time=1e-11) = instantiate_model(load_nonlinear_catalog(),
    "nonlinear.diode", "xd"; parameters=Dict("saturation_current" => 1e-14, "thermal_voltage" => 0.02585,
        "capacitance" => capacitance, "transit_time" => transit_time), ports=Dict("branch" => (node, "0")))

_ssb_compile(text, instances...) = compile_models(ModelAssembly(load_nonlinear_catalog(), parse_netlist(text);
    instances=collect(instances)))

# Series R–C to ground as a one-port block: C ẋ = (v - x)/R, i = (v - x)/R.
_ssb_series_rc(R, C) = LinearStateSpaceBlock(fill(C, 1, 1), fill(-1 / R, 1, 1), fill(1 / R, 1, 1),
    fill(-1 / R, 1, 1), fill(1 / R, 1, 1); passive=true, name="rc")

# Gaussian pulse response by inverse Fourier sums of a voltage transfer H(f).
function _ssb_ifft(H, frequencies, times, τ, t0)
    df = frequencies[2] - frequencies[1]
    G(f) = τ * sqrt(pi) * exp(-(pi * f * τ)^2) * cis(-2pi * f * t0)
    terms = [(k == 1 ? 0.5 : 1.0) * H[k] * G(frequencies[k]) for k in eachindex(frequencies)]
    return [2df * sum(real(terms[k] * cis(2pi * frequencies[k] * t)) for k in eachindex(frequencies)) for t in times]
end

# Through transfer V(b)/V(s) of a two-port admittance between 50 Ω source and load.
function _ssb_through(Y; rs=50.0, rl=50.0)
    x = (Y + Diagonal([1 / rs, 1 / rl])) \ [1 / rs, 0]
    return x[2]
end

@testset "Linear state-space blocks in the nonlinear DAE" begin
    @testset "Validation, flags and admittance" begin
        R, C = 2e3, 1e-9
        b = _ssb_series_rc(R, C)
        @test nports(b) == 1 && b.stable === true && b.passive === true
        @test occursin("1 ports, 1 states", sprint(show, b))
        for f in (0.0, 1e3, 1e5, 1e7)
            @test block_admittance(b, f)[1] ≈ (f == 0 ? 0.0 : 1 / (R + 1 / (2pi * im * f * C))) atol=1e-15
        end
        # E = I, D-only (n = 0) blocks and default terminals
        g = LinearStateSpaceBlock(zeros(0, 0), zeros(0, 0), zeros(0, 2), zeros(2, 0), [1e-3 -1e-3; -1e-3 1e-3];
            terminals=["a", ("b", "c")])
        @test g.terminals == [("a", "0"), ("b", "c")] && block_admittance(g, 5.0) == ComplexF64[1e-3 -1e-3; -1e-3 1e-3]
        @test LinearStateSpaceBlock(I, fill(-1.0, 1, 1), ones(1, 1), ones(1, 1), zeros(1, 1)).E == ones(1, 1)
        # Typed errors: sizes, non-real, nonfinite, singular pencil, no ports
        @test_throws DimensionMismatch LinearStateSpaceBlock(I, -ones(2, 2), ones(1, 1), ones(1, 2), zeros(1, 1))
        @test_throws DimensionMismatch LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(2, 1), zeros(1, 1))
        @test_throws ArgumentError LinearStateSpaceBlock(I, fill(-1.0 + 1im, 1, 1), ones(1, 1), ones(1, 1), zeros(1, 1))
        @test_throws ArgumentError LinearStateSpaceBlock(I, fill(NaN, 1, 1), ones(1, 1), ones(1, 1), zeros(1, 1))
        # Resonators as blocks: series R–L–C one-port, states (i, v_C), E = diag(L, C)
        for model in (SeriesRLC(5.0, 1e-6, 1e-9), SeriesRLC(0.0, 1e-6, 1e-9))
            rl, ll, cl = model.resistance, model.inductance, model.capacitance
            rlc = LinearStateSpaceBlock([ll 0.0; 0.0 cl], [-rl -1.0; 1.0 0.0], reshape([1.0, 0.0], 2, 1),
                [1.0 0.0], zeros(1, 1); energy=rl == 0 ? :lossless : :passive)
            @test rlc.regular && rlc.stable === true                    # lossless: marginal poles accepted
            for f in (1e3, 1e6, 4.9e6, 2e7)
                @test block_admittance(rlc, f)[1] ≈ rlc_admittance(model, f) rtol=1e-10
            end
            @test block_admittance(rlc, 0.0)[1] == 0
        end
        # Singular pencils are implicit relations (no admittance), flagged and kept.
        implicit = LinearStateSpaceBlock(zeros(2, 2), [1.0 1.0; 1.0 1.0], ones(2, 1), ones(1, 2), zeros(1, 1))
        @test implicit.regular === false && implicit.stable === nothing
        @test occursin("singular pencil", sprint(show, implicit))
        @test_throws ArgumentError block_admittance(implicit, 1.0)
        # Energy contracts
        @test b.energy === :passive && LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1)).energy === :unverified
        lossless = LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1); energy=:lossless)
        @test lossless.passive === true
        @test_throws ArgumentError LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1); energy=:magic)
        @test_throws ArgumentError LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1);
            energy=:external, passive=true)
        @test_throws ArgumentError LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1);
            energy=:passive, passive=false)
        @test state_space_instance("xl", lossless; ports=["a"]).reservoir === nothing
        @test_throws ArgumentError LinearStateSpaceBlock(I, zeros(0, 0), zeros(0, 0), zeros(0, 0), zeros(0, 0))
        @test_throws ArgumentError LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1);
            check_stability=:sometimes)
        # Stability: right-half-plane poles are flagged and rejected unless allowed;
        # marginal poles (series capacitor: E ẋ = v, i = ẋ·C is realized as a pole at 0) are stable.
        unstable = LinearStateSpaceBlock(I, fill(1e3, 1, 1), ones(1, 1), ones(1, 1), zeros(1, 1))
        @test unstable.stable === false
        @test_throws ArgumentError state_space_instance("xu", unstable; ports=["a"])
        @test state_space_instance("xu", unstable; ports=["a"], allow_unstable=true).name == "xu"
        @test LinearStateSpaceBlock(I, zeros(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1)).stable === true
        @test LinearStateSpaceBlock(I, fill(1e3, 1, 1), ones(1, 1), ones(1, 1), zeros(1, 1);
            check_stability=false).stable === nothing
        @test_throws ArgumentError block_admittance(LinearStateSpaceBlock(I, zeros(1, 1), ones(1, 1), ones(1, 1),
            zeros(1, 1)), 0.0)
        # Port binding
        @test_throws ArgumentError state_space_instance("xb", b)                       # no default terminals
        @test_throws DimensionMismatch state_space_instance("xb", b; ports=["a", "b"])
        @test_throws ArgumentError state_space_instance("xb", b; ports=[("a", "a")])
        @test_throws ArgumentError state_space_instance("xb", b; ports=[("#time", "0")])
        @test_throws ArgumentError state_space_instance("bad", b; ports=["a"])          # instance names start with x
        inst = state_space_instance("XB", b; ports=["a" => "m"])
        @test inst.name == "xb" && inst.terminals == ["a", "m"] && inst.reservoir === nothing
        @test state_space_instance("xq", LinearStateSpaceBlock(I, -ones(1, 1), ones(1, 1), ones(1, 1),
            zeros(1, 1)); ports=["a"]).reservoir == "xq"                              # unverified energy
    end

    @testset "RF catalog multiports (power-wave realizations) as blocks" begin
        registry = load_model_catalog()
        two(id, name; kw...) = instantiate_model(registry, id, name; ports=Dict("input" => ("a", "0"),
            "output" => ("b", "0")), kw...)
        drive = "V1 s 0 DC 1 AC 1\nRS s a 50\nRL b 0 50"
        dae(inst) = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(drive);
            instances=[state_space_instance(inst)]))
        frequencies = Frequency([0.0, 1e5, 1e6, 1e7])
        reference(implementation, f, ports) = block_admittance(LinearBlock(implementation, ports), f)
        # Matched attenuators: D-only block (a = 0.5), descriptor (a = 0.95), exact thru (a = 1)
        for amplitude in (0.5, 0.95)
            inst = two("rf.attenuator", "xatt"; parameters=Dict("amplitude" => amplitude))
            blk = LinearStateSpaceBlock(inst.implementation)
            @test blk.regular && blk.energy === :passive && size(blk.A, 1) == (amplitude == 0.5 ? 0 : 2)
            @test block_admittance(blk, 1e6) ≈ reference(inst.implementation, 1e6, ["a", "b"]) rtol=1e-12
            c = dae(inst)
            op = solve_dc(c)
            @test node_voltage(op, "a") ≈ 0.5 rtol=1e-12
            @test node_voltage(op, "b") ≈ amplitude / 2 rtol=1e-12
        end
        thru = two("rf.attenuator", "xthru"; parameters=Dict("amplitude" => 1.0))
        tblk = LinearStateSpaceBlock(thru.implementation)
        @test !tblk.regular && tblk.energy === :lossless
        c = dae(thru)
        op = solve_dc(c)
        @test node_voltage(op, "a") ≈ 0.5 rtol=1e-12
        @test node_voltage(op, "b") ≈ 0.5 rtol=1e-12
        @test device_currents(c, "xthru", op.state) ≈ [0.01, -0.01, -0.01, 0.01] rtol=1e-12
        @test node_voltage(solve_ac(c, frequencies; operating_point=op), "b") ≈ fill(0.5, 4) rtol=1e-12
        # Unilateral low-pass amplifier (external energy): V(b) = g·pole/(s+pole)·V1/2
        g, pole = 3.0, 2pi * 1e6
        amp = two("rf.amplifier.lowpass", "xamp"; parameters=Dict("gain" => g, "pole" => pole), reservoir="xamp")
        ablk = LinearStateSpaceBlock(amp.implementation)
        @test ablk.energy === :external && ablk.stable === true
        ca = dae(amp)
        @test only(ca.devices).instance.reservoir == "xamp"
        opa = solve_dc(ca)
        @test node_voltage(opa, "b") ≈ g / 2 rtol=1e-12
        ac = solve_ac(ca, frequencies; operating_point=opa)
        @test node_voltage(ac, "b") ≈ [g * pole / (2pi * im * f + pole) / 2 for f in frequencies.hz] rtol=1e-12
        cl = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(drive)))
        acl = solve_ac(cl, frequencies; operating_point=:auto, linear_blocks=[LinearBlock(amp.implementation, ["a", "b"])])
        @test node_voltage(ac, "b") ≈ node_voltage(acl, "b") rtol=1e-12
        T = collect(range(0, 2e-6; length=101))
        step = solve_transient(ca, T; waveforms=Dict("v1" => PulseSource(0, 1, 0, 1e-12, 1e-12, 1, 2)),
            reltol=1e-6, trtol=1)
        @test maximum(abs, node_voltage(step, "b")[2:end] - g / 2 .* (1 .- exp.(-pole .* T[2:end]))) <= 1e-4
        # Circulators: drive port 1, matched ports 2 and 3
        three(id, name; kw...) = instantiate_model(registry, id, name; ports=Dict("p1" => ("a", "0"),
            "p2" => ("b", "0"), "p3" => ("d", "0")), kw...)
        cdrive = drive * "\nR3 d 0 50"
        for (id, response) in (("rf.circulator", f -> 1.0), ("rf.circulator.lowpass", f -> 0.8 * pole / (2pi * im * f + pole)))
            inst = three(id, "xcirc"; parameters=id == "rf.circulator" ? Dict{String,Any}() :
                Dict{String,Any}("pole" => pole, "amplitude" => 0.8))
            blk = LinearStateSpaceBlock(inst.implementation)
            @test blk.regular && blk.passive === true
            @test block_admittance(blk, 3e5) ≈ reference(inst.implementation, 3e5, ["a", "b", "d"]) rtol=1e-12
            cc = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(cdrive); instances=[state_space_instance(inst)]))
            acc = solve_ac(cc, frequencies; operating_point=solve_dc(cc))
            @test node_voltage(acc, "b") ≈ [response(f) / 2 for f in frequencies.hz] rtol=1e-12
            @test maximum(abs, node_voltage(acc, "d")) <= 1e-12
        end
        @test_throws ArgumentError state_space_instance(instantiate_model(load_nonlinear_catalog(), "nonlinear.diode",
            "xd"; ports=Dict("branch" => ("a", "0"))))
    end

    @testset "Series R–C block equals the netlist in DC, AC, TD, HB and sweeps" begin
        R, C = 2e3, 1e-9
        source = "V1 s 0 DC 1 AC 1 PULSE(0 1 1u 10n 10n 5u 20u)\nR1 s a 1k"
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(source);
            instances=[state_space_instance("xb", _ssb_series_rc(R, C); ports=["a"])]))
        full = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(source * "\nR2 a m 2k\nC2 m 0 1n")))
        @test c isa CircuitDAE
        @test c.unknown_names == ["v:s", "v:a", "i:v1", "xb.x1"]
        @test c.storage_names == ["xb.x1"] && c.unknown_units[end] == :volt
        op, opf = solve_dc(c), solve_dc(full)
        @test node_voltage(op, "a") ≈ node_voltage(opf, "a") rtol=1e-12
        @test device_currents(c, "xb", op.state) ≈ [0.0, 0.0] atol=1e-15
        f = Frequency([1e2, 1e5, 3e5, 1e7])
        @test node_voltage(solve_ac(c, f; operating_point=op), "a") ≈
            node_voltage(solve_ac(full, f; operating_point=opf), "a") rtol=1e-12
        T = collect(range(0, 20e-6; length=201))
        r = solve_transient(c, T; reltol=1e-6, trtol=1)
        rf = solve_transient(full, T; reltol=1e-6, trtol=1)
        @test maximum(abs, node_voltage(r, "a") - node_voltage(rf, "a")) <= 2e-5
        # Block terminal currents (into the block) equal the R2–C2 branch current.
        @test maximum(abs, r.currents["xb.p1"] - branch_current(rf, "r2")) <= 2e-8
        @test r.currents["xb.n1"] ≈ -r.currents["xb.p1"]
        # Certified block: storage function P = E (the capacitor energy).
        @test _ssb_series_rc(R, C).storage == fill(C, 1, 1)
        @test r.stored_energy ≈ rf.stored_energy rtol=1e-3 atol=1e-6 * maximum(rf.stored_energy)
        @test energy_terms(r).dissipated ≈ energy_terms(rf).dissipated rtol=1e-3
        # Fixed-step legacy mode of the nonlinear engine
        rl = solve_transient(c, T; adaptive=false, maxstep=2e-8)
        @test maximum(abs, node_voltage(rl, "a") - node_voltage(rf, "a")) <= 1e-4
        # HB (periodic steady state) through the same evaluator
        h = 5
        spectra = Dict("v1" => [0.2, 0.5, 0, 0, 0, 0])
        hb = solve_hb(NonlinearHBProblem(c, 1e5, h; source_spectra=spectra); operating_point=:auto,
            atol=1e-13, rtol=1e-11)
        hbf = solve_hb(NonlinearHBProblem(full, 1e5, h; source_spectra=spectra); operating_point=:auto,
            atol=1e-13, rtol=1e-11)
        @test hb.converged && maximum(abs, node_voltage(hb, "a") - node_voltage(hbf, "a")) <= 1e-12
        # Threaded parameter sweep: one block per point
        values = [1e3, 2e3, 4e3]
        swept = sweep(values; threads=true) do Rv
            cc = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(source);
                instances=[state_space_instance("xb", _ssb_series_rc(Rv, C); ports=["a"])]))
            abs(node_voltage(solve_ac(cc, Frequency([1e5]); operating_point=solve_dc(cc)), "a")[1])
        end
        expected = [abs(inv(1 + 1e3 / (Rv + 1 / (2pi * im * 1e5 * C)))) for Rv in values]
        @test swept ≈ expected rtol=1e-12
        # Also usable as a frequency-domain LinearBlock (HB/AC/DC of nonlinear circuits)
        lb = LinearBlock(_ssb_series_rc(R, C), ["a"])
        @test block_admittance(lb, 1e5) ≈ block_admittance(_ssb_series_rc(R, C), 1e5)
    end

    @testset "Fixed sparse pattern and zero-allocation evaluation" begin
        rng = MersenneTwister(13)
        n = 6
        A = -Matrix(1e6I, n, n) + 1e5 * randn(rng, n, n)
        blk = LinearStateSpaceBlock(I, A, randn(rng, n, 2), randn(rng, 2, n) * 1e-3, 1e-3 * [2.0 -1.0; -1.0 2.0];
            check_stability=true)
        @test blk.stable === true
        c = _ssb_compile("V1 s 0 DC 0.7\nR1 s a 100\nR2 b 0 200", _ssb_diode("b"),
            state_space_instance("xs", blk; ports=["a", "b"]))
        ev = NonlinearEvaluator(c)
        J = jacobian_prototype(ev)
        pattern = (copy(J.colptr), copy(rowvals(J)))
        x = randn(rng, length(c.unknown_names)) .* 0.1
        _ssb_allocations(ev, x, jacobian) = @allocated evaluate!(ev, x; jacobian)
        _ssb_allocations(ev, x, true); _ssb_allocations(ev, x, false)
        @test _ssb_allocations(ev, x, true) == 0
        @test _ssb_allocations(ev, x, false) == 0
        @test (ev.dq.colptr, rowvals(ev.dq)) == pattern && (ev.df.colptr, rowvals(ev.df)) == pattern
        # Block entries are constant stamps: Jacobians are state independent there.
        df1 = copy(nonzeros(ev.df))
        evaluate!(ev, 2 .* x)
        changed = findall(nonzeros(ev.df) .!= df1)
        rows = rowvals(ev.df)[changed]
        diode_rows = Set(findall(n -> startswith(n, "xd") || n in ("kcl:b",), c.row_names))
        @test all(r -> r in diode_rows, rows)
        # The threaded evaluator sees the block as constant stamps too.
        tev = ThreadedEvaluator(NonlinearEvaluator(c); tasks=2)
        evaluate!(tev, x); evaluate!(ev, x)
        @test tev.f == ev.f && tev.q == ev.q && nonzeros(tev.df) == nonzeros(ev.df)
        # The validating public API agrees with the evaluator.
        v = nonlinear_values(c, x)
        evaluate!(ev, x)
        @test v.f ≈ ev.f && v.q ≈ ev.q
        # DC operating point satisfies the assembled equations (block rows included)
        op = solve_dc(c)
        m = length(c.unknown_names)
        @test norm(nonlinear_residual(c, op.state, zeros(m), 0.7 .* c.source_stamps["v1"]), Inf) <= 1e-12
    end

    @testset "Vector-fitted S-parameter filter: TD vs inverse FFT, AC and HB vs LinearBlock" begin
        network = read_touchstone(_SSB_FIXTURE)
        model = vector_fit(network; poles=8)
        @test model.passive === true && model.parameter === :s
        blk = state_space(model; block=true)
        @test blk isa LinearStateSpaceBlock && blk.passive === true && blk.stable === true
        # S(∞) ≈ -1 (shunt capacitance at the ports): descriptor form, port currents algebraic
        @test size(blk.A, 1) == size(state_space(model).A, 1) + 2 && rank(blk.E) == size(state_space(model).A, 1)
        fit_block = LinearBlock(model, ["a", "b"])
        for f in (0.0, 0.3e9, 1.234e9, 3.9e9, 2e10)
            Y = block_admittance(fit_block, f)
            @test norm(block_admittance(blk, f) - Y) <= 1e-12 * norm(Y)
        end
        terminated = "V1 s 0 DC 0 AC 1\nR1 s a 50\nRL b 0 50"
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(terminated);
            instances=[state_space_instance("xf", blk; ports=["a", "b"])]))
        # AC equals the frequency-domain LinearBlock path
        fa = Frequency([1e7, 0.5e9, 1.5e9, 3e9])
        op = solve_dc(c)
        ac = solve_ac(c, fa; operating_point=op)
        cl = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(terminated)))
        acl = solve_ac(cl, fa; operating_point=solve_dc(cl), linear_blocks=[fit_block])
        @test maximum(abs, node_voltage(ac, "b") - node_voltage(acl, "b")) <= 1e-10
        # TD Gaussian-pulse response vs inverse FFT of the rational model and of the data
        τ, t0 = 0.3e-9, 2e-9
        T = collect(range(0, 20e-9; length=801))
        r = solve_transient(c, T; waveforms=Dict("v1" => t -> exp(-((t - t0) / τ)^2)), reltol=1e-6, trtol=1)
        vb = node_voltage(r, "b")
        fm = collect(0:5e6:8e9)
        ref_model = _ssb_ifft([_ssb_through(block_admittance(blk, f)) for f in fm], fm, T, τ, t0)
        Yd = s2y(network)
        ref_data = _ssb_ifft([_ssb_through(Yd[:, :, k]) for k in 1:length(network)], network.frequency.hz, T, τ, t0)
        peak = maximum(abs, ref_model)
        @test peak > 0.4
        @test maximum(abs, ref_model - ref_data) <= 1e-5 * peak       # fit + truncation of the references
        @test maximum(abs, vb - ref_model) <= 3e-4 * peak
        @test maximum(abs, vb - ref_data) <= 3e-4 * peak
        # Y-parameter fit of the same data: E = I realization of state_space(ymodel), exact AC.
        # (Its shunt capacitance is fitted as a huge feedthrough minus a pole near -2e17 rad/s,
        # a numerically ill-conditioned TD realization; the :s fit above is the TD model.)
        ymodel = vector_fit(network; poles=8, parameter=:y)
        yblk = LinearStateSpaceBlock(ymodel)
        @test yblk.E == I && yblk.A == state_space(ymodel).A && yblk.D == ymodel.D
        cy = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(terminated);
            instances=[state_space_instance("xf", yblk; ports=["a", "b"])]))
        acy = solve_ac(cy, fa; operating_point=solve_dc(cy))
        acyl = solve_ac(cl, fa; operating_point=solve_dc(cl), linear_blocks=[LinearBlock(ymodel, ["a", "b"])])
        @test maximum(abs, node_voltage(acy, "b") - node_voltage(acyl, "b")) <= 1e-9
        # Nonlinear HB: rectifying diode in front of the filter, state-space block vs LinearBlock
        f0, h = 0.4e9, 7
        drive = "V1 s 0 DC 0.6\nR1 s a 50\nRL b 0 50"
        spectra = Dict("v1" => vcat([0.6, 0.5], zeros(h - 1)))
        hb_block = solve_hb(NonlinearHBProblem(_ssb_compile(drive, _ssb_diode("a"),
            state_space_instance("xf", blk; ports=["a", "b"])), f0, h; source_spectra=spectra);
            operating_point=:auto, atol=1e-13, rtol=1e-11)
        hb_lb = solve_hb(NonlinearHBProblem(_ssb_compile(drive, _ssb_diode("a")), f0, h; source_spectra=spectra,
            linear_blocks=[fit_block]); operating_point=:auto, atol=1e-13, rtol=1e-11)
        @test hb_block.converged && hb_lb.converged
        vb_hb = node_voltage(hb_block, "b")
        @test abs(vb_hb[3]) > 1e-3                                     # diode harmonics through the filter
        @test maximum(abs, vb_hb - node_voltage(hb_lb, "b")) <= 1e-8 * maximum(abs, vb_hb)
        # Improper models have no block
        @test_throws ArgumentError LinearStateSpaceBlock(RationalModel(ComplexF64[-1.0], ones(ComplexF64, 1, 1, 1),
            zeros(1, 1), ones(1, 1), :y, [50.0], :power, 0.0, nothing, 0.0))
    end

    @testset "Vector fitting with small pole counts (regression: poles=2, 3)" begin
        # Exact low-order admittances: one real pole, one complex pair, both.
        f = Frequency(collect(range(0, 2e4; length=201)))
        s = 2pi * im .* f.hz
        a, σ, ω = 2pi * 3e3, 2pi * 1e3, 2pi * 8e3
        responses = Dict(
            1 => x -> 5e-3 / (x + a) * a + 1e-3,
            2 => x -> (2e-3 * σ * x) / ((x + σ)^2 + ω^2) + 1e-3,
            3 => x -> 5e-3 / (x + a) * a + (2e-3 * σ * x) / ((x + σ)^2 + ω^2) + 1e-3)
        for count in (1, 2, 3)
            data = reshape(ComplexF64[responses[count](x) for x in s], 1, 1, :)
            model = vector_fit(f, data; parameter=:y, poles=count, passivity=false)
            @test sum(p -> isreal(p) ? 1 : 2, model.poles) == count
            @test all(p -> real(p) < 0, model.poles)
            @test model.rms_error < 1e-8 * maximum(abs, data)
            blk = LinearStateSpaceBlock(model)
            @test size(blk.A, 1) == count
            @test block_admittance(blk, 4.321e3) ≈ rational_response(model, 4.321e3) rtol=1e-10
        end
        # Measured two-port data with very few poles: a (coarse) fit, no bounds error.
        network = read_touchstone(_SSB_FIXTURE)
        for count in (1, 2, 3)
            model = vector_fit(network; poles=count)
            @test all(p -> real(p) < 0, model.poles) && isfinite(model.rms_error)
            @test sum(p -> isreal(p) ? 1 : 2, model.poles) == count
        end
    end

    @testset "PRIMA port blocks in a diode circuit equal the full circuit" begin
        N = 40
        lines = String[]
        for k in 1:N
            left, right = k == 1 ? "a" : "n$(k - 1)", k == N ? "b" : "n$k"
            push!(lines, "R$k $left $right 50", "C$k $right 0 2p")
        end
        ladder = join(lines, "\n")
        options = ReductionOptions(rtol=1e-6, atol=1e-12, bandwidth=5e9, max_order=30, validation_points=12)
        reduced_v = reduce_linear(parse_netlist(ladder * "\nVPA a 0 DC 0\nVPB b 0 DC 0");
            probes=[("current", "vpa"), ("current", "vpb")], options)
        reduced_i = reduce_linear(parse_netlist(ladder * "\nIPA a 0 DC 0\nIPB 0 b DC 0");
            probes=[("voltage", "a", "0"), ("voltage", "0", "b")], options)
        drive = "V1 s 0 DC 0.4\nRS s a 25\nRL b 0 100"
        full = _ssb_compile(ladder * "\n" * drive, _ssb_diode("a"))
        w = Dict("v1" => t -> 0.4 + 0.8 * sin(2pi * 2e8 * t))
        T = collect(range(0, 20e-9; length=401))
        rf = solve_transient(full, T; waveforms=w, reltol=1e-6, trtol=1)
        acf = solve_ac(compile_netlist(parse_netlist(ladder * "\nV1 s 0 DC 0 AC 1\nRS s a 25\nRL b 0 100")),
            Frequency([1e6, 1e8, 1e9, 3e9]))
        peak_a, peak_b = maximum(abs, node_voltage(rf, "a")), maximum(abs, node_voltage(rf, "b"))
        @test peak_a > 0.5 && peak_b > 0.01
        for (reduced, form) in ((reduced_v, :admittance), (reduced_i, :impedance))
            blk = port_block(reduced; name="ladder")
            @test blk.passive === true && blk.stable === true
            @test blk.terminals == (form == :admittance ? [("a", "0"), ("b", "0")] : [("a", "0"), ("0", "b")])
            @test size(blk.A, 1) == reduced.metadata.order + (form == :impedance ? 2 : 0)
            # Linear AC against the full ladder
            cl = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 s 0 DC 0 AC 1\nRS s a 25\nRL b 0 100");
                instances=[state_space_instance("xr", blk)]))
            ac = solve_ac(cl, Frequency([1e6, 1e8, 1e9, 3e9]); operating_point=solve_dc(cl))
            @test maximum(abs, node_voltage(ac, "b") - node_voltage(acf, "b")) <= 1e-5
            # Nonlinear TD with the diode
            cb = _ssb_compile(drive, _ssb_diode("a"), state_space_instance("xr", blk))
            @test length(cb.unknown_names) < length(full.unknown_names)
            rb = solve_transient(cb, T; waveforms=w, reltol=1e-6, trtol=1)
            @test maximum(abs, node_voltage(rb, "a") - node_voltage(rf, "a")) <= 1e-3 * peak_a
            @test maximum(abs, node_voltage(rb, "b") - node_voltage(rf, "b")) <= 1e-3 * peak_b
            @test node_voltage(solve_dc(cb), "b") ≈ node_voltage(solve_dc(full), "b") rtol=1e-8
        end
        # Exact (full-order) projection: AC to round-off
        exact = reduce_linear(parse_netlist(ladder * "\nVPA a 0 DC 0\nVPB b 0 DC 0");
            probes=[("current", "vpa"), ("current", "vpb")],
            options=ReductionOptions(rtol=1e-12, atol=1e-18, bandwidth=5e9, max_order=200, validation_points=8))
        ce = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 s 0 DC 0 AC 1\nRS s a 25\nRL b 0 100");
            instances=[state_space_instance("xr", port_block(exact))]))
        ace = solve_ac(ce, Frequency([1e6, 1e8, 1e9, 3e9]); operating_point=solve_dc(ce))
        @test maximum(abs, node_voltage(ace, "b") - node_voltage(acf, "b")) <= 1e-9
        # Ports need matching probes; non-source inputs are rejected
        @test_throws ArgumentError port_block(reduce_linear(parse_netlist(ladder * "\nVPA a 0 DC 0");
            probes=[("voltage", "b", "0")], options))
    end
end
