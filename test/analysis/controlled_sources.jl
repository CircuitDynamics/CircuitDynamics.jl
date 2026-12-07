using Test, LinearAlgebra, CircuitDynamics

const CS_REGISTRY = load_model_catalog()
cs_nonlinear(text; models=[]) = compile_nonlinear(ModelAssembly(CS_REGISTRY, parse_netlist(text);
    instances=[instantiate_model(CS_REGISTRY, id, name; parameters, ports=Dict("branch"=>ports))
               for (id, name, ports, parameters) in models]))

@testset "Controlled sources and mutual inductance" begin
    @testset "Element construction and validation" begin
        e = NetlistElement("E1", :E, "out", "0"; control_positive="a", control_negative="b", value=3)
        @test (e.kind, e.control_positive, e.control_negative, e.value) == (:E, "a", "b", 3.0)
        f = NetlistElement("F1", :F, "o", "0"; control_source="Vs", value=2)
        @test f.control_source == "vs"
        k = NetlistElement("K1", :K, "0", "0"; coupled=("L1", "L2"), value=0.5)
        @test k.coupled == ("l1", "l2")
        @test_throws ArgumentError NetlistElement("E1", :E, "o", "0"; value=1)
        @test_throws ArgumentError NetlistElement("E1", :E, "o", "0"; control_positive="a", control_negative="a", value=1)
        @test_throws ArgumentError NetlistElement("G1", :G, "o", "0"; control_source="v1", value=1)
        @test_throws ArgumentError NetlistElement("F1", :F, "o", "0"; value=1)
        @test_throws ArgumentError NetlistElement("H1", :H, "o", "0"; control_source="h1", value=1)
        @test_throws ArgumentError NetlistElement("K1", :K, "0", "0"; coupled=("l1", "l1"), value=0.5)
        @test_throws ArgumentError NetlistElement("K1", :K, "0", "0"; coupled=("l1", "c1"), value=0.5)
        @test_throws ArgumentError NetlistElement("K1", :K, "a", "0"; coupled=("l1", "l2"), value=0.5)
        @test_throws ArgumentError NetlistElement("K1", :K, "0", "0"; coupled=("l1", "l2"), value=1.01)
        @test_throws ArgumentError NetlistElement("E1", :E, "o", "0"; control_positive="a", control_negative="0", value=1, dc=1)
        @test_throws ArgumentError NetlistElement("R1", :R, "a", "0"; value=1, control_source="v1")
        # Netlist-level reference checks
        @test_throws ArgumentError parse_netlist("V1 a 0 1\nR1 a 0 1\nF1 b 0 Vx 2\nR2 b 0 1")
        @test_throws ArgumentError parse_netlist("V1 a 0 1\nR1 a 0 1\nF1 b 0 R1 2\nR2 b 0 1")
        @test_throws ArgumentError parse_netlist("V1 a 0 1\nL1 a 0 1m\nK1 L1 L2 0.5")
        @test_throws ArgumentError parse_netlist("V1 a 0 1\nL1 a 0 1m\nL2 b 0 1m\nR b 0 1\nK1 L1 L2 0.5\nK2 L2 L1 0.4")
        @test_throws ArgumentError parse_netlist("V1 a 0 1\nL1 a 0 1m\nL2 b 0 1m\nR b 0 1\nK1 L1 L2 1.5")
        # Existing kinds keep their unknown order; branches follow element order.
        c = compile_netlist(parse_netlist("V1 a 0 1\nE1 b 0 a 0 2\nL1 b c 1m\nR1 c 0 1\nH1 d 0 V1 3\nR2 d 0 1"))
        @test c.branches == ["v1", "e1", "l1", "h1"]
        @test c.nodes == ["a", "b", "c", "d"]
    end

    @testset "Inverting amplifier with a VCVS (DC/AC/TD, linear and nonlinear engines)" begin
        A, R1, R2 = 1e5, 1e3, 1e4
        text = "V1 in 0 DC 1 AC 1\nR1 in m $R1\nR2 m out $R2\nE1 out 0 0 m $A\nRL out 0 2k"
        expected = -(R2/R1) / (1 + (1 + R2/R1)/A)
        c = compile_netlist(parse_netlist(text))
        dc = solve_dc(c)
        @test real(node_voltage(dc, "out")[1]) ≈ expected rtol=1e-12
        # E supplies the load and feedback currents: i_E = -(Vout/RL + (Vout-Vm)/R2)
        vm = real(node_voltage(dc, "m")[1])
        @test real(branch_current(dc, "e1")[1]) ≈ -(expected/2e3 + (expected - vm)/R2) rtol=1e-10
        ac = solve_ac(c, Frequency([1, 1e3, 1e6]))
        @test all(isapprox.(node_voltage(ac, "out"), expected; rtol=1e-12))
        t = collect(range(0, 1e-3; length=101))
        td = solve_transient(c, t; waveforms=Dict("v1"=>SinusoidalSource(0.5, 2e3)))
        @test maximum(abs, node_voltage(td, "out") .- expected .* node_voltage(td, "in")) < 1e-12
        @test maximum(abs, td.energy_balance) < 1e-15
        # Nonlinear engine falls back to compile_netlist stamps for E.
        nl = cs_nonlinear(text)
        op = solve_dc(nl)
        @test node_voltage(op, "out") ≈ expected rtol=1e-9
        @test branch_current(op, "e1") ≈ real(branch_current(dc, "e1")[1]) rtol=1e-9
        nac = solve_ac(nl, Frequency([1e3]); operating_point=op)
        @test node_voltage(nac, "out")[1] ≈ expected rtol=1e-9
        ntd = solve_transient(nl, t; waveforms=Dict("v1"=>SinusoidalSource(0.5, 2e3)), reltol=1e-6)
        @test maximum(abs, node_voltage(ntd, "out") .- expected .* node_voltage(ntd, "in")) < 1e-8
        @test haskey(ntd.currents, "e1")
        @test branch_current(ntd, "e1") ≈ -(node_voltage(ntd, "out") ./ 2e3 .+
            (node_voltage(ntd, "out") .- node_voltage(ntd, "m")) ./ R2) rtol=1e-6 atol=1e-12
    end

    @testset "Current mirror with a CCCS" begin
        # Reference branch 1 mA through the 0 V sense source; F mirrors 2x into Ro.
        text = "V1 a 0 DC 1 AC 1\nR1 a b 1k\nVs b 0 0\nF1 0 o Vs 2\nRo o 0 100"
        c = compile_netlist(parse_netlist(text))
        dc = solve_dc(c)
        @test real(branch_current(dc, "vs")[1]) ≈ 1e-3 rtol=1e-12
        @test real(node_voltage(dc, "o")[1]) ≈ 2e-3*100 rtol=1e-12
        @test real(branch_current(dc, "f1")[1]) ≈ 2e-3 rtol=1e-12
        ac = solve_ac(c, Frequency([10.0, 1e4]))
        @test all(isapprox.(node_voltage(ac, "o"), 0.2; rtol=1e-12))
        td = solve_transient(c, [0.0, 1e-6, 2e-6]; waveforms=Dict("v1"=>t -> 1 + 1e5t))
        @test node_voltage(td, "o") ≈ 0.2 .* (1 .+ 1e5 .* td.time) rtol=1e-12
        @test branch_current(td, "f1") ≈ 2 .* branch_current(td, "vs") rtol=1e-12
        # Power delivered by F appears in the energy balance (purely resistive: zero storage).
        @test maximum(abs, td.energy_balance) < 1e-18
        op = solve_dc(cs_nonlinear(text))
        @test node_voltage(op, "o") ≈ 0.2 rtol=1e-9
        @test branch_current(op, "f1") ≈ 2e-3 rtol=1e-9
    end

    @testset "Gyrator from two VCCS simulates an inductor" begin
        g, C, R = 1e-3, 1e-9, 100.0
        L = C/g^2   # 1 mH
        gyrator = "V1 s 0 DC 0 AC 1\nR1 s a $R\nG1 a 0 b 0 $g\nG2 b 0 a 0 $(-g)\nCg b 0 $C"
        inductor = "V1 s 0 DC 0 AC 1\nR1 s a $R\nL1 a 0 $L"
        cg, cl = compile_netlist(parse_netlist(gyrator)), compile_netlist(parse_netlist(inductor))
        f = Frequency([1e2, 1e4, R/(2pi*L), 1e6])
        @test maximum(abs, node_voltage(solve_ac(cg, f), "a") - node_voltage(solve_ac(cl, f), "a")) < 1e-12
        # DC: the gyrated capacitor is an exact short (control-only topology passes the reference check).
        dcg = compile_netlist(parse_netlist(replace(gyrator, "DC 0" => "DC 1")))
        @test abs(node_voltage(solve_dc(dcg), "a")[1]) < 1e-14
        @test real(node_voltage(solve_dc(dcg), "b")[1]) ≈ (1/R)/g rtol=1e-12   # v_b = I_L/g
        # Step response: i_L(t) = (1/R)(1-exp(-tR/L)) ⇔ v_a = exp(-tR/L)
        t = collect(range(0, 5L/R; length=2001))
        td = solve_transient(cg, t; waveforms=Dict("v1"=>1.0), initial=Dict("cg"=>0.0))
        @test maximum(abs, node_voltage(td, "a") .- exp.(-t*R/L)) < 2e-6
        @test maximum(abs, td.energy_balance) < 1e-15
        ntd = solve_transient(cs_nonlinear(gyrator), t; waveforms=Dict("v1"=>1.0), initial=Dict("cg"=>0.0),
            reltol=1e-6, trtol=1)
        @test maximum(abs, node_voltage(ntd, "a") .- exp.(-t*R/L)) < 1e-4
    end

    @testset "CCVS transimpedance" begin
        text = "I1 0 a DC 1m AC 1m\nVs a 0 0\nH1 o 0 Vs 2k\nRo o 0 1k"
        c = compile_netlist(parse_netlist(text))
        @test real(node_voltage(solve_dc(c), "o")[1]) ≈ 2.0 rtol=1e-12
        @test node_voltage(solve_ac(c, Frequency([1e3])), "o")[1] ≈ 2.0 rtol=1e-12
        @test real(branch_current(solve_dc(c), "h1")[1]) ≈ -2e-3 rtol=1e-12
        td = solve_transient(c, [0.0, 1.0]; waveforms=Dict("i1"=>t -> 1e-3*(1 + t)))
        @test node_voltage(td, "o") ≈ [2.0, 4.0] rtol=1e-12
        nl = cs_nonlinear(text)
        @test node_voltage(solve_dc(nl), "o") ≈ 2.0 rtol=1e-9
    end

    @testset "Transformer with K: ratio, energy conservation, invalid couplings" begin
        L1, L2, k, R1, RL = 1e-3, 4e-3, 0.98, 1.0, 1e3
        M = k*sqrt(L1*L2)
        text = "V1 a 0 DC 0 AC 1\nR1 a p $R1\nL1 p 0 $L1\nL2 s 0 $L2\nK1 L1 L2 $k\nRL s 0 $RL"
        c = compile_netlist(parse_netlist(text))
        @test c.E[length(c.nodes)+2, length(c.nodes)+3] == -M
        f = [1e3, 1e5]
        ac = solve_ac(c, Frequency(f))
        for (j, fj) in enumerate(f)
            w = 2pi*fj
            i1 = 1/(R1 + im*w*L1 + w^2*M^2/(RL + im*w*L2))
            vs = im*w*M*RL*i1/(RL + im*w*L2)
            @test node_voltage(ac, "s")[j] ≈ vs rtol=1e-10
            @test branch_current(ac, "l1")[j] ≈ i1 rtol=1e-10
        end
        # Light load: voltage ratio approaches k*sqrt(L2/L1)
        open_secondary = compile_netlist(parse_netlist(replace(text, "RL s 0 $RL" => "RL s 0 1e9")))
        r = solve_ac(open_secondary, Frequency([1e5]))
        @test node_voltage(r, "s")[1]/node_voltage(r, "p")[1] ≈ k*sqrt(L2/L1) rtol=1e-6
        @test_throws ArgumentError branch_current(ac, "k1")
        # TD energy: stored = (L1 i1² + L2 i2²)/2 + M i1 i2, balance at round-off.
        t = collect(range(0, 2e-4; length=2001))
        td = solve_transient(c, t; waveforms=Dict("v1"=>SinusoidalSource(1.0, 2e4)),
            initial=Dict("l1"=>0.0, "l2"=>0.0))
        i1, i2 = branch_current(td, "l1"), branch_current(td, "l2")
        @test td.stored_energy ≈ L1 .* i1.^2 ./ 2 .+ L2 .* i2.^2 ./ 2 .+ M .* i1 .* i2 rtol=1e-12 atol=1e-20
        @test maximum(td.stored_energy) > 1e-8
        @test maximum(abs, td.energy_balance) < 1e-12 * maximum(td.stored_energy) * 1e4
        @test !haskey(td.currents, "k1")
        nl = cs_nonlinear(text)
        ntd = solve_transient(nl, t; waveforms=Dict("v1"=>SinusoidalSource(1.0, 2e4)),
            initial=Dict("l1"=>0.0, "l2"=>0.0), reltol=1e-6, trtol=1)
        fine = solve_transient(c, t; waveforms=Dict("v1"=>SinusoidalSource(1.0, 2e4)),
            initial=Dict("l1"=>0.0, "l2"=>0.0), maxstep=2e-9)
        @test maximum(abs, node_voltage(ntd, "s") .- node_voltage(fine, "s")) < 2e-3 * maximum(abs, node_voltage(fine, "s"))
        @test maximum(abs, fine.energy_balance) < 1e-12 * maximum(fine.stored_energy) * 1e4
        @test ntd.stored_energy[end] ≈ L1*branch_current(ntd, "l1")[end]^2/2 + L2*branch_current(ntd, "l2")[end]^2/2 +
            M*branch_current(ntd, "l1")[end]*branch_current(ntd, "l2")[end] rtol=1e-10
        # Perfect coupling (k = 1) is positive semidefinite and allowed.
        @test compile_netlist(parse_netlist(replace(text, "K1 L1 L2 $k" => "K1 L1 L2 1"))) isa LinearCircuit
        # |k| > 1 and a non-PSD three-coil group are rejected.
        @test_throws ArgumentError compile_netlist(parse_netlist(replace(text, "K1 L1 L2 $k" => "K1 L1 L2 1.2")))
        three = "V1 a 0 1\nR1 a p 1\nL1 p 0 1m\nL2 q 0 1m\nL3 r 0 1m\nR2 q 0 1\nR3 r 0 1\n" *
                "K12 L1 L2 0.9\nK13 L1 L3 0.9\nK23 L2 L3 -0.9"
        @test_throws ArgumentError compile_netlist(parse_netlist(three))
        @test compile_netlist(parse_netlist(replace(three, "K23 L2 L3 -0.9" => "K23 L2 L3 0.9"))) isa LinearCircuit
    end

    @testset "Controlled sources in nonlinear DC/AC/TD/HB match equivalent drives" begin
        cap = [("nonlinear.capacitor", "xmodel", ("a", "0"), Dict("capacitance"=>1e-6, "cubic"=>2e-5))]
        # E/H drive `b` with the Thevenin voltage 2*V1; G/F inject the Norton current
        # 2*V1 (A) into `b` (1 Ω sense resistor for F, so I(Vs) = V1).
        thevenin = cs_nonlinear("V1 b 0 DC 0.1\nR1 b a 100"; models=cap)
        norton = cs_nonlinear("I1 0 b DC 0.1\nRb b 0 1\nR1 b a 100"; models=cap)
        buffered = [
            ("E", thevenin, "V1 s 0 DC 0.05\nRs s 0 1k\nE1 b 0 s 0 2\nR1 b a 100"),
            ("H", thevenin, "V1 s 0 DC 0.05\nRs s x 1\nVs x 0 0\nH1 b 0 Vs 2\nR1 b a 100"),
            ("G", norton, "V1 s 0 DC 0.05\nRs s 0 1k\nG1 0 b s 0 2\nRb b 0 1\nR1 b a 100"),
            ("F", norton, "V1 s 0 DC 0.05\nRs s x 1\nVs x 0 0\nF1 0 b Vs 2\nRb b 0 1\nR1 b a 100")]
        f = 1000.0
        times = collect(range(0, 3/f; length=301))
        spectra(name) = Dict(name=>vcat([0.1, 0.15], zeros(8)))
        drive(name) = Dict(name=>SinusoidalSource(0.3, f; offset=0.1))
        references = Dict()
        for (label, ref) in (("thevenin", thevenin), ("norton", norton))
            source = label == "thevenin" ? "v1" : "i1"
            op = solve_dc(ref)
            references[ref] = (; op, ac=solve_ac(ref, Frequency([f]); operating_point=op, sources=Dict(source=>1.0)),
                hb=solve_hb(NonlinearHBProblem(ref, f, 9; source_spectra=spectra(source)); operating_point=op),
                td=solve_transient(ref, times; waveforms=drive(source), reltol=1e-6))
        end
        for (kind, ref, text) in buffered
            c = cs_nonlinear(text; models=cap)
            expected = references[ref]
            op = solve_dc(c)
            @test node_voltage(op, "a") ≈ node_voltage(expected.op, "a") rtol=1e-9
            # Small-signal AC: unit AC on V1 equals 2 units on the reference drive.
            ac = solve_ac(c, Frequency([f]); operating_point=op, sources=Dict("v1"=>0.5))
            @test node_voltage(ac, "a")[1] ≈ node_voltage(expected.ac, "a")[1] rtol=1e-8
            hb = solve_hb(NonlinearHBProblem(c, f, 9; source_spectra=Dict("v1"=>vcat([0.05, 0.075], zeros(8))));
                operating_point=op)
            row = findfirst(==("v:a"), c.unknown_names)
            refrow = findfirst(==("v:a"), ref.unknown_names)
            @test maximum(abs, hb_waveform(hb, times)[row, :] .- hb_waveform(expected.hb, times)[refrow, :]) < 1e-9
            td = solve_transient(c, times; waveforms=Dict("v1"=>SinusoidalSource(0.15, f; offset=0.05)), reltol=1e-6)
            @test maximum(abs, node_voltage(td, "a") .- node_voltage(expected.td, "a")) < 1e-4
            @test haskey(td.currents, lowercase(kind) * "1")
        end
    end
end
