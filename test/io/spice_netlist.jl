using Test, LinearAlgebra, CircuitDynamics

const SPICE_FIXTURES = joinpath(@__DIR__, "..", "fixtures", "spice")
spice_maxerr(a, b) = maximum(abs, a .- b)
spice_registered(id) = any(key -> key[1] == id, keys(load_model_catalog().definitions))

@testset "SPICE netlist compatibility" begin
    @testset "Numbers, suffixes and expressions" begin
        @test spice_number("1k") == 1e3
        @test spice_number("1MEG") == 1e6
        @test spice_number("1m") == 1e-3
        @test spice_number("2.5u") ≈ 2.5e-6
        @test spice_number("10pF") ≈ 10e-12
        @test spice_number("1F") ≈ 1e-15          # SPICE: F is femto
        @test spice_number("3mil") ≈ 3*25.4e-6
        @test spice_number("4.7kOhm") ≈ 4.7e3
        @test spice_number("1e-3") == 1e-3
        @test spice_number("1.5D2") == 150
        @test spice_number("5V") == 5
        @test spice_number("2T") == 2e12 && spice_number("3g") == 3e9 && spice_number("7n") ≈ 7e-9
        @test spice_number("1µ") ≈ 1e-6
        for bad in ("k1", "1..2", "", "1e999", "abc", "1 k")
            @test_throws ArgumentError spice_number(bad)
        end
        ev(text; params=Dict()) = begin
            scope = CircuitDynamics._SpiceScope()
            for (k, v) in params
                scope.values[k] = v
            end
            CircuitDynamics._spice_parameter_value(text, scope)
        end
        @test ev("{1+2*3}") == 7
        @test ev("2^3^2") == 2^9
        @test ev("-2^2") == -4
        @test ev("{sin(pi/2) + max(1, 3, 2) + limit(5, 0, 2)}") ≈ 6
        @test ev("if(1 > 2, 10, 20)") == 20
        @test ev("1 < 2 ? 3 : 4") == 3
        @test ev("{a*b}"; params=Dict("a"=>2.0, "b"=>4.0)) == 8
        @test ev("'2k*3'") == 6000
        @test ev("pwr(-2, 2) + pwrs(-2, 2) + sgn(-3) + abs(-1)") == 4 - 4 - 1 + 1
        @test ev("log10(1000) + ln(exp(2)) + sqrt(16) + floor(2.7) + ceil(2.1) + int(-2.7)") ≈ 3 + 2 + 4 + 2 + 3 - 2
        for bad in ("{1/0}", "{sqrt(-1)}", "{(-8)^0.5}", "{unknown(1)}", "{missing}", "{run(`ls`)}",
                    "{1 +}", "{V(a)}", "{a=1}", "{Base.exit(1)}", "{ccall(:x)}")
            @test_throws ArgumentError ev(bad)
        end
        @test_throws ArgumentError ev("{max(1)}")
    end

    @testset "Deck syntax: title, comments, continuation, ground, case, .end" begin
        deck = parse_spice("""My Title Line
            * comment
            V1 IN 0 DC 1 ; inline comment
            R1 in OUT
            + 1k
            R2 out GND 1k
            .op
            .end
            R3 this is ignored after .end
            """)
        @test deck.title == "My Title Line"
        sc = spice_circuit(deck)
        @test [e.name for e in sc.netlist.elements] == ["v1", "r1", "r2"]
        @test sc.netlist.elements[3].negative == "0"
        @test sc.netlist.elements[2].value == 1e3
        @test spice_circuit(parse_spice("V1 a 0 1\nR1 a 0 1"; title=false)).netlist.elements[1].name == "v1"
        @test_throws ArgumentError parse_spice("title\n+ R1 a 0 1")
        @test_throws ArgumentError spice_circuit(parse_spice("t\nR1 a 0 1\nr1 b 0 2"))
        @test_throws ArgumentError spice_circuit(parse_spice("t\nR1 a 0 {"))
        @test_throws ArgumentError spice_circuit(parse_spice("t\nQ1 a b c"))
        # T lines parse (see test/analysis/transmission_lines.jl); a T card without delay is invalid.
        @test_throws ArgumentError spice_circuit(parse_spice("t\nT1 a 0 b 0 Z0=50"))
        @test_throws ArgumentError spice_circuit(parse_spice("t\nR1 a 0 1k tc1=0.1"))
        @test_throws ArgumentError run_netlist("t\nR1 a 0 1\n.noise V(a) V1 dec 10 1 1k")
        @test_throws ArgumentError run_netlist("t\nR1 a 0 1\nV1 a 0 1")   # no analysis
        @test_throws ArgumentError run_netlist("no_such_file.cir")
        e = try
            spice_circuit(parse_spice("t\nR1 a 0 1\nR2 a 0 bad"))
        catch err
            err
        end
        @test occursin("<string>:3", sprint(showerror, e))
    end

    @testset "Element cards round-trip into NetlistElements" begin
        text = """elements
            R1 a b 2k
            C1 b 0 3p ic=0.5
            L1 b c 4u m=2
            V1 a 0 DC 1 AC 2 45
            I1 0 c 1m
            E1 e 0 a b 10
            G1 g 0 a 0 2m
            F1 f 0 V1 3
            H1 h 0 V1 50
            L2 d 0 1m
            K1 L1 L2 0.5
            Re e 0 1
            Rg g 0 1
            Rf f 0 1
            Rh h 0 1
            Rd d 0 1
            """
        sc = spice_circuit(parse_spice(text))
        el = Dict(e.name => e for e in sc.netlist.elements)
        @test (el["r1"].kind, el["r1"].positive, el["r1"].negative, el["r1"].value) == (:R, "a", "b", 2e3)
        @test el["c1"].value ≈ 3e-12 && sc.element_ic["c1"] == 0.5
        @test el["l1"].value ≈ 2e-6        # m=2 parallel copies
        @test el["v1"].dc == 1 && el["v1"].ac ≈ 2cis(deg2rad(45))
        @test el["i1"].dc ≈ 1e-3
        @test (el["e1"].control_positive, el["e1"].control_negative, el["e1"].value) == ("a", "b", 10.0)
        @test el["g1"].value ≈ 2e-3 && el["g1"].control_positive == "a"
        @test el["f1"].control_source == "v1" && el["f1"].value == 3
        @test el["h1"].control_source == "v1" && el["h1"].value == 50
        @test el["k1"].coupled == ("l1", "l2") && el["k1"].value == 0.5
        # The same element cards are accepted by the strict flat parser.
        flat = parse_netlist("E1 e 0 a b 10\nG1 g 0 a 0 2m\nF1 f 0 V1 3\nH1 h 0 V1 50\nV1 a 0 1\nRb b 0 1\n" *
            "L1 x 0 1m\nL2 y 0 1m\nK1 L1 L2 0.5\nRx x 0 1\nRy y 0 1\nRe e 0 1\nRg g 0 1\nRf f 0 1\nRh h 0 1")
        @test Set(e.kind for e in flat.elements) == Set([:E, :G, :F, :H, :V, :R, :L, :K])
        # Multi-inductor K couples every pair.
        multi = spice_circuit(parse_spice("t\nL1 a 0 1m\nL2 b 0 1m\nL3 c 0 1m\nV1 a 0 0\nRb b 0 1\nRc c 0 1\nK1 L1 L2 L3 0.3"))
        @test sort([e.coupled for e in multi.netlist.elements if e.kind == :K]) ==
            [("l1", "l2"), ("l1", "l3"), ("l2", "l3")]
    end

    @testset "Round trip: Netlist → netlist_text → parse_spice" begin
        elements = [
            NetlistElement("V1", :V, "a", "0"; dc=1, ac=2cis(0.3), waveform=PulseSource(0, 1, 1e-6, 1e-9, 1e-9, 1e-6, 4e-6)),
            NetlistElement("V2", :V, "b", "0"; dc=0.3, waveform=SinusoidalSource(2, 1e3; phase=0.4, offset=0.1)),
            NetlistElement("V3", :V, "c", "0"; waveform=ExpSource(0, 1, 1e-6, 2e-6, 5e-6, 1e-6)),
            NetlistElement("I1", :I, "0", "d"; waveform=PWLSource([0, 1e-3, 2e-3], [0, 1, 0]; repeat=true)),
            NetlistElement("I2", :I, "0", "e"; ac=1e-3, waveform=SFFMSource(0, 1e-3, 1e4, 2, 1e3)),
            NetlistElement("V4", :V, "f", "0"; waveform=CircuitDynamics.SpiceSineSource(0, 1, 1e3, 1e-3, 10, 30, 3)),
            NetlistElement("V5", :V, "g", "0"; waveform=CircuitDynamics.SpicePulseSource(0, 1, 1e-6, 0, 0, 1e-6, Inf)),
            NetlistElement("I3", :I, "h", "0"; waveform=CircuitDynamics._spice_pwl([0, 5, 1e-3, 0, 2e-3, 1, 3e-3, 0], 0.0, 1e-3)),
            NetlistElement("R1", :R, "a", "b"; value=1.5e3),
            NetlistElement("L1", :L, "b", "c"; value=2e-6),
            NetlistElement("L2", :L, "x", "0"; value=3e-6),
            NetlistElement("C1", :C, "c", "0"; value=4e-12),
            NetlistElement("E1", :E, "d", "0"; control_positive="a", control_negative="b", value=-7.5),
            NetlistElement("G1", :G, "e", "f"; control_positive="g", control_negative="0", value=1e-3),
            NetlistElement("F1", :F, "x", "y"; control_source="V1", value=0.25),
            NetlistElement("H1", :H, "y", "0"; control_source="L1", value=50),
            NetlistElement("K1", :K, "0", "0"; coupled=("L1", "L2"), value=-0.3)]
        netlist = Netlist(elements; ports=[NetlistPort("p1", "a", "0"; z0=75)], title="round trip")
        text = netlist_text(netlist)
        back = spice_circuit(parse_spice(text)).netlist
        @test back.title == "round trip"
        @test only(back.ports).z0 == 75
        times = [0, 0.3e-6, 1.2e-6, 2.5e-6, 7e-6, 1.5e-3, 2.7e-3, 4.1e-3]
        for (a, b) in zip(netlist.elements, back.elements)
            @test (a.name, a.kind, a.positive, a.negative, a.control_positive, a.control_negative,
                a.control_source, a.coupled) == (b.name, b.kind, b.positive, b.negative, b.control_positive,
                b.control_negative, b.control_source, b.coupled)
            @test a.value ≈ b.value && a.dc ≈ b.dc && a.ac ≈ b.ac
            @test typeof(a.waveform) == typeof(b.waveform)
            if a.waveform !== nothing
                @test [a.waveform(t) for t in times] ≈ [b.waveform(t) for t in times] atol=1e-12
                @test source_breakpoints(a.waveform, 0, 5e-3) ≈ source_breakpoints(b.waveform, 0, 5e-3)
            end
        end
        @test spice_card(elements[13]) == "e1 d 0 a b -7.5"
        @test spice_card(elements[end]) == "k1 l1 l2 -0.29999999999999999"
        @test_throws ArgumentError HierarchicalNetlist([elements[13]])
        @test_throws ArgumentError HierarchicalNetlist([elements[2]])
    end

    @testset "Source waveforms map to the source law types" begin
        src(card; tran=".tran 1u 1m") = only(e for e in spice_circuit(parse_spice("t\n$card\nR1 a 0 1\n$tran")).netlist.elements if e.kind == :V)
        p = src("V1 a 0 PULSE(0 1 1u 1n 1n 5u 10u)")
        @test p.waveform isa PulseSource && p.waveform.period == 10e-6 && p.dc == 0
        @test src("V1 a 0 PULSE 0 1 1u 1n 1n 5u 10u").waveform == p.waveform
        z = src("V1 a 0 PULSE(0 2 1u 0 0 5u)").waveform   # zero rise/fall, single pulse
        @test z isa CircuitDynamics.SpicePulseSource
        @test z(0.5e-6) == 0 && z(1e-6) == 2 && z(5.9e-6) == 2 && z(6.1e-6) == 0 && z(20e-6) == 0
        @test issubset([1e-6, 6e-6], source_breakpoints(z, 0, 1e-3))
        s = src("V1 a 0 SIN(1 2 1k 0 0 30)")
        @test s.waveform isa SinusoidalSource
        @test all(t -> s.waveform(t) ≈ 1 + 2sin(2pi*1e3*t + deg2rad(30)), (0.0, 1.1e-4, 7.7e-4))
        @test s.dc ≈ 1 + 2sin(deg2rad(30))     # DC value defaults to the t = 0 value
        d = src("V1 a 0 SIN(0 1 1k 1m 100 0 2)").waveform
        @test d isa CircuitDynamics.SpiceSineSource
        @test d(0.5e-3) == 0 && d(1.25e-3) ≈ exp(-100*0.25e-3) && d(4e-3) ≈ d(3e-3)
        @test issubset([1e-3, 3e-3], source_breakpoints(d, 0, 5e-3))
        e = src("V1 a 0 EXP(0 1 1u 2u 10u 3u)").waveform
        @test e isa ExpSource && (e.td1, e.tau1, e.td2, e.tau2) == (1e-6, 2e-6, 10e-6, 3e-6)
        e2 = src("V1 a 0 EXP(0 1)"; tran=".tran 2u 1m").waveform
        @test (e2.td1, e2.tau1, e2.td2, e2.tau2) == (0.0, 2e-6, 2e-6, 2e-6)
        w = src("V1 a 0 PWL(0 0 1m 1 2m 0) td=1m").waveform
        @test w isa PWLSource && w.times == [1e-3, 2e-3, 3e-3] && w(2e-3) == 1
        r = src("V1 a 0 PWL(0 0 1m 1 2m 0) r=0").waveform
        @test r isa PWLSource && r.repeat && r(2.5e-3) ≈ 0.5
        ri = src("V1 a 0 PWL(0 5 1m 0 2m 1 3m 0) r=1m").waveform
        @test ri isa CircuitDynamics.SpicePWLSource && ri(0) == 5 && ri(4.5e-3) ≈ ri(2.5e-3) ≈ 0.5
        f = src("V1 a 0 SFFM(0 1 10k 2 1k)").waveform
        @test f isa SFFMSource && f(3e-5) ≈ sin(2pi*1e4*3e-5 + 2sin(2pi*1e3*3e-5))
        ac = src("V1 a 0 AC 2 -90")
        @test ac.ac ≈ -2im && ac.dc == 0 && ac.waveform === nothing
        both = src("V1 a 0 DC 1 AC 1 SIN(0 1 1k)")
        @test both.dc == 1 && both.ac == 1 && both.waveform isa SinusoidalSource
        pwlfile = joinpath(mktempdir(@__DIR__), "pwl.txt")
        write(pwlfile, "0 0\n1m 2\n2m 0\n")
        @test src("V1 a 0 PWL file=$(pwlfile)").waveform(1e-3) == 2
        rm(dirname(pwlfile); recursive=true)
        @test_throws ArgumentError src("V1 a 0 PWL(0 0 1m 1) r=0.5m")
        @test_throws ArgumentError src("V1 a 0 PWL(0 0 1m 1 2m 0) r=1m")   # discontinuous repeat
        @test_throws ArgumentError src("V1 a 0 SIN(0 1 1k) SIN(0 1 1k)")
        @test_throws ArgumentError src("V1 a 0 PULSE(0 1 0 1u 1u 1m 1u)")
        @test_throws ArgumentError src("V1 a 0 1 Rser=1")
        @test_throws ArgumentError src("V1 a 0 EXP(0 1)"; tran="")
    end

    @testset ".param, .func and .subckt parameter scoping" begin
        text = """scoping
            .param gain=2 rl={2*base} base=500
            .func twice(x) {2*x}
            .subckt stage in out params: k=1 r=1k
            .param inner={k*gain}
            E1 mid 0 in 0 {inner}
            R1 mid out {r}
            R2 out 0 {r}
            .ends stage
            .subckt pair in out params: k2=1
            X1 in m stage k={k2}
            X2 m out stage k={twice(k2)} r={rl}
            .ends pair
            V1 a 0 1
            X1 a b pair k2=3
            .op
            """
        run = run_netlist(text)
        # stage gain = k*gain/2 (equal R1/R2 divider); pair = (3*2/2)*(6*2/2) = 18
        @test run["op"]["V(b)"][1] ≈ 18 rtol=1e-12
        sc = run.circuit
        names = [e.name for e in sc.netlist.elements]
        @test "e:x1/x2/e1" in names && "r:x1/x2/r1" in names
        @test only(e for e in sc.netlist.elements if e.name == "r:x1/x2/r1").value == 1e3   # rl = 2*base
        @test "x1/x2:mid" in [e.positive for e in sc.netlist.elements]
        @test sc.parameters["rl"] == 1000
        # Overrides
        @test run_netlist(text; parameters=Dict("gain"=>1))["op"]["V(b)"][1] ≈ 18/4 rtol=1e-12
        @test spice_circuit(text; parameters=Dict("base"=>1000)).netlist.elements[end].value == 2000
        # Errors: undeclared instance parameter, cycles, recursion, unknown subckt, pin count
        @test_throws ArgumentError spice_circuit("t\n.subckt s a params: r=1\nR1 a 0 {r}\n.ends\nV1 n 0 1\nX1 n s q=2")
        @test_throws ArgumentError spice_circuit("t\n.param a={b} b={a}\nR1 n 0 {a}\nV1 n 0 1")
        @test_throws ArgumentError spice_circuit("t\n.subckt s a\nX1 a s\n.ends\nV1 n 0 1\nX1 n s")
        @test_throws ArgumentError spice_circuit("t\nV1 n 0 1\nX1 n missing")
        @test_throws ArgumentError spice_circuit("t\n.subckt s a b\nR1 a b 1\n.ends\nV1 n 0 1\nX1 n s")
        @test_throws ArgumentError spice_circuit("t\n.subckt s a\nR1 a 0 1\nV1 n 0 1")
        @test_throws ArgumentError spice_circuit("t\n.subckt s a\nR1 a 0 1\n.op\n.ends\nV1 n 0 1\nX1 n s")
        # Local element references (F/H control, K inductors) resolve inside the instance.
        local_refs = """local references
            .subckt mirror in out
            Vs in 0 0
            F1 0 out Vs 2
            L1 out 0 1m
            L2 aux 0 1m
            K1 L1 L2 0.5
            Ra aux 0 1
            .ends
            I1 0 a 1m
            X1 a b mirror
            Rb b 0 1k
            .op
            """
        sc2 = spice_circuit(local_refs)
        f = only(e for e in sc2.netlist.elements if e.kind == :F)
        @test f.control_source == "v:x1/vs"
        @test only(e for e in sc2.netlist.elements if e.kind == :K).coupled == ("l:x1/l1", "l:x1/l2")
        @test run_netlist(local_refs)["op"]["V(b)"][1] ≈ 0 atol=1e-12   # L1 shorts the mirror output at DC
    end

    @testset ".include and .lib sections" begin
        run = run_netlist(joinpath(SPICE_FIXTURES, "include_deck.cir"))
        @test run["op"]["V(mid)"][1] ≈ 3 * (2000/3) / (2000 + 2000/3) rtol=1e-12
        @test run.circuit.parameters["rload"] == 2000
        @test_throws ArgumentError parse_spice("t\n.include does_not_exist.inc\nR1 a 0 1")
        @test_throws ArgumentError parse_spice("t\n.lib lib/parts.lib fast\nR1 a 0 1"; directory=SPICE_FIXTURES)
        @test_throws ArgumentError parse_spice("t\n.endl\nR1 a 0 1")
    end

    @testset "Device lines bind .model cards to registry ids" begin
        text = """devices
            .model qn NPN(IS=1e-15 BF=100 VAF=50 CJE=1p)
            .model qp PNP(IS=2e-15 BF=50)
            .model mn NMOS(LEVEL=1 VTO=0.7 KP=100u LAMBDA=0.02)
            .model mp PMOS(VTO=-0.7 KP=40u)
            .model jn NJF(VTO=-2 BETA=1m)
            .model jp PJF(VTO=2 BETA=1m)
            .model sw1 SW(Ron=1 Roff=1meg Vt=0.5 Vh=0.1)
            .model csw1 CSW(It=1m Ih=0.2m Ron=2 Roff=1g)
            .model dd D(IS=1e-14 RS=2 CJO=1p VJ=0.7 M=0.4 BV=50 IBV=1u mfg=Acme type=silicon)
            V1 vcc 0 5
            Q1 c b e qn 2
            Q2 c2 b2 e2 s2 qp area=3
            M1 d g s bulk mn L=1u W=10u M=2
            M2 d2 g2 s2 vcc mp
            J1 d g s jn
            J2 d g s jp 1.5
            S1 a b c 0 sw1
            W1 a b V1 csw1
            D1 a k dd
            B1 out 0 V={2*V(a,b) + time}
            B2 0 out2 I=if(V(c) > 1, 1m, 0)
            """
        sc = spice_circuit(text)
        dev = Dict(d.name => d for d in sc.devices)
        @test (dev["q1"].id, dev["q1"].terminals) == ("spice.npn", ["c", "b", "e"])
        @test dev["q1"].parameters == Dict("is"=>1e-15, "bf"=>100.0, "vaf"=>50.0, "cje"=>1e-12, "area"=>2.0)
        @test (dev["q2"].id, dev["q2"].terminals, dev["q2"].parameters["area"]) == ("spice.pnp", ["c2", "b2", "e2", "s2"], 3.0)
        @test (dev["m1"].id, dev["m1"].terminals) == ("spice.nmos", ["d", "g", "s", "bulk"])
        @test dev["m1"].parameters == Dict("vto"=>0.7, "kp"=>1e-4, "lambda"=>0.02, "l"=>1e-6, "w"=>1e-5, "m"=>2.0)
        @test dev["m2"].id == "spice.pmos" && dev["m2"].parameters["vto"] == -0.7
        @test (dev["j1"].id, dev["j1"].terminals) == ("spice.njf", ["d", "g", "s"])
        @test dev["j2"].id == "spice.pjf" && dev["j2"].parameters["area"] == 1.5
        @test (dev["s1"].id, dev["s1"].terminals) == ("spice.vswitch", ["a", "b", "c", "0"])
        @test dev["s1"].parameters == Dict("ron"=>1.0, "roff"=>1e6, "vt"=>0.5, "vh"=>0.1)
        # W: exact 1 Ω CCVS converts I(V1) into the switch control voltage.
        @test (dev["w1"].id, dev["w1"].terminals) == ("spice.vswitch", ["a", "b", "w1#ctl", "0"])
        @test dev["w1"].parameters == Dict("ron"=>2.0, "roff"=>1e9, "vt"=>1e-3, "vh"=>2e-4)
        helper = only(e for e in sc.netlist.elements if e.kind == :H)
        @test (helper.positive, helper.control_source, helper.value) == ("w1#ctl", "v1", 1.0)
        @test (dev["d1"].id, dev["d1"].terminals) == ("spice.diode", ["a", "k"])
        @test dev["d1"].parameters == Dict("is"=>1e-14, "rs"=>2.0, "cjo"=>1e-12, "vj"=>0.7, "m"=>0.4, "bv"=>50.0, "ibv"=>1e-6)
        @test dev["b1"].id == "behavioral" && dev["b1"].kind == :V && dev["b1"].terminals == ["out", "0", "a", "b"]
        @test dev["b1"].expression == "((2.0*V(a,b))+time)"
        @test dev["b2"].kind == :I && occursin("V(c)", dev["b2"].expression)
        @test all(d -> startswith(d.instance, "x_"), sc.devices) && allunique(d.instance for d in sc.devices)
        # Unregistered ids raise an ArgumentError naming the id.
        for (id, card) in (("spice.npn", "Q1 c b 0 qn"), ("spice.nmos", "M1 c b 0 0 mn"), ("spice.njf", "J1 c b 0 jn"),
                           ("spice.vswitch", "S1 c 0 b 0 sw1"))
            deck = "t\n.model qn NPN(IS=1e-15)\n.model mn NMOS(VTO=1)\n.model jn NJF(VTO=-1)\n.model sw1 SW(Ron=1)\n" *
                "V1 b 0 1\nR1 c 0 1k\n$card\n.op"
            if spice_registered(id)
                @test run_netlist(deck) isa NetlistRun
            else
                err = try run_netlist(deck) catch e e end
                @test err isa ArgumentError && occursin(id, err.msg)
            end
        end
        # B sources run through the behavioral device (voltage and current forms).
        bdeck = "t\nV1 a 0 1.5\nR1 a 0 1k\nB1 b 0 V={2*V(a)}\nR2 b 0 1k\nB2 0 c I={V(a)^2/1k}\nR3 c 0 2k\n.op"
        brun = run_netlist(bdeck)
        @test brun["op"]["V(b)"][1] ≈ 3.0 rtol=1e-9
        @test brun["op"]["V(c)"][1] ≈ 1.5^2 / 1e3 * 2e3 rtol=1e-9
        # Behavioral V source sensing a bridge whose common mode is held only by junction GMIN.
        bridge = run_netlist("bridge\nVIN a 0 DC 0\nD1 a p dm\nD2 0 p dm\nD3 m a dm\nD4 m 0 dm\nRL p m 1k\n" *
            "B1 out 0 V={V(p,m)*0.5}\nRO out 0 1k\n.model dm D(IS=1e-14 RS=0.5)\n.op\n.end")
        @test abs(bridge["op"]["V(out)"][1]) < 1e-9
        hier = run_netlist("t\n.subckt dbl i o\nB1 o 0 V={2*V(i)}\n.ends\nV1 a 0 1\nX1 a y dbl\nX2 a z dbl\nR1 y 0 1k\nR2 z 0 1k\n.op")
        @test hier["op"]["V(y)"][1] ≈ 2.0 rtol=1e-9
        @test hier["op"]["V(z)"][1] ≈ 2.0 rtol=1e-9
        # Subcircuit devices get flattened names, nodes and local models.
        sub = spice_circuit("t\n.subckt cell a\n.model dl D(IS=1e-12)\nD1 a n dl\nR1 n 0 1\n.ends\nV1 x 0 1\nX1 x cell")
        @test only(sub.devices).name == "d:x1/d1" && only(sub.devices).terminals == ["x", "x1:n"]
        @test only(sub.devices).parameters["is"] == 1e-12
        @test_throws ArgumentError spice_circuit("t\n.model m1 NMOS(LEVEL=3)\nM1 d g 0 0 m1\nV1 d 0 1")
        @test_throws ArgumentError spice_circuit("t\n.model q1 NPN\nM1 d g 0 0 q1\nV1 d 0 1")
        @test_throws ArgumentError spice_circuit("t\nD1 a 0 nomodel\nV1 a 0 1")
        @test_throws ArgumentError spice_circuit("t\n.model d1 D(TNOM=50)\nD1 a 0 d1\nV1 a 0 1")
        @test_throws ArgumentError spice_circuit("t\n.model d1 D\nD1 a 0 d1 off\nV1 a 0 1")
        @test_throws ArgumentError spice_circuit("t\nE1 a 0 POLY(1) b 0 0 1\nV1 b 0 1")
    end

    @testset "Diode rectifier: D fallback vs API circuit and LTspice" begin
        path = joinpath(SPICE_FIXTURES, "ltspice_rectifier.cir")
        run = run_netlist(path)
        if !spice_registered("spice.diode")
            registry = load_model_catalog()
            diode = instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch"=>("a", "out")),
                parameters=Dict("saturation_current"=>1e-14, "ideality"=>1.05, "capacitance"=>2e-12,
                    "transit_time"=>0.0, "thermal_voltage"=>CircuitDynamics._SPICE_THERMAL_VOLTAGE))
            api = compile_models(ModelAssembly(registry, parse_netlist("V1 in 0 0\nRs in a 10\nR1 out 0 1k\nC1 out 0 10u");
                instances=[diode]))
            t = run["tran"].scale
            ref = solve_transient(api, t; waveforms=Dict("v1"=>SinusoidalSource(5.0, 1e3; phase=-pi/2)))
            @test spice_maxerr(run["tran"]["V(out)"], node_voltage(ref, "out")) < 1e-12
            @test run["tran"]["I(D1)"] ≈ branch_current(ref, "xd")
            # Unsupported diode parameters without spice.diode are explicit errors.
            err = try run_netlist(replace(read(path, String), "CJO=2p" => "CJO=2p RS=1")) catch e e end
            @test err isa ArgumentError && occursin("RS", err.msg) && occursin("spice.diode", err.msg)
        end
        # A 1 Ω source with the 2 pF junction (2 ps mode) runs with the SPICE step floor.
        stiff = run_netlist(replace(read(path, String), "Rs in a 10" => "Rs in a 1"))
        @test 4.2 < measurement(stiff, "vmax") < 4.3
        # LTspice XVII reference (.meas in the fixture deck): vmax = 3.91563, vlast = 3.65522.
        @test measurement(run, "vmax") ≈ 3.91563 rtol=5e-3
        @test measurement(run, "vlast") ≈ 3.65522 rtol=5e-3
    end

    @testset "run_netlist: RC/RLC decks vs analytic and the existing API" begin
        rc = """RC low-pass
            V1 in 0 PULSE(0 1 0 1n 1n 5m 10m) AC 1
            R1 in out 1k
            C1 out 0 1u
            .tran 10u 4m
            .ac dec 10 10 100k
            .op
            .meas tran v1m FIND V(out) AT=1m
            .meas tran t50 WHEN V(out)=0.5 RISE=1
            .meas tran vavg AVG V(out) FROM=0 TO=1m
            .meas tran vrms RMS V(out) FROM=0 TO=1m
            .meas tran vpp PP V(out)
            .meas tran vmax MAX V(out)
            .meas tran vmin MIN V(out) FROM=1m TO=2m
            .meas tran q INTEG I(C1) FROM=10u TO=4m
            .meas tran trise TRIG V(out) VAL=0.1 RISE=1 TARG V(out) VAL=0.9 RISE=1
            .meas tran ratio PARAM vmax/v1m
            .meas ac f3db WHEN mag(V(out))=0.70710678 FALL=1
            .meas ac g1k FIND db(V(out)) AT=1k
            .meas ac p1k FIND ph(V(out)) AT=1k
            .meas tran never WHEN V(out)=5
            .end
            """
        run = run_netlist(rc)
        tau = 1e-3
        tran = run["tran"]
        t0 = 0.5e-9   # half the 1 ns rise time
        exact(t) = t <= 1e-9 ? 0.0 : 1 - exp(-(t - t0)/tau)
        @test spice_maxerr(tran["V(out)"], exact.(tran.scale)) < 2e-5
        # Same result as the API with the same grid and law.
        circuit = compile_netlist(parse_netlist("V1 in 0 PULSE(0 1 0 1n 1n 5m 10m)\nR1 in out 1k\nC1 out 0 1u"))
        api = solve_transient(circuit, tran.scale)
        @test tran["V(out)"] == node_voltage(api, "out")
        @test tran["I(C1)"] == branch_current(api, "c1")
        @test measurement(run, "v1m") ≈ exact(1e-3) rtol=1e-4
        @test measurement(run, "t50") ≈ tau*log(2) + t0 rtol=1e-4
        @test measurement(run, "vavg") ≈ (1e-3 - tau*(1 - exp(-1)))/1e-3 rtol=1e-3
        @test measurement(run, "vrms") ≈ sqrt((1e-3 - 2tau*(1-exp(-1)) + tau/2*(1-exp(-2)))/1e-3) rtol=1e-3
        @test measurement(run, "vmax") ≈ exact(4e-3) rtol=1e-6
        @test measurement(run, "vpp") ≈ exact(4e-3) rtol=1e-6
        @test measurement(run, "vmin") ≈ exact(1e-3) rtol=1e-4
        @test measurement(run, "q") ≈ 1e-6*(exact(4e-3) - exact(1e-5)) rtol=1e-4      # ∫ i_C dt = C*Δv_C
        @test measurement(run, "trise") ≈ tau*log(9) rtol=1e-3
        @test measurement(run, "ratio") ≈ exact(4e-3)/exact(1e-3) rtol=1e-4
        @test measurement(run, "f3db") ≈ 1/(2pi*tau) rtol=2e-2     # interpolation on a 10/decade grid
        @test measurement(run, "g1k") ≈ -10log10(1 + (2pi*1e3*tau)^2) rtol=1e-12
        @test measurement(run, "p1k") ≈ -rad2deg(atan(2pi*1e3*tau)) rtol=1e-12
        @test_throws ArgumentError measurement(run, "never")
        @test_throws ArgumentError measurement(run, "missing_name")
        ac = run["ac"]
        @test length(ac.scale) == 41 && ac.scale[1] == 10 && ac.scale[end] ≈ 1e5
        @test ac["V(out)"] ≈ 1 ./ (1 .+ 2pi*im .* ac.scale .* tau) rtol=1e-12
        @test ac["V(in)-V(out)"] ≈ ac["V(in,out)"]
        @test ac["I(R1)"] ≈ ac["I(C1)"]
        @test run["op"]["V(out)"] == [0.0]
        @test length(run_netlist("t\nV1 a 0 AC 1\nR1 a b 1\nC1 b 0 1\n.ac oct 3 1 8")["ac"].scale) == 10
        @test run_netlist("t\nV1 a 0 AC 1\nR1 a b 1\nC1 b 0 1\n.ac lin 5 1 2")["ac"].scale ≈ range(1, 2; length=5)
        rlc = """series RLC
            V1 in 0 PULSE(0 1 0 1n 1n 1 2)
            R1 in a 10
            L1 a b 1m
            C1 b 0 1u
            .tran 1u 2m 0 0.1u
            .meas tran vpk MAX V(b)
            .end
            """
        r = run_netlist(rlc)
        alpha, w0 = 10/(2*1e-3), 1/sqrt(1e-3*1e-6)
        wd = sqrt(w0^2 - alpha^2)
        vb(t) = 1 - exp(-alpha*t)*(cos(wd*t) + alpha/wd*sin(wd*t))
        @test spice_maxerr(r["tran"]["V(b)"], vb.(r["tran"].scale .- 0.5e-9)) < 1e-4
        @test measurement(r, "vpk") ≈ 1 + exp(-alpha*pi/wd) rtol=5e-4
        # tstart trims output; UIC and .ic initial conditions
        trimmed = run_netlist("t\nV1 a 0 1\nR1 a b 1k\nC1 b 0 1u\n.tran 10u 2m 1m")["tran"]
        @test first(trimmed.scale) == 1e-3 && last(trimmed.scale) == 2e-3
        uic = run_netlist("t\nV1 a 0 0\nR1 a b 1k\nC1 b 0 1u\n.ic V(b)=1\n.tran 10u 1m uic")["tran"]
        @test uic["V(b)"] ≈ exp.(-uic.scale ./ 1e-3) rtol=1e-4
        held = run_netlist("t\nV1 a 0 0\nR1 a b 1k\nC1 b 0 1u ic=2\n.tran 10u 1m")["tran"]
        @test held["V(b)"][1] ≈ 2
        @test held["V(b)"][end] ≈ 2exp(-1) rtol=1e-4
        nodeic = run_netlist("t\nV1 a 0 2\nR1 a b 1k\nR2 b c 1k\nC1 c 0 1u\n.ic V(c)=0.5\n.tran 10u 1m")["tran"]
        @test nodeic["V(c)"][1] ≈ 0.5
        @test nodeic["V(c)"][end] ≈ 2 - 1.5exp(-1e-3/2e-3) rtol=1e-4
        inductor = run_netlist("t\nV1 a 0 0\nR1 a b 1\nL1 b 0 1m ic=1\n.tran 10u 2m")["tran"]
        @test inductor["I(L1)"] ≈ exp.(-inductor.scale ./ 1e-3) rtol=1e-4
    end

    @testset "Directives: .dc (nested), .op, .options, .nodeset, .save, .step, .temp" begin
        dc = run_netlist("t\nV1 a 0 1\nV2 b 0 0\nR1 a m 1k\nR2 b m 1k\nR3 m 0 1k\n.dc V1 0 3 1 V2 0 1 1")["dc"]
        @test dc.scale_name == "v1" && dc.scale == [0, 1, 2, 3, 0, 1, 2, 3]
        @test dc["v2"] == [0, 0, 0, 0, 1, 1, 1, 1]
        @test dc["V(m)"] ≈ (dc.scale .+ dc["v2"]) ./ 3
        @test dc["I(V1)"] ≈ -(dc.scale .- dc["V(m)"]) ./ 1e3
        @test run_netlist("t\nI1 0 a 1\nR1 a 0 2\n.dc dec I1 1 100 2")["dc"].scale ≈ [1, sqrt(10), 10, sqrt(1000), 100]
        @test_throws ArgumentError run_netlist("t\nV1 a 0 1\nR1 a 0 1\n.dc R1 0 1 0.1")
        @test_throws ArgumentError run_netlist("t\nV1 a 0 1\nR1 a 0 1\n.dc V1 0 1 0")
        # .options map to solver keywords; gear selects the adaptive variable-order BDF engine.
        g = run_netlist("t\nV1 a 0 1\nR1 a b 1k\nC1 b 0 1u\n.options method=gear reltol=1e-6 plotwinsize=0\n.tran 10u 1m uic")
        @test g.compiled isa CompiledNonlinearCircuit && g["tran"].solution.method == :gear
        @test g["tran"]["V(b)"] ≈ 1 .- exp.(-g["tran"].scale ./ 1e-3) atol=5e-4
        @test_throws ArgumentError run_netlist("t\nV1 a 0 1\nR1 a 0 1\n.options bogus=1\n.op")
        @test_throws ArgumentError run_netlist("t\nV1 a 0 1\nR1 a 0 1\n.options method=magic\n.op")
        @test run_netlist("t\nV1 a 0 1\nR1 a 0 1\n.temp 27\n.op") isa NetlistRun
        @test_throws ArgumentError run_netlist("t\nV1 a 0 1\nR1 a 0 1\n.temp 50\n.op")
        # .nodeset seeds the nonlinear DC guess (result unchanged for a unique OP).
        ns = run_netlist("t\nV1 a 0 1\nR1 a b 1k\n.model d1 D(IS=1e-14)\nD1 b 0 d1\n.nodeset V(b)=0.6\n.op")
        @test 0.5 < ns["op"]["V(b)"][1] < 0.7
        @test_throws ArgumentError run_netlist("t\nV1 a 0 1\nR1 a b 1k\n.model d1 D\nD1 b 0 d1\n.nodeset V(zz)=1\n.op")
        # .ic in nonlinear decks: held initial solution, and UIC
        for uic in ("", " uic")
            nl = run_netlist("t\nV1 a 0 0\nR1 a b 1k\nC1 b 0 1u\n.model d1 D(IS=1e-14)\nD1 b 0 d1\n" *
                             ".ic V(b)=0.3\n.tran 10u 1m$uic")["tran"]
            @test nl["V(b)"][1] ≈ 0.3 rtol=1e-6
            @test 0 < nl["V(b)"][end] < 0.3 * exp(-1) * 1.01
        end
        # .save keeps only the requested vectors
        saved = run_netlist("t\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n.save V(b) I(R1)\n.op")["op"]
        @test saved.names == ["V(b)", "I(R1)"] && saved["I(R1)"] ≈ [0.5e-3]
        @test_throws ArgumentError saved["V(a)"]
        # .step param (list, lin, nested) and source stepping
        st = run_netlist("t\n.param R=1k\nV1 a 0 1\nR1 a b {R}\nR2 b 0 1k\n.step param R list 1k 3k\n" *
                         ".step V1 1 2 1\n.op\n.meas op vb FIND V(b)")
        @test length(st.steps) == 4
        @test [s["r"] for s in st.steps] == [1e3, 3e3, 1e3, 3e3] && [s["v1"] for s in st.steps] == [1, 1, 2, 2]
        @test measurement(st, "vb") ≈ [0.5, 0.25, 1.0, 0.5]
        @test st["op", 4]["V(b)"] ≈ [0.5]
        @test length(st["op", :]) == 4
        @test_throws ArgumentError st["op"]
        lin = run_netlist("t\n.param c=1u\nV1 a 0 1\nR1 a b 1k\nC1 b 0 {c}\n.step param c 1u 3u 1u\n" *
                          ".tran 10u 1m uic\n.meas tran v FIND V(b) AT=1m")
        @test measurement(lin, "v") ≈ [1 - exp(-1/k) for k in 1:3] rtol=1e-4
        @test measurement(lin, "v"; step=2) ≈ 1 - exp(-1/2) rtol=1e-4
        dec = run_netlist("t\nV1 a 0 1\nR1 a 0 {R}\n.step dec param R 1 100 1\n.op")
        @test [s["r"] for s in dec.steps] ≈ [1, 10, 100]
    end

    @testset "Netlists from the 05 scaling generators match the API" begin
        isdefined(@__MODULE__, :ScalingCircuits) ||
            include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
        for c in (ScalingCircuits.rc_ladder(8), ScalingCircuits.rlc_line(6))
            compiled = ScalingCircuits.compile_scaling(c)
            op = run_netlist(ScalingCircuits.ltspice_netlist(c; analysis=:op))
            @test op["op"]["V($(c.probe))"] ≈ real(node_voltage(solve_dc(compiled), c.probe)) rtol=1e-12
            ac = run_netlist(ScalingCircuits.ltspice_netlist(c; analysis=:ac))["ac"]
            api_ac = solve_ac(compiled, Frequency(ac.scale))
            @test ac["V($(c.probe))"] ≈ node_voltage(api_ac, c.probe) rtol=1e-10
            @test ac.names == ["V($(c.probe))"]
            tran = run_netlist(ScalingCircuits.ltspice_netlist(c; analysis=:tran))["tran"]
            api = solve_transient(compiled, tran.scale; waveforms=ScalingCircuits.stimulus(c), maxstep=c.tstep)
            @test spice_maxerr(tran["V($(c.probe))"], node_voltage(api, c.probe)) < 1e-12
        end
        if !spice_registered("spice.diode")
            c = ScalingCircuits.diode_ladder(4)
            compiled = ScalingCircuits.compile_scaling(c)
            op = run_netlist(ScalingCircuits.ltspice_netlist(c; analysis=:op))
            # Only the thermal voltage convention differs (0.02585 V there, kT/q at 27 °C here).
            @test op["op"]["V($(c.probe))"][1] ≈ node_voltage(solve_dc(compiled), c.probe) rtol=2e-3
        end
    end

    @testset ".raw writer and reader" begin
        dir = mktempdir()
        run = run_netlist("""raw deck
            .param R=1k
            V1 in 0 SIN(0 1 1k) AC 1
            R1 in out {R}
            C1 out 0 1u
            .tran 20u 2m
            .ac dec 5 10 10k
            .dc V1 -1 1 0.5
            .op
            .step param R list 1k 2k
            """)
        for name in ("tran", "ac", "dc", "op"), format in (:binary, :ascii), encoding in (:utf16, :ascii)
            path = write_raw(joinpath(dir, "$name-$format-$encoding.raw"), run, name; format, encoding)
            plot = only(read_raw(path))
            results = run[name, :]
            @test "stepped" in plot.flags
            ranges = raw_steps(plot)
            @test length(ranges) == 2
            for (k, r) in enumerate(results), vector in r.names
                @test plot[vector][ranges[k]] == r[vector]
            end
            name == "ac" && @test eltype(plot.data) == ComplexF64 && "log" in plot.flags
            name in ("tran", "ac", "dc") && @test plot.data[ranges[2], 1] == results[2].scale
            name == "op" && @test plot.types[1] == "param" && plot["r"] == [1e3, 2e3]
            @test plot.title == "raw deck"
        end
        single = run_netlist("t\nV1 a 0 1\nR1 a b 1\nC1 b 0 1\n.tran 0.1 1")["tran"]
        path = write_raw(joinpath(dir, "single.raw"), single)
        plot = only(read_raw(path))
        @test !("stepped" in plot.flags) && plot.variables[1] == "time" && plot["V(b)"] == single["V(b)"]
        @test plot.plotname == "Transient Analysis" && "double" in plot.flags
        io = IOBuffer()
        write_raw(io, single; format=:ascii)
        @test only(read_raw(take!(io)))["time"] == single.scale
        rm(dir; recursive=true)
        # LTspice XVII files: binary complex AC, compressed binary DC, ASCII TD, stepped OP.
        ac = only(read_raw(joinpath(SPICE_FIXTURES, "ltspice_ac.raw")))
        f = real.(ac["frequency"])
        @test f ≈ [10, 10^1.5, 100, 10^2.5, 1000]
        @test ac["V(out)"] ≈ 1 ./ (1 .+ 2pi*im .* f .* 1e-3) rtol=1e-12
        @test ac["I(V1)"] ≈ -ac["I(R1)"] rtol=1e-12
        @test run_netlist(joinpath(SPICE_FIXTURES, "ltspice_ac.cir"))["ac"]["V(out)"] ≈ ac["V(out)"] rtol=1e-12
        dcraw = only(read_raw(joinpath(SPICE_FIXTURES, "ltspice_dc.raw")))
        @test dcraw["v1"] == [0, 1, 2]
        @test dcraw["V(out)"] ≈ [0, 0.5, 1] rtol=1e-6
        @test run_netlist(joinpath(SPICE_FIXTURES, "ltspice_dc.cir"))["dc"]["V(out)"] ≈ dcraw["V(out)"] rtol=1e-6
        step = only(read_raw(joinpath(SPICE_FIXTURES, "ltspice_step.raw")))
        @test raw_steps(step) == [1:1, 2:2] && step["r"] == [1e3, 3e3]
        @test step["V(out)"] ≈ [0.5, 0.25] rtol=1e-6
        tr = only(read_raw(joinpath(SPICE_FIXTURES, "ltspice_tran.raw")))
        @test tr.flags == ["real", "forward"] && issorted(tr["time"])
        mine = run_netlist(joinpath(SPICE_FIXTURES, "ltspice_tran.cir"); tran=(; maxstep=1e-6))
        t = tr["time"]
        early = findall(x -> 2e-6 < x < 0.99e-3, t)
        @test spice_maxerr(tr["V(out)"][early], 1 .- exp.(-(t[early] .- 0.5e-6) ./ 1e-3)) < 2e-3   # LTspice accuracy
        # LTspice .meas values (fixture log): vend=0.632171, tcross=0.000694403, vavg=0.367329
        @test measurement(mine, "vend") ≈ 0.632171 rtol=1e-3
        @test measurement(mine, "tcross") ≈ 0.000694403 rtol=2e-3
        @test measurement(mine, "tcross") ≈ 1e-3*log(2) + 0.5e-6 rtol=1e-5
        @test measurement(mine, "vavg") ≈ 0.367329 rtol=3e-3
    end
end
