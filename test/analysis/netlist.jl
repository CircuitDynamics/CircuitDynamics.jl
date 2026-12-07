@testset "Netlist parsing and values" begin
    text = """
    * strict linear netlist
    .title Parsing fixture
    R1 A b 1K ; inline comment
    L1 b C 2u
    C1 C GND 3p
    V1 A 0 DC -2 AC 4 90
    I1 b 0 1m AC 2m -90
    .port probe A 0
    .end
    * comments after .end are allowed
    """
    netlist = parse_netlist(text)
    @test netlist.title == "Parsing fixture"
    @test length(netlist.elements) == 5
    @test netlist.elements[1].value == 1000
    @test netlist.elements[2].value == 2e-6
    @test netlist.elements[3].negative == "0"
    @test netlist.elements[4].dc == -2
    @test netlist.elements[4].ac ≈ 4im
    @test netlist.elements[5].dc == 1e-3
    @test netlist.elements[5].ac ≈ -2e-3im
    @test netlist.ports[1].z0 == 50
    @test parse_netlist("R1 a 0 1M").elements[1].value == 1e-3
    @test parse_netlist("R1 a 0 1MEG").elements[1].value == 1e6
    @test parse_netlist("R1 a 0 1D3").elements[1].value == 1000
    for (token, expected) in (("1t", 1e12), ("1g", 1e9), (".5n", .5e-9),
                               ("+2f", 2e-15), ("1e-3k", 1.0))
        @test parse_netlist("C1 a 0 $token").elements[1].value == expected
    end
    programmed = Netlist([NetlistElement("R1", :R, "a", "0"; value=50)];
                         ports=[NetlistPort("p", "a")])
    @test programmed.elements[1].positive == "a"
    mktemp() do path, io
        write(io, "R1 a 0 50\n.port p a 0\n")
        close(io)
        @test read_netlist(path).elements[1].value == 50
        @test compile_netlist(path).nodes == ["a"]
    end
end

@testset "Shared MNA descriptor and source conventions" begin
    circuit = compile_netlist(parse_netlist("""
    Vdrive source 0 DC 1 AC 2 90
    R1 source out 1000
    C1 out 0 1u
    """))
    @test circuit.nodes == ["source", "out"]
    @test circuit.branches == ["vdrive"]
    @test circuit.E[2, 2] == 1e-6
    @test circuit.K[1, 3] == circuit.K[3, 1] == 1
    dc = solve_dc(circuit)
    @test node_voltage(dc, "out") ≈ [1]
    @test branch_current(dc, "C1") == [0]
    @test abs(branch_current(dc, "vdrive")[1]) < 1e-15
    f = Frequency([0, 100, 1000])
    ac = solve_ac(circuit, f)
    expected = 2im ./ (1 .+ 2pi * im .* f.hz .* 1e-3)
    @test node_voltage(ac, "OUT") ≈ expected atol=1e-13
    @test branch_current(ac, "r1") ≈ branch_current(ac, "c1") atol=1e-15
    @test branch_current(ac, "vdrive") ≈ -branch_current(ac, "r1") atol=1e-15
    for k in eachindex(f.hz)
        rhs = circuit.source_stamps["vdrive"] .* ac.sources["vdrive"][k]
        @test (circuit.K + 2pi * im * f[k] * circuit.E) * ac.state[:, k] ≈ rhs atol=1e-13
    end
    harmonics = solve_harmonics(circuit, 100, 3)
    @test node_voltage(harmonics, "out")[1] ≈ 1
    @test node_voltage(harmonics, "out")[2] ≈ expected[2] / 2
    @test node_voltage(harmonics, "out")[3:end] == [0, 0]
    override = Dict("VDRIVE" => ComplexF64[0.2, 0.5, 0, 0.1im])
    tones = solve_harmonics(circuit, 100, 3; source_spectra=override)
    @test node_voltage(tones, "out") ≈ override["VDRIVE"] ./
          (1 .+ 2pi * im .* tones.frequency.hz .* 1e-3) atol=1e-13
    @test branch_current(tones, "r1") ≈ branch_current(tones, "c1") atol=1e-15
    hb = HBProblem(100, 3, circuit; nodes=["out"], source_spectra=override)
    result = solve_hb(hb; atol=1e-14, rtol=1e-12)
    @test result.voltage[1, :] ≈ node_voltage(tones, "out") atol=1e-12

    current = compile_netlist(parse_netlist("I1 a 0 DC 1m AC 2m\nR1 a 0 1k"))
    @test node_voltage(solve_dc(current), "a") ≈ [-1]
    @test node_voltage(solve_ac(current, Frequency([1])), "a") ≈ [-2]
    @test branch_current(solve_ac(current, Frequency([1])), "i1") == [0.002]
    @test branch_current(solve_harmonics(current, 1, 1), "i1") == [0.001, 0.001]
    @test node_voltage(solve_dc(current), "0") == [0]
end

@testset "RF port extraction without singular impedance conversions" begin
    f = Frequency([0, 1e6, 1e9])
    match = parse_netlist("R1 a 0 50\n.port p a 0 50")
    @test maximum(abs, netlist_network(match, f).s) < 1e-14
    shunt = parse_netlist("R1 a 0 100\n.port p a 0 50")
    @test netlist_network(shunt, f).s[1, 1, :] ≈ fill(1/3, length(f)) atol=1e-13
    differential = parse_netlist("R1 a b 100\nRground a 0 100\n.port p a b 50")
    @test netlist_network(differential, f).s[1, 1, :] ≈ fill(1/3, length(f)) atol=1e-13
    with_short = parse_netlist("L1 input output 1u\n.port p1 input 0 50\n.port p2 output 0 50")
    @test netlist_network(with_short, f).s[:, :, 1] ≈ [0 1; 1 0] atol=1e-13
    @test netlist_network(with_short, f).s ≈
          series_impedance(f, hz -> 2pi * im * hz * 1e-6).s atol=1e-13
    ideal_short = parse_netlist("Vprobe input output 0\n.port p1 input 0 50\n.port p2 output 0 50")
    @test netlist_network(ideal_short, f).s ≈ thru(f).s atol=1e-13
end

@testset "Equivalent netlist resonator: all S entries, loading, DC and HB" begin
    directory = joinpath(@__DIR__, "..", "..", "examples", "netlists")
    passive = read_netlist(joinpath(directory, "rlc_resonator.cir"))
    driven = compile_netlist(joinpath(directory, "rlc_driven.cir"))
    model = SeriesRLC(5, 1e-6, 1e-12)
    f0 = resonance_frequency(model)
    f = Frequency(0.5 * f0, 1.5 * f0, 1001)
    n = netlist_network(passive, f)
    @test maximum(abs, n.s - series_rlc(f, model).s) < 1e-12
    @test netlist_network(passive, Frequency([0])).s[:, :, 1] ≈
          Matrix{ComplexF64}(I, 2, 2) atol=1e-13
    unequal = Netlist(passive.elements;
                     ports=[NetlistPort("input", "input"; z0=25), NetlistPort("output", "output"; z0=75)])
    @test maximum(abs, netlist_network(unequal, f).s - series_rlc(f, model; z0=[25, 75]).s) < 1e-12
    ac = solve_ac(driven, f)
    @test maximum(abs, 2 .* node_voltage(ac, "output") - n.s[2, 1, :]) < 1e-12
    omega = 2pi .* f.hz
    expected = 1 ./ (1 .- omega.^2 .* model.inductance .* model.capacitance .+
                    im .* omega .* 105 .* model.capacitance)
    @test maximum(abs, node_voltage(ac, "cap", "output") - expected) < 1e-11
    @test maximum(abs, branch_current(ac, "lres") - branch_current(ac, "cres")) < 1e-13
    @test maximum(abs, branch_current(ac, "rloss") - branch_current(ac, "rload")) < 1e-13
    @test ispassive(n) && isreciprocal(n)
    @test noise_figure(NoiseNetwork(n, ThermalNoise(290))) ≈
          noise_figure(NoiseNetwork(series_rlc(f, model), ThermalNoise(290))) atol=1e-11
    harmonic = solve_harmonics(driven, f0, 5)
    vc = node_voltage(harmonic, "cap", "output")[2]
    @test 2abs(vc) ≈ quality_factor(model; series_resistance=100)
    hb = HBProblem(f0, 5, driven; nodes=["cap", "output"])
    result = solve_hb(hb; atol=1e-14, rtol=1e-12)
    @test result.converged
    @test result.voltage[1, :] ≈ node_voltage(harmonic, "cap") atol=1e-12
    @test result.voltage[2, :] ≈ node_voltage(harmonic, "output") atol=1e-12
    @test result.residual_norm < 1e-13
    @test maximum(abs, solve_dc(driven).state) < 1e-13
end

@testset "Nonlinear HB extension through a netlist embedding" begin
    circuit = compile_netlist(parse_netlist("V1 source 0 DC 0.1 AC 0.2\nR1 source out 50"))
    device = HBBranch(PolynomialDevice([0.0, 0.0, 0.0, 0.02]), 1)
    problem = HBProblem(1e6, 5, circuit; nodes=["out"], devices=[device])
    direct_source = zeros(ComplexF64, 1, 6)
    direct_source[1, 1:2] .= [0.1, 0.1] ./ 50
    direct = HBProblem(1e6, 5, fill(ComplexF64(1/50), 1, 1, 6), direct_source; devices=[device])
    @test solve_hb(problem).voltage ≈ solve_hb(direct).voltage atol=1e-12
end

@testset "Explicit netlist errors and singular circuit diagnostics" begin
    for text in ("", "R1 a 0 0", "L1 a 0 -1u", "C1 a a 1p", "R1 a 0 NaN",
                 "R1 a 0 1kOhm", "R1 a 0 1e999", "R1 a 0 1 2", "V1 a 0 AC -1",
                 "V1 a 0 DC", "V1 a 0 AC", "V1 a 0 SIN(1)", "V1 a 0 DC 1 DC 2",
                 "V1 a 0 AC 1 AC 2", ".tran 1n 1u", ".include file.cir", ".param R=1",
                 "D1 a 0 model", "R1 a 0 1\nr1 b 0 2", ".end\nR1 a 0 1",
                 "R1 a 0 1\n.port p missing 0", "R1 a 0 1\n.port p a 0 -1",
                 "R1 a 0 1\n.port p a 0\n.port P a 0", ".title one\n.title two\nR1 a 0 1")
        @test_throws ArgumentError parse_netlist(text)
    end
    bad = try
        parse_netlist("* comment\nR1 a 0 wrong")
    catch e
        e
    end
    @test occursin("line 2", sprint(showerror, bad))
    @test_throws ArgumentError NetlistElement("Q1", :R, "a", "0"; value=1)
    @test_throws ArgumentError NetlistElement("R1", :R, "a", "0"; value=1, dc=1)
    @test_throws ArgumentError NetlistPort("p", "a", "a")
    floating = compile_netlist(parse_netlist("R1 a b 50"))
    @test_throws CircuitSolveError solve_dc(floating)
    @test_throws CircuitSolveError solve_ac(floating, Frequency([1]))
    triangle = compile_netlist(parse_netlist("R1 a b 13\nR2 b c 17\nR3 c a 23\nI1 a b AC 1"))
    @test_throws CircuitSolveError solve_ac(triangle, Frequency([1]))
    conflict = compile_netlist(parse_netlist("V1 a 0 1\nV2 a 0 2"))
    @test_throws CircuitSolveError solve_dc(conflict)
    capacitive = compile_netlist(parse_netlist("I1 a 0 AC 1\nC1 a 0 1u"))
    @test_throws CircuitSolveError solve_dc(capacitive)
    @test node_voltage(solve_ac(capacitive, Frequency([1])), "a") ≈ [im / (2pi * 1e-6)]
    @test_throws ArgumentError netlist_network(conflict, Frequency([1]))
    @test_throws ArgumentError netlist_network(floating, Frequency([1]))
    @test_throws ArgumentError node_voltage(solve_ac(capacitive, Frequency([1])), "missing")
    @test_throws ArgumentError branch_current(solve_ac(capacitive, Frequency([1])), "missing")
    @test_throws ArgumentError solve_harmonics(capacitive, 1, 1; source_spectra=Dict("unknown" => [0, 1]))
    @test_throws DimensionMismatch solve_harmonics(capacitive, 1, 1; source_spectra=Dict("i1" => [1]))
    @test_throws ArgumentError solve_harmonics(capacitive, 1, 1; source_spectra=Dict("i1" => [1im, 1]))
    @test_throws ArgumentError solve_harmonics(capacitive, 1, 1; source_spectra=[0, 1])
    @test_throws ArgumentError HBProblem(1, 1, capacitive; nodes=["unknown"])
    @test_throws ArgumentError HBProblem(1, 1, capacitive; nodes=["a", "a"])
    @test_throws ArgumentError HBProblem(1, 1, capacitive; nodes="a")
    circuit = compile_netlist(parse_netlist("V1 source 0 AC 1\nL1 source out 1u\nR1 out 0 50"))
    @test_throws CircuitSolveError HBProblem(1, 1, circuit; nodes=["source", "out"])
    @test length(solve_harmonics(circuit, 1, 1).frequency) == 2
end
