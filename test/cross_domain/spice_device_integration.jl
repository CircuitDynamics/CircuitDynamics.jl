using Test
using LinearAlgebra
using CircuitDynamics

# Integration: SPICE decks exercising N-terminal
# devices, behavioral sources, junction gmin, source-loop initialization,
# device terminal currents and the transient energy policy together.

const W2_PULSE = PulseSource(0, 1.8, 0.1e-9, 50e-12, 50e-12, 1e-9, 2e-9)

w2_ring(supply) = """ring
.model nm NMOS(VTO=0.5 KP=200u LAMBDA=0.02 CGSO=1n CGDO=1n)
.model pm PMOS(VTO=-0.5 KP=80u LAMBDA=0.02 CGSO=1n CGDO=1n)
$supply
""" * join(["M$(k)p n$(mod1(k+1,5)) n$k vdd vdd pm W=2u L=0.18u\nM$(k)n n$(mod1(k+1,5)) n$k 0 0 nm W=1u L=0.18u\nC$k n$(mod1(k+1,5)) 0 5f"
    for k in 1:5], "\n") * """

.ic V(n1)=1.8 V(n2)=0
.tran 1p 2n
.meas tran vpp PP V(n1)
.end"""

@testset "SPICE device integration" begin
    @testset "CMOS inverter: terminal currents satisfy KCL; energy policy" begin
        deck = """inv
        .model nm NMOS(VTO=0.5 KP=200u CGSO=1n CGDO=1n)
        .model pm PMOS(VTO=-0.5 KP=80u CGSO=1n CGDO=1n)
        VDD vdd 0 1.8
        VIN in 0 DC 0
        M1 out in 0 0 nm W=1u L=0.18u
        M2 out in vdd vdd pm W=2u L=0.18u
        CL out 0 10f
        .end"""
        c = spice_compile(spice_circuit(deck))
        t = range(0, 4e-9; length=401)
        r = solve_transient(c, t; waveforms=Dict("vin"=>W2_PULSE), reltol=1e-5, trtol=1)
        @test all(k -> haskey(r.currents, k), ["x_m1.d", "x_m1.g", "x_m1.s", "x_m1.b", "x_m2.d"])
        kcl = r.currents["x_m1.d"] .+ r.currents["x_m2.d"] .+ r.currents["cl"]
        @test maximum(abs, kcl) < 2e-3 * maximum(abs, r.currents["x_m1.d"])
        out = node_voltage(r, "out")
        @test out[1] ≈ 1.8 atol=1e-3                     # input low → output high
        @test minimum(out) < 0.1                         # switches low while input is high
        # Energy bookkeeping covers the devices (conservative overlap/junction
        # charges, static channel and diode currents).
        @test all(isfinite, r.stored_energy) && all(isfinite, r.energy_balance)
        tracked = solve_transient(c, t; waveforms=Dict("vin"=>W2_PULSE), reltol=1e-5, trtol=1, energy=true)
        terms = energy_terms(tracked)
        @test tracked.energy_tracking && terms.supplied[end] > 0
        @test maximum(abs, tracked.energy_balance) < 1e-2 * terms.supplied[end]
    end

    @testset "Ring oscillator with an ideal supply (C across V source) via run_netlist" begin
        ideal = run_netlist(w2_ring("VDD vdd 0 1.8"))
        resistive = run_netlist(w2_ring("VDD vs 0 1.8\nRVDD vs vdd 0.1"))
        @test 1.6 < measurement(ideal, "vpp") < 2.2
        @test measurement(ideal, "vpp") ≈ measurement(resistive, "vpp") rtol=0.05
    end

    @testset "Diode bridge sensed by a behavioral source (junction gmin)" begin
        run = run_netlist("""bridge
        VIN a 0 SIN(0 10 1k)
        D1 a p dm
        D2 0 p dm
        D3 m a dm
        D4 m 0 dm
        RL p m 1k
        CL p m 10u
        B1 out 0 V={V(p,m)*0.5}
        RO out 0 1k
        .model dm D(IS=1e-14 RS=0.5 CJO=5p)
        .tran 10u 5m
        .meas tran vavg AVG V(p,m) FROM=3m TO=5m
        .meas tran bavg AVG V(out) FROM=3m TO=5m
        .end""")
        vavg = measurement(run, "vavg")
        @test 10 - 2*0.85 < vavg < 10 - 2*0.6
        @test measurement(run, "bavg") ≈ vavg/2 rtol=1e-6
    end

    @testset "BJT common-emitter amplifier: AC gain vs small-signal estimate" begin
        run = run_netlist("""ce
        .model qn NPN(IS=1e-15 BF=100 VAF=50)
        VCC vcc 0 12
        VIN in 0 DC 0 AC 1
        CIN in b 10u
        RB1 vcc b 100k
        RB2 b 0 22k
        RC vcc c 4.7k
        RE e 0 1k
        CE e 0 100u
        Q1 c b e qn
        .op
        .ac dec 10 10 1meg
        .meas ac gain MAX mag(V(c))
        .end""")
        vc, ve, vb = run["op"]["V(c)"][1], run["op"]["V(e)"][1], run["op"]["V(b)"][1]
        ic = (12 - vc)/4.7e3
        @test ve/1e3 ≈ ic*(1 + 1/100) rtol=0.05
        gm, ro = ic/0.025852, (50 + vc - ve)/ic
        # Mid-band gain gm*(RC || ro) with the emitter bypassed, loaded by rpi-free source.
        @test measurement(run, "gain") ≈ gm * (4.7e3*ro/(4.7e3 + ro)) rtol=0.05
    end

    @testset "Exact simplification around N-terminal devices" begin
        text = "V1 in 0 1.2\nR1 in a 500\nR2 a b 500\nR3 b g 1k\nRD vdd d 2k\nVDD vdd 0 1.8"
        registry = load_model_catalog()
        mos = instantiate_model(registry, "spice.nmos", "xm1";
            parameters=Dict("vto"=>0.5, "kp"=>2e-4, "w"=>1e-6, "l"=>1e-6), terminals=["d", "g", "0", "0"])
        assembly = ModelAssembly(registry, parse_netlist(text); instances=[mos])
        full = solve_dc(compile_models(assembly))
        reduced_c = compile_models(assembly; simplify=true)
        reduced = solve_dc(reduced_c)
        @test length(reduced_c.unknown_names) < length(full.circuit.unknown_names)
        @test node_voltage(reduced, "d") ≈ node_voltage(full, "d") rtol=1e-12
        @test node_voltage(reduced, "g") ≈ node_voltage(full, "g") rtol=1e-12
    end
end
