using Test
using LinearAlgebra
using CircuitDynamics

# Nonlinear capacitor q = C0 v + C2 v³/3 (stored energy C0 v²/2 + C2 v⁴/4):
# automatic (quadrature) and declared stored energy.
@device EBNLCap(a, b; C0=1e-9, C2=2e-10) energy=:lossless begin
    v = V(a, b)
    Q(a, b) <= C0*v + C2*v^3/3
end
@device EBNLCapDeclared(a, b; C0=1e-9, C2=2e-10) energy=:lossless begin
    v = V(a, b)
    Q(a, b) <= C0*v + C2*v^3/3
    stored_energy(C0*v^2/2 + C2*v^4/4)
end
@device EBBadEnergy(a, b; C0=1e-9) begin
    Q(a, b) <= C0*V(a, b)
    stored_energy(C0*V(a, b)^2)
end
# Inductor with an internal current state (power-conjugate rows) and a
# charge that depends on two voltages asymmetrically (non-conservative).
@device EBInductor(a, b; L=1e-6) energy=:lossless begin
    i = state(:i, :current)
    I(a, b) <= i
    Q(i) <= L*i
    I(i) <= -V(a, b)
end
@device EBAsymmetric(a, b, c; C=1e-12) begin
    Q(a) <= C*(V(a) + V(b)^2)
    Q(b) <= C*V(b)
end

eb_nlcap(T) = ModelAssembly(ModelRegistry(), parse_netlist("V1 s 0 PULSE(0 2 1u 1u 1u 5u 20u)\nR1 s a 1k");
    instances=[device_instance(T(), "xc"; terminals=["a", "0"])])
eb_tline(name, a, b; z0=50.0, td=1e-9) =
    NetlistElement(name, :T, a, "0"; value=z0, delay=td, control_positive=b, control_negative="0")
eb_line_netlist(Rs, RL; tr=0.1e-9) = Netlist([
    NetlistElement("V1", :V, "in", "0"; waveform=PWLSource([0.0, tr], [0.0, 1.0])),
    NetlistElement("R1", :R, "in", "a"; value=Rs), eb_tline("T1", "a", "b"),
    NetlistElement("R2", :R, "b", "0"; value=RL)])
function eb_quadrature_allocations(m, y)
    q = CircuitDynamics._energy_values(m, y)[1]
    buf = CircuitDynamics._energy_segbuf()
    energy = CircuitDynamics._device_quadrature_energy(m, y, q, buf)
    return energy, @allocated CircuitDynamics._device_quadrature_energy(m, y, q, buf)
end
eb_cumtrapz(t, p) = [k == 1 ? 0.0 : sum((t[j]-t[j-1])*(p[j]+p[j-1])/2 for j in 2:k) for k in eachindex(t)]

@testset "Energy bookkeeping (devices, lines, blocks)" begin
    @testset "Device classes, stored energy and declared potentials" begin
        auto, declared = EBNLCap(), EBNLCapDeclared()
        @test device_energy_class(auto) === :conservative
        @test device_energy_class(declared) === :declared
        for v in (-1.3, 0.0, 0.4, 2.5)
            exact = 1e-9*v^2/2 + 2e-10*v^4/4
            @test device_energy(auto, [v + 0.3, 0.3]) ≈ exact rtol=1e-10 atol=1e-30
            @test device_energy(declared, [v + 0.3, 0.3]) ≈ exact rtol=1e-12 atol=1e-30
        end
        @test_throws ArgumentError EBBadEnergy()
        @test device_energy_class(EBInductor()) === :quadratic
        @test device_energy(EBInductor(), [0.2, 0.1, 2e-3]) ≈ 1e-6*(2e-3)^2/2 rtol=1e-12
        @test device_energy_class(EBAsymmetric()) === :nonconservative
        @test_throws ArgumentError device_energy(EBAsymmetric(), zeros(3))
        # Junction diode (depletion + diffusion charge): quadrature ∫ v dq
        # against a fine chord sum.
        diode = SpiceDiode(; is=1e-14, cjo=2e-12, tt=1e-9)
        @test device_energy_class(diode) === :conservative
        vs = range(0, 0.7; length=20001)
        qs = [CircuitDynamics.device_values(diode, [v, 0.0]).q[1] for v in vs]
        chord = sum((vs[k]+vs[k-1])/2*(qs[k]-qs[k-1]) for k in 2:length(vs))
        @test device_energy(diode, [0.7, 0.0]) ≈ chord rtol=1e-6
        # The quadrature reuses the workspace's panel buffer: no allocations.
        energy, bytes = eb_quadrature_allocations(diode, CircuitDynamics.SVector(0.7, 0.0))
        @test energy ≈ device_energy(diode, [0.7, 0.0]) rtol=1e-14
        @test bytes == 0
        # Meyer gate charges are not conservative; overlap-only MOSFETs are.
        @test device_energy_class(SpiceMOSFET(; tox=10e-9, cgso=1e-9, w=1e-6, l=1e-6)) === :nonconservative
        @test device_energy_class(SpiceMOSFET(; cgso=1e-9, cgdo=1e-9, w=1e-6, l=1e-6)) === :conservative
        @test device_energy_class(behavioral_device(:I, "1m*V(c)"; terminals=("p", "n"))) === :none
    end

    @testset "Nonlinear capacitor: closed-form stored energy and balance" begin
        t = collect(range(0, 20e-6; length=401))
        for T in (EBNLCap, EBNLCapDeclared)
            c = compile_nonlinear(eb_nlcap(T))
            tracked = solve_transient(c, t; reltol=1e-5, trtol=1, energy=true)
            v = node_voltage(tracked, "a")
            @test tracked.stored_energy ≈ 1e-9 .* v.^2 ./ 2 .+ 2e-10 .* v.^4 ./ 4 rtol=1e-9 atol=1e-24
            @test maximum(abs, tracked.energy_balance) < 1e-3 * maximum(tracked.stored_energy)
            terms = energy_terms(tracked; components=true)
            @test terms.stored == tracked.stored_energy
            @test terms.components["xc"].stored == tracked.stored_energy
            @test all(iszero, terms.nonconservative) && all(iszero, terms.absorbed)
            @test terms.components["v1"].supplied ≈ terms.supplied
            @test terms.components["r1"].dissipated ≈ terms.dissipated
            @test terms.balance ≈ terms.stored .- terms.stored[1] .+ terms.dissipated .- terms.supplied
        end
        # Lossless LC tank with the nonlinear capacitor: stored energy is conserved.
        lc = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("L1 a 0 1u");
            instances=[device_instance(EBNLCapDeclared(), "xc"; terminals=["a", "0"])]))
        r = solve_transient(lc, range(0, 2e-6; length=201); initial=Dict("l1" => 0.0, "xc.v(a,b)" => 1.0),
            reltol=1e-6, trtol=1)
        @test r.stored_energy[1] ≈ 1e-9/2 + 2e-10/4 rtol=1e-12
        @test maximum(abs, r.stored_energy .- r.stored_energy[1]) < 1e-4 * r.stored_energy[1]
        @test maximum(abs, r.energy_balance) < 1e-4 * r.stored_energy[1]
    end

    @testset "RC with junction diode: energy=true vs sample-based" begin
        deck = """drc
        V1 in 0 PULSE(0 2 1n 1n 1n 20n 50n)
        R1 in a 1k
        D1 a 0 dm
        C1 a 0 10p
        .model dm D(IS=1e-14 CJO=2p TT=1n)
        .end"""
        c = spice_compile(spice_circuit(deck))
        t = range(0, 100e-9; length=201)
        tracked = solve_transient(c, t; reltol=1e-5, trtol=1, energy=true)
        steps = solve_transient(c, t; reltol=1e-5, trtol=1, save_steps=true)
        coarse = solve_transient(c, t; reltol=1e-5, trtol=1)
        @test tracked.energy_tracking && !steps.energy_tracking
        terms = energy_terms(tracked)
        @test terms.dissipated[end] > 0
        @test maximum(abs, tracked.energy_balance) < 1e-4 * terms.supplied[end]
        @test maximum(abs, steps.energy_balance) < 1e-4 * terms.supplied[end]
        @test maximum(abs, coarse.energy_balance) < 2e-2 * terms.supplied[end]
        # Same states, same stored energy; integrated terms agree.
        @test coarse.stored_energy == tracked.stored_energy
        stepped = energy_terms(steps)
        @test stepped.balance ≈ steps.energy_balance rtol=1e-9 atol=1e-12 * terms.supplied[end]
        @test stepped.supplied[end] ≈ terms.supplied[end] rtol=2e-2
        # Junction energy equals the device's stored-energy function.
        va = node_voltage(tracked, "a")
        diode = c.devices[1].instance.implementation
        junction = energy_terms(tracked; components=true).components["x_d1"].stored
        @test junction ≈ [device_energy(diode, [v, 0.0]) for v in va]
        # Legacy fixed step tracks by default (no devices): unchanged contract.
        @test !coarse.energy_tracking
    end

    @testset "Ideal line: energy in flight, lossless conservation, matched load" begin
        Z0, TD, tr = 50.0, 1e-9, 0.1e-9
        times = collect(range(0, 10e-9; length=2001))
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), eb_line_netlist(Z0, Z0; tr)))
        r = solve_transient(c, times; maxstep=5e-12)
        e = energy_terms(r; components=true)
        line = e.components["t1"].stored
        # Lossless: the energy in flight is the energy that entered both ports.
        va, vb = node_voltage(r, "a"), node_voltage(r, "b")
        i1, i2 = branch_current(r, "t1"), r.state[end, :]
        port = eb_cumtrapz(r.time, va .* i1 .+ vb .* i2)
        @test maximum(abs, line .- port) < 1e-4 * maximum(line)
        # Matched steady state: (τ/Z0)v²/2 + τZ0 i²/2 with v = 1/2, i = 1/(2Z0).
        @test line[end] ≈ TD/Z0*0.25/2 + TD*Z0*(0.5/Z0)^2/2 rtol=1e-9
        # Matched load: dissipation of a ramp delayed by TD.
        tend = times[end]
        @test e.components["r2"].dissipated[end] ≈ 0.25/Z0*(tend - TD - tr + tr/3) rtol=1e-4
        @test maximum(abs, e.balance) < 1e-4 * e.supplied[end]
        @test maximum(abs, r.energy_balance) < 1e-4 * e.supplied[end]
        # Open line (lossless after the source resistor) and energy=true.
        open = compile_nonlinear(ModelAssembly(ModelRegistry(), eb_line_netlist(25.0, 1e12; tr)))
        ro = solve_transient(open, times; energy=true, maxstep=5e-12)
        @test maximum(abs, ro.energy_balance) < 1e-4 * maximum(ro.stored_energy)
        # Linear engine entry (`compile_netlist`) shares the same bookkeeping.
        rl = solve_transient(compile_netlist(eb_line_netlist(Z0, Z0; tr)), times; maxstep=5e-12)
        @test rl.stored_energy ≈ r.stored_energy && energy_terms(rl).supplied ≈ e.supplied
    end

    @testset "State-space blocks: storage functions and port energy" begin
        C, R1, R2 = 1e-9, 1e3, 2e3
        # R1 in series with (R2 ∥ C), state x = s⋅v_C (P = E does not certify
        # for s = 10): Riccati (available) storage.
        s = 10.0
        E, A, B = fill(C/s, 1, 1), fill(-(1/R1+1/R2)/s, 1, 1), fill(1/R1, 1, 1)
        Cm, D = fill(-1/(R1*s), 1, 1), fill(1/R1, 1, 1)
        auto = LinearStateSpaceBlock(E, A, B, Cm, D; passive=true, name="auto")
        @test auto.storage !== nothing && 0 < auto.storage[1] <= C/s^2
        physical = LinearStateSpaceBlock(E, A, B, Cm, D; passive=true, storage=fill(C/s^2, 1, 1), name="phys")
        none = LinearStateSpaceBlock(E, A, B, Cm, D; name="none")
        @test none.storage === nothing
        @test_throws DimensionMismatch LinearStateSpaceBlock(E, A, B, Cm, D; storage=[1.0 0.0; 0.0 1.0])
        @test_throws ArgumentError LinearStateSpaceBlock(E, A, B, Cm, D; storage=fill(-1.0, 1, 1))
        source = "V1 s 0 PULSE(0 1 1u 10n 10n 5u 20u)\nR0 s a 1k"
        full = compile_nonlinear(ModelAssembly(ModelRegistry(),
            parse_netlist(source * "\nR1 a m 1k\nR2 m 0 2k\nC1 m 0 1n")))
        T = collect(range(0, 20e-6; length=201))
        rf = solve_transient(full, T; reltol=1e-6, trtol=1, energy=true)
        for (blk, class) in ((auto, :storage), (physical, :storage), (none, :port))
            c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist(source);
                instances=[state_space_instance("xb", blk; ports=["a"])]))
            @test device_energy_class(c.devices[1].instance.implementation) === class
            r = solve_transient(c, T; reltol=1e-6, trtol=1, energy=true)
            e = energy_terms(r; components=true)
            @test maximum(abs, r.energy_balance) < 1e-4 * e.supplied[end]
            @test e.supplied ≈ energy_terms(rf).supplied rtol=1e-4
            if class === :storage
                @test all(iszero, e.absorbed)
                d = diff(e.components["xb"].dissipated)
                @test all(>=(-1e-6 * maximum(d)), d)   # passive
            else
                @test all(iszero, r.stored_energy) && e.absorbed[end] > 0
            end
            blk === physical && @test r.stored_energy ≈ rf.stored_energy rtol=1e-4 atol=1e-6 * maximum(rf.stored_energy)
        end
    end

    @testset "CMOS inverter with Meyer charges: non-conservative work" begin
        deck = """inv
        .model nm NMOS(VTO=0.5 KP=200u CGSO=1n CGDO=1n TOX=10n)
        .model pm PMOS(VTO=-0.5 KP=80u CGSO=1n CGDO=1n TOX=10n)
        VDD vs 0 1.8
        RS vs vdd 10
        VIN vi 0 DC 0
        RI vi in 100
        M1 out in 0 0 nm W=1u L=0.18u
        M2 out in vdd vdd pm W=2u L=0.18u
        CL out 0 10f
        .end"""
        c = spice_compile(spice_circuit(deck))
        @test all(b -> device_energy_class(b.instance.implementation) === :nonconservative, c.devices)
        pulse = Dict("vin" => PulseSource(0, 1.8, 0.1e-9, 50e-12, 50e-12, 1e-9, 2e-9))
        t = range(0, 4e-9; length=401)
        tracked = solve_transient(c, t; waveforms=pulse, reltol=1e-4, energy=true)
        e = energy_terms(tracked; components=true)
        @test all(isfinite, tracked.stored_energy) && all(isfinite, tracked.energy_balance)
        @test maximum(abs, tracked.energy_balance) < 2e-3 * e.supplied[end]
        @test e.nonconservative[end] != 0 && abs(e.nonconservative[end]) < 0.1 * e.supplied[end]
        @test e.nonconservative ≈ e.components["x_m1"].nonconservative .+ e.components["x_m2"].nonconservative
        @test e.components["x_m1"].dissipated[end] > 0 && e.components["x_m2"].dissipated[end] > 0
        steps = solve_transient(c, t; waveforms=pulse, reltol=1e-4, save_steps=true)
        @test maximum(abs, steps.energy_balance) < 2e-3 * e.supplied[end]
    end

    @testset "Behavioral source supplies energy" begin
        deck = """beh
        V1 a 0 SIN(0 1 1meg)
        R1 a 0 1k
        B1 b 0 V=2*V(a)
        R2 b c 100
        C2 c 0 1n
        .end"""
        c = spice_compile(spice_circuit(deck))
        r = solve_transient(c, range(0, 3e-6; length=301); reltol=1e-6, trtol=1, save_steps=true)
        e = energy_terms(r; components=true)
        b = e.components["x_b1"]
        vb, vc = node_voltage(r, "b"), node_voltage(r, "c")
        @test b.supplied ≈ eb_cumtrapz(r.time, vb .* (vb .- vc) ./ 100) rtol=1e-6
        @test all(iszero, b.dissipated) && b.supplied[end] > 0
        @test r.stored_energy ≈ 1e-9 .* vc.^2 ./ 2
        @test maximum(abs, r.energy_balance) < 1e-4 * b.supplied[end]
    end

    @testset "Event devices (hysteretic switch)" begin
        deck = """relaxation oscillator
        V1 vdd 0 DC 1
        R1 vdd c 1k
        C1 c 0 1n
        S1 c 0 c 0 sw
        .model sw SW(Ron=10 Roff=1G Vt=0.5 Vh=0.2)
        .end
        """
        c = spice_compile(spice_circuit(deck))
        r = solve_transient(c, range(0, 3e-6; length=301); initial=Dict("c1" => 0.0), reltol=1e-5,
            energy=true)
        @test !isempty(r.events)
        e = energy_terms(r; components=true)
        @test e.components["x_s1"].dissipated[end] > 0
        @test maximum(abs, r.energy_balance) < 1e-3 * e.supplied[end]
    end

    @testset "Linear engine itemized terms" begin
        c = compile_netlist(parse_netlist("V1 a 0 PULSE(0 1 1u 1u 1u 5u 20u)\nR1 a b 1k\nC1 b 0 1n\nL1 b 0 1m"))
        r = solve_transient(c, range(0, 20e-6; length=2001))
        e = energy_terms(r; components=true)
        @test e.stored ≈ r.stored_energy
        @test maximum(abs, e.balance) < 1e-3 * e.supplied[end]
        @test e.components["r1"].dissipated ≈ e.dissipated
        @test sprint(show, e) isa String
    end
end
