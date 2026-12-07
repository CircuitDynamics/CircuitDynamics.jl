using Test
using LinearAlgebra
using CircuitDynamics

include(joinpath(@__DIR__, "..", "..", "examples", "snspd_netlist.jl"))

# Results of the former step-doubling hotspot integrator and of the former
# RK4 nanowire integrator (tight tolerances), recorded before those engines were
# replaced by event devices on the adaptive TD engine (parity references).
const EV_HOTSPOT_LEGACY = Dict(
    1.8e-5 => (kinds=[:switching, :retrapping, :switching, :retrapping, :switching, :retrapping],
        times=[1.0000300000999998e-8, 1.0259949461844115e-8, 3.0000309627000006e-8, 3.0260190228271715e-8, 5.000030962753295e-8, 5.02601902535505e-8],
        current=[1.8e-5, 1.8e-5, 1.8e-5, 1.8e-5, 1.8e-5, 1.8e-5, 9.333118667629698e-6, 1.2743305365368943e-5, 1.4811675894038011e-5, 1.6066196266833777e-5, 1.682709638225828e-5, 1.728860262656833e-5, 1.756851849097472e-5, 1.7738294939531357e-5, 1.784126889045713e-5, 1.7903725342217155e-5, 9.332606629512975e-6, 1.2742994407213907e-5, 1.4811485688804793e-5, 1.6066080902281722e-5, 1.682702641058004e-5, 1.7288560186875485e-5, 1.7568492750167517e-5, 1.7738279327045298e-5, 1.7841259421067585e-5, 1.7903719598779416e-5, 9.33260452714162e-6, 1.274299313207474e-5, 1.4811484915396843e-5, 1.606608043319447e-5, 1.682703265886884e-5],
        resistance=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    2.5e-5 => (kinds=[:switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping, :switching, :retrapping],
        times=[0.0, 2.4754205731843176e-10, 6.762505367398261e-9, 7.018743178238715e-9, 1.0000567546751703e-8, 1.0272215463960763e-8, 1.6787189618498085e-8, 1.7043428322446067e-8, 2.3558392003923646e-8, 2.3814628909511377e-8, 3.000003435200001e-8, 3.025708691875529e-8, 3.6772049246728415e-8, 3.702828600873648e-8, 4.3543249582499275e-8, 4.379948580229217e-8, 5.000003271102905e-8, 5.025704607515708e-8, 5.677200839966535e-8, 5.7028245080265214e-8],
        current=[2.5e-5, 1.1843231766638996e-5, 1.702006863782438e-5, 2.0159958477980044e-5, 9.045527278929404e-6, 1.5323161366266373e-5, 1.1761810169479345e-5, 1.6970663313333962e-5, 2.0129995274152376e-5, 8.9467627777903e-6, 1.5263282828851687e-5, 1.9094420959539678e-5, 5.533152703477885e-6, 1.3192837138271106e-5, 1.783864034480558e-5, 2.0656444083004094e-5, 1.1811800406099536e-5, 1.700100467807304e-5, 2.0148395677162853e-5, 9.007421578369255e-6, 1.530007401166358e-5, 1.9116735794656785e-5, 5.606718235579052e-6, 1.323744943845889e-5, 1.786569889651078e-5, 2.0672855817388255e-5, 1.1811935090659146e-5, 1.700108636784526e-5, 2.0148445224179187e-5, 9.007577559285019e-6, 1.53001692652065e-5],
        resistance=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
)
const EV_SNSPD_RK4 = (current=[2.2599999999999997e-5, 2.2599999999999997e-5, 2.2599999999999997e-5, 3.923734165022617e-6, 1.2603315269711619e-5, 1.724916025078084e-5, 1.9735901872040153e-5, 2.1066958744600753e-5, 2.1779422147651687e-5, 2.216077632653846e-5, 2.2364900509102248e-5, 2.247416031065725e-5, 2.2532642868117623e-5, 2.2563946325367495e-5, 2.2580701858612733e-5, 2.2589670449273237e-5, 2.2594470989921998e-5, 2.259704053416734e-5, 2.259841591209074e-5, 2.2599152098842783e-5, 2.259954615121534e-5, 2.2599757072251215e-5, 2.2599869970146166e-5, 2.259993040003469e-5, 2.259996274582315e-5, 2.2599980059276083e-5, 2.2599989326499628e-5, 2.259999428688695e-5, 2.2599996941990937e-5, 2.2599998363165696e-5, 2.2599999123865735e-5],
    temperature=[2.0, 2.0, 2.0, 6.378776203060418, 3.610861742694939, 2.592602917743219, 2.218006430229241, 2.0802000837294052, 2.0295039619860757, 2.0108539010484425, 2.0039929270524763, 2.001468915772792, 2.0005403839136555, 2.000198796132186, 2.0000731330100208, 2.0000269041308583, 2.0000098974766245, 2.0000036410781687, 2.0000013394778016, 2.000000492766345, 2.0000001812786077, 2.000000066688675, 2.0000000245333913, 2.0000000090253307, 2.0000000033202334, 2.000000001221445, 2.000000000449345, 2.0000000001653055, 2.0000000000608122, 2.0000000000223714, 2.000000000008229])
const EV_NTRON_RK4 = (current1=[0.0, 0.0, 0.0, 1.1904761904761914e-6, 3.8401175969170654e-11, 1.7434106919776147e-15, 7.915072297113701e-20, 3.593437263911451e-24, 1.631417994050155e-28, 7.406626235135957e-33, 3.3626031088951484e-37, 1.5266194497991367e-41, 6.930841580262551e-46, 3.1465972097378754e-50, 1.4285529232880344e-54, 6.485620238647343e-59, 2.944467033334577e-63, 1.3367859651619179e-67, 6.068998893257027e-72, 2.7553212351308417e-76, 1.2509139056192279e-80, 5.679140346033714e-85, 2.578325728498744e-89, 1.1705580699165744e-93, 5.314325416302742e-98, 2.4127000066193388e-102, 1.0953641085063582e-106, 4.972945359606123e-111, 2.2577137006388047e-115, 1.0250004344418759e-119, 4.6534947735346995e-124],
    current2=[2.2599999999999997e-5, 2.2599999999999997e-5, 2.2599999999999997e-5, 4.229118251536868e-6, 1.276677559216474e-5, 1.7336654256514594e-5, 1.9782734038552856e-5, 2.109202619695796e-5, 2.1792839788014337e-5, 2.216795827188868e-5, 2.23687447274312e-5, 2.2476217972452235e-5, 2.2533744255109764e-5, 2.256453585534239e-5, 2.2581017411269346e-5, 2.2589839352439014e-5, 2.2594561397271817e-5, 2.2597088925734537e-5, 2.259844181423013e-5, 2.2599165963258935e-5, 2.2599553572302525e-5, 2.2599761044472848e-5, 2.259987209632317e-5, 2.2599931538095246e-5, 2.2599963354983078e-5, 2.259998038533587e-5, 2.2599989501026823e-5, 2.259999438030459e-5, 2.259999699199381e-5, 2.2599998389930328e-5, 2.2599999138191803e-5])

const EV_REG = load_model_catalog()
ev_inst(id, name, terms, p) = instantiate_model(EV_REG, id, name; parameters=Dict{String,Float64}(p), terminals=terms)
ev_switch(name, terms; kw...) = ev_inst("spice.vswitch", name, terms, Dict(string(k) => Float64(v) for (k, v) in kw))
ev_circuit(text, instances) = compile_nonlinear(ModelAssembly(EV_REG, parse_netlist(text); instances))

# Sawtooth integrator: internal state z with dz/dt = V(p, n)/tau, reset to 0
# when z reaches 1 (a user-defined event device through the public API).
struct EvSawKernel end
function (::EvSawKernel)(y, p)
    z = y[3]
    zero_ = zero(y[1] + z)
    # Terminals draw a small current (1/r); the state row: d(z)/dt - V/tau = 0.
    i = (y[1] - y[2]) / p.r
    return (typeof(y)((zero_, zero_, z + zero_)), typeof(y)((i, -i, -(y[1] - y[2]) / p.tau + zero_)))
end
mutable struct EvSawResets
    count::Int
end
CircuitDynamics.event_count(::EvSawKernel, p) = 1
CircuitDynamics.event_guards!(g, ::EvSawKernel, p, y, t) = (g[1] = y[3] - 1; g)
CircuitDynamics.event_apply!(::EvSawKernel, p, k, y, t) = (p.resets.count += 1; y[3] = 0.0; :reset)
CircuitDynamics.event_initialize!(::EvSawKernel, p, y, t) = false
CircuitDynamics.event_freeze!(::EvSawKernel, p, frozen::Bool) = nothing
CircuitDynamics.event_state(::EvSawKernel, p) = p.resets.count
CircuitDynamics.event_state!(::EvSawKernel, p, s) = (p.resets.count = s; nothing)
CircuitDynamics.event_guard_scale(::EvSawKernel, p, k) = 1e-3

@testset "TD events: located events, hysteretic switches, event devices" begin
    @testset "spice.vswitch: hysteresis, hard switch, static characteristics" begin
        smooth = ev_switch("x_s", ["a", "b", "c", "d"]; vh=-0.1)
        @test event_count(smooth.implementation) == 0
        hyst = ev_switch("x_s", ["a", "b", "c", "d"]; vh=0.2, vt=0.5)
        @test event_count(hyst.implementation) == 1
        @test EV_REG.definitions[("spice.vswitch", 1)].parameters[end].default == 0.0   # SPICE default VH=0
        # Static (DC) characteristics: smooth over vt ± vh, or vt ± 0.1 V for vh = 0.
        for (vc, g) in ((0.35, 1e-6), (0.4, 1e-6), (0.5, 1 / sqrt(10 * 1e6)), (0.6, 1e-1), (0.65, 1e-1))
            c = ev_circuit("V1 a 0 DC 1\nVC c 0 DC $vc", [ev_switch("x_s", ["a", "0", "c", "0"]; ron=10, roff=1e6, vt=0.5)])
            @test -model_state(solve_dc(c), "i:v1") ≈ g rtol=1e-12
        end
        c = ev_circuit("V1 a 0 DC 1\nVC c 0 DC 0.5", [ev_switch("x_s", ["a", "0", "c", "0"]; ron=10, roff=1e6, vt=0.5, vh=0.2)])
        @test -model_state(solve_dc(c), "i:v1") ≈ 1 / sqrt(10 * 1e6) rtol=1e-12
        @test_throws ArgumentError HystereticSwitch(; vh=-1)
        @test_throws ArgumentError HystereticSwitch(; ron=0)
    end

    @testset "Hysteretic relaxation oscillator: period vs analytic" begin
        Vdd, R1, C1, ron, roff, vt, vh = 1.0, 1e3, 1e-9, 10.0, 1e9, 0.5, 0.2
        c = ev_circuit("V1 vdd 0 DC $Vdd\nR1 vdd c $R1\nC1 c 0 $C1",
            [ev_switch("x_s", ["c", "0", "c", "0"]; ron, roff, vt, vh)])
        VH, VL = vt + vh, vt - vh
        r1, V1 = R1 * roff / (R1 + roff), Vdd * roff / (R1 + roff)
        r2, V2 = R1 * ron / (R1 + ron), Vdd * ron / (R1 + ron)
        period = r1 * C1 * log((V1 - VL) / (V1 - VH)) + r2 * C1 * log((VH - V2) / (VL - V2))
        first_on = r1 * C1 * log(V1 / (V1 - VH))
        times = collect(range(0, 12e-6; length=1201))
        dc_before = solve_dc(c).state
        for (kw, bound) in (((;), 1e-2), ((; reltol=1e-6, trtol=1), 2e-4))
            r = solve_transient(c, times; initial=Dict("v(c)" => 0.0), kw...)
            on = [e.time for e in r.events if e.kind == :on]
            off = [e.time for e in r.events if e.kind == :off]
            @test length(on) >= 12 && abs(length(on) - length(off)) <= 1
            @test all(e -> e.device == "x_s" && e.guard == 1, r.events)
            @test [e.kind for e in r.events][1:4] == [:on, :off, :on, :off]
            @test event_times(r) == [e.time for e in r.events] && issorted(event_times(r))
            @test maximum(abs, diff(on) .- period) / period < bound
            @test abs(on[1] - first_on) / first_on < bound
            # Thresholds are met at the events.
            @test all(e -> abs((e.before[3] - e.before[4]) - (e.kind == :on ? VH : VL)) < 1e-3, r.events)
            v = node_voltage(r, "c")
            @test maximum(v) < VH + 2e-3 && minimum(v[times .> first_on]) > VL - 2e-3
            # Terminal currents use the mode valid at each sample (left-sided at events).
            i = r.currents["x_s.p"]
            for k in eachindex(times)
                any(e -> abs(e.time - times[k]) < 1e-15, r.events) && continue
                @test any(R -> isapprox(i[k], v[k] / R; rtol=1e-9, atol=1e-15), (ron, roff))
            end
        end
        # The caller's circuit keeps its static modes; runs are deterministic.
        @test solve_dc(c).state == dc_before
        r1run = solve_transient(c, times; initial=Dict("v(c)" => 0.0))
        r2run = solve_transient(c, times; initial=Dict("v(c)" => 0.0))
        @test r1run.state == r2run.state && event_times(r1run) == event_times(r2run)
        @test r1run.circuit === c
    end

    @testset "Buck converter (hard switch + diode + LC): ripple and average" begin
        Vin, T, D, L, C, R, ron = 12.0, 10e-6, 0.5, 100e-6, 10e-6, 5.0, 0.01
        net = "V1 in 0 DC $Vin\nVG g 0 PULSE(0 5 0 10n 10n $(D*T-10e-9) $T)\nL1 sw out $L\nC1 out 0 $C\nR1 out 0 $R"
        c = ev_circuit(net, [ev_switch("x_s", ["in", "sw", "g", "0"]; ron, roff=1e7, vt=2.5, vh=0),
            ev_inst("spice.diode", "x_d", ["0", "sw"], Dict("is" => 1e-14, "n" => 1.0))])
        periods = 300
        times = collect(range(0, periods * T; length=periods * 100 + 1))
        r = solve_transient(c, times; reltol=1e-4)
        @test length(r.events) == 2periods
        @test all(e -> abs(mod(e.time, T) - (e.kind == :on ? 5e-9 : D * T + 5e-9)) < 1e-11, r.events)
        last10 = findall(t -> t >= (periods - 10) * T, r.time)
        vout, il = node_voltage(r, "out")[last10], branch_current(r, "l1")[last10]
        vavg = sum(vout) / length(vout)
        IL = vavg / R
        Vd = CircuitDynamics._SPICE_VT * log(IL / 1e-14 + 1)
        vpred = D * (Vin - IL * ron) - (1 - D) * Vd
        di = (Vin - IL * ron - vpred) * D * T / L
        @test abs(vavg - vpred) / vpred < 1e-3
        @test abs((maximum(il) - minimum(il)) - di) / di < 5e-3
        @test abs((maximum(vout) - minimum(vout)) - di * T / (8C)) / (di * T / (8C)) < 2e-2
    end

    @testset "SPICE deck: S element with hysteresis and default VH=0" begin
        deck = """relaxation oscillator
        V1 vdd 0 DC 1
        R1 vdd c 1k
        C1 c 0 1n
        S1 c 0 c 0 sw
        .model sw SW(Ron=10 Roff=1G Vt=0.5 Vh=0.2)
        .ic V(c)=0
        .tran 10n 6u
        .end
        """
        r = run_netlist(deck)["tran"].solution
        @test r isa NonlinearTransientResult
        @test count(e -> e.kind == :on, r.events) >= 5
        on = [e.time for e in r.events if e.kind == :on]
        @test all(d -> abs(d - 8.55879e-7) / 8.55879e-7 < 2e-2, diff(on))
        # vh = 0 (default) in this self-controlled loop is a sliding mode at vt:
        # zero-time chatter is reported, not integrated through.
        @test_throws CircuitSolveError run_netlist(replace(deck, " Vh=0.2" => ""))
        buck = """buck
        V1 in 0 DC 12
        VG g 0 PULSE(0 5 0 10n 10n 4.99u 10u)
        S1 in sw g 0 sw
        D1 0 sw dd
        L1 sw out 100u
        C1 out 0 10u
        R1 out 0 5
        .model sw SW(Ron=0.01 Roff=10Meg Vt=2.5)
        .model dd D(Is=1e-14)
        .tran 1u 200u
        .end
        """
        b = run_netlist(buck)["tran"].solution
        @test length(b.events) == 40
        @test all(e -> abs(e.before[3] - 2.5) < 1e-3, b.events)   # hard switch at vt
    end

    @testset "User event device: internal-state reset (sawtooth)" begin
        tau, vin = 1e-6, 2.0
        device = TerminalDevice("Saw", ("p", "n"), EvSawKernel(); states=(("z", :voltage),),
            parameters=(; r=1e6, tau, resets=EvSawResets(0)), energy=:passive)
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 a 0 DC $vin\nR1 a 0 1k");
            instances=[device_instance(device, "x_saw"; terminals=["a", "0"])]))
        times = collect(range(0, 5e-6; length=501))
        r = solve_transient(c, times; initial=Dict(only(c.storage_names) => 0.0), reltol=1e-6)
        z = model_state(r, "x_saw.z")
        @test all(e -> e.kind == :reset && e.after[3] == 0 && abs(e.before[3] - 1) < 1e-8, r.events)
        @test length(r.events) == 9
        @test maximum(abs, diff(event_times(r)) .- tau / vin) < 1e-9 * tau
        @test maximum(z) <= 1 + 1e-8 && minimum(z) >= 0
        @test device.parameters.resets.count == 0      # the run used a private copy
    end

    @testset "Zero-time chatter is an explicit error" begin
        c = ev_circuit("V1 vdd 0 DC 1\nR1 vdd c 1k", [ev_switch("x_s", ["c", "0", "c", "0"]; ron=10, roff=1e9, vt=0.5)])
        @test_throws CircuitSolveError solve_transient(c, [0, 1e-6])
    end

    @testset "Hotspot event device vs the former step-doubling integrator" begin
        times = range(0, 60e-9; length=601)
        for bias in (18e-6, 25e-6)
            ref = EV_HOTSPOT_LEGACY[bias]
            case = snspd_figure_case(bias; times)
            u = case.trace
            p = hotspot_parameters(case.model)
            @test [e.kind for e in u.events] == ref.kinds
            @test maximum(abs, [e.time for e in u.events] .- ref.times) < 2e-12
            @test maximum(abs, branch_current(u, "lwire")[1:20:601] .- ref.current) < 1e-7
            @test maximum(abs, hotspot_resistance(u, "lwire")[1:20:601] .- ref.resistance) < 0.02 * p.normal_resistance
            @test maximum(abs, u.energy_balance) < 5e-20
            @test event_times(u) == [e.time for e in u.events]
        end
    end

    @testset "Nanowires on the adaptive engine vs the former RK4 integrator" begin
        w = Nanowire(; inductance=80e-9, heat_capacity=2e-18, thermal_conductance=2e-9, bath_temperature=2,
            critical_temperature=8, critical_current=25e-6, normal_resistance=1000)
        d = SNSPD(w; bias_current=22.6e-6)
        times = collect(range(0, 30e-9; length=301))
        photon = EnergyPulse(2e-9, 5e-12, 1.28e-19)
        trace = simulate_snspd(d, times; photons=[photon])
        @test trace.metadata.method == :adaptive_td
        @test maximum(abs, trace.current[1:10:end, 1] .- EV_SNSPD_RK4.current) < 1e-8
        @test maximum(abs, trace.temperature[1:10:end, 1] .- EV_SNSPD_RK4.temperature) < 1e-2
        @test maximum(abs, trace.energy_balance) < 1e-24     # exact discrete energy bookkeeping
        tight = simulate_snspd(d, times; photons=[photon], rtol=1e-7)
        @test maximum(abs, tight.current[1:10:end, 1] .- EV_SNSPD_RK4.current) < 1e-9
        gate = Nanowire(; inductance=5e-9, heat_capacity=0.5e-18, thermal_conductance=0.5e-9, bath_temperature=2,
            critical_temperature=8, critical_current=5e-6, normal_resistance=1000)
        nt = NTron(gate, w; channel_bias_current=22.6e-6, thermal_coupling=2e-9)
        pulse = CurrentPulse(2e-9, 1e-9, 25e-6)
        uni = simulate_ntron(nt, times; gate_pulses=[pulse])
        @test maximum(abs, uni.current[1:10:end, 1] .- EV_NTRON_RK4.current1) < 2e-8
        @test maximum(abs, uni.current[1:10:end, 2] .- EV_NTRON_RK4.current2) < 2e-8
        @test uni.coupling_power[:, 1] == -uni.coupling_power[:, 2]
        # Galvanic n-tron with constant resistance laws: exact linear dynamics.
        g2 = Nanowire(; inductance=5e-9, heat_capacity=1e-17, thermal_conductance=1e-8, bath_temperature=2,
            critical_temperature=8, critical_current=5e-6, normal_resistance=1000, resistance_law=(w, i, t) -> 10.0)
        c2 = Nanowire(; inductance=80e-9, heat_capacity=2e-17, thermal_conductance=2e-8, bath_temperature=2,
            critical_temperature=8, critical_current=25e-6, normal_resistance=1000, resistance_law=(w, i, t) -> 100.0)
        gd = GalvanicNTron(g2, c2; gate_bias_current=1e-6, channel_bias_current=10e-6, thermal_coupling=2e-9)
        mass, dissipation, forcing = [45e-9 40e-9; 40e-9 80e-9], [110.0 50.0; 50.0 150.0], [50e-6, 500e-6]
        equilibrium = dissipation \ forcing
        time = collect(range(0, 2e-9; length=101))
        oracle = reduce(vcat, transpose.([equilibrium - exp(-(mass \ dissipation) * t) * equilibrium for t in time]))
        tr = simulate_ntron(gd, time; initial=[0, 0, 2, 2], rtol=1e-8, atol_current=1e-14, atol_temperature=1e-9)
        @test maximum(abs, tr.current .- oracle) < 1e-11
        @test tr.metadata.physical_model == :galvanic_three_terminal_lumped_phenomenological
        typed = Nanowire(; inductance=5e-9, heat_capacity=1e-17, thermal_conductance=1e-8, bath_temperature=2,
            critical_temperature=8, critical_current=5e-6, normal_resistance=1000,
            resistance_law=(w, i::Float64, t::Float64) -> 10.0)
        @test_throws ArgumentError simulate_snspd(SNSPD(typed; bias_current=1e-6), time)
    end
end
