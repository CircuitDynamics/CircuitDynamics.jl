using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics

# SPICE compact models registered as N-terminal devices:
# analytic DC curves, hand-derived small-signal parameters, circuits.

const _SEMI_REG = load_model_catalog()
const _SEMI_VT = CircuitDynamics._SPICE_VT

semi_circuit(text, insts) = compile_nonlinear(ModelAssembly(_SEMI_REG, parse_netlist(text); instances=insts))
semi_inst(id, name, terminals, parameters=Dict()) =
    instantiate_model(_SEMI_REG, id, name; terminals, parameters)

semi_alloc(ev, x) = (evaluate!(ev, x); @allocated evaluate!(ev, x))

function semi_bisect(f, a, b; tol=1e-15)
    fa = f(a)
    for _ in 1:400
        m = (a+b)/2
        fm = f(m)
        (sign(fm) == sign(fa)) ? (a = m; fa = fm) : (b = m)
        abs(b-a) <= tol*max(1, abs(m)) && break
    end
    return (a+b)/2
end

function semi_fd_check(c, x; h=1e-7)
    ev = NonlinearEvaluator(c)
    evaluate!(ev, x)
    df, dq = Matrix(ev.df), Matrix(ev.dq)
    n = length(x)
    Jf, Jq = zeros(n, n), zeros(n, n)
    for j in 1:n
        s = h*max(1.0, abs(x[j]))
        xp, xm = copy(x), copy(x); xp[j] += s; xm[j] -= s
        evaluate!(ev, xp; jacobian=false); fp, qp = copy(ev.f), copy(ev.q)
        evaluate!(ev, xm; jacobian=false); fm, qm = copy(ev.f), copy(ev.q)
        Jf[:, j] = (fp-fm)/(2s); Jq[:, j] = (qp-qm)/(2s)
    end
    return norm(Jf-df, Inf)/max(norm(df, Inf), eps()), norm(Jq-dq, Inf)/max(norm(dq, Inf), 1e-300)
end

const SEMI_NMOS = Dict("vto"=>0.7, "kp"=>1e-4, "w"=>2e-6, "l"=>1e-6, "lambda"=>0.02, "tox"=>2e-8,
    "cgso"=>2e-10, "cgdo"=>2e-10, "cgbo"=>1e-10, "cbd"=>2e-15, "cbs"=>2e-15)
const SEMI_PMOS = Dict("vto"=>-0.7, "kp"=>5e-5, "w"=>4e-6, "l"=>1e-6, "lambda"=>0.02, "tox"=>2e-8,
    "cgso"=>2e-10, "cgdo"=>2e-10, "cgbo"=>1e-10, "cbd"=>2e-15, "cbs"=>2e-15)

@testset "SPICE semiconductor devices" begin
    @testset "Catalog ids, parameter names and terminal binding" begin
        expected = Dict(
            "spice.diode" => (["a", "k"], ["is", "n", "rs", "cjo", "vj", "m", "tt", "bv", "ibv", "area", "gmin"]),
            "spice.npn" => (["c", "b", "e", "s"], ["is", "bf", "br", "nf", "nr", "vaf", "var", "ikf", "ikr",
                "ise", "ne", "isc", "nc", "rb", "re", "rc", "cje", "vje", "mje", "cjc", "vjc", "mjc", "tf", "tr", "area", "gmin"]),
            "spice.nmos" => (["d", "g", "s", "b"], ["vto", "kp", "gamma", "phi", "lambda", "rd", "rs", "cbd",
                "cbs", "cgso", "cgdo", "cgbo", "tox", "w", "l", "m", "gmin"]),
            "spice.njf" => (["d", "g", "s"], ["vto", "beta", "lambda", "rd", "rs", "cgs", "cgd", "is", "area", "gmin"]),
            "spice.vswitch" => (["p", "n", "cp", "cn"], ["ron", "roff", "vt", "vh"]))
        expected["spice.pnp"] = expected["spice.npn"]
        expected["spice.pmos"] = expected["spice.nmos"]
        expected["spice.pjf"] = expected["spice.njf"]
        for (id, (terminals, params)) in expected
            d = _SEMI_REG.definitions[(id, 1)]
            @test d.terminals == terminals
            @test [p.name for p in d.parameters] == params
            @test d.capabilities == [:dc, :ac, :td, :hb]
            @test d.energy == :passive && d.noise == :unsupported && !d.reducible
        end
        q3 = semi_inst("spice.npn", "xq", ["c", "b", "e"])
        @test q3.terminals == ["c", "b", "e", "0"]
        @test_throws ArgumentError semi_inst("spice.npn", "xq", ["c", "b"])
        @test_throws ArgumentError semi_inst("spice.nmos", "xm", ["d", "g", "s"])
        @test_throws ArgumentError semi_inst("spice.diode", "xd", ["a", "k"], Dict("m"=>1.0))
        @test_throws ArgumentError semi_inst("spice.diode", "xd", ["a", "k"], Dict("is"=>0.0))
        @test_throws ArgumentError instantiate_model(_SEMI_REG, "spice.diode", "xd"; ports=Dict("branch"=>("a", "k")))
        @test_throws ArgumentError instantiate_model(_SEMI_REG, "nonlinear.diode", "xd"; terminals=["a", "k"])
        # SPICE reader call pattern: flattened names, Float64 parameter dictionaries
        m = instantiate_model(_SEMI_REG, "spice.nmos", "x_x1:m3";
            parameters=Dict{String,Float64}("vto"=>0.5, "w"=>2e-6, "l"=>1e-6, "m"=>2.0),
            terminals=["x1:d", "x1:g", "0", "0"])
        @test m.name == "x_x1:m3" && m.terminals == ["x1:d", "x1:g", "0", "0"]
        @test m.implementation.parameters.beta ≈ 2e-5*2*2
        # vh = 0 (SPICE/LTspice default) is the event-driven hard switch.
        hard = instantiate_model(_SEMI_REG, "spice.vswitch", "x_s1";
            parameters=Dict{String,Float64}("vh"=>0.0), terminals=["a", "b", "c", "d"])
        @test hard.implementation.kernel isa CircuitDynamics._HystSwitchKernel && event_count(hard.implementation) == 1
        @test_throws ArgumentError instantiate_model(_SEMI_REG, "spice.vswitch", "x_s1";
            parameters=Dict{String,Float64}("ron"=>0.0), terminals=["a", "b", "c", "d"])
    end

    @testset "Diode: hand Jacobians, IV with rs, breakdown, junction charge" begin
        d = SpiceDiode(is=1e-14, n=1.5, cjo=2e-12, vj=0.8, m=0.4, tt=5e-9, gmin=0)
        vte = 1.5*_SEMI_VT
        for v in (-2.0, -0.2, 0.0, 0.3, 0.39, 0.6)
            vals = device_values(d, [v, 0.0])
            i, g = 1e-14*expm1(v/vte), 1e-14/vte*exp(v/vte)
            cj = v < 0.4 ? 2e-12*(1-v/0.8)^-0.4 : 2e-12/(0.5^1.4)*(1-0.5*1.4+0.4*v/0.8)
            @test vals.f ≈ [i, -i] rtol=1e-12
            @test vals.df[1, 1] ≈ g rtol=1e-12
            @test vals.dq[1, 1] ≈ cj+5e-9g rtol=1e-12
        end
        # charge continuity at fc*vj
        q(v) = device_values(d, [v, 0.0]).q[1]
        @test q(0.4-1e-12) ≈ q(0.4+1e-12) rtol=1e-9
        # IV with series resistance: V = I rs + nVt log(1 + I/is)
        for vs in (0.5, 0.75, 1.0)
            c = semi_circuit("V1 a 0 DC $vs", [semi_inst("spice.diode", "xd", ["a", "0"],
                Dict("is"=>1e-14, "n"=>1.2, "rs"=>20.0, "area"=>2.0, "gmin"=>0.0))])
            op = solve_dc(c)
            i = -model_state(op, "i:v1")
            expect = semi_bisect(I -> I*10+1.2*_SEMI_VT*log1p(I/2e-14)-vs, 0.0, vs/10)
            @test i ≈ expect rtol=1e-8
            @test device_currents(c, "xd", op.state) ≈ [i, -i] rtol=1e-8
        end
        # breakdown: current -ibv at v = -bv
        db = SpiceDiode(bv=5.0, ibv=1e-3, gmin=0)
        @test device_values(db, [-5.0, 0.0]).f[1] ≈ -1e-3-1e-14 rtol=1e-12
        c = semi_circuit("V1 in 0 DC -20\nR1 in a 1k", [semi_inst("spice.diode", "xd", ["a", "0"],
            Dict("bv"=>5.0, "ibv"=>1e-3))])
        op = solve_dc(c)
        va = node_voltage(op, "a")
        @test (-20-va)/1e3 ≈ device_currents(c, "xd", op.state)[1] rtol=1e-9
        @test -5.5 < va < -5.0
        @test semi_alloc(NonlinearEvaluator(c), op.state) == 0
    end

    @testset "BJT: forward-active Ic/Ib, Early, FD Jacobians, CE amplifier DC+AC" begin
        p = Dict("is"=>1e-15, "bf"=>120.0, "br"=>2.0, "vaf"=>60.0, "ise"=>1e-14, "ne"=>1.8, "gmin"=>0.0)
        for (vbe, vce) in ((0.6, 2.0), (0.68, 5.0), (0.72, 1.0))
            c = semi_circuit("VB b 0 DC $vbe\nVC c 0 DC $vce", [semi_inst("spice.npn", "xq", ["c", "b", "0"], p)])
            op = solve_dc(c)
            vbc = vbe-vce
            ebe, ebc = expm1(vbe/_SEMI_VT), expm1(vbc/_SEMI_VT)
            qb = 1/(1-vbc/60)
            ic = 1e-15*(ebe-ebc)/qb-1e-15/2*ebc
            ib = 1e-15/120*ebe+1e-14*expm1(vbe/(1.8*_SEMI_VT))+1e-15/2*ebc
            @test -model_state(op, "i:vc") ≈ ic rtol=1e-10
            @test -model_state(op, "i:vb") ≈ ib rtol=1e-10
        end
        pnp = semi_circuit("VB b 0 DC -0.65\nVC c 0 DC -3", [semi_inst("spice.pnp", "xq", ["c", "b", "0"],
            Dict("is"=>1e-15, "bf"=>80.0, "gmin"=>0.0))])
        op = solve_dc(pnp)
        @test model_state(op, "i:vc") ≈ 1e-15*expm1(0.65/_SEMI_VT) rtol=1e-6
        # internal nodes rb/re/rc and charges: FD Jacobian check at a biased state
        full = Dict("is"=>1e-15, "bf"=>100.0, "vaf"=>50.0, "var"=>20.0, "ikf"=>0.05, "ikr"=>0.01,
            "rb"=>50.0, "re"=>2.0, "rc"=>10.0, "cje"=>1e-12, "cjc"=>5e-13, "tf"=>1e-10, "tr"=>1e-8,
            "isc"=>1e-14)
        c = semi_circuit("VC vc 0 DC 5\nRC vc c 1k\nVB vb 0 DC 1\nRB vb b 10k\nRE e 0 100",
            [semi_inst("spice.npn", "xq", ["c", "b", "e"], full)])
        @test c.unknown_names[end-2:end] == ["xq.c_int", "xq.b_int", "xq.e_int"]
        op = solve_dc(c)
        ef, eq = semi_fd_check(c, op.state)
        @test ef < 1e-6 && eq < 1e-5
        @test semi_alloc(NonlinearEvaluator(c), op.state) == 0
        # common-emitter amplifier: DC bias and AC gain vs small-signal analysis
        c = semi_circuit("VCC vcc 0 DC 10\nRC vcc c 2k\nVB vb 0 DC 1 AC 1\nRB vb b 100k",
            [semi_inst("spice.npn", "xq", ["c", "b", "0"], Dict("is"=>1e-15, "bf"=>100.0, "vaf"=>80.0,
                "cje"=>1e-12, "cjc"=>0.5e-12, "tf"=>1e-10))])
        op = solve_dc(c)
        ic, ibase = device_currents(c, "xq", op.state)[1:2]
        vbe, vce = node_voltage(op, "b"), node_voltage(op, "c")
        @test ibase ≈ (1-vbe)/100e3 rtol=1e-6
        @test ic ≈ (10-vce)/2e3 rtol=1e-6
        @test ic/ibase ≈ 100*(1+(vce-vbe)/80) rtol=1e-3
        # small signal: gm, rπ, ro, Cπ = cje(·)+tf·gm, Cμ = cjc(·)
        h = 1e-6
        f(vb, vc) = begin
            v = device_values(op.circuit.devices[1].instance.implementation, [vc, vb, 0.0, 0.0])
            v.f[1:2]
        end
        gm = (f(vbe+h, vce)[1]-f(vbe-h, vce)[1])/(2h)
        go = (f(vbe, vce+h)[1]-f(vbe, vce-h)[1])/(2h)
        gpi = (f(vbe+h, vce)[2]-f(vbe-h, vce)[2])/(2h)
        @test gm ≈ ic/_SEMI_VT rtol=2e-2
        ac = solve_ac(c, Frequency([10.0]); operating_point=op)
        expect = -gm*(1/(1/2e3+go))*(1/(1+gpi*100e3))
        @test node_voltage(ac, "c")[1] ≈ expect rtol=1e-4
        # high-frequency roll-off is present (Miller / Cπ)
        @test abs(node_voltage(solve_ac(c, 1e8; operating_point=op), "c")[1]) < abs(expect)/2
    end

    @testset "MOSFET level 1: cutoff/triode/saturation, hand Jacobians, Meyer charges" begin
        m = SpiceMOSFET(vto=0.7, kp=1e-4, w=10e-6, l=1e-6, lambda=0.05, gamma=0.4, phi=0.7, gmin=0)
        β = 1e-4*10
        vth(vbs) = 0.7+0.4*((vbs <= 0 ? sqrt(0.7-vbs) : sqrt(0.7)-vbs/(2sqrt(0.7)))-sqrt(0.7))
        for (vgs, vds, vbs) in ((0.5, 1.0, 0.0), (2.0, 3.0, 0.0), (2.0, 0.4, -1.0), (1.5, -0.3, 0.0))
            vals = device_values(m, [vds, vgs, 0.0, vbs])
            vt = vds >= 0 ? vth(vbs) : vth(vbs-vds)
            vgst = vds >= 0 ? vgs-vt : vgs-vds-vt
            vd = abs(vds)
            ids = vgst <= 0 ? 0.0 : vgst <= vd ? β/2*vgst^2*(1+0.05vd) : β*vd*(vgst-vd/2)*(1+0.05vd)
            ids *= sign(vds)
            bulk = 1e-14*expm1((vbs-vds)/_SEMI_VT)       # b → d junction
            @test vals.f[1] ≈ ids-bulk rtol=1e-10 atol=1e-20
            if vds > 0 && vgst > vd      # triode: hand derivatives
                @test vals.df[1, 2] ≈ β*vd*(1+0.05vd) rtol=1e-9
                @test vals.df[1, 1] ≈ β*(vgst-vd)*(1+0.05vd)+β*vd*(vgst-vd/2)*0.05 rtol=1e-6
            elseif vds > 0 && vgst > 0   # saturation
                @test vals.df[1, 2] ≈ β*vgst*(1+0.05vd) rtol=1e-9
                @test vals.df[1, 1] ≈ β/2*vgst^2*0.05 rtol=1e-6
                dvt = 0.4/(2sqrt(0.7-vbs))   # body effect gmb = gm·dvth/dvsb
                @test vals.df[1, 4] ≈ β*vgst*(1+0.05vd)*dvt rtol=1e-6
            end
        end
        # Meyer: self capacitances of the intrinsic charges
        mc = SpiceMOSFET(vto=0.7, kp=1e-4, w=10e-6, l=1e-6, tox=2e-8)
        cox = 3.9*8.854187817e-12/2e-8*10e-6*1e-6
        sat = device_values(mc, [3.0, 2.0, 0.0, 0.0])            # saturation
        @test -sat.dq[3, 2] ≈ 2cox/3 rtol=1e-10                    # Cgs
        @test abs(sat.dq[1, 2]) < 1e-12*cox                        # Cgd = 0
        @test sat.dq[3, 3] ≈ 2cox/3 rtol=1e-10                     # Meyer Cgs = ∂qgs/∂vgs|vgd
        @test abs(sat.dq[1, 1]) < 1e-12*cox                        # Meyer Cgd = 0
        lin = device_values(mc, [1e-9, 2.0, 0.0, 0.0])            # vds → 0
        @test lin.dq[3, 3] ≈ cox/2 rtol=1e-6                       # Meyer Cgs = Cox/2
        @test lin.dq[1, 1] ≈ cox/2 rtol=1e-6                       # Meyer Cgd = Cox/2
        acc = device_values(mc, [0.0, -2.0, 0.0, 0.0])            # accumulation: Cgb = Cox
        @test -acc.dq[4, 2] ≈ cox rtol=1e-10
        @test sum(sat.q) ≈ 0 atol=1e-30
        # DC currents through the circuit (sources on every terminal)
        for (vgs, vds) in ((0.3, 2.0), (1.5, 0.2), (1.5, 3.0))
            c = semi_circuit("VG g 0 DC $vgs\nVD d 0 DC $vds", [semi_inst("spice.nmos", "xm", ["d", "g", "0", "0"],
                Dict("vto"=>0.7, "kp"=>1e-4, "w"=>10e-6, "l"=>1e-6, "lambda"=>0.05, "gmin"=>0.0))])
            op = solve_dc(c)
            vgst = vgs-0.7
            ids = vgst <= 0 ? 0.0 : vgst <= vds ? β/2*vgst^2*(1+0.05vds) : β*vds*(vgst-vds/2)*(1+0.05vds)
            @test -model_state(op, "i:vd") ≈ ids-1e-14*expm1(-vds/_SEMI_VT) rtol=1e-10 atol=1e-11
        end
        # PMOS mirror image
        c = semi_circuit("VG g 0 DC -1.5\nVD d 0 DC -3", [semi_inst("spice.pmos", "xm", ["d", "g", "0", "0"],
            Dict("vto"=>-0.7, "kp"=>5e-5, "w"=>10e-6, "l"=>1e-6, "gmin"=>0.0))])
        @test model_state(solve_dc(c), "i:vd") ≈ 5e-4/2*0.8^2 rtol=1e-8
        # FD check with internal drain/source nodes
        c = semi_circuit("VG g 0 DC 1.8\nVD vd 0 DC 2\nR1 vd d 1k\nVB b 0 DC -0.5",
            [semi_inst("spice.nmos", "xm", ["d", "g", "0", "b"], merge(SEMI_NMOS, Dict("rd"=>30.0, "rs"=>20.0, "gamma"=>0.5)))])
        @test c.unknown_names[end-1:end] == ["xm.d_int", "xm.s_int"]
        op = solve_dc(c)
        ef, eq = semi_fd_check(c, op.state)
        @test ef < 1e-6 && eq < 1e-5
        @test semi_alloc(NonlinearEvaluator(c), op.state) == 0
        # fetlim/limvds wiring through limit_step!
        ev = NonlinearEvaluator(c)
        xo = copy(op.state); xt = copy(xo)
        ig = findfirst(==("v:g"), c.unknown_names)
        xt[ig] += 20.0
        @test limit_step!(ev, xt, xo)
        @test xt[ig] < xo[ig]+20
        xt = copy(xo); xt .+= 1e-9
        @test !limit_step!(ev, xt, xo)
    end

    @testset "JFET: saturation and linear currents, gate junctions" begin
        β = 1e-4*2
        for (vgs, vds) in ((-1.0, 3.0), (-0.5, 0.3), (-2.5, 1.0), (0.3, 2.0))
            c = semi_circuit("VG g 0 DC $vgs\nVD d 0 DC $vds", [semi_inst("spice.njf", "xj", ["d", "g", "0"],
                Dict("vto"=>-2.0, "beta"=>1e-4, "lambda"=>0.01, "area"=>2.0, "cgs"=>1e-12, "cgd"=>1e-12, "gmin"=>0.0))])
            op = solve_dc(c)
            vgst = vgs+2
            id = vgst <= 0 ? 0.0 : vgst >= vds ? β*(1+0.01vds)*vds*(2vgst-vds) : β*(1+0.01vds)*vgst^2
            igd = 2e-14*expm1((vgs-vds)/_SEMI_VT)
            igs = 2e-14*expm1(vgs/_SEMI_VT)
            @test -model_state(op, "i:vd") ≈ id-igd rtol=1e-10 atol=1e-17
            @test -model_state(op, "i:vg") ≈ igs+igd rtol=1e-10 atol=1e-17
        end
        c = semi_circuit("VG g 0 DC 1\nVD d 0 DC -3", [semi_inst("spice.pjf", "xj", ["d", "g", "0"],
            Dict("vto"=>-2.0, "beta"=>1e-4, "rd"=>10.0, "rs"=>10.0))])
        op = solve_dc(c)
        ef, _ = semi_fd_check(c, op.state)
        @test ef < 1e-6
        @test model_state(op, "i:vd") > 0
    end

    @testset "Smooth switch" begin
        for (vc, r) in ((-1.0, 1e6), (2.0, 10.0), (0.5, sqrt(10.0*1e6))), vh in (0.5, -0.5)
            c = semi_circuit("V1 a 0 DC 1\nVC c 0 DC $vc", [semi_inst("spice.vswitch", "xs", ["a", "0", "c", "0"],
                Dict("ron"=>10.0, "roff"=>1e6, "vt"=>0.5, "vh"=>vh))])
            @test -model_state(solve_dc(c), "i:v1") ≈ 1/r rtol=1e-12
        end
    end

    @testset "CMOS inverter VTC (DC sweep) vs square-law analysis" begin
        p = Dict("vto"=>0.7, "kp"=>1e-4, "w"=>10e-6, "l"=>1e-6)
        q = Dict("vto"=>-0.7, "kp"=>5e-5, "w"=>20e-6, "l"=>1e-6)
        c = semi_circuit("VDD vdd 0 DC 3.3\nVIN in 0 DC 0",
            [semi_inst("spice.nmos", "xn", ["out", "in", "0", "0"], p),
             semi_inst("spice.pmos", "xp", ["out", "in", "vdd", "vdd"], q)])
        β = 1e-3
        sq(vgst, vds) = vgst <= 0 ? 0.0 : vgst <= vds ? β/2*vgst^2 : β*vds*(vgst-vds/2)
        leak(v) = 1e-14*(expm1(-v/_SEMI_VT)-expm1((v-3.3)/_SEMI_VT))
        guess = nothing
        vtc = Float64[]
        for vin in 0:0.1:3.3
            op = solve_dc(c; sources=Dict("vin"=>vin), initial=guess)
            guess = op
            vout = node_voltage(op, "out")
            push!(vtc, vout)
            expect = semi_bisect(v -> sq(vin-0.7, v)-sq(3.3-vin-0.7, 3.3-v)-leak(v), -1e-3, 3.3+1e-3; tol=1e-14)
            @test vout ≈ expect atol=1e-6
        end
        @test vtc[1] ≈ 3.3 atol=1e-6
        @test vtc[end] ≈ 0 atol=1e-6
        @test all(diff(vtc) .<= 1e-9)
        vin = collect(0:0.1:3.3)                 # switching threshold Vm = VDD/2 (βn = βp)
        k = findfirst(i -> vtc[i] >= vin[i] && vtc[i+1] < vin[i+1], 1:length(vin)-1)
        @test vin[k] < 1.65 < vin[k+1]
    end

    @testset "NMOS current mirror and differential pair" begin
        p = Dict("vto"=>0.7, "kp"=>1e-4, "w"=>10e-6, "l"=>1e-6, "lambda"=>0.04, "gmin"=>0.0)
        c = semi_circuit("VDD vdd 0 DC 5\nRREF vdd g 20k\nVOUT o 0 DC 3",
            [semi_inst("spice.nmos", "x1", ["g", "g", "0", "0"], p),
             semi_inst("spice.nmos", "x2", ["o", "g", "0", "0"], p)])
        op = solve_dc(c)
        β = 1e-3
        vgs = semi_bisect(v -> (5-v)/20e3-β/2*(v-0.7)^2*(1+0.04v)+1e-14*expm1(-v/_SEMI_VT), 0.7, 5.0)
        @test node_voltage(op, "g") ≈ vgs rtol=1e-8
        iout = -model_state(op, "i:vout")
        @test iout ≈ β/2*(vgs-0.7)^2*(1+0.04*3)-1e-14*expm1(-3/_SEMI_VT) rtol=1e-8
        @test iout/((5-vgs)/20e3) ≈ (1+0.04*3)/(1+0.04vgs) rtol=1e-6
        # differential pair with ideal tail current and resistive loads
        q = Dict("vto"=>0.7, "kp"=>1e-4, "w"=>10e-6, "l"=>1e-6, "gmin"=>0.0)
        c = semi_circuit("VDD vdd 0 DC 5\nR1 vdd o1 5k\nR2 vdd o2 5k\nV1 g1 0 DC 2 AC 1\nV2 g2 0 DC 2\nIT t 0 DC 400u",
            [semi_inst("spice.nmos", "xa", ["o1", "g1", "t", "t"], q),
             semi_inst("spice.nmos", "xb", ["o2", "g2", "t", "t"], q)])
        op = solve_dc(c)
        @test node_voltage(op, "o1") ≈ 5-5e3*200e-6 rtol=1e-6
        vt = node_voltage(op, "t")
        @test β/2*(2-vt-0.7)^2 ≈ 200e-6 rtol=1e-6
        gm = sqrt(2β*200e-6)
        ac = solve_ac(c, 1e3; operating_point=op)
        @test node_voltage(ac, "o1", "o2")[1] ≈ -gm*5e3 rtol=1e-6
        @test node_voltage(ac, "t")[1] ≈ 0.5 rtol=1e-9     # common mode follows
        # large-signal steering: all tail current through one side
        op = solve_dc(c; sources=Dict("v1"=>3.0))
        @test node_voltage(op, "o1") ≈ 5-5e3*400e-6 rtol=1e-3
    end

    @testset "5-stage CMOS ring oscillator (adaptive TD) vs gate delays" begin
        function inverter(k, a, b)
            [semi_inst("spice.nmos", "xmn$k", [b, a, "0", "0"], SEMI_NMOS),
             semi_inst("spice.pmos", "xmp$k", [b, a, "vdd", "vdd"], SEMI_PMOS)]
        end
        # A small supply resistance keeps vdd a dynamic node: nonlinear TD
        # initialization cannot yet differentiate capacitance across an ideal source.
        lines = ["VDD vs 0 DC 3.3", "RDD vs vdd 0.1"]
        for k in 1:5; push!(lines, "C$k n$k 0 20f"); end
        c = semi_circuit(join(lines, "\n"), vcat([inverter(k, "n$k", "n$(mod(k, 5)+1)") for k in 1:5]...))
        ev = NonlinearEvaluator(c)
        op = solve_dc(c)
        @test all(k -> abs(node_voltage(op, "n$k")-1.65) < 0.05, 1:5)   # metastable point
        @test semi_alloc(ev, op.state) == 0
        x0 = copy(op.state); x0[findfirst(==("v:n1"), c.unknown_names)] = 0.0
        T = range(0, 6e-9, length=3001)
        r = solve_transient(c, T; initial=x0)
        v = node_voltage(r, "n1")
        rising(v, T) = [T[k-1]+(1.65-v[k-1])/(v[k]-v[k-1])*(T[k]-T[k-1]) for k in 2:length(T) if v[k-1] < 1.65 <= v[k]]
        cross = rising(v, T)
        @test length(cross) >= 3
        period = mean_period = (cross[end]-cross[2])/(length(cross)-2)
        @test maximum(v) > 3.2 && minimum(v) < 0.1                        # full swing
        # independent gate-delay measurement on a driven 4-inverter chain
        lines = ["VDD vs 0 DC 3.3", "RDD vs vdd 0.1", "VIN vi 0 DC 0", "RIN vi m0 1"]
        for k in 1:4; push!(lines, "C$k m$k 0 20f"); end
        chain = semi_circuit(join(lines, "\n"), vcat([inverter(k, "m$(k-1)", "m$k") for k in 1:4]...))
        T2 = range(0, 4e-9, length=4001)
        r2 = solve_transient(chain, T2; waveforms=Dict("vin"=>PulseSource(0.0, 3.3, 0.2e-9, 0.05e-9, 0.05e-9, 1.5e-9, 10e-9)))
        v2, v3 = node_voltage(r2, "m2"), node_voltage(r2, "m3")
        falling(v, T) = [T[k-1]+(1.65-v[k-1])/(v[k]-v[k-1])*(T[k]-T[k-1]) for k in 2:length(T) if v[k-1] > 1.65 >= v[k]]
        tphl = falling(v3, T2)[1]-rising(v2, T2)[1]
        tplh = rising(v3, T2)[1]-falling(v2, T2)[1]
        @test tphl > 0 && tplh > 0
        @test period ≈ 5*(tphl+tplh) rtol=0.05
        @info "SEMI_RING_OSCILLATOR" period frequency=1/period tphl tplh accepted=r.accepted_steps rejected=r.rejected_steps
    end

    @testset "GMIN junction conductance (SPICE semantics) and the diode bridge" begin
        vt = _SEMI_VT
        @test SpiceDiode().parameters.gmin == 1e-12
        @test _SEMI_REG.definitions[("spice.diode", 1)].parameters[end].default == 1e-12
        d = SpiceDiode(is=1e-14)
        @test device_values(d, [-5.0, 0.0]).f[1] ≈ 1e-14*expm1(-5/vt)-1e-12*5 rtol=1e-13
        @test device_values(d, [-5.0, 0.0]).f[1] ≈ -1e-14-5e-12 rtol=1e-12
        @test device_values(d, [-5.0, 0.0]).df[1, 1] ≈ 1e-12 rtol=1e-12
        @test device_values(SpiceDiode(is=1e-14, rs=2.0, gmin=1e-9), [-5.0, 0.0, -5.0]).f[2] ≈ 1e-14+5e-9 rtol=1e-12
        # MOS bulk junction leakage (b–d reverse biased by vds = 2 V) includes gmin
        m = SpiceMOSFET(vto=0.7)
        vals = device_values(m, [2.0, 0.0, 0.0, 0.0])
        @test vals.f[1] ≈ -(1e-14*expm1(-2/vt)-2e-12) rtol=1e-12
        @test vals.f[4] ≈ 1e-14*expm1(-2/vt)-2e-12 rtol=1e-12
        @test vals.df[1, 1] ≈ 1e-12+1e-14/vt*exp(-2/vt) rtol=1e-9
        # BJT: gmin across b–e and b–c
        b = SpiceBJT(is=1e-16, bf=100.0, br=2.0, gmin=1e-12)
        vals = device_values(b, [0.0, -3.0, 0.0, 0.0])
        e = 1e-16*expm1(-3/vt)
        @test vals.f[2] ≈ e/100+e/2+1e-12*(-6) rtol=1e-12
        # JFET gate junctions
        j = SpiceJFET(is=1e-14)
        vals = device_values(j, [2.0, -1.0, 0.0])
        @test vals.f[2] ≈ 1e-14*(expm1(-1/vt)+expm1(-3/vt))-1e-12*4 rtol=1e-12

        deck = """bridge
        VIN a 0 SIN(0 10 1k)
        D1 a p dm
        D2 0 p dm
        D3 m a dm
        D4 m 0 dm
        RL p m 1k
        CL p m 10u
        .model dm D(IS=1e-14 RS=0.5 CJO=5p)
        .tran 10u 5m
        .end
        """
        # DC with a 10 V source: two forward junctions + 2·rs + load
        dcdeck = replace(replace(deck, "SIN(0 10 1k)" => "DC 10"), ".tran 10u 5m" => ".op")
        op = run_netlist(dcdeck)["op"]
        ij(v) = 1e-14*expm1(v/vt)+1e-12*v
        vd = semi_bisect(v -> 2*(v+0.5*ij(v))+1e3*ij(v)-10, 0.0, 1.0)
        @test op["V(p)"][1]-op["V(m)"][1] ≈ 1e3*ij(vd) rtol=1e-6
        @test op["V(p)"][1] ≈ 10-vd-0.5ij(vd) rtol=1e-6
        # the transient deck runs (DC initialization at VIN = 0 is no longer singular)
        run = run_netlist(deck)
        tr = run.results[1]
        @test tr.kind == :tran
        T = tr.scale
        vl = tr["V(p)"]-tr["V(m)"]
        @test maximum(abs, run.compiled.devices[1].instance.implementation.parameters.gmin .- 1e-12) == 0
        window = findall(t -> 3e-3 <= t <= 5e-3, T)
        trapz(x, t) = sum((t[k+1]-t[k])*(x[k]+x[k+1])/2 for k in 1:length(t)-1)
        average = trapz(vl[window], T[window])/(T[window[end]]-T[window[1]])
        @test 10-2*0.85-0.5 < average < 10-2*0.6                       # physically plausible
        # independent reference: branch diodes + explicit rs and gmin resistors,
        # tight fixed-step trapezoidal integration
        reg = load_model_catalog()
        lines = ["VIN a 0 DC 0", "RL p m 1k", "CL p m 10u",
            "RS1 a d1 0.5", "RS2 0 d2 0.5", "RS3 m d3 0.5", "RS4 m d4 0.5",
            "RG1 d1 p 1e12", "RG2 d2 p 1e12", "RG3 d3 a 1e12", "RG4 d4 0 1e12"]
        dio(k, a, c) = instantiate_model(reg, "nonlinear.diode", "xd$k"; ports=Dict("branch"=>(a, c)),
            parameters=Dict("saturation_current"=>1e-14, "thermal_voltage"=>vt, "ideality"=>1.0,
                "capacitance"=>5e-12, "transit_time"=>0.0))
        ref = compile_nonlinear(ModelAssembly(reg, parse_netlist(join(lines, "\n"));
            instances=[dio(1, "d1", "p"), dio(2, "d2", "p"), dio(3, "d3", "a"), dio(4, "d4", "0")]))
        Tref = collect(range(0, 5e-3, length=5001))
        rref = solve_transient(ref, Tref; waveforms=Dict("vin"=>t -> 10sin(2π*1e3*t)), adaptive=false)
        vref = node_voltage(rref, "p")-node_voltage(rref, "m")
        wref = findall(t -> 3e-3 <= t <= 5e-3, Tref)
        reference = trapz(vref[wref], Tref[wref])/(Tref[wref[end]]-Tref[wref[1]])
        @test average ≈ reference rtol=2e-3                             # default reltol = 1e-3
        tight = run_netlist(replace(deck, ".tran 10u 5m" => ".options reltol=1e-5\n.tran 10u 5m")).results[1]
        vt5 = tight["V(p)"]-tight["V(m)"]
        w5 = findall(t -> 3e-3 <= t <= 5e-3, tight.scale)
        average5 = trapz(vt5[w5], tight.scale[w5])/(tight.scale[w5[end]]-tight.scale[w5[1]])
        @test average5 ≈ reference rtol=3e-4
        # same integrator on the SPICE-device circuit: the device models agree
        same = solve_transient(run.compiled, Tref; waveforms=Dict("vin"=>t -> 10sin(2π*1e3*t)), adaptive=false)
        vsame = node_voltage(same, "p")-node_voltage(same, "m")
        @test trapz(vsame[wref], Tref[wref])/(Tref[wref[end]]-Tref[wref[1]]) ≈ reference rtol=1e-5
        @info "SEMI_BRIDGE" average average5 reference peak=maximum(vl[window])
        # .options gmin reaches every junction device whose model card does not set it
        run = run_netlist(replace(deck, ".tran 10u 5m" => ".options gmin=1e-9\n.tran 10u 1m"))
        @test all(b -> b.instance.implementation.parameters.gmin == 1e-9, run.compiled.devices)
    end
end
