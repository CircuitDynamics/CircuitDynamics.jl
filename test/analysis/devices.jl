using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics

# Generic N-terminal device IR, @device authoring, lowering into the sparse
# evaluator, limiting, bypass and behavioral sources.

@device DevTestDiode(p, n; Is=1e-14, N=1.0, Vt=0.02585, Cj0=0.0, tt=0.0) energy=:passive begin
    v = V(p, n)
    id = Is*(exp(v/(N*Vt))-1)
    I(p, n) <= id
    Q(p, n) <= Cj0*v+tt*id
    limit(v, :pn; vt=N*Vt, is=Is)
end

# τ dx/dt = V(in); the output injects x/R0 amperes into `out`.
@device DevTestIntegrator(in, out; tau=1e-6, R0=1.0) begin
    x = state(:x, :voltage)
    Q(x) <= tau*x
    I(x) <= -V(in)
    I(out) <= -x/R0
end

# Three-terminal device with a transcapacitance and a ground-referenced current.
@device DevTestTriode(a, b, c; g=1e-3, k=2e-3, C=1e-12) begin
    vab, vcb = V(a, b), V(c, b)
    I(a, b) <= g*vab+k*vcb*vab
    I(c) <= g*vcb^2
    Q(a, b) <= C*vab+C*vcb/2
    Q(c, b) <= C*vcb
end

# Function barriers: measure steady-state allocations of the hot-path calls.
devtest_alloc(ev, x; jacobian=true) = (evaluate!(ev, x; jacobian); @allocated evaluate!(ev, x; jacobian))

function devtest_limit_alloc(ev, xo, ia)
    xt = copy(xo); xt[ia] = 3.0
    limit_step!(ev, xt, xo)
    xt[ia] = 3.0
    return @allocated limit_step!(ev, xt, xo)
end

function devtest_fd_jacobian(ev, x; h=1e-7)
    n = length(x)
    evaluate!(ev, x)
    f0, q0 = copy(ev.f), copy(ev.q)
    Jf, Jq = zeros(n, n), zeros(n, n)
    for j in 1:n
        step = h*max(1.0, abs(x[j]))
        xp, xm = copy(x), copy(x)
        xp[j] += step; xm[j] -= step
        evaluate!(ev, xp; jacobian=false); fp, qp = copy(ev.f), copy(ev.q)
        evaluate!(ev, xm; jacobian=false); fm, qm = copy(ev.f), copy(ev.q)
        Jf[:, j] = (fp-fm)/(2step); Jq[:, j] = (qp-qm)/(2step)
    end
    evaluate!(ev, x)
    return Jf, Jq
end

@testset "N-terminal devices (TerminalDevice, @device, behavioral)" begin
    @testset "IR, ForwardDiff vs hand-derived Jacobians" begin
        d = DevTestDiode(Is=1e-12, Cj0=2e-12, tt=1e-9)
        @test d isa TerminalDevice
        @test device_terminals(d) == ["p", "n"]
        @test d.storage_labels == ["v(p,n)"]
        for v in (-1.0, 0.0, 0.3, 0.65)
            vals = device_values(d, [v+0.2, 0.2])
            i = 1e-12*(exp(v/0.02585)-1)
            g = 1e-12/0.02585*exp(v/0.02585)
            @test vals.f ≈ [i, -i] rtol=1e-13
            @test vals.df ≈ [g -g; -g g] rtol=1e-13
            @test vals.q ≈ [2e-12v+1e-9i, -(2e-12v+1e-9i)] rtol=1e-12 atol=1e-30
            @test vals.dq ≈ (2e-12+1e-9g)*[1 -1; -1 1] rtol=1e-13
        end
        t = DevTestTriode()
        vals = device_values(t, [0.7, 0.2, 0.5])
        vab, vcb = 0.5, 0.3
        # hand derivatives w.r.t. (va, vb, vc)
        dia = [1e-3+2e-3vcb, -(1e-3+2e-3vcb)-2e-3vab, 2e-3vab]
        dic = [0.0, -2e-3vcb, 2e-3vcb]
        @test vals.df[1, :] ≈ dia rtol=1e-13
        @test vals.df[3, :] ≈ dic rtol=1e-13
        @test vals.df[2, :] ≈ -dia rtol=1e-13
        @test sum(vals.dq; dims=1) ≈ zeros(1, 3) atol=1e-25
        @test vals.dq[1, :] ≈ 1e-12*[1, -1.5, 0.5] rtol=1e-13
        @test size(device_storage(t).rows, 1) == 2
        integ = DevTestIntegrator(tau=2e-6)
        @test device_states(integ)[1].name == "x"
        @test integ.storage_labels == ["x"]
        # no-charge devices declare no storage
        @test isempty(DevTestDiode().storage_labels)
        @test_throws ArgumentError DevTestDiode(Bad=1.0)
        @test_throws DimensionMismatch device_values(d, [0.1])
        # a single charge depending nonlinearly on two coordinates is rejected
        bad(y, p) = (CircuitDynamics.SVector(y[1]*y[2], zero(y[1])), CircuitDynamics.SVector(zero(y[1]), zero(y[1])))
        @test_throws ArgumentError TerminalDevice("bad", ("a", "b"), bad)
        @test_throws ArgumentError TerminalDevice("dup", ("a", "a"), (y, p) -> (y, y))
    end

    @testset "Lowering, sparse evaluator, zero allocations, FD check" begin
        net = parse_netlist("V1 in 0 DC 1\nR1 in a 1k\nR2 b 0 2k\nC1 c 0 1p\nR3 c 0 10k")
        reg = ModelRegistry()
        tri = device_instance(DevTestTriode(), "xt"; terminals=["a", "b", "c"], reservoir="xt")
        dio = device_instance(DevTestDiode(Cj0=1e-12), "xd"; terminals=["b", "0"])
        c = compile_nonlinear(ModelAssembly(reg, net; instances=[tri, dio]))
        @test length(c.devices) == 2
        @test isempty(c.blocks)
        @test c.unknown_names == ["v:in", "v:a", "v:b", "v:c", "i:v1"]
        @test c.storage_names == ["c1", "xt.v(a,c)", "xt.v(b,c)", "xd.v(p,n)"]
        ev = NonlinearEvaluator(c)
        x = [1.0, 0.8, 0.3, 0.45, -2e-4]
        evaluate!(ev, x)
        @test devtest_alloc(ev, x) == 0
        @test devtest_alloc(ev, x; jacobian=false) == 0
        # dense reference built from device_values
        n = length(x)
        q, f = c.E*x, c.K*x
        dq, df = Matrix(c.E), Matrix(c.K)
        for b in c.devices
            y = [j == 0 ? 0.0 : x[j] for j in b.cols]
            v = device_values(b.instance.implementation, y)
            # Affine charges/currents are folded into the constant E/K (TODO/17).
            stamps = CircuitDynamics._linear_device_stamps(b.instance.implementation)
            foldq, foldf = CircuitDynamics._fold_charges(stamps), CircuitDynamics._fold_currents(stamps)
            for i in eachindex(b.rows), j in eachindex(b.cols)
                b.rows[i] == 0 && continue
                j == 1 && (foldq || (q[b.rows[i]] += v.q[i]); foldf || (f[b.rows[i]] += v.f[i]))
                b.cols[j] == 0 && continue
                foldq || (dq[b.rows[i], b.cols[j]] += v.dq[i, j])
                foldf || (df[b.rows[i], b.cols[j]] += v.df[i, j])
            end
        end
        @test device_linearity(tri.implementation) == :charge   # linear charges folded, currents evaluated
        @test ev.q ≈ q rtol=1e-14 atol=1e-30
        @test ev.f ≈ f rtol=1e-14 atol=1e-20
        @test Matrix(ev.dq) ≈ dq rtol=1e-14 atol=1e-30
        @test Matrix(ev.df) ≈ df rtol=1e-14 atol=1e-20
        Jf, Jq = devtest_fd_jacobian(ev, x)
        @test norm(Jf-Matrix(ev.df), Inf) <= 1e-6*norm(Matrix(ev.df), Inf)
        @test norm(Jq-Matrix(ev.dq), Inf) <= 1e-6*norm(Matrix(ev.dq), Inf)
        values = nonlinear_values(c, x; check_index=true)
        @test values.f ≈ ev.f
        P = jacobian_prototype(ev)
        pattern = Set(zip(findnz(P)[1:2]...))
        @test all(ij -> ij in pattern, zip(findnz(sparse(df))[1:2]...))
        @test all(ij -> ij in pattern, zip(findnz(sparse(dq))[1:2]...))
        J = jacobian_prototype(ev)
        combine_jacobian!(J, ev, 2.0, 0.5)
        @test Matrix(J) ≈ 2dq+0.5df
        op = solve_dc(c)
        @test norm(op.state[1]-1.0) < 1e-12
        # KCL at node a: the device draws the R1 current
        ib = device_currents(c, "xt", op.state)
        @test length(ib) == 3
        @test ib[1] ≈ (1-node_voltage(op, "a"))/1e3 rtol=1e-6
        @test_throws ArgumentError device_currents(c, "xnope", op.state)
    end

    @testset "Internal states: integrator in TD" begin
        net = parse_netlist("V1 in 0 DC 0\nR1 out 0 1")
        inst = device_instance(DevTestIntegrator(tau=1e-6, R0=1.0), "xi"; terminals=["in", "out"],
            reservoir="xi")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), net; instances=[inst]))
        @test c.unknown_names[end] == "xi.x"
        @test c.row_units[end] == :ampere && c.unknown_units[end] == :volt
        @test c.unknown_names == ["v:in", "v:out", "i:v1", "xi.x"]
        T = range(0, 2e-6, length=21)
        # τ dx/dt = V(in) has no DC operating point; start from x = 0
        r = solve_transient(c, T; waveforms=Dict("v1"=>t -> 1.0), initial=[1.0, 0.0, 0.0, 0.0],
            reltol=1e-6, abstol=1e-15)
        # x(t) = ∫ V(in) dt / τ = t/τ (from the t = 0 operating point x = 0)
        @test maximum(abs.(node_voltage(r, "out")-T./1e-6)) < 1e-4
    end

    @testset "Limiting (pnjlim via limit_step!) and SPICE limit functions" begin
        net = parse_netlist("V1 in 0 DC 5\nR1 in a 1k")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), net;
            instances=[device_instance(DevTestDiode(Is=1e-14), "xd"; terminals=["a", "0"])]))
        ev = NonlinearEvaluator(c)
        @test ev.limiting
        ia = findfirst(==("v:a"), c.unknown_names)
        xo = zeros(3); xo[ia] = 0.7
        xt = copy(xo); xt[ia] = 3.0
        @test limit_step!(ev, xt, xo)
        vt = 0.02585
        @test xt[ia] ≈ 0.7+vt*log(1+(3.0-0.7)/vt)
        xt = copy(xo); xt[ia] = 0.71
        @test !limit_step!(ev, xt, xo)
        @test xt[ia] == 0.71
        @test devtest_limit_alloc(ev, xo, ia) == 0
        op = solve_dc(c)
        id = (5-op.state[ia])/1e3
        @test id ≈ 1e-14*(exp(op.state[ia]/vt)-1) rtol=1e-8
        # SPICE3 fetlim/limvds reference cases
        @test CircuitDynamics._fetlim(5.0, 0.0, 0.7) == 1.2          # off → capped at vto+0.5
        @test CircuitDynamics._fetlim(-10.0, 0.0, 0.7) == 0.0-(abs(2*(0.0-0.7))+2)
        @test CircuitDynamics._fetlim(2.0, 1.0, 0.7) == 2.0          # middle region, small step
        @test CircuitDynamics._fetlim(10.0, 1.0, 0.7) == 4.7         # middle region capped at vto+4
        @test CircuitDynamics._fetlim(0.2, 1.0, 0.7) == 0.2          # decreasing to vto-0.5
        @test CircuitDynamics._fetlim(-1.0, 1.0, 0.7) ≈ 0.2
        @test CircuitDynamics._limvds(10.0, 1.0) == 4.0
        @test CircuitDynamics._limvds(-3.0, 1.0) == -0.5
        @test CircuitDynamics._limvds(30.0, 5.0) == 17.0
        @test CircuitDynamics._limvds(1.0, 5.0) == 2.0
    end

    @testset "Registration and instantiation by id" begin
        reg = ModelRegistry()
        register_device!(reg, DevTestDiode; id="user.diode2", units=Dict("is"=>:ampere),
            bounds=Dict("is"=>(0.0, 1.0)))
        @test_throws ArgumentError register_device!(reg, DevTestDiode; id="user.diode2")
        def = reg.definitions[("user.diode2", 1)]
        @test def.terminals == ["p", "n"]
        @test [p.name for p in def.parameters] == ["is", "n", "vt", "cj0", "tt"]
        @test def.parameters[1].unit == :ampere
        @test def.capabilities == [:dc, :ac, :td, :hb]
        x = instantiate_model(reg, "user.diode2", "xd"; terminals=["a", "gnd"], parameters=Dict("Is"=>2e-12))
        @test x.terminals == ["a", "0"]
        @test x.implementation.parameters.Is == 2e-12
        @test isempty(x.ports)
        @test_throws ArgumentError instantiate_model(reg, "user.diode2", "xd"; terminals=["a"])
        @test_throws ArgumentError instantiate_model(reg, "user.diode2", "xd"; ports=Dict("branch"=>("a", "0")))
        @test_throws ArgumentError instantiate_model(reg, "user.diode2", "xd"; terminals=["a", "0"],
            parameters=Dict("is"=>-1.0))
        @test_throws ArgumentError instantiate_model(reg, "user.diode2", "xd"; terminals=["a", "0"],
            parameters=Dict("bogus"=>1.0))
        net = parse_netlist("V1 in 0 DC 5\nR1 in a 1k")
        c = compile_models(ModelAssembly(reg, net; instances=[x]))
        @test c isa CompiledNonlinearCircuit
        # unverified/external devices need an explicit reservoir
        @test_throws ArgumentError device_instance(DevTestTriode(), "xt"; terminals=["a", "b", "c"])
        @test_throws ArgumentError device_instance(DevTestTriode(), "bad"; terminals=["a", "b", "c"], reservoir="r")
        # factory-based registration
        register_device!(reg, p -> DevTestTriode(; g=p["g"]); id="user.triode", terminals=["a", "b", "c"],
            parameters=[ModelParameter("g", :siemens, 1e-3)])
        @test instantiate_model(reg, "user.triode", "xt"; terminals=["a", "b", "c"], reservoir="xt").implementation isa TerminalDevice
        # reduced TD rejects N-terminal devices explicitly
        @test_throws ArgumentError compile_td(ModelAssembly(reg, net; instances=[x]); probes=["a"])
    end

    @testset "Device bypass" begin
        reg = load_model_catalog()
        lines = ["VDD vdd 0 DC 3", "VIN in 0 DC 0.4"]
        insts = ModelInstance[]
        prev = "in"
        for k in 1:6
            push!(lines, "R$k vdd n$k 10k")
            push!(insts, instantiate_model(reg, "spice.nmos", "xm$k"; terminals=["n$k", prev, "0", "0"],
                parameters=Dict("vto"=>0.8, "kp"=>2e-5, "w"=>10e-6, "l"=>1e-6)))
            prev = "n$k"
        end
        c = compile_nonlinear(ModelAssembly(reg, parse_netlist(join(lines, "\n")); instances=insts))
        ref = solve_dc(c)
        ev = NonlinearEvaluator(c; bypass=true)
        op = solve_dc(c; evaluator=ev)
        @test norm(op.state-ref.state, Inf) < 1e-4
        x = ref.state
        evaluate!(ev, x)
        b0, e0 = ev.bypassed, ev.device_evaluations
        f0, J0 = copy(ev.f), copy(nonzeros(ev.df))
        evaluate!(ev, x .+ 1e-9)
        @test ev.bypassed == b0+6 && ev.device_evaluations == e0
        evaluate!(ev, x)
        @test ev.f == f0 && nonzeros(ev.df) == J0
        @test devtest_alloc(ev, x) == 0
        xb = copy(x); xb[findfirst(==("v:n1"), c.unknown_names)] += 0.1
        evaluate!(ev, xb)
        @test ev.device_evaluations > e0
        plain = NonlinearEvaluator(c)
        evaluate!(plain, xb); evaluate!(ev, xb)
        @test ev.f ≈ plain.f
    end

    @testset "Behavioral sources (safe expression compiler)" begin
        @test CircuitDynamics._spice_number("1.5k") == 1500.0
        @test CircuitDynamics._spice_number("10meg") == 1e7
        @test CircuitDynamics._spice_number("2u") ≈ 2e-6
        @test CircuitDynamics._spice_number("1mil") ≈ 25.4e-6
        @test CircuitDynamics._spice_number("5mA") ≈ 5e-3
        @test CircuitDynamics._spice_number("3e-3") == 3e-3
        # I = V(a)^2/1k into a 1k resistor: V(out) = V(a)^2
        b = behavioral_device(:I, "V(a)^2/1k"; terminals=("0", "out"))
        @test device_terminals(b) == ["0", "out", "a"]
        @test b.energy == :external
        for va in (0.5, 2.0, -3.0)
            net = parse_netlist("V1 a 0 DC $va\nR1 out 0 1k")
            c = compile_nonlinear(ModelAssembly(ModelRegistry(), net;
                instances=[device_instance(b, "xb"; reservoir="xb")]))
            op = solve_dc(c)
            @test node_voltage(op, "out") ≈ va^2 rtol=1e-10
            @test devtest_alloc(NonlinearEvaluator(c), op.state) == 0
        end
        # V = 2*V(in): DC and AC gain
        b = behavioral_device(:V, "2*V(in)"; terminals=("out", "0"))
        net = parse_netlist("V1 in 0 DC 0.7 AC 1\nR1 out 0 1k")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), net;
            instances=[device_instance(b, "xe"; reservoir="xe")]))
        op = solve_dc(c)
        @test node_voltage(op, "out") ≈ 1.4 rtol=1e-12
        @test model_state(op, "xe.i") ≈ -1.4e-3 rtol=1e-10
        ac = solve_ac(c, Frequency([1e3, 1e6]); operating_point=op)
        @test node_voltage(ac, "out") ≈ [2.0, 2.0] rtol=1e-12
        # functions, parameters, conditionals and nonlinear algebra
        b = behavioral_device(:V, "if(V(x) > 1, gain*tanh(V(x,y))*(V(x)-1)^2, 0) - limit(V(y), 0, 0.5) + max(0, min(1, sqrt(V(y)*V(y)+1)-0.5))";
            terminals=("o", "0"), parameters=Dict("GAIN"=>3))
        for (vx, vy) in ((2.0, 0.25), (0.3, -0.16))
            net = parse_netlist("V1 x 0 DC $vx\nV2 y 0 DC $vy\nR1 o 0 1k")
            c = compile_nonlinear(ModelAssembly(ModelRegistry(), net;
                instances=[device_instance(b, "xe"; reservoir="xe")]))
            expect = (vx > 1 ? 3tanh(vx-vy)*(vx-1)^2 : 0.0)-clamp(vy, 0, 0.5)+max(0, min(1, sqrt(vy^2+1)-0.5))
            @test node_voltage(solve_dc(c), "o") ≈ expect rtol=1e-12
        end
        # time-dependent source: V = 2*sin(2π·1MHz·time) via the time node
        b = behavioral_device(:V, "2*sin(2*pi*1meg*time)"; terminals=("o", "0"))
        @test "time" in device_terminals(b)
        net = parse_netlist("VT time 0 DC 0\nR1 o 0 1k")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), net;
            instances=[device_instance(b, "xe"; reservoir="xe")]))
        T = range(0, 1e-6, length=11)
        r = solve_transient(c, T; waveforms=Dict("vt"=>t -> t), force_output_steps=true)
        @test node_voltage(r, "o") ≈ 2sin.(2π*1e6 .* T) atol=1e-6
        # safety: no arbitrary code, unknown names or current control
        for bad in ("run(`ls`)", "exec(1)", "Base.exit()", "x", "V(a", "1 +", "I(V1)*2",
                    "eval(1)", "V(a); 2", "\$(1)", "sin(1,2)", "max(1)", "", "2 ** ")
            @test_throws ArgumentError behavioral_device(:I, bad)
        end
        @test_throws ArgumentError behavioral_device(:Q, "1")
        @test_throws ArgumentError behavioral_device(:I, "1"; terminals=("a", "a"))
        # SPICE B adapter (hook): flattened hierarchical node names
        hook = (name="x1:b1", kind=:I, expression="V(x1:a, x1:b)*2m + 1u*V(3)",
            terminals=["x1:out", "0", "x1:b", "3", "x1:a"], parameters=Dict("k"=>2.0))
        inst = CircuitDynamics._spice_behavioral_instance(nothing, hook)
        @test inst.name == "x_x1:b1" && inst.reservoir == "x_x1:b1"
        @test Set(inst.terminals) == Set(["x1:out", "0", "x1:a", "x1:b", "3"])
        net = parse_netlist("V1 x1:a 0 DC 2\nV2 x1:b 0 DC 0.5\nV3 3 0 DC 4\nR1 x1:out 0 1k")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), net; instances=[inst]))
        @test node_voltage(solve_dc(c), "x1:out") ≈ -(1.5*2e-3+4e-6)*1e3 rtol=1e-12
        v = behavioral_instance(nothing, "xe:2", "BV", "V=2*V(x1:a)", ["o", "0", "x1:a"])
        @test v.implementation.states[1].quantity == :current
        @test_throws ArgumentError behavioral_instance(nothing, "b1", :I, "V(q)", ["o", "0"])
        @test_throws ArgumentError behavioral_instance(nothing, "b1", :V, "I=V(o)", ["o", "0"])
        @test_throws ArgumentError behavioral_device(:I, "V(a b)")
        # the compiled tree is an ordinary typed callable (no generated code)
        tree, nodes, uses_time = CircuitDynamics._compile_behavioral("V(a,b)*2+exp(V(c))")
        @test nodes == ["a", "b", "c"] && !uses_time
        @test tree([0.5, 0.25, 0.0]) ≈ 1.5
    end

    @testset "HB and AC: N-terminal diode equals the branch diode" begin
        reg = load_model_catalog()
        net = parse_netlist("V1 s 0 DC 0.3\nR1 s a 100")
        vt = CircuitDynamics._SPICE_VT
        branch = instantiate_model(reg, "nonlinear.diode", "xd"; ports=Dict("branch"=>("a", "0")),
            parameters=Dict("saturation_current"=>1e-12, "thermal_voltage"=>vt, "capacitance"=>0.0,
                "transit_time"=>1e-6))
        terminal = instantiate_model(reg, "spice.diode", "xd"; terminals=["a", "0"],
            parameters=Dict("is"=>1e-12, "tt"=>1e-6))
        results = map((branch, terminal)) do inst
            c = compile_nonlinear(ModelAssembly(reg, net; instances=[inst]))
            op = solve_dc(c)
            p = NonlinearHBProblem(c, 1e4, 5; source_spectra=Dict("v1"=>[0.3, 0.1, 0, 0, 0, 0]))
            hb = solve_hb(p; operating_point=op, atol=1e-13, rtol=1e-11)
            ac = solve_ac(c, Frequency([1e3, 1e5]); operating_point=op, sources=Dict("v1"=>1.0))
            (node_voltage(op, "a"), vec(hb.state[findfirst(==("v:a"), c.unknown_names), :]),
                node_voltage(ac, "a"))
        end
        @test results[1][1] ≈ results[2][1] rtol=1e-10
        @test results[1][2] ≈ results[2][2] rtol=1e-8 atol=1e-12
        @test results[1][3] ≈ results[2][3] rtol=1e-9
    end

    @testset "Homotopy with N-terminal devices" begin
        reg = load_model_catalog()
        lines = ["V1 in 0 DC 30", "R1 in a1 1"]
        insts = [instantiate_model(reg, "spice.diode", "xd$k";
            terminals=[k == 1 ? "a1" : "a$k", k == 10 ? "0" : "a$(k+1)"], parameters=Dict("is"=>1e-14))
            for k in 1:10]
        c = compile_nonlinear(ModelAssembly(reg, parse_netlist(join(lines, "\n")); instances=insts))
        ref = solve_dc(c)
        current = (30-node_voltage(ref, "a1"))/1
        @test current ≈ 1e-14*(exp(node_voltage(ref, "a10")/CircuitDynamics._SPICE_VT)-1) rtol=1e-6
        for strategy in (:gmin, :source, :pseudo_transient)
            op = solve_dc(c; homotopy=strategy, maxiter=2, stage_maxiter=80, ptc_steps=400)
            @test op.strategy == strategy
            @test norm(op.state-ref.state, Inf) < 1e-6
        end
    end
end
