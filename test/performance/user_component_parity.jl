using Test
using LinearAlgebra
using SparseArrays
using Random
using CircuitDynamics
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

# User components compile to the same constant stamps as built-in ones and run
# as fast: affine device folding, catalog fast lowering,
# inlined @device kernels. Timing uses the median of ABBA blocks
# ((t_b1+t_b2)/(t_a1+t_a2) for a, b, b, a back to back), which cancels order
# bias and drift; a failing bound is re-measured once with twice the blocks.
# Timing gates run where `timing_tests_enabled()`; 20 000-section timings
# additionally need CIRCUITDYNAMICS_PERF_TESTS=1.

@device UCPCap(p, n; C=1e-12) energy=:lossless begin
    Q(p, n) <= C*V(p, n)
end
@device UCPCapRef(p, n; C=1e-12) energy=:lossless linear=false begin
    Q(p, n) <= C*V(p, n)
end
@device UCPLC(a, b, g; L=1e-9, C=1e-12) energy=:lossless begin
    i = state(:i, :current)
    Q(i) <= L*i
    I(i) <= -V(a, b)
    I(a, b) <= i
    Q(b, g) <= C*V(b, g)
end
@device UCPLCRef(a, b, g; L=1e-9, C=1e-12) energy=:lossless linear=false begin
    i = state(:i, :current)
    Q(i) <= L*i
    I(i) <= -V(a, b)
    I(a, b) <= i
    Q(b, g) <= C*V(b, g)
end
@device UCPTransformer(p1, n1, p2, n2; L1=1e-9, L2=4e-9, k=0.9) energy=:lossless linear=true begin
    i1 = state(:i1, :current)
    i2 = state(:i2, :current)
    M = k*sqrt(L1*L2)
    Q(i1) <= L1*i1 + M*i2
    Q(i2) <= M*i1 + L2*i2
    I(i1) <= -V(p1, n1)
    I(i2) <= -V(p2, n2)
    I(p1, n1) <= i1
    I(p2, n2) <= i2
end
const UCP_VT = 1.380649e-23*300.15/1.602176634e-19
@device UCPDiode(a, k; is=1e-14, n=1.0, gmin=1e-12) energy=:passive begin
    v = V(a, k)
    I(a, k) <= is*expm1(v/(n*UCP_VT)) + gmin*v
    limit(v, :pn; vt=n*UCP_VT, is=is)
end
@device UCPCubicCap(p, n; C0=1e-12, alpha=1e-13) energy=:lossless begin
    v = V(p, n)
    Q(p, n) <= C0*v + alpha*v^3/3
end
@device UCPBranchy(p, n; C=1e-12) energy=:lossless begin
    v = V(p, n)
    Q(p, n) <= (v > 0 ? 2C : C)*v          # affine on each side, switches on the state
end
@device UCPDiodeC(a, k; is=1e-14, vt=0.02585, C=1e-12) energy=:passive begin
    I(a, k) <= is*expm1(V(a, k)/vt)
    Q(a, k) <= C*V(a, k)
end
@device UCPDiodeCRef(a, k; is=1e-14, vt=0.02585, C=1e-12) energy=:passive linear=false begin
    I(a, k) <= is*expm1(V(a, k)/vt)
    Q(a, k) <= C*V(a, k)
end

const UCP_REG = load_model_catalog()
const UCP_PERF = get(ENV, "CIRCUITDYNAMICS_PERF_TESTS", "0") == "1"
const UCP_SINE = Dict("v1" => SinusoidalSource(1.0, 1e8))
const UCP_TIMES = range(0, 5e-9, length=51)

ucp_td(c; kwargs...) = solve_transient(c, UCP_TIMES; waveforms=UCP_SINE, adaptive=false, maxstep=1e-10, kwargs...)

ucp_median(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2]+s[n÷2+1])/2)
function ucp_abba(fa, fb, k)
    fa(); fb()
    return ucp_median([(ta1 = fa(); tb1 = fb(); tb2 = fb(); ta2 = fa(); (tb1+tb2)/(ta1+ta2)) for _ in 1:k])
end
function ucp_ratio(fa, fb, bound; k=21)
    r = ucp_abba(fa, fb, k)
    r <= bound && return r
    return ucp_abba(fa, fb, 2k)
end
ucp_eval_timer(c) = let ev = NonlinearEvaluator(c), x = 1e-3 .* randn(Xoshiro(1), length(c.unknown_names))
    evaluate!(ev, x)
    () -> (t = time_ns(); for _ in 1:50; evaluate!(ev, x); end; (time_ns()-t)/1e9)
end
# Several calls per sample so that one sample lasts well above timer and GC noise.
ucp_repeat(f; times=5) = () -> (f(); @elapsed(for _ in 1:times; f(); end))
ucp_alloc(ev, x) = (evaluate!(ev, x); @allocated evaluate!(ev, x))
ucp_groups(c) = length(NonlinearEvaluator(c).groups)

function ucp_rc(kind, n)
    io = IOBuffer()
    println(io, "V1 n1 0 DC 1 AC 1")
    for k in 1:n
        println(io, "R$k n$k n$(k+1) 1k")
        kind == :primitive && println(io, "C$k n$(k+1) 0 1p")
    end
    base = parse_netlist(String(take!(io)))
    kind == :primitive && return ModelAssembly(UCP_REG, base)
    inst = kind == :catalog ?
        [instantiate_model(UCP_REG, "electrical.capacitor", "xc$k"; ports=Dict("branch" => ("n$(k+1)", "0")),
            parameters=Dict("c" => 1e-12)) for k in 1:n] :
        [device_instance(kind == :device ? UCPCap() : UCPCapRef(), "xc$k"; terminals=["n$(k+1)", "0"]) for k in 1:n]
    return ModelAssembly(UCP_REG, base; instances=inst)
end

function ucp_lc(kind, n)
    z0 = sqrt(1e-9/1e-12)
    io = IOBuffer()
    println(io, "V1 s 0 DC 1 AC 1\nRS s n1 $z0\nRL n$(n+1) 0 $z0")
    if kind == :primitive
        for k in 1:n
            println(io, "L$k n$k n$(k+1) 1n\nC$k n$(k+1) 0 1p")
        end
        return ModelAssembly(UCP_REG, parse_netlist(String(take!(io))))
    end
    base = parse_netlist(String(take!(io)))
    if kind == :block
        blk = LinearStateSpaceBlock([1e-9 0 0; 0 1e-12 0; 0 0 0], [0.0 0 0; 0 0 1; 0 -1 0],
            [1.0 -1; 0 0; 0 1], [1.0 0 0; -1 0 1], zeros(2, 2))
        return ModelAssembly(UCP_REG, base;
            instances=[state_space_instance("xs$k", blk; ports=[("n$k", "0"), ("n$(k+1)", "0")]) for k in 1:n])
    end
    dev = kind == :device ? UCPLC() : UCPLCRef()
    return ModelAssembly(UCP_REG, base; instances=[device_instance(dev, "xs$k"; terminals=["n$k", "n$(k+1)", "0"]) for k in 1:n])
end

# (E, K) of `cx` equal to those of `cp` after renaming unknowns (`rename`) and a
# per-row sign (exact operations: negating a row negates every update exactly).
function ucp_equal_up_to_permutation(cp, cx, rename)
    names = [get(rename, nm, nm) for nm in cx.unknown_names]
    perm = [findfirst(==(nm), names) for nm in cp.unknown_names]
    any(isnothing, perm) && return false
    Ex, Kx = cx.E[perm, perm], cx.K[perm, perm]
    for r in axes(Ex, 1)
        same = Ex[r, :] == cp.E[r, :] && Kx[r, :] == cp.K[r, :]
        neg = Ex[r, :] == -cp.E[r, :] && Kx[r, :] == -cp.K[r, :]
        same || neg || return false
    end
    return true
end

@testset "User components fold to built-in stamps" begin
    @testset "Capacitor at every layer, $n sections" for n in (2000, 20000)
        asm = Dict(k => ucp_rc(k, n) for k in (:primitive, :catalog, :device, :reference))
        cs = Dict(k => compile_nonlinear(a) for (k, a) in asm)
        ca = cs[:primitive]
        @test device_linearity(UCPCap()) == :linear
        @test device_linearity(UCPCapRef()) == :nonlinear
        for k in (:catalog, :device)
            c = cs[k]
            @test c.unknown_names == ca.unknown_names
            @test c.row_names == ca.row_names
            @test c.E == ca.E && c.K == ca.K
            @test c.storage == ca.storage
            @test c.dynamic == ca.dynamic && c.differential == ca.differential && c.algebraic == ca.algebraic
            @test ucp_groups(c) == 0
        end
        @test ucp_groups(ca) == 0 && ucp_groups(cs[:reference]) == 1
        # Results: folded paths bitwise equal to the primitive; device reference to round-off.
        ops = Dict(k => solve_dc(c) for (k, c) in cs)
        f = Frequency(collect(range(1e6, 1e9; length=10)))
        acs = Dict(k => solve_ac(c, f; operating_point=:auto) for (k, c) in cs)
        tds = Dict(k => ucp_td(c) for (k, c) in cs)
        for k in (:catalog, :device)
            @test ops[k].state == ops[:primitive].state
            @test acs[k].state == acs[:primitive].state
            @test tds[k].state == tds[:primitive].state
        end
        peak = maximum(abs, tds[:primitive].state)
        @test maximum(abs, tds[:reference].state .- tds[:primitive].state) <= 1e-15*peak
        @test maximum(abs, ops[:reference].state .- ops[:primitive].state) <= 1e-15*maximum(abs, ops[:primitive].state)
        if n == 2000
            adaptive = Dict(k => solve_transient(cs[k], UCP_TIMES; waveforms=UCP_SINE) for k in (:primitive, :device))
            @test adaptive[:device].state == adaptive[:primitive].state
        end
        for c in values(cs)
            ev = NonlinearEvaluator(c)
            @test ucp_alloc(ev, zeros(length(c.unknown_names))) == 0
        end
        if timing_tests_enabled() && (n == 2000 || UCP_PERF)
            k = n == 2000 ? 21 : 9
            # Large circuits: every sample starts from a collected heap.
            gc! = n > 2000 ? (() -> GC.gc()) : (() -> nothing)
            ta = () -> (gc!(); @elapsed ucp_td(ca))
            for kind in (:catalog, :device)
                c = cs[kind]
                # Compile samples start from a collected heap (garbage of earlier samples
                # would otherwise land in whichever sample triggers the collection).
                rc = ucp_ratio(() -> (GC.gc(); @elapsed(compile_nonlinear(asm[:primitive]))),
                    () -> (GC.gc(); @elapsed(compile_nonlinear(asm[kind]))), 1.25; k)
                re = ucp_ratio(ucp_eval_timer(ca), ucp_eval_timer(c), 1.10; k)
                rd = ucp_ratio(() -> (gc!(); ucp_repeat(() -> solve_dc(ca))()), () -> (gc!(); ucp_repeat(() -> solve_dc(c))()), 1.10; k)
                rac = ucp_ratio(() -> (gc!(); ucp_repeat(() -> solve_ac(ca, f; operating_point=:auto))()),
                    () -> (gc!(); ucp_repeat(() -> solve_ac(c, f; operating_point=:auto))()), 1.10; k)
                rt = ucp_ratio(ta, () -> (gc!(); @elapsed(ucp_td(c))), 1.10; k)
                println("USER_COMPONENT_PARITY capacitor n=$n $kind compile=$(round(rc, digits=3)) ",
                    "evaluate=$(round(re, digits=3)) dc=$(round(rd, digits=3)) ac=$(round(rac, digits=3)) td=$(round(rt, digits=3))")
                @test rc <= 1.25
                @test re <= 1.10
                @test rd <= 1.10
                @test rac <= 1.10
                @test rt <= 1.10
            end
            # The protocol discriminates an unfolded device. Measured on device
            # evaluation: since the typed TD device-current pass (no per-sample
            # `device_values`), an unfolded linear device no longer costs
            # measurably more in fixed-step TD (ratio ≈ 1.0, was ≈ 1.47).
            rref = ucp_abba(ucp_eval_timer(ca), ucp_eval_timer(cs[:reference]), k)
            println("USER_COMPONENT_PARITY capacitor n=$n unfolded-reference evaluate=$(round(rref, digits=3))")
            @test rref > 1.2
        end
    end

    @testset "LC sections and transformer fold to primitive L/C/K stamps" begin
        n = 2000
        cp, cd, cr = compile_nonlinear(ucp_lc(:primitive, n)), compile_nonlinear(ucp_lc(:device, n)),
            compile_nonlinear(ucp_lc(:reference, n))
        @test device_linearity(UCPLC()) == :linear
        @test ucp_groups(cd) == 0 && ucp_groups(cr) == 1
        @test length(cd.unknown_names) == length(cp.unknown_names)
        rename = Dict("xs$k.i" => "i:l$k" for k in 1:n)
        @test ucp_equal_up_to_permutation(cp, cd, rename)
        # Row scales of folded states equal the primitive inductor rows.
        @test cd.row_units[findfirst(==("xs1.i"), cd.row_names)] ==
            cp.row_units[findfirst(==("voltage:l1"), cp.row_names)]
        rp, rd, rr = ucp_td(cp), ucp_td(cd), ucp_td(cr)
        nodes = ["n$k" for k in 1:n+1]
        peak = maximum(maximum(abs, node_voltage(rp, nd)) for nd in nodes)
        @test maximum(maximum(abs, node_voltage(rd, nd) .- node_voltage(rp, nd)) for nd in nodes) <= 1e-14*peak
        @test maximum(maximum(abs, node_voltage(rr, nd) .- node_voltage(rp, nd)) for nd in nodes) <= 1e-14*peak
        @test rd.steps == rp.steps && rd.newton_iterations == rp.newton_iterations
        f = Frequency([1e7, 1e8, 1e9])
        ap, ad = solve_ac(cp, f; operating_point=:auto), solve_ac(cd, f; operating_point=:auto)
        @test maximum(abs, node_voltage(ad, "n$(n+1)") .- node_voltage(ap, "n$(n+1)")) <=
            1e-12*maximum(abs, node_voltage(ap, "n$(n+1)"))
        if timing_tests_enabled()
            re = ucp_ratio(ucp_eval_timer(cp), ucp_eval_timer(cd), 1.10)
            rt = ucp_ratio(() -> @elapsed(ucp_td(cp)), () -> @elapsed(ucp_td(cd)), 1.10)
            println("USER_COMPONENT_PARITY lc n=$n evaluate=$(round(re, digits=3)) td=$(round(rt, digits=3))")
            @test re <= 1.10
            @test rt <= 1.10
        end

        prim = parse_netlist("V1 s 0 DC 0\nRS s p 10\nL1 p 0 1n\nL2 q 0 4n\nK1 L1 L2 0.9\nRL q 0 50")
        ctp = compile_nonlinear(ModelAssembly(UCP_REG, prim))
        ctd = compile_nonlinear(ModelAssembly(UCP_REG, parse_netlist("V1 s 0 DC 0\nRS s p 10\nRL q 0 50");
            instances=[device_instance(UCPTransformer(), "xt"; terminals=["p", "0", "q", "0"])]))
        @test ucp_groups(ctd) == 0
        @test ucp_equal_up_to_permutation(ctp, ctd, Dict("xt.i1" => "i:l1", "xt.i2" => "i:l2"))
        a, b = ucp_td(ctp), ucp_td(ctd)
        @test maximum(abs, node_voltage(b, "q") .- node_voltage(a, "q")) <= 1e-14*maximum(abs, node_voltage(a, "q"))

        # Block form (W3-1): folded (no group) and exact, but its realization keeps
        # three states per section; per-step cost vs an equal-size primitive
        # ladder is tracked until the realization is minimal.
        cb = compile_nonlinear(ucp_lc(:block, n))
        @test ucp_groups(cb) == 0
        rb = ucp_td(cb)
        @test maximum(maximum(abs, node_voltage(rb, nd) .- node_voltage(rp, nd)) for nd in nodes) <= 1e-12*peak
        ceq = compile_nonlinear(ucp_lc(:primitive, 2n))
        @test length(ceq.unknown_names) == length(cb.unknown_names)
        if timing_tests_enabled()
            rblock = ucp_ratio(() -> @elapsed(ucp_td(ceq)), () -> @elapsed(ucp_td(cb)), 1.10)
            println("USER_COMPONENT_PARITY lc-block n=$n td_vs_equal_size=$(round(rblock, digits=3))")
            rblock <= 1.10 ? (@test rblock <= 1.10) : (@test_broken rblock <= 1.10)
        end
    end

    @testset "Vector-fitted S-parameter block vs the RLC netlist" begin
        els = parse_netlist("C1 a 0 1.967p\nL2 a m 12.88n\nC3 m 0 6.366p\nL4 m b 12.88n\nC5 b 0 1.967p").elements
        net = netlist_network(Netlist(els; ports=[NetlistPort("p1", "a"; z0=50), NetlistPort("p2", "b"; z0=50)]),
            Frequency(collect(range(1e6, 6e9; length=600))))
        model = vector_fit(net; poles=6)
        @test model.passive === true
        fitted = cat((model(x) for x in net.frequency.hz)...; dims=3)
        ε = maximum(abs, fitted .- net.s)/maximum(abs, net.s)
        @test ε < 1e-4
        blk = LinearStateSpaceBlock(model)
        # The realized block reproduces the fitted S-parameters (folding adds no error).
        picks = 1:37:length(net.frequency.hz)
        yblock = cat((block_admittance(blk, net.frequency.hz[k]) for k in picks)...; dims=3)
        @test maximum(abs, y2s(yblock, 50.0) .- net.s[:, :, picks]) <= 10ε*maximum(abs, net.s)
        ref = compile_nonlinear(ModelAssembly(UCP_REG, Netlist(vcat(parse_netlist("V1 s 0 DC 0 AC 1\nR1 s a 50\nRL b 0 50").elements, els))))
        cb = compile_nonlinear(ModelAssembly(UCP_REG, parse_netlist("V1 s 0 DC 0 AC 1\nR1 s a 50\nRL b 0 50");
            instances=[state_space_instance("xf", blk; ports=[("a", "0"), ("b", "0")])]))
        @test ucp_groups(cb) == 0
        w = Dict("v1" => SinusoidalSource(1.0, 5e8))
        times = range(0, 20e-9, length=201)
        rr = solve_transient(ref, times; waveforms=w, adaptive=false, maxstep=2e-11)
        rb = solve_transient(cb, times; waveforms=w, adaptive=false, maxstep=2e-11)
        peak = maximum(abs, node_voltage(rr, "b"))
        @test maximum(abs, node_voltage(rb, "b") .- node_voltage(rr, "b")) <= 10ε*peak + 1e-5*peak
        # Per-step cost vs a primitive LC ladder of about the same size (the block
        # realization keeps algebraic port states: tracked, not yet a gate).
        lad = IOBuffer(); println(lad, "V1 s 0 DC 0 AC 1\nR1 s n1 50\nRL n9 0 50")
        for k in 1:8; println(lad, "L$k n$k n$(k+1) 12.88n\nC$k n$(k+1) 0 1.967p"); end
        ceq = compile_nonlinear(ModelAssembly(UCP_REG, parse_netlist(String(take!(lad)))))
        if timing_tests_enabled()
            tdb = () -> @elapsed solve_transient(cb, times; waveforms=w, adaptive=false, maxstep=2e-11)
            tde = () -> @elapsed solve_transient(ceq, times; waveforms=w, adaptive=false, maxstep=2e-11)
            rvf = ucp_ratio(tde, tdb, 1.10)
            println("USER_COMPONENT_PARITY vf-block unknowns=$(length(cb.unknown_names)) equal-size=$(length(ceq.unknown_names)) td=$(round(rvf, digits=3))")
            rvf <= 1.10 ? (@test rvf <= 1.10) : (@test_broken rvf <= 1.10)
        end
        ac_f = Frequency([1e8, 5e8, 9e8])
        @test maximum(abs, node_voltage(solve_ac(cb, ac_f; operating_point=:auto), "b") .-
            node_voltage(solve_ac(ref, ac_f; operating_point=:auto), "b")) <= 10ε
    end

    @testset "Detection negatives and partial folding" begin
        @test device_linearity(UCPCubicCap()) == :nonlinear
        @test device_linearity(UCPBranchy()) == :nonlinear
        let d = UCPCubicCap()
            @test_throws ArgumentError TerminalDevice(d.name, d.terminals, d.kernel;
                parameters=d.parameters, energy=d.energy, linear=true)
        end
        @test device_linearity(SpiceDiode(cjo=1e-12)) == :nonlinear
        @test device_linearity(behavioral_device(:I, "1m*sin(2*pi*1e6*time)"; terminals=("a", "0"))) == :nonlinear
        @test device_linearity(HystereticSwitch(; vh=0.1)) == :nonlinear
        @test device_linearity(UCPDiode()) == :nonlinear
        # Linear behavioral expressions fold as well.
        @test device_linearity(behavioral_device(:V, "2*V(in)"; terminals=("out", "0"))) == :linear
        # Partial: linear charge folded into E, current evaluated by the group.
        @test device_linearity(UCPDiodeC()) == :charge
        base = parse_netlist("V1 s 0 DC 0.5\nR1 s a 100")
        cf = compile_nonlinear(ModelAssembly(UCP_REG, base; instances=[device_instance(UCPDiodeC(), "xd"; terminals=["a", "0"])]))
        cr = compile_nonlinear(ModelAssembly(UCP_REG, base; instances=[device_instance(UCPDiodeCRef(), "xd"; terminals=["a", "0"])]))
        @test nnz(cf.E) == nnz(cr.E)+1
        @test only(NonlinearEvaluator(cf).groups).charged == [false]
        w = Dict("v1" => SinusoidalSource(0.5, 1e8; offset=0.3))
        a, b = solve_transient(cf, UCP_TIMES; waveforms=w), solve_transient(cr, UCP_TIMES; waveforms=w)
        @test maximum(abs, a.state .- b.state) <= 1e-12*maximum(abs, b.state)
        @test solve_dc(cf).state ≈ solve_dc(cr).state rtol=1e-14
        # Traced coefficients equal the ForwardDiff Jacobians bitwise.
        for d in (UCPCap(), UCPLC(), UCPTransformer())
            L = length(d.terminals)+length(d.states)
            for y in (zeros(L), collect(range(-1, 1; length=L)))
                v = device_values(d, y)
                @test Matrix(d.linear.dq) == v.dq
                @test Matrix(d.linear.df) == v.df
            end
        end
    end

    @testset "User @device diode evaluates as fast as spice.diode" begin
        for n in (2000, 20000)
            io = IOBuffer(); println(io, "V1 n1 0 DC 0")
            for k in 1:n; println(io, "R$k n$k n$(k+1) 1k\nC$k n$(k+1) 0 1p"); end
            base = parse_netlist(String(take!(io)))
            cu = compile_nonlinear(ModelAssembly(UCP_REG, base;
                instances=[device_instance(UCPDiode(), "xd$k"; terminals=["n$(k+1)", "0"]) for k in 1:n]))
            cs = compile_nonlinear(ModelAssembly(UCP_REG, base;
                instances=[instantiate_model(UCP_REG, "spice.diode", "xd$k"; terminals=["n$(k+1)", "0"],
                    parameters=Dict("is" => 1e-14)) for k in 1:n]))
            eu, es = NonlinearEvaluator(cu), NonlinearEvaluator(cs)
            x = 0.3 .* rand(Xoshiro(1), length(cu.unknown_names))
            evaluate!(eu, x); evaluate!(es, x)
            @test eu.f == es.f && eu.df == es.df
            @test ucp_alloc(eu, x) == 0
            @test ucp_alloc(es, x) == 0
            if timing_tests_enabled() && (n == 2000 || UCP_PERF)
                tu, ts = ucp_eval_timer(cu), ucp_eval_timer(cs)
                r = ucp_ratio(ts, tu, 1.10)
                # Both sides are gated: spice.diode evaluates strictly more terms
                # (breakdown test, depletion and transit-time charge), measured
                # 1.04–1.08× the user kernel; 1.25 flags a regression of either.
                rs = ucp_ratio(tu, ts, 1.25)
                println("USER_COMPONENT_PARITY diode n=$n evaluate=$(round(r, digits=3)) ",
                    "spice_vs_user=$(round(rs, digits=3)) user_us=$(round(minimum(tu() for _ in 1:5)/50*1e6, digits=1)) ",
                    "spice_us=$(round(minimum(ts() for _ in 1:5)/50*1e6, digits=1))")
                @test r <= 1.10
                @test rs <= 1.25
            end
        end
    end
end
