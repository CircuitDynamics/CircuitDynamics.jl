# Folding of linear time-invariant components: today's cost of
# user-written LC blocks and vector-fitted S-parameter blocks vs the same
# elements as netlist primitives, plus an offline check that folding the
# devices' constant Jacobians reproduces the primitive E/K exactly.
#
#   OPENBLAS_NUM_THREADS=1 julia --project=<checkout> benchmark/linear_block_folding.jl [sections...]
#
# Runs with `LinearStateSpaceBlock` when the type exists (extra
# rows are printed when the type exists). Measurement only; no production code.

using CircuitDynamics, SparseArrays, LinearAlgebra, Statistics, Printf, Random

const HAS_LSS = isdefined(CircuitDynamics, :LinearStateSpaceBlock)

# One LC low-pass section: series L from a to b (internal current state),
# shunt C from b to g.
@device LCSection(a, b, g; L=1e-9, C=1e-12) energy=:lossless begin
    i = state(:i, :current)
    Q(i) <= L*i              # L di/dt ...
    I(i) <= -V(a, b)         # ... = v(a,b)
    I(a, b) <= i
    Q(b, g) <= C*V(b, g)
end

# Coupled-inductor transformer: two current states, mutual inductance M.
@device Transformer(p1, n1, p2, n2; L1=1e-9, L2=4e-9, k=0.9) energy=:lossless begin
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

const REG = load_model_catalog()
const Z0 = sqrt(1e-9/1e-12)

function lc_netlist(n; primitives::Bool)
    io = IOBuffer()
    println(io, "V1 s 0 DC 0")
    println(io, "RS s n1 $(Z0)")
    if primitives
        for k in 1:n
            println(io, "L$k n$k n$(k+1) 1n")
            println(io, "C$k n$(k+1) 0 1p")
        end
    end
    println(io, "RL n$(n+1) 0 $(Z0)")
    return parse_netlist(String(take!(io)))
end

# State-space LC section: states [iL, w (= v_b), z (= C dw/dt)];
# ports (a,0), (b,0); outputs i_a = iL, i_b = -iL + z.
function lc_block(Lv=1e-9, Cv=1e-12)
    E = [Lv 0 0; 0 Cv 0; 0 0 0]
    A = [0.0 0 0; 0 0 1; 0 -1 0]
    B = [1.0 -1; 0 0; 0 1]
    C = [1.0 0 0; -1 0 1]
    return CircuitDynamics.LinearStateSpaceBlock(E, A, B, C, zeros(2, 2))
end

function lc_circuit(kind, n)
    kind == :primitive && return compile_nonlinear(ModelAssembly(REG, lc_netlist(n; primitives=true)))
    base = lc_netlist(n; primitives=false)
    inst = if kind == :device
        [device_instance(LCSection(), "xs$k"; terminals=["n$k", "n$(k+1)", "0"]) for k in 1:n]
    else
        blk = lc_block()
        [CircuitDynamics.state_space_instance("xs$k", blk; ports=[("n$k", "0"), ("n$(k+1)", "0")]) for k in 1:n]
    end
    return compile_nonlinear(ModelAssembly(REG, base; instances=inst))
end

med(f, reps) = (f(); median([@elapsed(f()) for _ in 1:reps]))

function abba(f, ca, cx, k)
    f(ca); f(cx)
    median([(t1 = f(ca); u1 = f(cx); u2 = f(cx); t2 = f(ca); (u1+u2)/(t1+t2)) for _ in 1:k])
end

const W = Dict("v1" => SinusoidalSource(1.0, 1e8))
const TIMES = range(0, 5e-9, length=51)
td(c) = solve_transient(c, TIMES; waveforms=W, adaptive=false, maxstep=1e-10)
td_time(c) = @elapsed td(c)
const EVS = IdDict{Any,Any}()
function ev_time(c)
    ev, x = get!(EVS, c) do
        e = NonlinearEvaluator(c)
        (e, 1e-3 .* randn(Xoshiro(1), length(c.unknown_names)))
    end
    evaluate!(ev, x)
    t = time_ns(); for _ in 1:50; evaluate!(ev, x); end
    return (time_ns()-t)/50e9
end

# Offline folding: add every device's constant local Jacobians (evaluated at
# zero) into E/K, as the proposed compile-time folding would.
function folded(c)
    E, K = copy(c.E), copy(c.K)
    for b in c.devices
        v = device_values(b.instance.implementation, zeros(length(b.cols)))
        dq, df = Matrix(v.dq), Matrix(v.df)
        for j in eachindex(b.cols), i in eachindex(b.rows)
            r, col = b.rows[i], b.cols[j]
            (r == 0 || col == 0) && continue
            iszero(dq[i, j]) || (E[r, col] += dq[i, j])
            iszero(df[i, j]) || (K[r, col] += df[i, j])
        end
    end
    return dropzeros!(E), dropzeros!(K)
end

# Compare (E, K) of `cx` (folded) with the primitive circuit up to the unknown
# permutation `rename` (device name -> primitive name) and per-row sign.
function compare_folded(cp, cx, rename)
    Ex, Kx = folded(cx)
    names = [get(rename, nm, nm) for nm in cx.unknown_names]
    perm = [findfirst(==(nm), names) for nm in cp.unknown_names]
    any(isnothing, perm) && return (; ok=false, flipped=-1, note="unknown sets differ")
    Ep, Kp = Ex[perm, perm], Kx[perm, perm]
    flipped, ok = 0, true
    for r in axes(Ep, 1)
        same = Ep[r, :] == cp.E[r, :] && Kp[r, :] == cp.K[r, :]
        neg = Ep[r, :] == -cp.E[r, :] && Kp[r, :] == -cp.K[r, :]
        same || (neg ? (flipped += 1) : (ok = false))
    end
    return (; ok, flipped, note="")
end

sizes = isempty(ARGS) ? [2000, 20000] : parse.(Int, ARGS)
println("LinearStateSpaceBlock available: ", HAS_LSS)
for n in sizes
    k = n <= 2000 ? 15 : 5
    kinds = HAS_LSS ? (:primitive, :device, :block) : (:primitive, :device)
    cs = Dict(kind => lc_circuit(kind, n) for kind in kinds)
    cp = cs[:primitive]
    rp = td(cp)
    println("\n== LC ladder, $n sections (TD fixed 0.1 ns × 50; ABBA medians of $k)")
    @printf("%-10s %8s %7s %7s %6s %11s %12s %10s %10s %10s %11s\n", "path", "unknowns", "nnzE", "nnzK",
        "groups", "compile ms", "evaluate! µs", "TD ms", "TD ratio", "ev ratio", "max|Δv|")
    for kind in kinds
        c = cs[kind]
        tc = med(() -> lc_circuit(kind, n), n <= 2000 ? 5 : 3)
        r = td(c)
        dv = maximum(abs, node_voltage(r, "n$(n+1)") .- node_voltage(rp, "n$(n+1)"))
        rtd = kind == :primitive ? 1.0 : abba(td_time, cp, c, k)
        rev = kind == :primitive ? 1.0 : abba(ev_time, cp, c, k)
        @printf("%-10s %8d %7d %7d %6d %11.1f %12.1f %10.1f %10.2f %10.2f %11.2e\n", kind,
            length(c.unknown_names), nnz(c.E), nnz(c.K), length(NonlinearEvaluator(c).groups),
            1e3tc, 1e6median([ev_time(c) for _ in 1:5]), 1e3med(() -> td_time(c), 3), rtd, rev, dv)
    end
    rename = Dict("xs$j.i" => "i:l$j" for j in 1:n)
    cmp = compare_folded(cp, cs[:device], rename)
    println("offline folding of the @device ladder vs primitive E/K (permuted): exact=$(cmp.ok), sign-flipped rows=$(cmp.flipped) $(cmp.note)")
end

# Transformer: @device vs primitive L1/L2/K.
let
    prim = parse_netlist("V1 s 0 DC 0\nRS s p 10\nL1 p 0 1n\nL2 q 0 4n\nK1 L1 L2 0.9\nRL q 0 50")
    cp = compile_nonlinear(ModelAssembly(REG, prim))
    base = parse_netlist("V1 s 0 DC 0\nRS s p 10\nRL q 0 50")
    cx = compile_nonlinear(ModelAssembly(REG, base;
        instances=[device_instance(Transformer(), "xt"; terminals=["p", "0", "q", "0"])]))
    rp, rx = td(cp), td(cx)
    cmp = compare_folded(cp, cx, Dict("xt.i1" => "i:l1", "xt.i2" => "i:l2"))
    @printf("\n== Transformer: max|Δv(q)| = %.2e, offline folding exact=%s, sign-flipped rows=%d %s\n",
        maximum(abs, node_voltage(rx, "q") .- node_voltage(rp, "q")), cmp.ok, cmp.flipped, cmp.note)
end

# Vector-fitted S-parameter block of a known 5th-order Butterworth LC filter
# (fc = 1 GHz, 50 Ω) vs the filter netlist.
println("\n== Vector-fitted S-parameter block (5th-order LC Butterworth, 50 Ω)")
let
    filt = "C1 a 0 1.967p\nL2 a m 12.88n\nC3 m 0 6.366p\nL4 m b 12.88n\nC5 b 0 1.967p"
    els = parse_netlist(filt).elements
    ports = [NetlistPort("p1", "a"; z0=50), NetlistPort("p2", "b"; z0=50)]
    f = Frequency(collect(range(1e6, 6e9, length=600)))
    net = netlist_network(Netlist(els; ports), f)
    t_fit = @elapsed model = vector_fit(net; poles=6)
    fitted = cat((model(x) for x in f.hz)...; dims=3)
    rel = maximum(abs, fitted .- net.s) / maximum(abs, net.s)
    @printf("fit: %d states (poles=6 requested), max |ΔS| / max|S| = %.2e over 1 MHz–6 GHz, fit time %.2f s, passive=%s\n",
        size(state_space(model).A, 1), rel, t_fit, model.passive)
    w = Dict("v1" => SinusoidalSource(1.0, 5e8))
    times = range(0, 20e-9, length=201)
    ref_nl = parse_netlist("V1 s 0 DC 0\nR1 s a 50\nRL b 0 50\n" * join(["$(uppercase(e.name)) $(e.positive) $(e.negative) $(e.value)" for e in els], "\n"))
    cref = compile_nonlinear(ModelAssembly(REG, ref_nl))
    run_ref() = solve_transient(cref, times; waveforms=w, adaptive=false, maxstep=2e-11)
    rref = run_ref()
    @printf("reference netlist: %d unknowns, TD (1000 fixed steps) %.2f ms\n", length(cref.unknown_names),
        1e3med(run_ref, 5))
    if HAS_LSS
        blk = CircuitDynamics.LinearStateSpaceBlock(model)
        cb = compile_nonlinear(ModelAssembly(REG, parse_netlist("V1 s 0 DC 0\nR1 s a 50\nRL b 0 50");
            instances=[CircuitDynamics.state_space_instance("xf", blk; ports=[("a", "0"), ("b", "0")])]))
        run_b() = solve_transient(cb, times; waveforms=w, adaptive=false, maxstep=2e-11)
        rb = run_b()
        @printf("VF block (folded): %d unknowns, %d device groups, TD %.2f ms, max|Δv(b)| = %.2e (peak %.3f)\n",
            length(cb.unknown_names), length(NonlinearEvaluator(cb).groups), 1e3med(run_b, 5),
            maximum(abs, node_voltage(rb, "b") .- node_voltage(rref, "b")), maximum(abs, node_voltage(rref, "b")))
    else
        # main: the only TD route for a fitted model is RealMultiport in the dense
        # CompiledModelCircuit (catalog-style definition).
        rm = RealMultiport(model)
        reg = load_model_catalog()
        register_model!(reg, ModelDefinition("user.vf_filter", 1, _ -> rm; description="VF filter",
            ports=[ModelPort("p1", "p1p", "p1n"; reference=50.0), ModelPort("p2", "p2p", "p2n"; reference=50.0)],
            capabilities=[:td, :ac, :linear_hb], validity="fitted band", energy=:unverified))
        x = instantiate_model(reg, "user.vf_filter", "xf"; ports=Dict("p1" => ("a", "0"), "p2" => ("b", "0")),
            reservoir="fit")
        cm = compile_models(ModelAssembly(reg, parse_netlist("V1 s 0 DC 0\nR1 s a 50\nRL b 0 50"); instances=[x]))
        run_m() = solve_transient(cm, times; waveforms=w, maxstep=2e-11)
        rmr = run_m()
        @printf("VF block via RealMultiport (dense CompiledModelCircuit): %d unknowns, TD %.2f ms, max|Δv(b)| = %.2e (peak %.3f)\n",
            size(cm.K, 1), 1e3med(run_m, 5), maximum(abs, node_voltage(rmr, "b") .- node_voltage(rref, "b")),
            maximum(abs, node_voltage(rref, "b")))
        println("(nonlinear CircuitDAE path: RealMultiport rejected by compile_nonlinear; LinearBlock is AC/HB only)")
    end
end

# Negative detection case: a nonlinear capacitor written as @device is not
# affine; its Jacobian changes with the state (so it must never be folded).
@device CubicCap(p, n; C0=1e-12, alpha=1e-13) energy=:lossless begin
    v = V(p, n)
    Q(p, n) <= C0*v + alpha*v^3/3
end
let d = CubicCap()
    j0 = device_values(d, [0.0, 0.0]).dq
    j1 = device_values(d, [1.0, 0.0]).dq
    println("\n== Negative case: CubicCap dq(0) == dq(1V)? ", j0 == j1, " (must be false: never folded)")
end
