# Capacitor at every layer: today's compiled structure and cost.
#
#   OPENBLAS_NUM_THREADS=1 julia --project=. benchmark/user_component_parity.jl [sections...]
#
# Builds an RC ladder (R_k n_k n_{k+1} 1k, C_k n_{k+1} 0 1p, V1 sine at n_1)
# with the capacitor written as
#   (a)  netlist primitive `C`                         (compile_nonlinear and compile_netlist)
#   (b)  catalog `electrical.capacitor` MetaComponent  (compile_nonlinear, compile_models)
#   (c)  user `@device` linear capacitor               (compile_nonlinear)
#   (c') affine `CurrentChargeLaw` (`LossyCapacitor(conductance=0)`), the only user-level
#        linear device folded into constant E/K today
# and reports unknowns, nnz(E), nnz(K), device groups, warm compile, evaluate!,
# and fixed-step TD (median of repeated runs). Also: user `@device` diode vs
# `spice.diode` evaluate!. Measurement only; no production code.

using CircuitDynamics, SparseArrays, LinearAlgebra, Statistics, Printf, Random

@device UserCap(p, n; C=1e-12) energy=:lossless begin
    Q(p, n) <= C*V(p, n)
end

@device UserNonlinearCap(p, n; C0=1e-12, alpha=1e-13) energy=:lossless begin
    v = V(p, n)
    Q(p, n) <= C0*v + alpha*v^3/3
end

# Dielectric absorption: main capacitor plus an internal R–C relaxation branch.
@device AbsorbingCap(p, n; C=1e-12, Cda=1e-13, Rda=1e6) energy=:passive begin
    x = state(:x, :voltage)
    Q(p, n) <= C*V(p, n)
    I(p, x) <= V(p, x)/Rda
    Q(x, n) <= Cda*V(x, n)
end

const VT = 1.380649e-23*300.15/1.602176634e-19
@device UserDiode(a, k; is=1e-14, n=1.0, gmin=1e-12) energy=:passive begin
    v = V(a, k)
    I(a, k) <= is*expm1(v/(n*VT)) + gmin*v
    limit(v, :pn; vt=n*VT, is=is)
end

const REG = load_model_catalog()

function ladder_netlist(n; caps::Bool)
    io = IOBuffer()
    println(io, "V1 n1 0 DC 0")
    for k in 1:n
        println(io, "R$k n$k n$(k+1) 1k")
        caps && println(io, "C$k n$(k+1) 0 1p")
    end
    return parse_netlist(String(take!(io)))
end

function capacitor_instances(kind, n)
    kind == :catalog && return [instantiate_model(REG, "electrical.capacitor", "xc$k";
        ports=Dict("branch" => ("n$(k+1)", "0")), parameters=Dict("c" => 1e-12)) for k in 1:n]
    kind == :device && return [device_instance(UserCap(C=1e-12), "xc$k"; terminals=["n$(k+1)", "0"]) for k in 1:n]
    kind == :affine && return [instantiate_model(REG, "electrical.lossy_capacitor", "xc$k";
        ports=Dict("branch" => ("n$(k+1)", "0")),
        parameters=Dict("capacitance" => 1e-12, "conductance" => 0.0)) for k in 1:n]
    error("unknown kind")
end

assembly(kind, n) = kind == :primitive ?
    ModelAssembly(REG, ladder_netlist(n; caps=true)) :
    ModelAssembly(REG, ladder_netlist(n; caps=false); instances=capacitor_instances(kind, n))

med(f, reps) = (f(); median([@elapsed(f()) for _ in 1:reps]))

function measure(kind, n; reps)
    a = assembly(kind, n)
    c = compile_nonlinear(a)
    tc = med(() -> compile_nonlinear(a), reps)
    ev = NonlinearEvaluator(c)
    x = 1e-3 .* randn(Xoshiro(1), length(c.unknown_names))
    evaluate!(ev, x)
    te = median([(t = time_ns(); for _ in 1:20; evaluate!(ev, x); end; (time_ns()-t)/20e9) for _ in 1:reps])
    alloc = @allocated evaluate!(ev, x)
    w = Dict("v1" => SinusoidalSource(1.0, 1e8))
    times = range(0, 5e-9, length=51)
    run() = solve_transient(c, times; waveforms=w, adaptive=false, maxstep=1e-10)
    r = run()
    tt = med(run, max(3, reps ÷ 3))
    groups = length(ev.groups)
    return (; kind, n, unknowns=length(c.unknown_names), nnzE=nnz(c.E), nnzK=nnz(c.K), groups,
        compile=tc, evaluate=te, alloc, td=tt, steps=r.steps, vout=node_voltage(r, "n$(n+1)"),
        state=r.state, names=c.unknown_names)
end

function linear_reference(n; reps)
    nl = ladder_netlist(n; caps=true)
    tc = med(() -> compile_netlist(nl), reps)
    lc = compile_netlist(nl)
    w = Dict("v1" => SinusoidalSource(1.0, 1e8))
    times = range(0, 5e-9, length=51)
    run() = solve_transient(lc, times; waveforms=w, maxstep=1e-10)
    tt = med(run, max(3, reps ÷ 3))
    return (; compile=tc, td=tt, vout=node_voltage(run(), "n$(n+1)"))
end

function models_reference(n; reps)
    a = assembly(:catalog, n)
    tc = med(() -> compile_models(a), max(3, reps ÷ 3))
    return (; compile=tc)
end

sizes = isempty(ARGS) ? [2000, 20000] : parse.(Int, ARGS)
for n in sizes
    reps = n <= 2000 ? 15 : 5
    println("\n== RC ladder, $n sections (median of $reps; TD fixed step 0.1 ns, 50 steps)")
    results = [measure(k, n; reps) for k in (:primitive, :catalog, :device, :affine)]
    base = results[1]
    @printf("%-10s %8s %7s %7s %6s %11s %12s %8s %10s %9s %11s\n", "path", "unknowns", "nnzE", "nnzK",
        "groups", "compile ms", "evaluate! µs", "alloc B", "TD ms", "ratio TD", "max|Δv|")
    for r in results
        dv = length(r.vout) == length(base.vout) ? maximum(abs, r.vout .- base.vout) : NaN
        @printf("%-10s %8d %7d %7d %6d %11.2f %12.2f %8d %10.2f %9.2f %11.2e\n", r.kind, r.unknowns,
            r.nnzE, r.nnzK, r.groups, 1e3r.compile, 1e6r.evaluate, r.alloc, 1e3r.td, r.td/base.td, dv)
    end
    lin = linear_reference(n; reps)
    @printf("compile_netlist (LinearCircuit) compile %.2f ms, linear TD %.2f ms, max|Δv| vs (a) %.2e\n",
        1e3lin.compile, 1e3lin.td, maximum(abs, lin.vout .- base.vout))
    if n <= 2000
        mr = models_reference(n; reps)
        @printf("compile_models (dense CompiledModelCircuit) of (b): %.2f ms\n", 1e3mr.compile)
    end
end

# Nonlinear counterpart: user @device diode vs built-in spice.diode (same law).
println("\n== Diode evaluate!: user @device vs spice.diode (no rs/cjo), diode per node")
for n in (2000, 20000)
    base = ladder_netlist(n; caps=true)
    user = [device_instance(UserDiode(), "xd$k"; terminals=["n$(k+1)", "0"]) for k in 1:n]
    spice = [instantiate_model(REG, "spice.diode", "xd$k"; terminals=["n$(k+1)", "0"],
        parameters=Dict("is" => 1e-14)) for k in 1:n]
    out = map((user, spice)) do inst
        c = compile_nonlinear(ModelAssembly(REG, base; instances=inst))
        ev = NonlinearEvaluator(c)
        x = 0.3 .* rand(Xoshiro(1), length(c.unknown_names))
        evaluate!(ev, x)
        t = median([(t0 = time_ns(); for _ in 1:20; evaluate!(ev, x); end; (time_ns()-t0)/20e9) for _ in 1:15])
        (; t, alloc=(@allocated evaluate!(ev, x)), f=copy(ev.f))
    end
    @printf("n=%d: user %.1f µs (%d B), spice.diode %.1f µs (%d B), ratio %.3f, max|Δf| %.2e\n", n,
        1e6out[1].t, out[1].alloc, 1e6out[2].t, out[2].alloc, out[1].t/out[2].t,
        maximum(abs, out[1].f .- out[2].f))
end

# The general-case examples of §2.6 compile and run today (as device groups).
println("\n== §2.6 (d) examples compile and solve")
for (label, dev) in (("nonlinear charge", UserNonlinearCap()), ("dielectric absorption", AbsorbingCap()))
    inst = [device_instance(dev, "xc1"; terminals=["n2", "0"])]
    c = compile_nonlinear(ModelAssembly(REG, ladder_netlist(1; caps=false); instances=inst))
    r = solve_transient(c, range(0, 5e-9, length=11); waveforms=Dict("v1" => SinusoidalSource(1.0, 1e8)))
    println(label, ": unknowns ", c.unknown_names, ", storage ", c.storage_names,
        ", v(n2)[end] = ", node_voltage(r, "n2")[end])
end
