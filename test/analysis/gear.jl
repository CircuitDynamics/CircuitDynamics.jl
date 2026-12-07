using Test
using LinearAlgebra
using CircuitDynamics

const GEAR_REG = load_model_catalog()
gear_circuit(text; instances=[]) = compile_nonlinear(ModelAssembly(GEAR_REG, parse_netlist(text); instances))
gear_slope(x, y) = (log(y[end]) - log(y[1])) / (log(x[end]) - log(x[1]))

@testset "Variable-order BDF (method=:gear)" begin
    # Two-time-constant RC network released from initial voltages (exact).
    R1, R2, C1, C2 = 1e3, 2e3, 1e-6, 0.5e-6
    rc = gear_circuit("R1 a 0 $R1\nR2 a b $R2\nC1 a 0 $C1\nC2 b 0 $C2")
    A = [-(1/R1+1/R2)/C1 1/(R2*C1); 1/(R2*C2) -1/(R2*C2)]
    v0 = [1.0, -0.5]
    exact(t) = (exp(A*t)*v0)[1]
    t = collect(range(0, 5e-3; length=201))
    init = Dict("c1" => v0[1], "c2" => v0[2])

    @testset "Convergence order of each maximum order" begin
        for k in 1:5
            steps, errs = Float64[], Float64[]
            for rt in (1e-7, 1e-9, 1e-11)
                r = solve_transient(rc, t; method=:gear, maxorder=k, reltol=rt, trtol=1, vntol=1e-16, initial=init)
                push!(steps, r.steps); push!(errs, maximum(abs, node_voltage(r, "a") .- exact.(t)))
            end
            p = -gear_slope(steps, errs)
            @info "GEAR_ORDER" maxorder=k steps errs p
            @test p >= k - 0.3
        end
        r = solve_transient(rc, t; method=:bdf, reltol=1e-9, trtol=1, vntol=1e-16, initial=init, save_steps=true)
        @test r.method == :gear
        tr = solve_transient(rc, t; method=:trapezoidal, reltol=1e-9, trtol=1, vntol=1e-16, initial=init)
        @test r.steps < tr.steps / 5
        # Dense output has the order of the step polynomial.
        out = [any(==(τ), t) for τ in r.time]
        e = [abs(node_voltage(r, "a")[k] - exact(r.time[k])) for k in eachindex(r.time)]
        @test maximum(e[out]) < 3 * maximum(e[.!out]) + 1e-12
        @test maximum(e) < 1e-7
    end

    @testset "Options, errors and SPICE mapping" begin
        @test_throws ArgumentError solve_transient(rc, t; method=:gear, maxorder=6, initial=init)
        @test_throws ArgumentError solve_transient(rc, t; method=:gear, maxorder=0, initial=init)
        @test_throws ArgumentError solve_transient(rc, t; method=:gear, adaptive=false, initial=init)
        deck = "t\nV1 a 0 1\nR1 a b 1k\nC1 b 0 1u\n.options method=gear maxord=4 reltol=1e-7\n.tran 10u 1m uic"
        g = run_netlist(deck)["tran"]
        @test g.solution.method == :gear
        @test g["V(b)"] ≈ 1 .- exp.(-g.scale ./ 1e-3) atol=1e-5
    end

    @testset "Stiff RC and stability on a lightly damped resonance" begin
        stiff = gear_circuit("V1 a 0 DC 1\nR1 a b 1\nC1 b 0 1e-9\nR2 b 0 1e3\nC2 b c 1e-6\nR3 c 0 1e3")
        ts = collect(range(0, 1e-2; length=101))
        rs = solve_transient(stiff, ts; method=:gear, initial=Dict("c1" => 0.0, "c2" => 0.0))
        rt = solve_transient(stiff, ts; method=:trapezoidal, initial=Dict("c1" => 0.0, "c2" => 0.0))
        @test rs.steps <= rt.steps
        @test node_voltage(rs, "b")[end] ≈ node_voltage(rt, "b")[end] rtol=1e-3
        # Q ≈ 1000 series RLC: BDF3–5 would amplify the mode; the stability
        # safeguard caps the order, so the envelope never grows.
        L, C, R = 1e-6, 1e-9, 0.0316
        lc = gear_circuit("R1 a b $R\nL1 b 0 $L\nC1 a 0 $C")
        α, ωd = R/(2L), sqrt(1/(L*C) - (R/(2L))^2)
        P = 2π/ωd
        tl = collect(range(0, 60P; length=6001))
        for rt in (1e-3, 1e-5), k in (2, 5)
            r = solve_transient(lc, tl; method=:gear, maxorder=k, reltol=rt, initial=Dict("c1" => 1.0, "l1" => 0.0))
            v = node_voltage(r, "a")
            envelope = [maximum(abs, v[j:j+99]) for j in 1:100:length(v)-99]
            @test all(diff(envelope) .<= 1e-6)                       # never grows
            @test envelope[end] <= exp(-α*tl[end-100]) + 1e-3
        end
        tight = solve_transient(lc, tl; method=:gear, reltol=1e-8, initial=Dict("c1" => 1.0, "l1" => 0.0))
        @test maximum(abs, node_voltage(tight, "a")[end-100:end]) ≈ exp(-α*tl[end]) rtol=0.02
    end

    @testset "Nonlinear circuits, events, delays and allocations" begin
        # Diode ladder driven by a sine: order selection on a forced oscillation.
        lines = ["V1 n0 0 DC 0.5"]
        for k in 1:40
            push!(lines, "R$k n$(k-1) n$k 10"); push!(lines, "C$k n$k 0 1e-9")
        end
        insts = [instantiate_model(GEAR_REG, "spice.diode", "xd$k"; parameters=Dict{String,Float64}("is" => 1e-14),
            terminals=["n$k", "0"]) for k in 1:40]
        ladder = gear_circuit(join(lines, "\n"); instances=insts)
        tq = range(0, 1e-7; length=101)
        w = Dict("v1" => SinusoidalSource(0.4, 1e8; offset=0.5))
        ref = solve_transient(ladder, tq; waveforms=w, method=:gear, reltol=1e-11, trtol=1)
        g = solve_transient(ladder, tq; waveforms=w, method=:gear, reltol=1e-8, trtol=1)
        tr = solve_transient(ladder, tq; waveforms=w, method=:trapezoidal, reltol=1e-8, trtol=1)
        eg, et = maximum(abs, g.state .- ref.state), maximum(abs, tr.state .- ref.state)
        @info "GEAR_LADDER" gear_steps=g.steps trap_steps=tr.steps gear_err=eg trap_err=et
        @test g.steps < tr.steps / 3
        @test eg < 5e-7
        # Located events (hysteretic relaxation oscillator) with :gear.
        osc = gear_circuit("V1 vdd 0 DC 1\nR1 vdd c 1k\nC1 c 0 1n"; instances=[instantiate_model(GEAR_REG, "spice.vswitch",
            "xs"; parameters=Dict{String,Float64}("ron" => 10, "roff" => 1e9, "vt" => 0.5, "vh" => 0.2),
            terminals=["c", "0", "c", "0"])])
        R1o, C1o, ron, roff, VH, VL = 1e3, 1e-9, 10.0, 1e9, 0.7, 0.3
        r1, V1 = R1o*roff/(R1o+roff), roff/(R1o+roff)
        r2, V2 = R1o*ron/(R1o+ron), ron/(R1o+ron)
        period = r1*C1o*log((V1-VL)/(V1-VH)) + r2*C1o*log((VH-V2)/(VL-V2))
        ro = solve_transient(osc, collect(range(0, 12e-6; length=1201)); method=:gear, reltol=1e-6, trtol=1,
            initial=Dict("v(c)" => 0.0))
        on = [e.time for e in ro.events if e.kind == :on]
        @test length(on) >= 12
        @test maximum(abs, diff(on) .- period) / period < 1e-4
        # Ideal T line (method of characteristics) with :gear: exact lattice.
        nl = Netlist([NetlistElement("V1", :V, "in", "0"; waveform=PWLSource([0.0, 0.1e-9], [0.0, 1.0])),
            NetlistElement("R1", :R, "in", "a"; value=25.0),
            NetlistElement("T1", :T, "a", "0"; value=50.0, delay=1e-9, control_positive="b", control_negative="0"),
            NetlistElement("R2", :R, "b", "0"; value=150.0)])
        line = compile_nonlinear(ModelAssembly(ModelRegistry(), nl))
        times = collect(range(0, 10e-9; length=1001))
        rl = solve_transient(line, times; method=:gear)
        Γs, ΓL, Vp = (25-50)/75, (150-50)/200, 50/75
        ramp(x) = clamp(x/0.1e-9, 0, 1)
        lattice(τ) = sum(Vp*(1+ΓL)*(ΓL*Γs)^k*ramp(τ-(2k+1)*1e-9) for k in 0:50)
        @test maximum(abs, node_voltage(rl, "b") .- lattice.(times)) < 1e-12
        # No per-step allocations.
        rcs = gear_circuit("V1 a 0 DC 1\nR1 a b 1k\nC1 b 0 1u")
        ws = Dict("v1" => SinusoidalSource(1.0, 500.0))
        allocs = map((1e-2, 1e-1)) do tend
            solve_transient(rcs, [0.0, tend]; waveforms=ws, method=:gear)
            (@allocated(solve_transient(rcs, [0.0, tend]; waveforms=ws, method=:gear)),
             solve_transient(rcs, [0.0, tend]; waveforms=ws, method=:gear).steps)
        end
        @test allocs[2][2] > 5allocs[1][2]
        @test allocs[2][1] == allocs[1][1]
    end
end
