using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics

# Output path of the adaptive TD engine (docs/benchmarks/ltspice-parity.md, "Where
# CircuitDynamics.jl is slower"): rate-factorization reuse, typed device-current pass, projection of
# dense outputs, and the linear engine's step reuse on jittered grids.

const TDO_BRIDGE = """bridge
.model D1N4148 D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p M=0.4 tt=20n)
V1 a 0 SIN(0 10 1k)
RS a b 1
D1 b p D1N4148
D2 0 p D1N4148
D3 n b D1N4148
D4 n 0 D1N4148
RL p n 1k
CL p n 10u
.tran 1u 3m
.end
"""

tdo_probe(r, name) = r["tran"][name]

# Reference: device currents through the validated `device_currents` API
# (`device_values` at each stored state and derivative).
function tdo_reference_currents(c, state, derivative)
    currents = Dict{String,Vector{Float64}}()
    for b in c.devices
        m = b.instance.implementation
        out = [zeros(size(state, 2)) for _ in m.terminals]
        for k in axes(state, 2)
            current = device_currents(c, b.instance.name, state[:, k], derivative[:, k])
            for t in eachindex(out)
                out[t][k] = current[t]
            end
        end
        for (t, terminal) in enumerate(m.terminals)
            currents["$(b.instance.name).$(terminal)"] = out[t]
        end
    end
    return currents
end

@testset "TD output path" begin
    run = run_netlist(TDO_BRIDGE)
    sol = run["tran"].solution
    c = sol.circuit
    n = length(c.unknown_names)

    @testset "Rate factorization reuse" begin
        ev = CircuitDynamics.NonlinearEvaluator(c)
        x = sol.state[:, 200]
        CircuitDynamics.evaluate!(ev, x)
        w = CircuitDynamics._NLRateWorkspace(c, ev)
        rhs, rhsrate = randn(n), randn(n)
        first = copy(CircuitDynamics._nl_rate_from!(w, ev, rhs, rhsrate))
        count = w.cache.factorizations
        @test count == 1
        second = copy(CircuitDynamics._nl_rate_from!(w, ev, rhs, rhsrate))
        @test w.cache.factorizations == count          # same values: reused
        @test second == first
        # A fresh workspace gives the identical rate.
        @test CircuitDynamics._nl_rate_from!(CircuitDynamics._NLRateWorkspace(c, ev), ev, rhs, rhsrate) == first
        CircuitDynamics.evaluate!(ev, sol.state[:, 400])
        CircuitDynamics._nl_rate_from!(w, ev, rhs, rhsrate)
        @test w.cache.factorizations == count + 1      # new values: refactored
        # Linear circuit: one factorization for every state.
        lc = compile_nonlinear(ModelAssembly(load_model_catalog(),
            parse_netlist("V1 a 0 DC 1\nR1 a b 1k\nC1 b 0 1u\nR2 b c 1k\nC2 c 0 1u")))
        nl = length(lc.unknown_names)
        lev = CircuitDynamics.NonlinearEvaluator(lc)
        CircuitDynamics.evaluate!(lev, zeros(nl))
        lw = CircuitDynamics._NLRateWorkspace(lc, lev)
        for k in 1:20
            CircuitDynamics.evaluate!(lev, randn(nl))
            CircuitDynamics._nl_rate_from!(lw, lev, randn(nl), randn(nl))
        end
        @test lw.cache.factorizations == 1
    end

    @testset "Derivatives are the consistent rates" begin
        # Steps landing on a fine grid: centred differences of the states.
        fine = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-6, force_output_steps=true))["tran"].solution
        t, X, D = fine.time, fine.state, fine.derivative
        node = findfirst(==("v:p"), fine.circuit.unknown_names)
        k = 2:length(t)-1
        fd = [(X[node, j+1] - X[node, j-1]) / (t[j+1] - t[j-1]) for j in k]
        scale = maximum(abs, D[node, k])
        @test maximum(abs, fd .- D[node, k]) <= 0.02 * scale
    end

    @testset "Typed device-current pass" begin
        reference = tdo_reference_currents(c, sol.state, sol.derivative)
        @test !isempty(reference)
        for (name, current) in reference
            @test sol.currents[name] == current           # bitwise identical
        end
        # The shared summation is `f + dq*ydot` (independent dense product, to
        # the rounding bound of the two summation orders).
        for b in c.devices, k in (1, size(sol.state, 2) ÷ 2, size(sol.state, 2))
            m = b.instance.implementation
            v = device_values(m, [j == 0 ? 0.0 : sol.state[j, k] for j in b.cols])
            ydot = [j == 0 ? 0.0 : sol.derivative[j, k] for j in b.cols]
            terminals = eachindex(m.terminals)
            dense = (v.f .+ v.dq * ydot)[terminals]
            bound = (4 * length(ydot) * eps() .* (abs.(v.f) .+ abs.(v.dq) * abs.(ydot)))[terminals]
            @test all(abs.(device_currents(c, b.instance.name, sol.state[:, k], sol.derivative[:, k]) .- dense) .<= bound)
        end
    end

    @testset "Dense-output projection" begin
        ref = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-7, trtol=0.1, force_output_steps=true))["tran"]
        coarse = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-4, save_steps=true))["tran"]
        plain = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-4))["tran"]
        grid = Set(plain.scale)
        steps = [i for i in eachindex(coarse.scale) if !(coarse.scale[i] in grid)]
        @test length(steps) < length(plain.scale) / 5      # mostly dense outputs
        dense_error, step_error = 0.0, 0.0
        for probe in ("V(b)", "V(p)", "V(n)")
            r = ref[probe]
            dense_error = max(dense_error, maximum(abs, plain[probe] .- r))
            for i in steps
                τ = coarse.scale[i]
                j = clamp(searchsortedlast(ref.scale, τ), 1, length(ref.scale) - 1)
                s = (τ - ref.scale[j]) / (ref.scale[j+1] - ref.scale[j])
                step_error = max(step_error, abs(coarse[probe][i] - ((1 - s) * r[j] + s * r[j+1])))
            end
        end
        @info "TD_OUTPUT_PROJECTION" dense_error step_error
        # Without projection the dense outputs of the source-driven diode
        # nodes miss by ≈ 0.1 V (quadratic through 100 µs steps of a sine).
        @test dense_error < 0.02
        @test dense_error < 3 * step_error + 2e-3
        # Algebraic source node is exact at dense outputs.
        # (interpolated: ≈ 0.1 V off; projected where it misses by more than
        # the step's local-error tolerance trtol·reltol·max|v| = 7 mV)
        @test maximum(abs, plain["V(a)"] .- 10 .* sin.(2π * 1e3 .* plain.scale)) < 7e-3
    end

    @testset "Algebraic midpoint error control" begin
        # The source current (no storage) carries the conduction pulses that
        # charge CL. Truncation-error control alone steps over them (output
        # error ≈ 0.1 V at the default reltol); the midpoint check resolves
        # them (≈ 4 mV) and corrects the dense output.
        ref = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-7, trtol=0.1, force_output_steps=true))["tran"]
        on = run_netlist(TDO_BRIDGE)["tran"]
        off = run_netlist(TDO_BRIDGE; tran=(; projection=:none))["tran"]
        out(r) = r["V(p)"] .- r["V(n)"]
        on_error = maximum(abs, out(on) .- out(ref))
        @info "TD_ALGEBRAIC_CHECK" on_error off_error = maximum(abs, out(off) .- out(ref)) on.solution.accepted_steps off.solution.accepted_steps
        @test on_error < 0.02
        @test maximum(abs, on["I(V1)"] .- ref["I(V1)"]) < 5e-3
        @test on.solution.accepted_steps > off.solution.accepted_steps
        # The corrected dense output keeps linear algebraic relations (KVL
        # across RS) to round-off.
        @test maximum(abs, on["I(V1)"] .+ (on["V(a)"] .- on["V(b)"])) < 1e-9
    end

    @testset "Linear engine: step reuse on jittered grids" begin
        @test CircuitDynamics._linear_pieces(16 * (1 + 1e-12)) == 16
        @test CircuitDynamics._linear_pieces(16 * (1 + 1e-6)) == 17
        @test CircuitDynamics._linear_pieces(0.25) == 1
        s = CircuitDynamics._linear_stepper(sparse([1.0;;]), sparse([1.0;;]), 0.5)
        @test !CircuitDynamics._step_reusable(s, 1e-6)
        CircuitDynamics._linear_step!(s, 1e-6, 1e-6)
        @test CircuitDynamics._step_reusable(s, 1e-6 * (1 + 1e-11))
        @test !CircuitDynamics._step_reusable(s, 1e-6 * (1 + 1e-7))
        # The engine's piece/step sequence on a decimal output grid with
        # TMAX = TSTEP/16 needs a single factorization (the 1e-12 rule and
        # plain `ceil` refactored at most steps).
        grid = collect(range(0, 5e-3; length=5001))
        limit = 1e-6 / 16
        stepper = CircuitDynamics._linear_stepper(sparse([1.0 0; 0 1]), sparse([1.0 0; 0 2]), 0.5)
        refactors, total = 0, 0
        for i in 2:length(grid)
            start, stop = grid[i-1], grid[i]
            pieces = CircuitDynamics._linear_pieces((stop - start) / limit)
            left = start
            for piece in 1:pieces
                right = piece == pieces ? stop : start + (stop - start) * (piece / pieces)
                step = right - left
                CircuitDynamics._step_reusable(stepper, step) ||
                    (refactors += 1; CircuitDynamics._linear_step!(stepper, step, right))
                total += 1
                left = right
            end
        end
        @test total == 16 * 5000
        @test refactors == 1
        # RC ladders (dense ≤ 64 and sparse > 64 unknowns) on a decimal grid
        # with TMAX = TSTEP/16: trapezoidal accuracy, 16 pieces per interval.
        for sections in (10, 100)
            lines = ["V1 n0 0 PULSE(0 1 0 1n 1n 1 2)"]
            for k in 1:sections
                push!(lines, "R$k n$(k-1) n$k 10"); push!(lines, "C$k n$k 0 1n")
            end
            deck = "ladder\n" * join(lines, "\n") * "\n.tran 10n 2u 0 0.625n\n.end"
            r = run_netlist(deck)["tran"]
            fine = run_netlist(replace(deck, "0.625n" => "0.15625n"))["tran"]
            @test r.solution.steps <= 16 * (length(r.scale) - 1) + 2   # + pulse breakpoints
            v, vf = r["V(n$sections)"], fine["V(n$sections)"]
            @test maximum(abs, v .- vf) < 1e-3
        end
    end

    LAZY = CircuitDynamics._LazyVectors{Float64}
    computations() = CircuitDynamics._LAZY_VECTOR_COMPUTATIONS[]
    LAZY_DECK = """lazy
        .model DX D(Is=1e-14 Cjo=2p)
        V1 a 0 SIN(0 1 1k)
        R1 a b 1k
        C1 b 0 1u
        D1 b 0 DX
        .tran 5u 2m
        .end"""

    @testset "OutputSelection and selection_keep_set" begin
        s = OutputSelection(["V(Out)", "v(a, b)", "I(R1)", "I(xm1.d)", "Ic(Q1)", :nodes, "V(gnd)"])
        @test !s.all && s.voltages == [("out", "0"), ("a", "b"), ("0", "0")]
        @test s.currents == [("i", "r1"), ("i", "xm1.d"), ("ic", "q1")] && s.classes == [:nodes]
        @test OutputSelection().all && OutputSelection(:all).all && OutputSelection([:all, "V(a)"]).all
        @test OutputSelection(s) === s
        @test_throws ArgumentError OutputSelection(["W(a)"])
        @test_throws ArgumentError OutputSelection(["V(a,b,c)"])
        @test_throws ArgumentError OutputSelection(["V()"])
        @test_throws ArgumentError OutputSelection([:volts])
        @test_throws ArgumentError OutputSelection(42)
        netlist = parse_netlist("V1 a 0 DC 1\nR1 a b 1k\nC1 b 0 1u\nR2 b c 1k\nC2 c 0 1u")
        lin = compile_netlist(netlist)
        for x in (netlist, lin)
            @test selection_keep_set(["V(c)", "I(R1)"], x) == (["c"], ["r1"])
            @test selection_keep_set(["V(b,c)", "V(b)"], x) == (["b", "c"], String[])
            @test selection_keep_set([:nodes], x) == (["a", "b", "c"], String[])
            @test selection_keep_set([:currents], x) == (String[], ["c1", "c2", "r1", "r2", "v1"])
            @test selection_keep_set(:all, x) == (["a", "b", "c"], ["c1", "c2", "r1", "r2", "v1"])
            @test selection_keep_set([:energy], x) == selection_keep_set(:all, x)
            @test selection_keep_set([:derivatives, "V(a)"], x) == (["a"], String[])
            @test_throws ArgumentError selection_keep_set(["V(z)"], x)
            @test_throws ArgumentError selection_keep_set(["I(R9)"], x)
        end
        # Device instances and terminals on compiled nonlinear circuits.
        nl = run_netlist(LAZY_DECK)["tran"].solution.circuit
        @test selection_keep_set(["I(x_d1)", "V(b)"], nl) == (["b"], ["x_d1"])
        dterm = first(sort(filter(k -> startswith(k, "x_d1."),
            collect(keys(run_netlist(LAZY_DECK)["tran"].solution.currents)))))
        @test selection_keep_set(["I($dterm)"], nl) == (String[], ["x_d1"])
        @test_throws ArgumentError selection_keep_set(["I(x_d1.zz)"], nl)
        # run_netlist: `save` replaces `.save`; classes; optimize wired (see output_selection.jl).
        deck = "rc\nV1 in 0 PULSE(0 1 0 1n 1n 5m 10m)\nR1 in out 1k\nC1 out 0 1u\n.save V(in)\n.tran 10u 1m\n.end"
        r = run_netlist(deck; save=["V(out)", "I(R1)"])["tran"]
        @test sort(collect(keys(r.vectors))) == ["i(r1)", "v(out)"]
        @test collect(keys(r.solution.currents)) == ["r1"]
        @test sort(collect(keys(run_netlist(deck)["tran"].vectors))) == ["v(in)"]      # `.save` as before
        @test sort(collect(keys(run_netlist(deck; save=[:nodes])["tran"].vectors))) == ["v(in)", "v(out)"]
        @test length(run_netlist(deck; save=[:currents])["tran"].vectors) == 3
        @test run_netlist(deck; save=["V(out)"], optimize=:none)["tran"]["V(out)"] == r["V(out)"]
        @test_throws ArgumentError run_netlist(deck; optimize=:fast)
        @test run_netlist(deck; optimize=:exact)["tran"]["V(in)"] == run_netlist(deck)["tran"]["V(in)"]
        @test_throws ArgumentError run_netlist(deck; optimize=:reduced)       # needs a band
        nlr = run_netlist(LAZY_DECK; save=["V(b)", "I(D1)"])["tran"]
        @test sort(collect(keys(nlr.vectors))) == ["i(d1)", "v(b)"]
        @test sort(collect(keys(nlr.solution.currents))) == sort(filter(k -> startswith(k, "x_d1."),
            collect(keys(run_netlist(LAZY_DECK)["tran"].solution.currents))))
    end

    @testset "Lazy vectors: one mechanism for AC and TD" begin
        # The AC element currents (8ae1053) are unchanged: pending until read.
        ac = run_netlist("ac\nV1 a 0 AC 1\nR1 a b 1k\nC1 b 0 1u\nL1 b c 1m\nR2 c 0 50\n.ac dec 5 10 1meg\n.end")["ac"]
        @test ac.vectors isa CircuitDynamics._LazyVectors{ComplexF64}
        pending = length(ac.vectors.pending)
        @test pending >= 4
        n0 = computations()
        i1 = ac["I(R1)"]
        @test computations() == n0 + 1 && length(ac.vectors.pending) == pending - 1
        @test i1 ≈ (ac["V(a)"] .- ac["V(b)"]) ./ 1e3
        # TD results of both engines use the same dictionary type.
        r = run_netlist(LAZY_DECK)["tran"].solution
        @test r.currents isa LAZY
        lin = solve_transient(compile_netlist(parse_netlist("V1 a 0 DC 1\nR1 a b 1k\nC1 b 0 1u")),
            collect(range(0, 1e-3; length=11)))
        @test lin.currents isa LAZY
    end

    @testset "Adaptive engine: demand-driven outputs" begin
        # Two identical runs: one read everything first (eager), the other
        # lazily in a different order; values are bitwise identical.
        eager = run_netlist(LAZY_DECK)["tran"].solution
        allcurrents = Dict(k => v for (k, v) in eager.currents)          # computes everything
        D, E, B = eager.derivative, eager.stored_energy, eager.energy_balance
        r = run_netlist(LAZY_DECK)["tran"].solution
        l = r.lazy
        @test l.derivative isa Function && l.energy isa Function          # nothing computed yet
        @test isempty(r.currents.values) && length(r.currents) == length(allcurrents)
        dkeys = sort(filter(k -> startswith(k, "x_d1."), collect(keys(allcurrents))))
        @test length(dkeys) == 2
        n0 = computations()
        d1 = r.currents[dkeys[1]]                                        # device first: needs the rates
        @test l.derivative isa Matrix{Float64}
        @test computations() == n0 + 1                                    # one entry computed
        @test length(r.currents.pending) == length(allcurrents) - 1
        r1 = r.currents["r1"]
        @test r1 == allcurrents["r1"] && d1 == allcurrents[dkeys[1]]
        @test r.currents[dkeys[2]] == allcurrents[dkeys[2]]
        # (devices: stored energy undefined, NaN — compared with `isequal`)
        @test isequal(r.energy_balance, B) && isequal(r.stored_energy, E) && r.derivative == D
        @test r.derivative === r.derivative                               # cached
        @test Dict(k => v for (k, v) in r.currents) == allcurrents
        # Lazy rates equal a direct evaluation from the same states.
        direct = CircuitDynamics._td_output_rates(r.circuit, CircuitDynamics.NonlinearEvaluator(r.circuit),
            CircuitDynamics._nl_laws(r.circuit, Dict()), r.time, r.state, false)
        @test r.derivative == direct
        # Untouched entries are never computed: resistor current only.
        q = run_netlist(LAZY_DECK)["tran"].solution
        n0 = computations()
        @test q.currents["r1"] == allcurrents["r1"]
        @test computations() == n0 + 1 && q.lazy.derivative isa Function && q.lazy.energy isa Function
        # `save`: only the selected currents exist (device: all terminals).
        sv = solve_transient(r.circuit, r.time; save=["I(R1)", "I(x_d1)", "V(b)"])
        @test sort(collect(keys(sv.currents))) == ["r1"; dkeys]
        @test all(isfinite, sv.currents["r1"]) && sv.lazy.derivative isa Function
        @test sort(collect(keys(solve_transient(r.circuit, r.time; save=["I(x_d1.a)"]).currents))) == dkeys ||
            sort(collect(keys(solve_transient(r.circuit, r.time; save=["I($(dkeys[1]))"]).currents))) == dkeys
        @test length(solve_transient(r.circuit, r.time; save=[:currents, "V(b)"]).currents) == length(allcurrents)
        @test isempty(solve_transient(r.circuit, r.time; save=["V(b)"]).currents)
        @test_throws ArgumentError solve_transient(r.circuit, r.time; save=["I(nope)"])
        @test_throws ArgumentError solve_transient(r.circuit, r.time; save=["V(nope)"])
        @test_throws ArgumentError solve_transient(r.circuit, r.time; save=["r1"])
        @test_throws ArgumentError solve_transient(r.circuit, r.time; save=[1])
        @test_throws ArgumentError solve_transient(r.circuit, r.time; save=[:volts])
        @test_throws ArgumentError solve_transient(r.circuit, r.time; optimize=:fast)
        # save=:all: nothing to optimize; :reduced still needs a band.
        @test solve_transient(r.circuit, r.time; optimize=:exact).state == solve_transient(r.circuit, r.time).state
        @test_throws ArgumentError solve_transient(r.circuit, r.time; save=["V(out)"], optimize=:reduced)
        @test solve_transient(r.circuit, r.time; optimize=:none).state == solve_transient(r.circuit, r.time).state
        # `.save` of voltages only: no current is computed (not even the
        # static device-current fallback of the vector set).
        n0 = computations()
        vonly = run_netlist(replace(LAZY_DECK, ".tran" => ".save V(b)\n.tran"))["tran"]
        @test computations() == n0 && isempty(vonly.solution.currents)
        # A saved device current comes from the result's typed pass.
        dsave = run_netlist(replace(LAZY_DECK, ".tran" => ".save V(b) I(D1)\n.tran"))["tran"]
        @test sort(collect(keys(dsave.solution.currents))) == dkeys
        @test dsave["I(D1)"] == dsave.solution.currents[dkeys[1]]
        # Interpolated rates: no index-1 solve; centred differences of the
        # 1 µs output grid agree except at diode kinks (99th percentile).
        none = run_netlist(TDO_BRIDGE; tran=(; derivative=:interpolated))["tran"].solution
        full = run_netlist(TDO_BRIDGE)["tran"].solution
        @test none.state == full.state
        @test none.lazy.derivative isa Matrix{Float64}
        node = findfirst(==("v:p"), c.unknown_names)
        X, tt = none.state[node, :], none.time
        fd = [(X[k+1] - X[k-1]) / (tt[k+1] - tt[k-1]) for k in 2:length(tt)-1]
        dev = sort(abs.(none.derivative[node, 2:end-1] .- fd))
        @test dev[cld(length(dev), 2)] <= 1e-6 * maximum(abs, fd)
        @test dev[ceil(Int, 0.99 * length(dev))] <= 0.1 * maximum(abs, fd)
        @test none.currents["rl"] == full.currents["rl"]
        @test_throws ArgumentError run_netlist(TDO_BRIDGE; tran=(; derivative=:polynomial))
        # A restricting `.save`: the engine keeps only the saved currents, the
        # vector set computes only what is saved, no rate solve without a saved
        # capacitor/device current; the projection is screened on its nodes.
        n0 = computations()
        saved = run_netlist(replace(TDO_BRIDGE, ".tran" => ".save V(p) I(RL)\n.tran"))["tran"]
        sol = saved.solution
        @test computations() == n0 + 2       # I(RL): vector-set entry + result entry
        @test collect(keys(sol.currents)) == ["rl"] && sol.lazy.derivative isa Function
        # (dense samples screened on the saved nodes only: within the step's
        # local-error tolerance trtol·reltol·max|v| = 0.07 V of the full run)
        @test maximum(abs, saved["V(p)"] .- full.state[node, :]) <= 0.07
        @test saved["I(RL)"] == sol.currents["rl"]
        withc = run_netlist(replace(TDO_BRIDGE, ".tran" => ".save V(p) I(CL)\n.tran"))["tran"]
        @test withc.solution.lazy.derivative isa Matrix{Float64}
        # No `.save`: every vector available, each computed when read.
        everything = run_netlist(TDO_BRIDGE)["tran"]
        @test length(everything.solution.currents) == length(full.currents)
        @test isempty(everything.solution.currents.values)
        @test everything["I(RL)"] == full.currents["rl"]
        # Projection options.
        ref = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-7, trtol=0.1, force_output_steps=true))["tran"]
        off = run_netlist(TDO_BRIDGE; tran=(; projection=:none, reltol=1e-4))["tran"]
        on = run_netlist(TDO_BRIDGE; tran=(; reltol=1e-4))["tran"]
        @test maximum(abs, on["V(b)"] .- ref["V(b)"]) < maximum(abs, off["V(b)"] .- ref["V(b)"]) / 4   # 0.007 vs 0.034 V
        @test_throws ArgumentError run_netlist(TDO_BRIDGE; tran=(; projection=["v:nope"]))
        @test_throws ArgumentError run_netlist(TDO_BRIDGE; tran=(; projection=:some))
    end

    @testset "Linear engine: demand-driven outputs" begin
        circuit = compile_netlist(parse_netlist("V1 in 0 PULSE(0 1 0 1n 1n 5m 10m)\nR1 in out 1k\nC1 out 0 1u\nR2 out 0 10k"))
        t = collect(range(0, 2e-3; length=201))
        eager = solve_transient(circuit, t)
        allcurrents = Dict(k => v for (k, v) in eager.currents)
        E, B = eager.stored_energy, eager.energy_balance
        r = solve_transient(circuit, t)
        @test r.lazy.energy isa Function && isempty(r.currents.values)
        n0 = computations()
        ic = r.currents["c1"]                                             # capacitor first (rates)
        @test computations() == n0 + 1 && length(r.currents.pending) == 3
        @test ic == allcurrents["c1"] && r.currents["r1"] == allcurrents["r1"]
        @test r.energy_balance == B && r.stored_energy == E
        @test allcurrents["r1"] == (node_voltage(r, "in") .- node_voltage(r, "out")) ./ 1e3
        @test ic ≈ allcurrents["r1"] .- node_voltage(r, "out") ./ 1e4 rtol=1e-6 atol=1e-12
        @test maximum(abs, B) < 1e-9
        @test sort(collect(keys(allcurrents))) == ["c1", "r1", "r2", "v1"]
        sv = solve_transient(circuit, t; save=["I(R1)", "V(out)"])
        @test collect(keys(sv.currents)) == ["r1"] && sv.currents["r1"] == allcurrents["r1"]
        @test sv.state == eager.state
        @test_throws ArgumentError solve_transient(circuit, t; save=["I(nope)"])
        @test_throws ArgumentError solve_transient(circuit, t; optimize=:reduced)
        @test length(solve_transient(circuit, t; save=:all).currents) == 4
        deck = "rc\nV1 in 0 PULSE(0 1 0 1n 1n 5m 10m)\nR1 in out 1k\nC1 out 0 1u\nR2 out 0 10k\n.tran 10u 2m\n"
        n0 = computations()
        saved = run_netlist(deck * ".save V(out) I(R1)\n.end")["tran"]
        @test computations() == n0 + 2
        full = run_netlist(deck * ".end")["tran"]
        @test collect(keys(saved.solution.currents)) == ["r1"]
        @test saved["I(R1)"] == full["I(R1)"] && saved["V(out)"] == full["V(out)"]
        # No `.save`: every vector is available, each computed when read.
        @test length(full.solution.currents) == 4 && haskey(full.vectors, "i(c1)")
        @test full["I(C1)"] == full.solution.currents["c1"] == allcurrents["c1"]
        # `.meas` reads what it needs.
        measured = run_netlist(deck * ".save V(out)\n.meas tran ic AVG I(C1)\n.end")
        @test haskey(measured["tran"].solution.currents.values, "c1")
    end
end
