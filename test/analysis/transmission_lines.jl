using Test
using LinearAlgebra
using CircuitDynamics

const TL_FIXTURES = joinpath(@__DIR__, "..", "fixtures", "spice")

tl_ramp(t, tr) = clamp(t / tr, 0, 1)
# Exact lattice diagram of a ramp step (rise tr) from a source resistor Rs
# into a lossless line (Z0, TD) terminated by RL.
function tl_lattice(t, Rs, Z0, RL, TD, tr; port=:load)
    Γs, ΓL = (Rs - Z0) / (Rs + Z0), (RL - Z0) / (RL + Z0)
    Vp = Z0 / (Rs + Z0)
    port == :load && return sum(Vp * (1 + ΓL) * (ΓL * Γs)^k * tl_ramp(t - (2k + 1) * TD, tr) for k in 0:200)
    return Vp * tl_ramp(t, tr) + sum(Vp * (1 + Γs) * ΓL * (ΓL * Γs)^k * tl_ramp(t - 2(k + 1) * TD, tr) for k in 0:200)
end
tl_line(name, a, b; z0=50.0, td=1e-9) =
    NetlistElement(name, :T, a, "0"; value=z0, delay=td, control_positive=b, control_negative="0")
function tl_step_netlist(Rs, RL; z0=50.0, td=1e-9, tr=0.1e-9)
    return Netlist([NetlistElement("V1", :V, "in", "0"; waveform=PWLSource([0.0, tr], [0.0, 1.0])),
        NetlistElement("R1", :R, "in", "a"; value=Rs), tl_line("T1", "a", "b"; z0, td),
        NetlistElement("R2", :R, "b", "0"; value=RL)])
end
function tl_interp(ts, ys, τ)
    k = searchsortedlast(ts, τ)
    k >= length(ts) && return ys[end]
    θ = (τ - ts[k]) / (ts[k+1] - ts[k])
    return (1 - θ) * ys[k] + θ * ys[k+1]
end

@testset "Ideal transmission lines (T)" begin
    @testset "Netlist element, stamps and DC" begin
        t = tl_line("T1", "a", "b"; z0=75, td=2e-9)
        @test t.kind == :T && t.value == 75 && t.delay == 2e-9
        @test (t.positive, t.negative, t.control_positive, t.control_negative) == ("a", "0", "b", "0")
        @test_throws ArgumentError NetlistElement("T1", :T, "a", "0"; value=50, control_positive="b", control_negative="0")
        @test_throws ArgumentError NetlistElement("T1", :T, "a", "0"; value=0, delay=1e-9, control_positive="b", control_negative="0")
        @test_throws ArgumentError NetlistElement("T1", :T, "a", "0"; value=50, delay=-1, control_positive="b", control_negative="0")
        @test_throws ArgumentError NetlistElement("T1", :T, "a", "0"; value=50, delay=1e-9)
        @test_throws ArgumentError NetlistElement("T1", :T, "a", "0"; value=50, delay=1e-9, control_positive="b", control_negative="b")
        @test_throws ArgumentError NetlistElement("R1", :R, "a", "0"; value=50, delay=1e-9)
        nl = Netlist([NetlistElement("V1", :V, "in", "0"; dc=2.0), NetlistElement("R1", :R, "in", "a"; value=25.0),
            tl_line("T1", "a", "b"), NetlistElement("R2", :R, "b", "0"; value=75.0)])
        c = compile_netlist(nl)
        @test c.branches == ["v1", "t1", "t1#2"]
        dc = solve_dc(c)
        # DC: the line is a lossless connection (v1 = v2, i1 = -i2).
        @test real(node_voltage(dc, "a")[1]) ≈ 2 * 75 / 100 rtol=1e-12
        @test real(node_voltage(dc, "b")[1]) ≈ 2 * 75 / 100 rtol=1e-12
        @test real(branch_current(dc, "t1")[1]) ≈ 2 / 100 rtol=1e-12
        @test real(dc.state[end, 1]) ≈ -2 / 100 rtol=1e-12
    end

    @testset "Step response vs exact lattice diagram" begin
        Rs, Z0, TD, tr = 25.0, 50.0, 1e-9, 0.1e-9
        times = collect(range(0, 10e-9; length=1001))
        for RL in (1e9, 1e-3, 50.0, 150.0)   # open, short, matched, mismatched
            c = compile_netlist(tl_step_netlist(Rs, RL; z0=Z0, td=TD, tr))
            r = solve_transient(c, times)
            @test r isa TransientResult
            @test maximum(abs, node_voltage(r, "b") .- [tl_lattice(t, Rs, Z0, RL, TD, tr) for t in times]) < 1e-12
            @test maximum(abs, node_voltage(r, "a") .- [tl_lattice(t, Rs, Z0, RL, TD, tr; port=:in) for t in times]) < 1e-12
            # Port currents: i1 into the line at a, i2 = -v(b)/RL into it at b.
            @test branch_current(r, "t1") ≈ (node_voltage(r, "in") .- node_voltage(r, "a")) ./ Rs atol=1e-12
            # Energy in flight on the line closes the balance.
            @test all(isfinite, r.stored_energy) && r.stored_energy[1] == 0
            @test maximum(abs, r.energy_balance) < 1e-3 * maximum(r.stored_energy)
        end
        # Nonlinear engine directly: steps never exceed the delay; delay
        # breakpoints land on every wave arrival.
        nl = compile_nonlinear(ModelAssembly(ModelRegistry(), tl_step_netlist(25.0, 150.0)))
        r = solve_transient(nl, times; save_steps=true)
        @test maximum(diff(r.step_times)) <= TD * (1 + 1e-12)
        @test all(k -> any(s -> abs(s - (0.1e-9 + k * TD)) < 1e-18, r.step_times), 1:9)
        @test maximum(abs, node_voltage(r, "b") .- [tl_lattice(t, 25.0, 50.0, 150.0, TD, tr) for t in r.time]) < 1e-12
        @test isempty(r.events) && maximum(abs, r.energy_balance) < 1e-3 * maximum(r.stored_energy)
        tracked = solve_transient(nl, times; energy=true)
        @test tracked.energy_tracking && tracked.stored_energy ≈ r.stored_energy[[argmin(abs.(r.time .- τ)) for τ in times]]
        @test maximum(abs, tracked.energy_balance) < 2e-3 * maximum(tracked.stored_energy)
        @test_throws ArgumentError solve_transient(nl, times; minstep=2e-9)
    end

    @testset "AC input impedance vs closed form" begin
        Z0, TD = 50.0, 1e-9
        f = Frequency(collect(range(1e6, 2e9; length=301)))
        β = 2π .* f.hz .* TD
        for RL in (1e-3, 25.0, 50.0, 150.0, 1e6)
            nl = Netlist([NetlistElement("I1", :I, "0", "a"; ac=1.0), tl_line("T1", "a", "b"; z0=Z0, td=TD),
                NetlistElement("R2", :R, "b", "0"; value=RL)])
            zin = node_voltage(solve_ac(compile_netlist(nl), f), "a")
            exact = Z0 .* (RL .+ im * Z0 .* tan.(β)) ./ (Z0 .+ im * RL .* tan.(β))
            @test maximum(abs.(zin .- exact) ./ abs.(exact)) < 1e-8
        end
        # Two-port transfer of a matched line is a pure delay.
        nl = Netlist([NetlistElement("V1", :V, "s", "0"; ac=1.0), NetlistElement("R1", :R, "s", "a"; value=Z0),
            tl_line("T1", "a", "b"; z0=Z0, td=TD), NetlistElement("R2", :R, "b", "0"; value=Z0)])
        ac = solve_ac(compile_netlist(nl), f)
        @test node_voltage(ac, "b") ≈ 0.5 .* cis.(-β) rtol=1e-12
        @test branch_current(ac, "t1") ≈ fill(0.5 / Z0, length(f.hz)) rtol=1e-12
    end

    @testset "Sine through a line: TD vs AC steady state" begin
        Z0, TD, f0 = 50.0, 0.37e-9, 0.5e9
        nl = Netlist([NetlistElement("V1", :V, "s", "0"; ac=1.0, waveform=SinusoidalSource(1, f0)),
            NetlistElement("R1", :R, "s", "a"; value=20.0), tl_line("T1", "a", "b"; z0=Z0, td=TD),
            NetlistElement("R2", :R, "b", "0"; value=120.0), NetlistElement("C2", :C, "b", "0"; value=1e-12)])
        phasor = node_voltage(solve_ac(compile_netlist(nl), Frequency([f0])), "b")[1]
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), nl))
        times = collect(range(0, 40e-9; length=4001))
        r = solve_transient(c, times; reltol=1e-5)
        late = findall(t -> t > 30e-9, times)
        exact = [real(phasor * cis(2π * f0 * t)) for t in times[late]]   # SinusoidalSource is a cosine
        @test maximum(abs, node_voltage(r, "b")[late] .- exact) < 2e-3 * abs(phasor)
    end

    @testset "SPICE T cards and LTspice reference" begin
        base = "t\nV1 in 0 DC 1\nR1 in a 25\nR2 b 0 75\n"
        for card in ("T1 a 0 b 0 Z0=50 TD=1n", "T1 a 0 b 0 Zo=50 Td=1n", "T1 a 0 b 0 Z0=50 F=250Meg",
                     "T1 a 0 b 0 Z0=50 F=125Meg NL=0.125")
            sc = spice_circuit(parse_spice(base * card))
            t = only(filter(e -> e.kind == :T, sc.netlist.elements))
            @test t.value == 50
            @test t.delay ≈ 1e-9 rtol=1e-12
            @test (t.positive, t.negative, t.control_positive, t.control_negative) == ("a", "0", "b", "0")
        end
        for bad in ("T1 a 0 b 0 TD=1n", "T1 a 0 b 0 Z0=50", "T1 a 0 b 0 Z0=50 TD=1n F=1G",
                    "T1 a 0 b 0 Z0=50 NL=0.25", "T1 a 0 b Z0=50 TD=1n", "T1 a 0 b 0 Z0=50 TD=1n LEN=2")
            @test_throws ArgumentError spice_circuit(parse_spice(base * bad))
        end
        # Subcircuit flattening keeps port-2 nodes.
        sub = ".subckt line p q\nT1 p 0 q 0 Z0=50 TD=1n\n.ends\nV1 in 0 DC 1\nR1 in a 25\nX1 a b line\nR2 b 0 75\n.op\n.end"
        run = run_netlist("t\n" * sub)
        @test run["op"]["V(b)"][1] ≈ 0.75 rtol=1e-12
        # LTspice reference (test/fixtures/spice/ltspice_tline.cir, .options plotwinsize=0).
        raw = only(read_raw(joinpath(TL_FIXTURES, "ltspice_tline.raw")))
        lt_t, lt_a, lt_b = abs.(raw["time"]), raw["V(a)"], raw["V(b)"]
        mine = run_netlist(joinpath(TL_FIXTURES, "ltspice_tline.cir"))["tran"].solution
        @test mine isa TransientResult
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), mine.circuit.netlist))
        grid = unique(lt_t)
        index = [searchsortedfirst(grid, τ) for τ in lt_t]
        for (reltol, bound) in ((1e-3, 0.02), (1e-5, 0.012))
            r = solve_transient(c, grid; reltol)
            @test maximum(abs, node_voltage(r, "b")[index] .- lt_b) < bound
            @test maximum(abs, node_voltage(r, "a")[index] .- lt_a) < bound
        end
        # The run_netlist output agrees with LTspice between the output samples too.
        @test maximum(abs(tl_interp(mine.time, node_voltage(mine, "b"), τ) - y) for (τ, y) in zip(lt_t, lt_b)) < 0.02
        # Convergence: tolerances tighten the error against a fine fixed-step reference.
        ref = solve_transient(c, grid; reltol=1e-6, trtol=1, maxstep=5e-13)
        e3 = maximum(abs, node_voltage(solve_transient(c, grid; reltol=1e-3), "b") .- node_voltage(ref, "b"))
        e5 = maximum(abs, node_voltage(solve_transient(c, grid; reltol=1e-5), "b") .- node_voltage(ref, "b"))
        @test e5 < e3 / 4 && e5 < 1e-3
    end

    @testset "Nonlinear AC/HB: LinearBlock realization vs linear AC" begin
        Z0, TD = 75.0, 0.3e-9
        lin = Netlist([NetlistElement("V1", :V, "s", "0"; ac=1.0), NetlistElement("R1", :R, "s", "a"; value=50.0),
            tl_line("T1", "a", "b"; z0=Z0, td=TD), NetlistElement("R2", :R, "b", "0"; value=100.0)])
        f = Frequency(collect(range(0.0, 3e9; length=31)))
        reference = solve_ac(compile_netlist(lin), f)
        realization = transmission_line_block("T1", "a", "b"; z0=Z0, delay=TD)
        @test length(realization.elements) == 2 && realization.block.ports == 4
        @test block_admittance(realization.block, 0.0) isa Matrix{ComplexF64}
        registry = load_model_catalog()
        diode = instantiate_model(registry, "spice.diode", "x_d1"; parameters=Dict{String,Float64}("is" => 1e-15),
            terminals=["b", "0"])
        text = "V1 s 0 DC 0 AC 1\nR1 s a 50\nR2 b 0 100"
        base = parse_netlist(text)
        c = compile_nonlinear(ModelAssembly(registry, Netlist(vcat(base.elements, realization.elements));
            instances=[diode]))
        ac = solve_ac(c, f; operating_point=:auto, linear_blocks=[realization.block])
        for node in ("a", "b")
            @test maximum(abs, node_voltage(ac, node) .- node_voltage(reference, node)) < 1e-6
        end
        # Small-signal HB (diode at zero bias is negligible): harmonic 1 equals AC.
        f0, h = 1e9, 3
        p = NonlinearHBProblem(c, f0, h; source_spectra=Dict("v1" => [0.0, 0.5e-3, 0.0, 0.0]),
            linear_blocks=[realization.block])
        hb = solve_hb(p; operating_point=:auto, atol=1e-15, rtol=1e-12)
        ref1 = node_voltage(solve_ac(compile_netlist(lin), Frequency([f0])), "b")[1]
        @test abs(2 * node_voltage(hb, "b")[2] - 1e-3 * ref1) < 1e-6 * abs(1e-3 * ref1)
        # Netlist T elements are rejected in nonlinear AC/HB with a hint.
        withT = compile_nonlinear(ModelAssembly(registry, Netlist(vcat(base.elements, [tl_line("T1", "a", "b"; z0=Z0, td=TD)]));
            instances=[diode]))
        @test solve_dc(withT).state isa Vector{Float64}
        err = try solve_ac(withT, f; operating_point=:auto) catch e e end
        @test err isa ArgumentError && occursin("transmission_line_block", err.msg)
        @test_throws ArgumentError NonlinearHBProblem(withT, f0, h; source_spectra=Dict("v1" => [0.0, 0.5e-3, 0.0, 0.0]))
        @test_throws ArgumentError transmission_line_block("T2", "a", "b"; z0=0, delay=1e-9)
    end

    @testset "Diode-clamped line end (nonlinear TD)" begin
        registry = load_model_catalog()
        diode = instantiate_model(registry, "spice.diode", "x_d1"; parameters=Dict{String,Float64}("is" => 1e-14),
            terminals=["b", "0"])
        nl = tl_step_netlist(50.0, 1e6; tr=0.05e-9)
        c = compile_nonlinear(ModelAssembly(registry, Netlist(vcat(nl.elements,
            [NetlistElement("C2", :C, "b", "0"; value=0.2e-12)])); instances=[diode]))
        times = collect(range(0, 6e-9; length=601))
        r = solve_transient(c, times; reltol=1e-4)
        vb = node_voltage(r, "b")
        @test maximum(abs, vb[times .< 0.99e-9]) < 1e-9          # before the wave arrives
        @test 0.5 < maximum(vb) < 0.85                            # clamped near a diode drop
        @test all(isfinite, r.state)
    end
end
