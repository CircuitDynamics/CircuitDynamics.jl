using Test
using LinearAlgebra
using Random
using SparseArrays
using TOML
using CircuitDynamics

# Unification entry points (CircuitDAE, compile_dae, legacy linear TD on
# the unified adaptive engine) and behavioral sources with I(Vname) and exact time.

const _UE_GOLDEN = joinpath(@__DIR__, "..", "fixtures", "golden")
const _UE_SPICE = joinpath(@__DIR__, "..", "fixtures", "spice")

function _ue_interp(time, values, grid)
    return map(grid) do t
        k = clamp(searchsortedlast(time, t), 1, length(time) - 1)
        θ = (t - time[k]) / (time[k + 1] - time[k])
        (1 - θ) * values[k] + θ * values[k + 1]
    end
end

_ue_observable(r, probe) = probe["kind"] == "voltage" ?
    node_voltage(r, probe["positive"], probe["negative"]) : branch_current(r, probe["branch"])

function _ue_td_options(reference)
    td = reference["td"]
    initial = Dict{String,Float64}(td["initial"])
    if haskey(td, "drive_amplitude")
        drive = SinusoidalSource(td["drive_amplitude"], reference["hb"]["f0"];
            offset=td["drive_offset"], phase=td["drive_phase"])
        return (; initial, maxstep=td["maxstep"], waveforms=Dict(reference["source"] => drive))
    end
    return (; initial, maxstep=td["maxstep"])
end

# Legacy vs unified TD on one linear circuit: same unknowns/currents/sources,
# waveforms within `atol + rtol*max`.
function _ue_parity(circuit, times; atol, rtol, kwargs...)
    legacy = solve_transient(circuit, times; kwargs...)
    unified = solve_transient_unified(circuit, times; reltol=1e-6, trtol=1, kwargs...)
    @test unified isa TransientResult && unified.circuit === circuit
    @test size(unified.state) == size(legacy.state) && unified.time == legacy.time
    @test Set(keys(unified.currents)) == Set(keys(legacy.currents))
    @test Set(keys(unified.sources)) == Set(keys(legacy.sources))
    for k in axes(legacy.state, 1)
        scale = maximum(abs, view(legacy.state, k, :))
        @test maximum(abs, view(unified.state, k, :) - view(legacy.state, k, :)) <= atol + rtol * scale
    end
    for (name, i) in legacy.currents
        @test maximum(abs, unified.currents[name] - i) <= atol + rtol * maximum(abs, i)
    end
    return legacy, unified
end

@testset "Unified DAE entry points and behavioral I(V)/time" begin
    @testset "CircuitDAE and compile_dae inputs" begin
        @test CircuitDAE === CompiledNonlinearCircuit
        text = "V1 a 0 DC 2\nR1 a b 1k\nR2 b 0 1k\nC1 b 0 1n"
        netlist = parse_netlist(text)
        linear = compile_netlist(netlist)
        for input in (netlist, linear, ModelAssembly(ModelRegistry(), netlist), "* deck\n" * text * "\n.end",
                      spice_circuit("* deck\n" * text * "\n.end"))
            dae = compile_dae(input)
            @test dae isa CircuitDAE
            @test dae.unknown_names == vcat(["v:$n" for n in linear.nodes], ["i:$b" for b in linear.branches])
            @test node_voltage(solve_dc(dae), "b") ≈ 1.0 rtol=1e-12
        end
        dae = compile_dae(netlist)
        @test compile_dae(dae) === dae
        path = joinpath(_UE_SPICE, "ltspice_tran.cir")
        @test compile_dae(path) isa CircuitDAE
        @test compile_dae(read_spice(path)) isa CircuitDAE
        @test_throws ArgumentError compile_dae(42)
        # Controlled sources and couplings go through the same stamps as compile_netlist.
        ctrl = parse_netlist("V1 a 0 DC 1\nR1 a 0 1k\nE1 b 0 a 0 3\nR2 b 0 1k\nH1 c 0 V1 100\nR3 c 0 1k")
        op = solve_dc(compile_dae(ctrl))
        @test node_voltage(op, "b") ≈ 3 && node_voltage(op, "c") ≈ -0.1
    end

    @testset "Golden linear fixtures: legacy TD = unified TD = closed form" begin
        files = sort(filter(f -> endswith(f, ".toml"), readdir(_UE_GOLDEN)))
        linear_cases = 0
        for file in files
            reference = TOML.parsefile(joinpath(_UE_GOLDEN, file))
            haskey(reference, "model") && continue
            linear_cases += 1
            @testset "$(reference["name"])" begin
                circuit = compile_netlist(parse_netlist(reference["netlist"]))
                grid = reference["td"]["time"]
                save_times = collect(range(first(grid), last(grid); length=199))
                options = _ue_td_options(reference)
                atol = maximum(p -> p["td_atol"], reference["probes"])
                legacy, unified = _ue_parity(circuit, save_times; atol, rtol=2e-3, options...)
                for probe in reference["probes"]
                    expected = reference["td"][probe["label"]]
                    bound = probe["td_atol"] + probe["td_rtol"] * maximum(abs, expected)
                    for result in (legacy, unified)
                        sampled = _ue_interp(result.time, _ue_observable(result, probe), grid)
                        @test maximum(abs, sampled - expected) <= bound
                    end
                end
                # Energy bookkeeping is kept: balance closes like the legacy engine's.
                @test maximum(abs, unified.stored_energy - legacy.stored_energy) <=
                    1e-2 * max(maximum(abs, legacy.stored_energy), 1e-30)
            end
        end
        @test linear_cases == 6
    end

    @testset "Other linear fixtures: SPICE PULSE deck, RLC, controlled sources, couplings" begin
        # LTspice RC pulse deck (raw waveform from LTspice in the fixtures)
        sc = spice_circuit(joinpath(_UE_SPICE, "ltspice_tran.cir"))
        circuit = spice_compile(sc)
        @test circuit isa LinearCircuit
        T = collect(range(0, 2e-3; length=401))
        legacy, unified = _ue_parity(circuit, T; atol=1e-4, rtol=2e-3, maxstep=1e-6)
        raw = only(read_raw(joinpath(_UE_SPICE, "ltspice_tran.raw")))
        t = raw["time"]
        early = findall(x -> 2e-6 < x < 0.99e-3, t)
        @test maximum(abs, _ue_interp(unified.time, node_voltage(unified, "out"), t[early]) -
            raw["V(out)"][early]) < 2e-3
        # Series RLC with initial storage (omitted storage values are zero)
        rlc = compile_netlist(parse_netlist("V1 a 0 DC 0\nR1 a b 10\nL1 b c 1m\nC1 c 0 1u"))
        _ue_parity(rlc, collect(range(0, 1e-3; length=301)); atol=1e-4, rtol=2e-3,
            initial=Dict("c1" => 1.0), maxstep=1e-7)
        _ue_parity(rlc, collect(range(0, 1e-3; length=301)); atol=1e-4, rtol=2e-3,
            initial=Dict("c1" => 1.0, "l1" => 1e-3), maxstep=1e-7, method=:backward_euler)
        # Waveform override, breakpoints, E/G/F/H/K elements
        ctrl = compile_netlist(parse_netlist("V1 a 0 DC 0\nR1 a b 1k\nC1 b 0 1u\nE1 c 0 b 0 2\nR2 c d 1k\n" *
            "L1 d 0 10m\nL2 e 0 10m\nK1 L1 L2 0.5\nR3 e 0 100\nG1 0 f b 0 1m\nR4 f 0 1k\nF1 0 g V1 2\nR5 g 0 1k\n" *
            "H1 h 0 V1 500\nR6 h 0 1k"))
        pulse = PulseSource(0, 1, 1e-4, 1e-5, 1e-5, 4e-4, 1e-3)
        _ue_parity(ctrl, collect(range(0, 2e-3; length=201)); atol=1e-4, rtol=2e-3,
            waveforms=Dict("v1" => pulse), maxstep=2e-6, breakpoints=[5e-4])
        # Inconsistent initial capacitor loops are rejected, as in the legacy engine.
        loop = compile_netlist(parse_netlist("C1 a 0 1n\nC2 a b 1n\nC3 b 0 1n\nR1 a 0 1k"))
        @test_throws CircuitSolveError solve_transient(loop, [0, 1e-9]; initial=Dict("c1" => 3, "c2" => 1, "c3" => 1))
        @test_throws CircuitSolveError solve_transient_unified(loop, [0, 1e-9]; initial=Dict("c1" => 3, "c2" => 1, "c3" => 1))
        good = solve_transient_unified(loop, [0, 1e-9]; initial=Dict("c1" => 3, "c2" => 1, "c3" => 2))
        @test node_voltage(good, "a")[1] ≈ 3 && node_voltage(good, "b")[1] ≈ 2
        @test_throws ArgumentError solve_transient_unified(loop, [0, 1e-9]; initial=Dict("c9" => 1))
        @test_throws ArgumentError solve_transient_unified(loop, [0, 1e-9]; nanowires=Dict("r1" => 1))
        # Netlist convenience method and the legacy-only keywords (accepted, unused)
        r = solve_transient_unified(parse_netlist("V1 a 0 DC 1\nR1 a b 1k\nC1 b 0 1u"), [0, 1e-3, 2e-3];
            rtol=1e-5, atol=1e-10, resistance_atol=1e-4, maxiters=20, initial_atol=0, initial_rtol=1e-10)
        @test node_voltage(r, "b") ≈ [1, 1, 1] rtol=1e-9
    end

    @testset "Behavioral sources: I(Vname) current control" begin
        # V(o) = 1000·I(V1) with I(V1) = -2 mA (SPICE sign: + to − through the source)
        b = behavioral_device(:V, "1000*I(V1)"; terminals=("o", "0"), current_control=true)
        @test "#i:v1" in device_terminals(b)
        @test_throws ArgumentError behavioral_device(:V, "1000*I(V1)"; terminals=("o", "0"))   # opt-in
        net = parse_netlist("V1 a 0 DC 2\nR1 a 0 1k\nR2 o 0 1k")
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), net; instances=[device_instance(b, "xb"; reservoir="xb")]))
        @test !any(startswith("v:#"), c.unknown_names)
        op = solve_dc(c)
        @test node_voltage(op, "o") ≈ -2.0 rtol=1e-12
        # Nonlinear current control equals the analytic law in TD and the CCVS element in AC.
        bn = behavioral_device(:I, "1e-3*tanh(500*I(V1))"; terminals=("0", "o"), current_control=true)
        cn = compile_nonlinear(ModelAssembly(ModelRegistry(), net; instances=[device_instance(bn, "xb"; reservoir="xb")]))
        T = collect(range(0, 2e-6; length=201))
        drive = t -> 2sin(2pi * 1e6 * t)
        r = solve_transient(cn, T; waveforms=Dict("v1" => drive), maxstep=1e-9)
        @test maximum(abs, node_voltage(r, "o") - [1e-3 * tanh(500 * (-drive(t) / 1e3)) * 1e3 for t in T]) <= 1e-6
        lin = behavioral_device(:V, "250*I(V1)"; terminals=("o", "0"), current_control=true)
        acnet = parse_netlist("V1 a 0 DC 1 AC 1\nR1 a 0 1k\nR2 o 0 1k")
        cb = compile_nonlinear(ModelAssembly(ModelRegistry(), acnet; instances=[device_instance(lin, "xb"; reservoir="xb")]))
        ch = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 a 0 DC 1 AC 1\nR1 a 0 1k\nR2 o 0 1k\nH1 o 0 V1 250")))
        f = Frequency([1e3, 1e6])
        @test node_voltage(solve_ac(cb, f; operating_point=solve_dc(cb)), "o") ≈
            node_voltage(solve_ac(ch, f; operating_point=solve_dc(ch)), "o") rtol=1e-12
        # Inductor branch currents and constitutive branches; unknown elements are explicit errors
        bl = behavioral_device(:V, "100*I(L1)"; terminals=("o", "0"), current_control=true)
        cl = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("V1 a 0 DC 1\nR1 a m 10\nL1 m 0 1m\nR2 o 0 1k");
            instances=[device_instance(bl, "xb"; reservoir="xb")]))
        @test node_voltage(solve_dc(cl), "o") ≈ 10.0 rtol=1e-12
        bad = behavioral_device(:V, "I(V9)"; terminals=("o", "0"), current_control=true)
        @test_throws ArgumentError compile_nonlinear(ModelAssembly(ModelRegistry(), net;
            instances=[device_instance(bad, "xb"; reservoir="xb")]))
        rbad = behavioral_device(:V, "I(R1)"; terminals=("o", "0"), current_control=true)
        @test_throws ArgumentError compile_nonlinear(ModelAssembly(ModelRegistry(), net;
            instances=[device_instance(rbad, "xb"; reservoir="xb")]))
        @test_throws ArgumentError behavioral_device(:V, "I(V1,V2)"; current_control=true)
        @test_throws ArgumentError behavioral_device(:V, "I()"; current_control=true)
    end

    @testset "Behavioral sources: exact simulation time (no user time node)" begin
        # Linear chirp current into 1 kΩ
        b = behavioral_device(:I, "1m*sin(2*pi*(1meg*time + 0.5*1e12*time*time))"; terminals=("0", "o"))
        @test "time" in device_terminals(b)
        inst = device_instance(b, "xc"; reservoir="xc")
        @test "#time" in inst.terminals
        @test !(:hb in inst.definition.capabilities)
        c = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("R1 o 0 1k"); instances=[inst]))
        @test c.unknown_names == ["v:o", "v:#time", "i:v#time"]
        T = collect(range(0, 2e-6; length=401))
        r = solve_transient(c, T; reltol=1e-6, maxstep=1e-9)
        exact = sin.(2pi .* (1e6 .* T .+ 0.5e12 .* T .^ 2))
        @test maximum(abs, node_voltage(r, "o") - exact) <= 1e-5
        @test node_voltage(r, "#time") ≈ T rtol=1e-12
        @test node_voltage(solve_dc(c), "o") == 0                       # operating point at t = 0
        @test_throws ArgumentError NonlinearHBProblem(c, 1e6, 3)          # time is not periodic
        # Shared exact time for several devices; voltage-controlled and timed together
        bv = behavioral_device(:V, "V(o)*cos(2*pi*1meg*t)"; terminals=("p", "0"))
        c2 = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("R1 o 0 1k\nR2 p 0 1k");
            instances=[inst, device_instance(bv, "xv"; reservoir="xv")]))
        @test count(==("v:#time"), c2.unknown_names) == 1
        r2 = solve_transient(c2, T; reltol=1e-6, maxstep=1e-9)
        @test maximum(abs, node_voltage(r2, "p") - exact .* cos.(2pi * 1e6 .* T)) <= 1e-5
        # Legacy explicit time node still reads the user's node
        legacy = behavioral_device(:V, "2*time"; terminals=("o", "0"), time_node="tnode")
        @test "tnode" in device_terminals(legacy) && !("time" in device_terminals(legacy))
        cl = compile_nonlinear(ModelAssembly(ModelRegistry(), parse_netlist("VT tnode 0 DC 0\nR1 o 0 1k");
            instances=[device_instance(legacy, "xl"; reservoir="xl")]))
        rl = solve_transient(cl, [0, 1e-6, 2e-6]; waveforms=Dict("vt" => t -> 3t), force_output_steps=true)
        @test node_voltage(rl, "o") ≈ [0, 6e-6, 12e-6] atol=1e-12
        # The reserved node cannot be driven by user elements
        @test_throws ArgumentError compile_nonlinear(ModelAssembly(ModelRegistry(),
            Netlist([NetlistElement("V9", :V, "#time", "0"), NetlistElement("R1", :R, "o", "0"; value=1e3)]);
            instances=[inst]))
        @test_throws ArgumentError behavioral_device(:V, "time + V(time)"; terminals=("o", "0"))
    end

    @testset "SPICE B sources with I(Vname) and time" begin
        deck = """* B sources
        V1 a 0 SIN(0 1 1meg)
        R1 a 0 500
        B1 o 0 V=200*I(V1)+0.5*sin(2*pi*250k*time)
        R2 o 0 1k
        B2 0 p I=1m*V(o)*I(V1)*1k
        R3 p 0 1k
        .tran 2n 4u
        .end
        """
        # Purely algebraic circuit: no local-error control, so cap the step (dense output).
        run = run_netlist(deck; tran=(; maxstep=1e-9))
        tran = run["tran"]
        t = tran.scale
        i1 = -sin.(2pi * 1e6 .* t) ./ 500
        @test maximum(abs, tran["I(V1)"] - i1) <= 1e-8
        @test maximum(abs, tran["V(o)"] - (200 .* i1 .+ 0.5 .* sin.(2pi * 2.5e5 .* t))) <= 1e-5
        @test maximum(abs, tran["V(p)"] - tran["V(o)"] .* i1 .* 1e3) <= 1e-5
        # Hierarchical I() names are flattened like the controlling element.
        sub = """* subckt
        .subckt amp in out
        VS in m DC 0
        RM m 0 1k
        BO out 0 V=1k*I(VS)
        .ends
        V1 x 0 DC 3
        X1 x y amp
        RL y 0 1k
        .op
        .end
        """
        @test run_netlist(sub)["op"]["V(y)"][1] ≈ 3.0 rtol=1e-9
        @test_throws ArgumentError run_netlist("* bad\nV1 a 0 1\nR1 a 0 1\nB1 o 0 V=I(V7)\nR2 o 0 1\n.op\n.end")
    end
    @testset "solve_transient engine dispatch" begin
        rc = compile_netlist(parse_netlist("V1 a 0 1\nR1 a b 1k\nC1 b 0 1n"))
        times = range(0, 5e-6; length=11)
        via_kw = solve_transient(rc, times; engine=:unified, reltol=1e-6, trtol=1)
        direct = solve_transient_unified(rc, times; reltol=1e-6, trtol=1)
        @test via_kw.state == direct.state
        @test solve_transient(rc, times; engine=:legacy).state == solve_transient(rc, times).state
        @test_throws ArgumentError solve_transient(rc, times; engine=:bogus)
    end
end
