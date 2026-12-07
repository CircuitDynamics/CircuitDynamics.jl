module TransientTests

using CircuitDynamics
using Test
using LinearAlgebra

@testset "Transient RC source laws, initialization and physical currents" begin
    netlist = parse_netlist("V1 source 0 DC 2 AC 7\nR1 source out 1k\nC1 out 0 1u")
    circuit = compile_netlist(netlist)
    k, e = copy(circuit.K), copy(circuit.E)
    times = collect(range(0, 0.005; length=201))
    equilibrium = solve_transient(circuit, times)
    @test node_voltage(equilibrium, "out") ≈ fill(2, length(times))
    @test maximum(abs, branch_current(equilibrium, "c1")) < 1e-14
    @test equilibrium.sources["v1"] == fill(2, length(times))
    @test circuit.K == k && circuit.E == e
    trace = solve_transient(netlist, times; waveforms=Dict("V1" => t -> 1.0),
                            initial=Dict("C1" => 0.0), maxstep=2.5e-5)
    oracle = 1 .- exp.(-times ./ 1e-3)
    @test maximum(abs, node_voltage(trace, "OUT") - oracle) < 2e-5
    @test node_voltage(trace, "gnd") == zeros(length(times))
    @test node_voltage(trace, "source", "out") ≈ 1 .- node_voltage(trace, "out")
    @test branch_current(trace, "r1") ≈ branch_current(trace, "c1") atol=1e-15
    @test branch_current(trace, "V1") ≈ -branch_current(trace, "r1") atol=1e-15
    @test maximum(abs, trace.energy_balance) < 1e-19
    @test trace.stored_energy ≈ 0.5e-6 .* node_voltage(trace, "out").^2
    @test trace.method == :trapezoidal
    @test trace.steps >= length(times) - 1
    @test size(trace.state) == (3, length(times))
    saved = copy(trace.state)
    current = branch_current(trace, "c1")
    current .= 0
    @test trace.state == saved
    @test maximum(branch_current(trace, "c1")) > 0
    times[1] = -1
    @test trace.time[1] == 0

    injection = solve_transient(parse_netlist("I1 out 0 DC 1m\nR1 out 0 1k"), [0, 1])
    @test node_voltage(injection, "out") ≈ [-1, -1]
    @test branch_current(injection, "i1") == [0.001, 0.001]
    @test branch_current(injection, "r1") ≈ [-0.001, -0.001]
    @test maximum(abs, injection.energy_balance) < 1e-15
    @test injection.stored_energy == [0, 0]
end

@testset "RL current storage and voltage-source constraints" begin
    circuit = compile_netlist(parse_netlist("V1 source 0 1\nR1 source out 10\nL1 out 0 1m"))
    times = collect(range(0, 5e-4; length=201))
    trace = solve_transient(circuit, times; initial=Dict("l1" => 0.0))
    oracle = (1 .- exp.(-times ./ 1e-4)) ./ 10
    @test maximum(abs, branch_current(trace, "l1") - oracle) < 2e-6
    @test branch_current(trace, "l1") ≈ branch_current(trace, "r1") atol=1e-15
    @test branch_current(trace, "v1") ≈ -branch_current(trace, "l1") atol=1e-15
    @test node_voltage(trace, "source") ≈ ones(length(times)) atol=1e-14
    @test maximum(abs, trace.energy_balance) < 1e-18
    @test trace.stored_energy ≈ 0.5e-3 .* branch_current(trace, "l1").^2
    equilibrium = solve_transient(circuit, (0.0, 1e-3))
    @test branch_current(equilibrium, "l1") ≈ [0.1, 0.1]
end

@testset "Trapezoidal and backward Euler convergence" begin
    circuit = compile_netlist(parse_netlist("V1 source 0 1\nR1 source out 1k\nC1 out 0 1u"))
    for (method, minimum_ratio) in ((:trapezoidal, 3.9), (:backward_euler, 1.9))
        errors = Float64[]
        for step in (5e-5, 2.5e-5, 1.25e-5)
            trace = solve_transient(circuit, [0, 0.001]; initial=Dict("c1" => 0),
                                    method, maxstep=step)
            push!(errors, abs(node_voltage(trace, "out")[end] - (1 - exp(-1))))
            if method == :backward_euler
                @test trace.energy_balance[end] < 0
            end
        end
        @test all(errors[1:end-1] ./ errors[2:end] .> minimum_ratio)
    end
end

@testset "RLC ringdown, ideal constraints, energy and lossless modes" begin
    circuit = compile_netlist(parse_netlist("R1 a 0 20\nL1 a cap 1m\nC1 cap 0 1u"))
    errors = Float64[]
    alpha, wd = 1e4, 3e4
    for step in (1e-6, 5e-7, 2.5e-7)
        times = collect(range(0, 0.001; step))
        trace = solve_transient(circuit, times; initial=Dict("c1" => 1, "l1" => 0))
        voltage = exp.(-alpha .* times) .* (cos.(wd .* times) .+ alpha / wd .* sin.(wd .* times))
        current = -exp.(-alpha .* times) .* sin.(wd .* times) ./ (1e-3 * wd)
        push!(errors, maximum(abs, node_voltage(trace, "cap") - voltage))
        @test maximum(abs, branch_current(trace, "l1") - current) < 3.2e-6
        @test maximum(abs, branch_current(trace, "c1") - branch_current(trace, "l1")) < 1e-14
        @test maximum(abs, node_voltage(trace, "a") / 20 + branch_current(trace, "l1")) < 1e-14
        @test maximum(abs, trace.energy_balance) < 1e-18
        @test maximum(diff(trace.stored_energy)) < 1e-20
    end
    @test all(errors[1:end-1] ./ errors[2:end] .> 3.9)

    lossless = parse_netlist("L1 tank 0 1u\nC1 tank 0 1p")
    trace = solve_transient(lossless, range(0, 1e-7; length=1001);
                            initial=Dict("c1" => 1))
    @test maximum(abs, trace.stored_energy .- 0.5e-12) < 1e-24
    @test maximum(abs, trace.energy_balance) < 1e-24

    capacitor = parse_netlist("C1 tank 0 1p")
    @test_throws CircuitSolveError solve_transient(capacitor, [0, 1])
    trace = solve_transient(capacitor, [0, 1]; initial=Dict("c1" => 3))
    @test node_voltage(trace, "tank") ≈ [3, 3]
    @test branch_current(trace, "c1") ≈ [0, 0]
end

@testset "Source breakpoints preserve storage and use right-sided samples" begin
    circuit = compile_netlist(parse_netlist("V1 source 0 0\nR1 source out 1k\nC1 out 0 1u"))
    waveform(t) = 0.001 <= t < 0.002 ? 1.0 : 0.0
    trace = solve_transient(circuit, [0, 0.001, 0.002, 0.003];
                            waveforms=Dict("v1" => waveform), breakpoints=[0.001, 0.002],
                            maxstep=1e-5, initial=Dict())
    @test trace.sources["v1"] == [0, 1, 0, 0]
    @test node_voltage(trace, "out") ≈ [0, 0, 1-exp(-1), (1-exp(-1))*exp(-1)] atol=4e-6
    @test branch_current(trace, "c1")[2] ≈ 0.001
    @test branch_current(trace, "c1")[3] ≈ -(1-exp(-1))/1000 atol=4e-9
    @test maximum(abs, trace.energy_balance) < 1e-19
    sparse = solve_transient(circuit, [0, 0.003]; waveforms=Dict("v1" => waveform),
                            breakpoints=[0.001, 0.002], maxstep=1e-5)
    @test node_voltage(sparse, "out")[end] ≈ node_voltage(trace, "out")[end] atol=1e-14
    later = solve_transient(circuit, [0.001, 0.002]; waveforms=Dict("v1" => 2.0))
    @test node_voltage(later, "out") ≈ [2, 2]
end

@testset "TD Fourier coefficients converge to compiled AC and HB" begin
    path = joinpath(@__DIR__, "..", "..", "examples", "netlists", "rlc_driven.cir")
    circuit = compile_netlist(path)
    f0 = resonance_frequency(SeriesRLC(5, 1e-6, 1e-12))
    harmonic = solve_harmonics(circuit, f0, 5)
    hb = solve_hb(HBProblem(f0, 5, circuit; nodes=["cap", "output"]); atol=1e-14, rtol=1e-12)
    expected = hb.voltage[1, 2] - hb.voltage[2, 2]
    @test expected ≈ node_voltage(harmonic, "cap", "output")[2]
    @test 2expected ≈ node_voltage(solve_ac(circuit, Frequency([f0])), "cap", "output")[1]
    errors = Float64[]
    for samples in (200, 400, 800)
        times = collect(0:100samples) ./ (samples * f0)
        trace = solve_transient(circuit, times; waveforms=Dict("vdrive" => t -> cos(2pi*f0*t)),
                                initial=Dict("cres" => 0, "lres" => 0))
        window = (length(times)-10samples+1):length(times)
        voltage = node_voltage(trace, "cap", "output")
        coefficient = sum(voltage[window] .* cis.(-2pi*f0 .* times[window])) / length(window)
        push!(errors, abs(coefficient - expected) / abs(expected))
        @test maximum(abs, trace.energy_balance) < 1e-21
        @test maximum(abs, branch_current(trace, "lres") - branch_current(trace, "cres")) < 1e-13
    end
    @test all(errors[1:end-1] ./ errors[2:end] .> 3.9)
    @test errors[end] < 1e-4
end

@testset "Netlist PULSE waveforms share the linear descriptor and breakpoints" begin
    pulse = PulseSource(0, 1, 1e-3, 1e-4, 1e-4, 1e-3, 3e-3)
    netlist = Netlist([
        NetlistElement("V1", :V, "source", "0"; waveform=pulse),
        NetlistElement("R1", :R, "source", "out"; value=1e3),
        NetlistElement("C1", :C, "out", "0"; value=1e-6)])
    circuit = compile_netlist(netlist)
    times = [0.0, 5e-3]
    automatic = solve_transient(circuit, times; maxstep=1e-5)
    explicit = solve_transient(circuit, times; maxstep=1e-5,
        waveforms=Dict("v1" => t -> pulse(t)), breakpoints=source_breakpoints(pulse, times...))
    @test automatic.state ≈ explicit.state atol=1e-14
    @test automatic.sources == explicit.sources
    @test automatic.steps == explicit.steps
    @test maximum(abs, automatic.energy_balance) < 1e-19
    @test isempty(automatic.hotspot_resistances) && isempty(automatic.events)
end

@testset "Storage topology rank and incompatible initial conditions" begin
    loop = parse_netlist("C1 a 0 1p\nC2 b 0 1u\nC3 a b 1f\nR1 a 0 1k\nR2 b 0 1k")
    trace = solve_transient(loop, [0, 1e-9]; initial=Dict("c1" => 3, "c2" => 1, "c3" => 2))
    @test node_voltage(trace, "a")[1] ≈ 3
    @test node_voltage(trace, "b")[1] ≈ 1
    @test_throws CircuitSolveError solve_transient(loop, [0, 1e-9];
        initial=Dict("c1" => 3, "c2" => 1, "c3" => 1))
    disparate = parse_netlist("L1 a 0 1\nC1 a 0 1e-24")
    @test node_voltage(solve_transient(disparate, [0, 1e-14]; initial=Dict("c1" => 1)), "a")[1] ≈ 1
    for text in ("V1 a 0 1\nC1 a 0 1u", "I1 a 0 1\nL1 a 0 1u",
                 "R1 a b 1k\nC1 a b 1u", "V1 a 0 1\nV2 a 0 1")
        @test_throws CircuitSolveError solve_transient(parse_netlist(text), [0, 1]; initial=Dict())
    end
end

@testset "Explicit transient input and solve failures" begin
    circuit = compile_netlist(parse_netlist("V1 source 0 0\nR1 source out 1k\nC1 out 0 1u"))
    for times in (Float64[], [0], [0, 0], [1, 0], [-1, 0], [0, Inf], [0, NaN], [0 1])
        @test_throws ArgumentError solve_transient(circuit, times)
    end
    for options in ((; method=:explicit_euler), (; maxstep=0), (; maxstep=Inf),
                    (; maxsteps=0), (; maxsteps=true), (; initial_atol=-1),
                    (; initial_rtol=NaN), (; breakpoints=[-1]), (; breakpoints=[2]),
                    (; breakpoints=[0 1]),
                    (; waveforms=Dict("missing" => 0)), (; waveforms=Dict("v1" => 1im)),
                    (; waveforms=Dict("v1" => t -> NaN)),
                    (; waveforms=Dict("v1" => t -> 1im)),
                    (; waveforms=Dict("V1" => 0, "v1" => 1)),
                    (; initial=Dict("r1" => 1)), (; initial=Dict("c1" => Inf)),
                    (; initial=[0]), (; waveforms=[0]))
        @test_throws ArgumentError solve_transient(circuit, [0, 1]; options...)
    end
    @test_throws CircuitSolveError solve_transient(circuit, [0, 1]; maxstep=1e-6, maxsteps=10)
    @test_throws ErrorException solve_transient(circuit, [0, 1];
        waveforms=Dict("v1" => t -> error("device implementation error")))
    trace = solve_transient(circuit, [0, 1])
    @test_throws ArgumentError node_voltage(trace, "missing")
    @test_throws ArgumentError branch_current(trace, "missing")
end

end
