using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
end

# Allocations of a warm call behind a function barrier (no global boxing).
function warm_allocations(f, args...)
    f(args...)
    return @allocated f(args...)
end

# Best of a few warm runs (the first call compiles).
function best_time(f; runs=3)
    f()
    return minimum(@elapsed(f()) for _ in 1:runs)
end

if timing_tests_enabled()
    @testset "Linear analyses scale near-linearly (n -> 10n)" begin
        small = ScalingCircuits.rc_ladder(1_000)
        large = ScalingCircuits.rc_ladder(10_000)
        frequency = Frequency(collect(range(1e3, 1e8; length=30)))
        times = range(0, 1e-6; length=201)
        ratios = Dict{Symbol,Float64}()
        ratios[:compile] = best_time(() -> compile_netlist(large.netlist)) /
            best_time(() -> compile_netlist(small.netlist))
        cs, cl = compile_netlist(small.netlist), compile_netlist(large.netlist)
        ratios[:ac] = best_time(() -> solve_ac(cl, frequency); runs=2) /
            best_time(() -> solve_ac(cs, frequency); runs=2)
        ratios[:td] = best_time(() -> solve_transient(cl, times; waveforms=ScalingCircuits.stimulus(large)); runs=2) /
            best_time(() -> solve_transient(cs, times; waveforms=ScalingCircuits.stimulus(small)); runs=2)
        for (analysis, ratio) in ratios
            println("SCALING_RATIO_10X ", analysis, " ", round(ratio; digits=2))
            @test ratio < 30
        end
    end
end

@testset "Fixed-pattern reuse: no allocation, no symbolic refactorization" begin
    circuit = compile_netlist(ScalingCircuits.rlc_line(500).netlist)
    K, E = circuit.K, circuit.E
    pattern = CircuitDynamics._frequency_pattern(K, E)
    A = copy(pattern.matrix)
    CircuitDynamics._frequency_matrix!(A, pattern, K, E, 2pi * im * 1e6)
    @test warm_allocations(CircuitDynamics._frequency_matrix!, A, pattern, K, E, 2pi * im * 2e6) == 0
    @test A == K + 2pi * im * 2e6 * E

    real_pattern = CircuitDynamics._frequency_pattern(K, E, Float64)
    a, b = copy(real_pattern.matrix), copy(real_pattern.matrix)
    @test warm_allocations(CircuitDynamics._fill_step!, nonzeros(a), nonzeros(b), nonzeros(K), nonzeros(E),
        real_pattern.kmap, real_pattern.emap, 0.5, 1e-11) == 0
    @test a == E / 1e-11 + 0.5 * K
    @test b == E / 1e-11 - 0.5 * K

    laws = [(name="v1", stamp=circuit.source_stamps["v1"], law=t -> 0.5 + 0.5sin(2pi * 1e9 * t))]
    values, rhs = zeros(1), zeros(size(K, 1))
    @test warm_allocations(CircuitDynamics._transient_inputs!, values, rhs, laws, 2e-10) == 0
    CircuitDynamics._transient_inputs!(values, rhs, laws, 2e-10)
    @test (values, rhs) == CircuitDynamics._transient_inputs(laws, size(K, 1), 2e-10)

    cache = LinearSolveCache(; context="reuse")
    x = zeros(ComplexF64, size(K, 1))
    rhs = complex(circuit.source_stamps["v1"])
    for f in range(1e6, 1e9; length=8)
        CircuitDynamics._frequency_matrix!(A, pattern, K, E, 2pi * im * f)
        factorize!(cache, A)
        solve!(x, cache, rhs)
        @test x ≈ (K + 2pi * im * f * E) \ rhs
    end
    @test cache.symbolic_factorizations == 1
    @test cache.factorizations == 8
    # Reused solves must not grow with repetition; the strict zero-allocation
    # gate for `solve!` itself belongs to the LinearSolveCache implementation.
    first_alloc = warm_allocations(solve!, x, cache, rhs)
    @test warm_allocations(solve!, x, cache, rhs) <= first_alloc
    @test first_alloc <= 64 * length(x) * sizeof(ComplexF64)
end
