using Test
using LinearAlgebra

threads_before = BLAS.get_num_threads()
if !isdefined(@__MODULE__, :CircuitBenchmarks)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "circuits.jl"))
end

@testset "Generic benchmark measurement contracts" begin
    @test BLAS.get_num_threads() == threads_before
    @test CircuitBenchmarks.sample_median([1.0, 5.0, 3.0]) == 3.0
    @test CircuitBenchmarks.sample_median([1.0, 3.0]) == 2.0
    @test_throws ArgumentError CircuitBenchmarks.sample_median(Float64[])

    executions, validations = Ref(0), Ref(0)
    operation = CircuitBenchmarks.CircuitBenchmarkFixtures.CircuitOperation(
        :custom, "caller_defined_operation",
        () -> begin
            executions[] += 1
            (answer=42.0,)
        end,
        value -> begin
            validations[] += 1
            value.answer == 42.0 || error("invalid synthetic result")
        end)
    if VERSION >= v"1.11"
        measurement = CircuitBenchmarks.measure_operation(operation; repetitions=3)
        @test executions[] == 5
        @test validations[] == executions[]
        @test measurement.value == (answer=42.0,)
        @test length(measurement.samples) == 3
        @test measurement.first.seconds >= 0
        @test measurement.first.bytes >= 0
        @test measurement.medians.seconds >= 0
        @test measurement.medians.bytes >= 0
        @test all(sample -> sample.jit_seconds >= 0, measurement.samples)
        @test all(sample -> sample.gc_seconds >= 0, measurement.samples)
        @test_throws ArgumentError CircuitBenchmarks.measure_operation(operation; repetitions=0)
        @test_throws ArgumentError CircuitBenchmarks.measure_operation(operation; repetitions=true)
        invalid = CircuitBenchmarks.CircuitBenchmarkFixtures.CircuitOperation(
            :custom, "explicit_failure", () -> 42,
            value -> error("declared result validation failed"))
        @test_throws ErrorException CircuitBenchmarks.measure_operation(invalid; repetitions=1)
    else
        @test_throws ArgumentError CircuitBenchmarks.measure_operation(operation)
    end
end
