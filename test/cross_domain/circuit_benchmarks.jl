using CircuitDynamics
using Test

if !isdefined(@__MODULE__, :CircuitBenchmarkFixtures)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "circuit_fixtures.jl"))
end
using .CircuitBenchmarkFixtures

@testset "Verified reusable circuit benchmark fixtures (no timings)" begin
    fixtures = circuit_fixtures()
    @test length(fixtures) == 5
    @test length(unique(f.name for f in fixtures)) == 5
    @test sum(length(f.variants) for f in fixtures) == 6
    for fixture in fixtures
        @testset "$(fixture.name)" begin
            @test length(fixture.frequency.hz) == 81
            @test length(fixture.times) == 385
            @test first(fixture.times) == 0.0
            @test last(fixture.times) == fixture.parameters.cycles/fixture.parameters.f0
            result = validate_fixture(fixture)
            @test !isempty(result.checks)
            for check in result.checks
                @test isfinite(check.error)
                @test check.error <= check.tolerance
                @test !isempty(check.units)
            end
            for (variant, run) in zip(fixture.variants, result.runs)
                @test Set(keys(run.results)) == Set((:dc,:ac,:td,:periodic))
                @test length(run.operations) == 4
                @test length(node_voltage(run.results[:ac], "a")) == 81
                @test run.results[:td].time == fixture.times
                @test length(node_voltage(run.results[:periodic], "a")) ==
                    fixture.parameters.harmonics+1
                methods = getfield.(run.operations, :method)
                @test count(==("exact_linear_harmonics"), methods) +
                    count(==("nonlinear_newton_hb"), methods) == 1
                @test !isempty(variant.unavailable)
                @test all(!isempty, values(variant.unavailable))
            end
        end
    end
    @test_throws ArgumentError ValidationCheck("invalid",NaN,1e-3,"V")
    @test_throws ErrorException ValidationCheck("failed",1.0,1e-3,"V")
end
