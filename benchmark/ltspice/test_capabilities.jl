using Test
using CircuitDynamics
using TOML

if !isdefined(@__MODULE__, :LTspiceBenchmarkRunner)
    include(joinpath(@__DIR__,"run.jl"))
end
using .LTspiceBenchmarkCases
using .LTspiceBenchmarkRunner

@testset "Nonlinear PULSE public capability detection" begin
    fixture = BenchmarkCase("pulse_capability",
        "V1 s 0 PULSE(0 1 0 1e-6 1e-6 1e-3 2e-3)\nR1 s 0 1\n",
        () -> error("capability detection must not build or solve"),
        ["s"],[:dc,:ac,:td],Dict();
        metadata=Dict("nonlinear"=>true,
            "sources"=>Dict("v1"=>Dict("kind"=>"pulse"))))
    for keywords in (Set{Symbol}(),Set([:rtol,:atol,:waveforms]),
            Set([:adaptive]),Set([:reltol]))
        result = LTspiceBenchmarkRunner.capabilities(fixture;
            keyword_detector=type -> begin
                @test type===CompiledNonlinearCircuit
                keywords
            end)
        @test result["td"]=="unsupported"
        @test occursin("PULSE",result["td_reason"])
        @test result["dc"]==result["ac"]=="supported"
    end
    result = LTspiceBenchmarkRunner.capabilities(fixture;
        keyword_detector=type -> begin
            @test type===CompiledNonlinearCircuit
            Set([:adaptive,:reltol,:abstol,:waveforms])
        end)
    @test result["td"]=="supported"
    @test result["dc"]==result["ac"]=="supported"
    @test !haskey(result,"td_reason")
    actual = public_transient_keywords(CompiledNonlinearCircuit)
    expected = :adaptive in actual && :reltol in actual ? "supported" : "unsupported"
    @test LTspiceBenchmarkRunner.capabilities(fixture)["td"]==expected
    linear = BenchmarkCase("linear_capability","R1 s 0 1\n",
        () -> error("capability detection must not build or solve"),
        ["s"],[:td],Dict())
    @test LTspiceBenchmarkRunner.capabilities(linear;
        keyword_detector=_ -> error("linear case must not inspect nonlinear features"))["td"]=="supported"
    @testset "Catalog LTE strategy follows the public accuracy contract" begin
        sinusoid = BenchmarkCase("sinusoidal_capability","V1 s 0 DC 0.1 AC 0.1\nR1 s 0 1\n",
            () -> error("catalog must not build or solve"),
            ["s"],[:dc,:ac,:td],Dict();
            metadata=Dict("nonlinear"=>true,
                "sources"=>Dict("v1"=>Dict("kind"=>"sinusoid"))))
        cases = Dict(case.name=>case for case in (fixture,sinusoid,linear))
        output = joinpath(@__DIR__,".capability-catalog-$(getpid())")
        try
            baseline = write_catalog(joinpath(output,"baseline");cases,
                keyword_detector=_ -> Set([:rtol,:atol,:waveforms]))
            @test all(!case["controls"]["adaptive_supported"] for case in baseline)
            @test all(!haskey(case["candidate_strategy"],"td") for case in baseline)
            @test only(filter(case->case["name"]==fixture.name,baseline))["capabilities"]["td"]=="unsupported"
            first_catalog = write_catalog(joinpath(output,"first_catalog");cases,
                keyword_detector=type -> type===CompiledNonlinearCircuit ?
                    Set([:adaptive,:reltol,:abstol,:waveforms]) : Set{Symbol}())
            stored = TOML.parsefile(joinpath(output,"first_catalog","catalog.toml"))["cases"]
            for case in stored
                if case["nonlinear"]
                    @test case["controls"]["adaptive_supported"]
                    @test case["candidate_strategy"]["td"]=="lte"
                    @test case["capabilities"]["td"]=="supported"
                else
                    @test !case["controls"]["adaptive_supported"]
                    @test !haskey(case["candidate_strategy"],"td")
                end
            end
            @test all(case["controls"]["adaptive_supported"]==case["nonlinear"] for case in first_catalog)
            @test !haskey(case_metadata(fixture)["controls"],"adaptive_supported")
            @test !haskey(case_metadata(fixture)["candidate_strategy"],"td")
            @test LTspiceBenchmarkRunner.adaptive_transient_contract(Set([:adaptive,:reltol,:atol]))
            @test !LTspiceBenchmarkRunner.adaptive_transient_contract(Set([:adaptive,:reltol]))
        finally
            isdir(output) && rm(output;recursive=true,force=true)
        end
    end
end
