using Test
using TOML
using Logging
include("models.jl")
using .JosephsonBenchmarkModels

@testset "Josephson benchmark independent fixture contract" begin
    registry = case_registry()
    @test length(registry) == 21
    @test length(case_registry(;smoke=true)) == 3
    @test allunique(c.name for c in registry)
    @test_throws ArgumentError case_by_name("missing")
    @test_throws ArgumentError case_registry(;smoke=1)
    @test_throws ArgumentError load_backend!(:unknown)
    @test_throws ArgumentError prepare_backend(:circuitdynamics,first(registry))
    @test_throws ArgumentError prepare_backend(:circuitdynamics_josephson,first(registry))
    @test_throws ArgumentError with_harmonics(first(registry),7)
    @test_throws ArgumentError Solution([0],["x"],fill(NaN,1,1),[1e-9])
    @test_throws DimensionMismatch Solution([0],["x"],zeros(1,1),[1e-9,1e-9])
    @test_throws ArgumentError Solution([0],["x"],zeros(1,1),[0])
    single = case_by_name("single_jj_dc")
    bad = copy(single.parameters)
    bad["junction_resistance_ohm"] = Inf
    @test_throws ArgumentError CaseSpec("bad",:single_jj,:dc,1,0,bad,[0.0])
    bad["junction_resistance_ohm"] = 100.0
    @test_throws ArgumentError CaseSpec("bad",:single_jj,:dc,1,0,bad,[0.0])
    bad = copy(single.parameters)
    bad["phi_bar_wb"] = 2.067833848e-15/(2π)
    @test_throws ArgumentError CaseSpec("bad",:single_jj,:dc,1,0,bad,[0.0])
    bad = copy(single.parameters)
    bad["dc_current_a"] = bad["critical_current_a"]
    @test_throws ArgumentError CaseSpec("bad",:single_jj,:dc,1,0,bad,[0.0])
    @test_throws ArgumentError with_harmonics(case_by_name("single_jj_hb_h3"),true)
    @test_throws ArgumentError with_harmonics(case_by_name("single_jj_hb_h3"),0)
    reference = reference_solution(single)
    wrong = copy(reference.values)
    wrong[1,1] += 0.01
    @test !audit_solution(single,Solution(reference.axis,reference.names,wrong,reference.atol))["passed"]
    for c in registry
        metadata = case_metadata(c)
        io = IOBuffer()
        TOML.print(io,metadata)
        @test TOML.parse(String(take!(io)))["name"] == c.name
        @test case_by_name(c.name).parameters == c.parameters
        if c.analysis == :hb
            @test reference_solution(c) === nothing
            refined = with_harmonics(c,2c.harmonics+3)
            @test refined.harmonics == 2c.harmonics+3
            @test refined.parameters == c.parameters
            @test refined.frequencies_hz == c.frequencies_hz
        else
            reference = reference_solution(c)
            @test audit_solution(c,reference)["passed"]
        end
    end
end

backend = Symbol(get(ENV,"JOSEPHSON_BENCHMARK_BACKEND","circuitdynamics"))
load_backend!(backend)

function correctness_solve(backend,case;tolerance)
    warnings = IOBuffer()
    solution = with_logger(SimpleLogger(warnings,Logging.Warn)) do
        solve_backend(backend,prepare_backend(backend,case);tolerance)
    end
    text = String(take!(warnings))
    isempty(text) || error("solver warnings invalidate correctness smoke:\n$text")
    return solution
end

function real_periodic_waveform(solution; samples=1024)
    angles = 2π.*collect(0:samples-1)./samples
    waveform = zeros(Float64,length(solution.names),samples)
    for (k,h) in enumerate(solution.axis)
        @test h >= 0 && isinteger(h)
        waveform .+= h == 0 ? real.(solution.values[:,k]) :
            2real.(solution.values[:,k]*transpose(exp.(im*h.*angles)))
    end
    return waveform
end

@testset "$backend public-API correctness smoke" begin
    # Correctness only: do not collect timings or final performance measurements here.
    cases = case_registry(;smoke=true)
    get(ENV,"JOSEPHSON_BENCHMARK_EXTENDED","false") == "true" &&
        append!(cases,[case_by_name("rlc_ladder_n8"),case_by_name("lc_ladder_n128"),
                       case_by_name("jj_ladder_n4_h3"),case_by_name("jj_ladder_n16_h7"),
                       case_by_name("single_jj_hb_h3")])
    get(ENV,"JOSEPHSON_BENCHMARK_LARGEST","false") == "true" &&
        push!(cases,case_by_name("jj_ladder_n64_h15"))
    if get(ENV,"JOSEPHSON_BENCHMARK_EXTENDED","false") == "true"
        massless = case_by_name("single_jj_hb_h3")
        p = copy(massless.parameters)
        p["junction_capacitance_f"] = 0.0
        push!(cases,CaseSpec("single_jj_c0_hb_h3",:single_jj,:hb,1,3,p,massless.frequencies_hz))
    end
    if backend == :circuitdynamics_josephson
        # The package's JosephsonCircuits backend is HB-only; AC/DC are rejected explicitly.
        for c in filter(c -> c.analysis != :hb, cases)
            @test_throws ArgumentError prepare_backend(backend,c)
        end
        filter!(c -> c.analysis == :hb, cases)
        any(c -> c.cells > 1,cases) || push!(cases,case_by_name("jj_ladder_n4_h7"))
    end
    for c in cases
        @testset "$(c.name)" begin
            solution = correctness_solve(backend,c;tolerance=1e-10)
            @test solution.names == case_metadata(c)["probe_names"]
            @test solution.axis == case_metadata(c)["axis"]
            @test solution.metadata["analysis"] == String(c.analysis)
            @test all(isfinite,solution.values)
            audit = audit_solution(c,solution)
            if backend == :circuitdynamics_josephson
                @test solution.metadata["hb_backend"] == "josephson"
                @test solution.metadata["josephson_revision"] ==
                    JosephsonBenchmarkModels.JC_BACKEND_REVISION
                # Same prepared problem through the native backend, in this process.
                native = Base.invokelatest(JosephsonBenchmarkModels._solve_circuitdynamics,
                    prepare_backend(backend,c),1e-10)
                @test native.metadata["hb_backend"] == "native"
                @test native.names == solution.names && native.axis == solution.axis
                agreement = maximum(abs.(solution.values-native.values)./
                    (solution.atol .+ 1e-4.*abs.(native.values)))
                @test agreement < 0.1
                println(c.name," josephson_backend_vs_native_budget_scaled=",agreement)
            end
            if backend == :josephson && c.name == "single_jj_hb_h3"
                # The exact v0.5.4 minimal FFT aliases this biased H3 fixture.
                # Preserve and test explicit physical rejection, not a relaxed audit.
                @test !audit["passed"]
                @test audit["kcl_error_a"] > audit["kcl_limit_a"]
            else
                @test audit["passed"]
            end
            io = IOBuffer()
            TOML.print(io,Dict("solution"=>solution.metadata,"audit"=>audit))
            @test !isempty(TOML.parse(String(take!(io))))
            println(c.name," first_probe=",solution.values[1,1:min(2,end)],
                    " fft_samples=",solution.metadata["fft_samples"]," audit_passed=",audit["passed"])
            if c.analysis == :ac
                @test solution.names == ["S11","S21","S12","S22"]
                @test solution.metadata["excited_input_ports"] == [1,2]
                @test size(solution.values,1) == 4
                wrong_reverse = copy(solution.values)
                wrong_reverse[3,1] += 0.01
                @test !audit_solution(c,Solution(solution.axis,solution.names,wrong_reverse,solution.atol))["passed"]
            end
            if c.analysis == :hb
                wrong = copy(solution.values)
                wrong[c.cells+1,2] += 1e-6
                @test !audit_solution(c,Solution(solution.axis,solution.names,wrong,solution.atol))["passed"]
                refined = with_harmonics(c,2c.harmonics+3)
                finer = correctness_solve(backend,refined;tolerance=1e-12)
                @test audit_solution(refined,finer)["passed"]
                @test finer.names == solution.names
                indices = [findfirst(==(f),finer.axis) for f in solution.axis]
                @test all(!isnothing,indices)
                projected = finer.values[:,Int.(indices)]
                # H=3 may have measurable spectral truncation; this is not a performance gate.
                scaled = maximum(abs.(projected-solution.values)./
                    (solution.atol .+ 1e-5.*maximum(abs.(finer.values);dims=2)))
                if audit["passed"]
                    @test scaled < 1
                else
                    @test scaled >= 1
                end
                println(c.name," retained_coefficient_budget_scaled=",scaled,
                        " illustrative_budget_passed=",scaled < 1)
                if first(solution.axis) == 0
                    @test all(isreal,solution.values[:,1])
                    wrong_dc = copy(solution.values)
                    wrong_dc[1,1] += 1e-5im
                    @test !audit_solution(c,Solution(solution.axis,solution.names,wrong_dc,solution.atol))["passed"]
                end
                candidate_wave = real_periodic_waveform(solution)
                reference_wave = real_periodic_waveform(finer)
                waveform_scaled = maximum(abs.(candidate_wave-reference_wave)./
                    (solution.atol .+ 1e-5.*maximum(abs.(reference_wave);dims=2)))
                @test isfinite(waveform_scaled)
                println(c.name," full_waveform_budget_scaled=",waveform_scaled,
                        " illustrative_budget_passed=",waveform_scaled < 1)
                if waveform_scaled >= 1
                    # Rejection of an under-resolved candidate is legitimate. Certify the
                    # finer empirical reference without discarding its higher harmonics.
                    finest_case = with_harmonics(refined,2refined.harmonics+3)
                    finest = correctness_solve(backend,finest_case;tolerance=1e-12)
                    @test audit_solution(finest_case,finest)["passed"]
                    finest_wave = real_periodic_waveform(finest)
                    reference_scaled = maximum(abs.(reference_wave-finest_wave)./
                        (finer.atol .+ 1e-5.*maximum(abs.(finest_wave);dims=2)))
                    @test reference_scaled < 1
                    println(refined.name," reference_full_waveform_budget_scaled=",reference_scaled)
                else
                    @test waveform_scaled < 1
                end
            end
        end
    end
    @test_throws ArgumentError load_backend!(backend == :circuitdynamics ? :josephson : :circuitdynamics)
    @test_throws ArgumentError solve_backend(backend,prepare_backend(backend,first(cases));tolerance=NaN)
end
