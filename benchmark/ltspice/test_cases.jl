using Test
using CircuitDynamics
using TOML
using LinearAlgebra

if !isdefined(@__MODULE__, :LTspiceBenchmarkRunner)
    include(joinpath(@__DIR__,"run.jl"))
end

using .LTspiceBenchmarkCases
using .LTspiceBenchmarkRunner
include(joinpath(@__DIR__,"test_capabilities.jl"))

struct AdaptiveProtocolTestCircuit end
function CircuitDynamics.solve_transient(::AdaptiveProtocolTestCircuit,times;
        waveforms,initial,maxstep,adaptive,reltol,abstol,vntol)
    adaptive && reltol>0 && abstol==vntol && maxstep>0 ||
        throw(ArgumentError("adaptive controls were not forwarded"))
    error("deliberate solver failure must propagate")
end

@testset "LTspice generic registry and waveform protocol" begin
    cases = benchmark_cases()
    @test length(cases)==20
    @test all(haskey(cases,name) for name in
        ("native_rc","native_rlc","lossy_capacitor","nonlinear_capacitor","diode_diffusion"))
    for case in values(cases)
        metadata = case_metadata(case)
        @test length(metadata["time_s"])<=200
        @test first(metadata["time_s"])==0
        @test all(>(0),diff(metadata["time_s"]))
        @test length(metadata["frequency_hz"])==41
        @test case.analyses==[:dc,:ac,:td]
        @test !metadata["cir_has_title"]
        @test !occursin(r"(?im)^\s*\.(end|op|ac|tran)\b",case.cir)
        @test metadata["uic"]
        @test haskey(metadata["controls"],"reference_maxstep")
        @test metadata["controls"]["reference_maxstep"]<metadata["controls"]["maxstep"]
        @test metadata["controls"]["maxstep"]<minimum(diff(metadata["time_s"]))
        @test metadata["tolerances"]["error_atol"]>0
        @test metadata["tolerances"]["error_reltol"]>0
        @test metadata["initial_conditions"] isa AbstractDict
        @test metadata["default"] isa Bool
        @test metadata["large"] isa Bool
    end
    for family in ("rc_ladder","rlc_line","diode_ladder","pulse_diode_bridge","rc_mesh_2d"),
            size in (100,1000,10000)
        n = case_metadata(cases["$(family)_$size"])["estimated_unknowns"]
        @test 0.9size<=n<=1.1size
    end
    @test_throws ArgumentError BenchmarkCase("", "R1 a 0 1", ()->nothing,["a"],[:dc],Dict())
    @test_throws ArgumentError BenchmarkCase("bad", ".op", ()->nothing,["a"],[:dc],Dict())
    @test_throws ArgumentError BenchmarkCase("bad", "R1 a 0 1", ()->nothing,["V(a)"],[:dc],Dict())
    @test_throws ArgumentError BenchmarkCase("bad", "R1 a 0 1", ()->nothing,["a"],[:hb],Dict())
    @test_throws ArgumentError register_case!(cases,cases["native_rc"])
    @test count(case_metadata(case)["default"] for case in values(cases))==5
    @test count(case_metadata(case)["large"] for case in values(cases))==15
    @test !haskey(cases["native_rc"].tolerances,"error_atol")
    @test case_metadata(cases["native_rc"])["tolerances"]["error_atol"]==1e-9
    @test case_metadata(cases["native_rc"])["tolerances"]["error_reltol"]==1e-6
    @test case_metadata(cases["native_rc"])["candidate_strategy"]==Dict("dc"=>"direct","ac"=>"direct")
    @test case_metadata(cases["native_rlc"])["candidate_strategy"]==Dict("dc"=>"direct","ac"=>"direct")
    @test isempty(case_metadata(cases["diode_diffusion"])["candidate_strategy"])
    @test case_metadata(cases["nonlinear_capacitor"])["initial_conditions"]==Dict("c1"=>0.0)
    calls = Ref(0)
    plugin = BenchmarkCase("plugin","V1 a 0 DC 0.5\nR1 a 0 10",
        () -> (calls[]+=1; compile_netlist(parse_netlist("V1 a 0 DC 0.5\nR1 a 0 10"))),
        ["a"],[:dc],Dict("dc"=>1e-12))
    extended = benchmark_cases(;generators=[()->plugin])
    @test haskey(extended,"plugin")
    @test calls[]==0
    @test build_case(plugin).circuit isa LinearCircuit
    @test calls[]==1
    @test sample_median([1.0,3.0,2.0])==2.0
    @test sample_median([1.0,3.0])==2.0
    @test LTspiceBenchmarkRunner.export_catalog isa Function
    @test_throws ArgumentError sample_median(Float64[])
    adaptive_case = BenchmarkCase("adaptive_protocol","R1 a 0 1",
        () -> AdaptiveProtocolTestCircuit(),["a"],[:td],Dict())
    adaptive_built = build_case(adaptive_case)
    adaptive_controls = LTspiceBenchmarkRunner.request_controls(Dict("profile"=>"reference"),
        adaptive_case,:td,adaptive_built.circuit)
    @test adaptive_controls["adaptive"]
    @test adaptive_controls["integration"]=="adaptive"
    @test adaptive_controls["solver_keywords"]["abstol"]==adaptive_controls["atol"]
    @test adaptive_controls["solver_keywords"]["vntol"]==adaptive_controls["atol"]
    @test_throws ErrorException run_analysis(adaptive_built,:td,[0.0,1e-3],adaptive_controls)

    @testset "Five existing circuits through public DC/AC/TD" begin
        for name in ("native_rc","native_rlc","lossy_capacitor","nonlinear_capacitor","diode_diffusion")
            case = cases[name]
            built = build_case(case)
            metadata = case_metadata(case)
            for analysis in (:dc,:ac,:td)
                request = Dict("profile"=>"reference","maxstep"=>metadata["controls"]["reference_maxstep"]*2)
                controls = LTspiceBenchmarkRunner.request_controls(request,case,analysis,built.circuit)
                grid = analysis==:dc ? [0.0] : metadata[analysis==:ac ? "frequency_hz" : "time_s"]
                result = run_analysis(built,analysis,grid,controls)
                values = LTspiceBenchmarkRunner.probe_values(result,case.probes,analysis,grid)
                @test size(values)==(1,length(grid))
                @test all(isfinite,values)
                expected = case.reference(analysis,grid)
                expected===nothing || @test maximum(abs,values-expected)<(analysis==:td ? 2e-5 : 1e-8)
                @test controls["integration"] in ("not_applicable","fixed_step","adaptive")
                if analysis==:td && !controls["adaptive"]
                    @test occursin("maxstep",controls["tolerance_semantics"])
                end
            end
        end
    end

    @testset "Approximately 100 unknown linear families" begin
        for family in ("rc_ladder","rlc_line","rc_mesh_2d")
            case = cases["$(family)_100"]
            built = build_case(case)
            metadata = case_metadata(case)
            @test 90<=length(solve_dc(built.circuit).state)<=110
            for analysis in (:ac,:td)
                grid = metadata[analysis==:ac ? "frequency_hz" : "time_s"]
                controls = LTspiceBenchmarkRunner.request_controls(Dict("profile"=>"candidate"),
                    case,analysis,built.circuit)
                result = run_analysis(built,analysis,grid,controls)
                samples = LTspiceBenchmarkRunner.probe_values(result,case.probes,analysis,grid)
                @test size(samples)==(length(case.probes),length(grid))
                @test all(isfinite,samples)
            end
        end
        @testset "Approximately 100 unknown diode families DC and AC" begin
            for name in ("diode_ladder_100","pulse_diode_bridge_100")
                case = cases[name]
                built = build_case(case)
                for analysis in (:dc,:ac)
                    grid = analysis==:dc ? [0.0] : case_metadata(case)["frequency_hz"]
                    controls = LTspiceBenchmarkRunner.request_controls(Dict("profile"=>"candidate"),
                        case,analysis,built.circuit)
                    result = run_analysis(built,analysis,grid,controls)
                    @test 90<=size(result.state,1)<=110
                    @test all(isfinite,LTspiceBenchmarkRunner.probe_values(result,case.probes,analysis,grid))
                end
            end
        end
    end

    directory = joinpath(@__DIR__,".test-output-$(getpid())")
    mkpath(directory)
    try
        @testset "Serialized catalog, requests, full common trajectory" begin
            LTspiceBenchmarks.export_catalog(directory;cases)
            catalog = TOML.parsefile(joinpath(directory,"catalog.toml"))
            @test length(catalog["cases"])==20
            @test all(c->c["analyses"]==["dc","ac","td"],catalog["cases"])
            @test count(c["default"] for c in catalog["cases"])==5
            @test sum(length(c["analytic_waveforms"]) for c in catalog["cases"])==13
            for case in catalog["cases"], (analysis,filename) in case["analytic_waveforms"]
                @test basename(filename)==filename
                rows = readlines(joinpath(directory,filename))
                grid_points = analysis=="dc" ? 1 : length(case[analysis=="ac" ? "frequency_hz" : "time_s"])
                @test length(rows)==grid_points+1
                @test first(rows)==(analysis=="ac" ? "frequency_hz,a_real,a_imag" :
                    analysis=="dc" ? "grid,a" : "time_s,a")
            end
            for analysis in ("dc","ac","td")
                output = joinpath(directory,analysis)
                request = Dict("case"=>"native_rc","analysis"=>analysis,
                    "output"=>output,"repetitions"=>2,"profile"=>"candidate","maxstep"=>1e-6)
                metadata = solve_request(request;cases)
                stored = TOML.parsefile(joinpath(output,"result.toml"))
                @test stored["status"]=="ok"
                @test length(stored["samples_seconds"])==2
                @test stored["warm_seconds"]==sample_median(stored["samples_seconds"])
                @test stored["first_seconds"]>=0
                @test stored["controls"]["maxstep"]==1e-6
                @test stored["effectivecontrols"]==stored["controls"]==stored["effective_controls"]
                @test stored["reference"]["kind"]=="analytic"
                @test stored["reference"]["independent"]
                lines = readlines(joinpath(output,stored["waveform"]))
                @test length(lines)==metadata["grid_points"]+1
                @test first(lines)==(analysis=="ac" ? "frequency_hz,a_real,a_imag" :
                    analysis=="dc" ? "grid,a" : "time_s,a")
                @test analysis!="dc" || startswith(lines[2],"0.0,")
                @test readlines(joinpath(output,"reference.csv"))[1]==lines[1]
                cold_output = joinpath(directory,"cold_"*analysis)
                cold = solve_request(merge(request,Dict(
                    "output"=>cold_output,"repetitions"=>1,"measurement_mode"=>"cold"));cases)
                @test cold["measurement_mode"]=="cold"
                @test cold["observations"]==1
                @test !haskey(cold,"warm_seconds") && !haskey(cold,"samples_seconds")
                @test !isfile(joinpath(cold_output,"reference.csv"))
                @test cold["first_seconds"]>=0
                @test readlines(joinpath(cold_output,"waveform.csv"))==lines
                @test_throws ArgumentError solve_request(merge(request,Dict(
                    "output"=>cold_output,"repetitions"=>2,"measurement_mode"=>"cold"));cases)
            end
            output = joinpath(directory,"nonlinear")
            metadata = solve_request(Dict("case"=>"nonlinear_capacitor","analysis"=>"td",
                "output"=>output,"repetitions"=>1,"maxstep"=>1e-5);cases)
            @test metadata["status"]=="ok"
            @test metadata["reference"]["kind"]=="catalog_independent_pair"
            @test !metadata["reference"]["convergence_checked"]
            @test !haskey(metadata,"reference_waveform")
            @test occursin("Newton",metadata["controls"]["tolerance_semantics"])
            @test metadata["controls"]["solver_keywords"]["rtol"]==metadata["controls"]["reltol"]
            output = joinpath(directory,"plugin")
            metadata = solve_request(Dict("case"=>"plugin","analysis"=>"dc",
                "output"=>output,"repetitions"=>1);cases=extended)
            @test metadata["status"]=="ok"

            sentinel = BenchmarkCase("guard","R1 a 0 1",()->error("must not build"),
                ["a"],[:dc],Dict();metadata=Dict("estimated_unknowns"=>10000))
            guards = Dict("guard"=>sentinel)
            metadata = solve_request(Dict("case"=>"guard","analysis"=>"dc",
                "output"=>joinpath(directory,"guard"),"repetitions"=>1);cases=guards)
            @test metadata["status"]=="cost_guard"
            @test !haskey(metadata,"waveform")
            @test_throws ErrorException solve_request(Dict("case"=>"guard","analysis"=>"dc",
                "output"=>joinpath(directory,"guard"),"repetitions"=>1,"allow_large"=>true);cases=guards)
            if LTspiceBenchmarkRunner.capabilities(cases["pulse_diode_bridge_100"])["td"]=="unsupported"
                metadata = solve_request(Dict("case"=>"pulse_diode_bridge_100","analysis"=>"td",
                    "output"=>joinpath(directory,"unsupported"),"repetitions"=>1);cases)
                @test metadata["status"]=="unsupported"
                @test occursin("PULSE",metadata["reason"])
                @test !haskey(metadata,"waveform")
                @test !isfile(joinpath(directory,"unsupported","waveform.csv"))
            else
                @test LTspiceBenchmarkRunner.capabilities(cases["pulse_diode_bridge_100"])["td"]=="supported"
            end
            request = Dict("case"=>"native_rc","analysis"=>"dc",
                "output"=>joinpath(directory,"invalid"),"repetitions"=>1)
            for bad in (0,-1,true,1.5)
                @test_throws ArgumentError solve_request(merge(request,Dict("repetitions"=>bad));cases)
            end
            for bad in (0,-1,NaN,Inf,true)
                @test_throws ArgumentError solve_request(merge(request,Dict("maxstep"=>bad));cases)
            end
            @test_throws ArgumentError solve_request(merge(request,Dict("profile"=>"unknown"));cases)
            @test_throws ArgumentError solve_request(merge(request,Dict("case"=>"missing"));cases)
            @testset "Shared-process tolerance batch preserves cold/warm scopes" begin
                entries = [Dict("case"=>"native_rc","analysis"=>"td",
                    "output"=>joinpath(directory,"batch-$index"),"repetitions"=>1,
                    "maxstep"=>step,"reltol"=>1e-8,"atol"=>1e-10)
                    for (index,step) in enumerate((1e-5,2e-6))]
                push!(entries,Dict("case"=>"rc_ladder_10000","analysis"=>"dc",
                    "output"=>joinpath(directory,"batch-guard"),"repetitions"=>1))
                batch = Dict("requests"=>entries,"output"=>joinpath(directory,"batch"))
                path = joinpath(directory,"batch-request.toml")
                open(path,"w") do io
                    TOML.print(io,batch)
                end
                summary = solve_requests(TOML.parsefile(path);cases)
                @test summary["status"]=="completed"
                @test summary["shared_process"]
                @test summary["process_internal_seconds"]>=0
                @test getindex.(summary["requests"],"status")==["ok","ok","cost_guard"]
                @test isfile(joinpath(batch["output"],"batch.toml"))
                for (index,entry) in enumerate(entries)
                    stored = TOML.parsefile(joinpath(entry["output"],"result.toml"))
                    @test stored["batch_index"]==index
                    @test stored["batch_size"]==3
                    @test stored["shared_process"]
                    @test !stored["per_request_cold_available"]
                    @test occursin("entire batch",stored["cold_scope"])
                    @test !haskey(stored,"cold_seconds")
                    if stored["status"]=="ok"
                        @test occursin("shared process",stored["first_observed_scope"])
                        @test stored["warm_seconds"]==only(stored["samples_seconds"])
                        @test length(readlines(joinpath(entry["output"],"waveform.csv")))==194
                    end
                end
                single = solve_requests(merge(request,Dict("output"=>joinpath(directory,"wrapped")));cases)
                @test single["status"]=="ok"
                @test !haskey(single,"shared_process")
                @test_throws ArgumentError solve_requests(Dict("requests"=>[]);cases)
                @test_throws ArgumentError solve_requests(Dict("requests"=>[entries[1],entries[1]]);cases)
                @test_throws ArgumentError solve_requests(Dict("requests"=>[Dict("requests"=>[])]);cases)
            end
        end
    finally
        rm(directory;recursive=true,force=true)
    end
end

include(joinpath(@__DIR__,"test_scalar_reference.jl"))
