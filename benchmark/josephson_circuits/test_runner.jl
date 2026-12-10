using Test
include("run.jl")
const JC = JosephsonComparison

@testset "Josephson comparison CLI and process isolation" begin
    @test JC.parse_options(String[]).mode == "list"
    @test JC.parse_options(["--smoke"]).mode == "smoke"
    @test JC.parse_options(["--benchmark", "--expected-revision", "6001358"]).mode == "benchmark"
    @test_throws ArgumentError JC.parse_options(["--benchmark"])
    @test_throws ArgumentError JC.parse_options(["--list", "--smoke"])
    @test_throws ArgumentError JC.parse_options(["--threads", "0"])
    @test_throws ArgumentError JC.parse_options(["--tolerances", "NaN"])
    @test_throws ArgumentError JC.parse_options(["--timeout", "-1"])
    @test_throws ArgumentError JC.parse_options(["--cases", "../bad"])
    @test_throws ArgumentError JC.parse_options(["--output"])
    @test_throws ArgumentError JC.parse_options(["--unknown"])
    @test_throws ArgumentError JC.parse_options(["--threads", "1", "--threads", "2"])
    @test JC.parse_options(["--tolerances", "1e-8,1e-12"]).tolerances == [1e-8, 1e-12]
    @test JC.parse_options(["--cases", "a,b"]).cases == ["a", "b"]
    @test_throws ArgumentError JC.assert_source_revision("main")
    @test JC.assert_source_revision(JC.git_output("rev-parse", "HEAD")) ==
        JC.git_output("rev-parse", "HEAD")
    tree_ids = JC.solver_tree_ids(JC.git_output("rev-parse", "HEAD"))
    @test sort(collect(keys(tree_ids))) == sort(JC.SOLVER_PATHS)
    @test all(id -> occursin(r"^[0-9a-f]{40}$", id), values(tree_ids))

    @test Set(keys(JC.ENGINE_PROJECTS)) == Set(string.(JC.ENGINES))
    @test JC.ENGINE_PROJECTS["circuitdynamics"] == JC.CD_ENV
    cd_project = JC.TOML.parsefile(joinpath(JC.CD_ENV, "Project.toml"))
    @test normpath(joinpath(JC.CD_ENV, cd_project["sources"]["CircuitDynamics"]["path"])) == normpath(JC.ROOT)
    @test normpath(joinpath(JC.CD_ENV, cd_project["sources"]["SuperconductingDevices"]["path"])) ==
        normpath(JC.ROOT, "lib", "SuperconductingDevices")
    @test haskey(JC.harness_hashes(), relpath(joinpath(JC.CD_ENV, "Project.toml"), JC.ROOT))
    @test isfile(joinpath(JC.ENGINE_PROJECTS["circuitdynamics_josephson"], "Project.toml"))
    @test haskey(JC.harness_hashes(), relpath(joinpath(JC.JC_BACKEND_ENV, "Project.toml"), JC.ROOT))
    backend_project = JC.TOML.parsefile(joinpath(JC.JC_BACKEND_ENV, "Project.toml"))
    @test backend_project["sources"]["JosephsonCircuits"]["rev"] ==
        JC.JosephsonBenchmarkModels.JC_BACKEND_REVISION
    @test normpath(joinpath(JC.JC_BACKEND_ENV, backend_project["sources"]["CircuitDynamics"]["path"])) ==
        normpath(JC.ROOT)

    cases = JC.JosephsonBenchmarkModels.case_registry(; smoke=true)
    @test !isempty(cases)
    for case in cases
        request = JC.make_request(JC.Options(), case, :circuitdynamics, "cold", 1e-10)
        @test request["repetitions"] == 1
        @test JC.make_request(JC.Options(), case, :josephson, "warm", 1e-10)["repetitions"] == 5
        @test JC.make_request(JC.Options(), case, :circuitdynamics_josephson, "warm",
            1e-10)["backend"] == "circuitdynamics_josephson"
        @test JC.JosephsonBenchmarkModels.case_metadata(JC.requested_case(request))["name"] ==
            JC.JosephsonBenchmarkModels.case_metadata(case)["name"]
        if JC.JosephsonBenchmarkModels.case_metadata(case)["analysis"] != "hb"
            @test_throws ArgumentError JC.requested_case(merge(request, Dict("harmonics" => 7)))
        end
    end
    mktempdir() do directory
        output = joinpath(directory, "results")
        @test JC.prepare_output(JC.Options(output=output)) == output
        write(joinpath(output, "keep.txt"), "do not replace")
        @test_throws ArgumentError JC.prepare_output(JC.Options(output=output))
        @test read(joinpath(output, "keep.txt"), String) == "do not replace"
        if !isnothing(Sys.which("false"))
            request = JC.make_request(JC.Options(), first(cases), :circuitdynamics, "validate", 1e-10)
            result = JC.launch_worker(JC.Options(julia=Sys.which("false")), request, directory, "failed")
            @test result["status"] == "missing_worker_result"
            @test result["process_wall_seconds"] > 0
            @test isfile(joinpath(directory, result["stderr"]))
            @test_throws ArgumentError JC.launch_worker(JC.Options(), request, directory, "failed")
        end
    end

    process = run(pipeline(ignorestatus(`$(Base.julia_cmd()) --startup-file=no -e "sleep(30)"`),
        stdout=devnull, stderr=devnull); wait=false)
    try
        @test JC.wait_with_timeout(process, 0.05) == :timed_out
        @test process_exited(process)
        @test !success(process)
    finally
        if !process_exited(process)
            kill(process, Base.SIGKILL)
            wait(process)
        end
    end
end
