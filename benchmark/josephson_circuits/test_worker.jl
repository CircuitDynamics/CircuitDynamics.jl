module WorkerScopeTests
using Test
include("protocol.jl")

module JosephsonBenchmarkModels
const prepared_ids = Int[]
const solved_ids = Int[]
const audit_failure = Ref(0)

function prepare_backend(backend, case)
    id = length(prepared_ids) + 1
    push!(prepared_ids, id)
    return (id=id,)
end
function solve_backend(backend, prepared; tolerance)
    push!(solved_ids, prepared.id)
    return (axis=[0.0], names=["v1"], values=reshape(ComplexF64[1.0], 1, 1),
        atol=[1e-6], metadata=Dict{String,Any}())
end
audit_solution(case, solution) =
    Dict{String,Any}("passed" => length(solved_ids) != audit_failure[])
end

include("worker.jl")

function reset_observations()
    empty!(JosephsonBenchmarkModels.prepared_ids)
    empty!(JosephsonBenchmarkModels.solved_ids)
    JosephsonBenchmarkModels.audit_failure[] = 0
end

@testset "Actual observation lifecycle, without simulator timing" begin
    @test_throws ArgumentError observe_analyses(:circuitdynamics, nothing, 1e-10, "cold", 2)
    @test_throws ArgumentError observe_analyses(:circuitdynamics, nothing, 1e-10, "warm", 0)
    @test_throws ArgumentError observe_analyses(:circuitdynamics, nothing, 1e-10, "unknown", 1)
    for mode in ("cold", "validate")
        reset_observations()
        solution, measurements, audits, count = observe_analyses(:circuitdynamics, nothing, 1e-10, mode, 1)
        @test count == 1
        @test JosephsonBenchmarkModels.prepared_ids == [1]
        @test JosephsonBenchmarkModels.solved_ids == [1]
        @test length(audits) == 1
        @test !haskey(measurements, "warm_samples")
        @test !haskey(measurements, "warm_seconds")
        @test mode != "validate" || isempty(measurements)
    end
    reset_observations()
    solution, measurements, audits, count = observe_analyses(:circuitdynamics, nothing, 1e-10, "warm", 4)
    @test count == 6
    @test JosephsonBenchmarkModels.prepared_ids == collect(1:6)
    @test JosephsonBenchmarkModels.solved_ids == collect(1:6)
    @test length(audits) == 6
    @test length(measurements["warm_samples"]) == 4
    @test measurements["warm_seconds"] > 0
    @test measurements["warm_min_seconds"] <= measurements["warm_seconds"] <= measurements["warm_max_seconds"]
    @test measurements["warm_gc_seconds"] >= 0
    @test all(sample["end_to_end_seconds"] ==
        sample["preparation_seconds"] + sample["solve_seconds"] for sample in measurements["warm_samples"])
    reset_observations()
    JosephsonBenchmarkModels.audit_failure[] = 3
    _, _, audits, _ = observe_analyses(:circuitdynamics, nothing, 1e-10, "warm", 4)
    @test !all(a -> a["passed"], audits)
    @test audits[3]["passed"] == false
    @test audits[end]["passed"] == true

    warnings = String[]
    output = IOBuffer()
    with_logger(WarningRecorder(warnings, ConsoleLogger(output))) do
        @warn "intentional nonconvergence test"
    end
    @test warnings == ["intentional nonconvergence test"]
    @test occursin("intentional nonconvergence test", String(take!(output)))
end
end
