using Test

# Threaded sweeps, device evaluation and TD output samples must be bitwise
# identical to the serial paths; checked in a `julia -t 4` subprocess.
@testset "Threaded determinism (subprocess, 4 threads)" begin
    worker = joinpath(@__DIR__, "threaded_worker.jl")
    project = dirname(Base.active_project())
    cmd = addenv(`$(Base.julia_cmd()) -t 4 --startup-file=no --project=$project $worker`,
        "OPENBLAS_NUM_THREADS" => "1")
    @test success(pipeline(cmd; stdout, stderr))
end
