# What `using CircuitDynamics` spends its time on, each in a fresh process:
#   julia --startup-file=no --project=. app/latency_using.jl
# 1. `using CircuitDynamics` alone; 2. the dependencies first, then CircuitDynamics;
# 3. allocations and compile share of the load (`@timed`); 4. methods compiled
# during the load (`--trace-compile`); 5. package image size; 6. per-package
# load times (`@time_imports`).
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())
const PROJECT = normpath(joinpath(@__DIR__, ".."))
const DEPS = "FFTW, KLU, Krylov, ForwardDiff, StaticArrays, SparseArrays, PrecompileTools, TOML, Printf, LinearAlgebra"

run_julia(code; flags=String[]) = readchomp(setenv(`$(JULIA) --startup-file=no $(flags) --project=$(PROJECT) -e $(code)`,
    merge(ENV, Dict("OPENBLAS_NUM_THREADS" => "1"))))

function main(reps=3)
    alone = [parse(Float64, run_julia("print(@elapsed using CircuitDynamics)")) for _ in 1:reps]
    split_times = [parse.(Float64, split(run_julia("a = @elapsed using $(DEPS); b = @elapsed using CircuitDynamics; print(a, \" \", b)")))
                   for _ in 1:reps]
    stats = run_julia("s = @timed using CircuitDynamics; print(s.time, \" \", s.bytes, \" \", s.compile_time)")
    t, bytes, compile = parse.(Float64, split(stats))
    dir = joinpath(PROJECT, "benchmark", "results", "parity", "latency")
    mkpath(dir)
    trace = joinpath(dir, "trace_using.jl")
    run_julia("using CircuitDynamics"; flags=["--trace-compile=$(trace)"])
    compiled = count(!isempty, readlines(trace))
    image = run_julia("using CircuitDynamics; o = Base.pkgorigins[Base.PkgId(CircuitDynamics)]; " *
        "print(filesize(replace(o.cachepath, r\"\\.ji\$\" => \".\" * Base.BinaryPlatforms.platform_dlext())) / 1e6)")
    r(x) = round(x; digits=3)
    println("using CircuitDynamics alone (", reps, " fresh processes): ", join(r.(alone), ", "), " s")
    println("dependencies first: ", join(r.(first.(split_times)), ", "), " s; then CircuitDynamics: ",
        join(r.(last.(split_times)), ", "), " s")
    println("@timed using CircuitDynamics: ", r(t), " s, ", round(bytes / 2^20; digits=1), " MiB allocated, compile ",
        round(100 * compile / t; digits=1), " % of the time")
    println("methods compiled while loading (--trace-compile): ", compiled)
    println("package image: ", round(parse(Float64, image); digits=1), " MB")
    println("@time_imports using CircuitDynamics:")
    println(run_julia("using InteractiveUtils; @time_imports using CircuitDynamics"))
end

main()
