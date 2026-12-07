using CircuitDynamics
using LinearAlgebra
using Printf
include("timing.jl")

BLAS.set_num_threads(1)
count = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 100_000
repeats = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 15
count > 0 && repeats > 0 || error("count and repeats must be positive")
results = joinpath(@__DIR__, "results")
mkpath(results)

function workload(count)
    a = Array{ComplexF64,3}(undef, 2, 2, count)
    for k in 1:count
        a[1, 1, k] = 0.1 + 0.01im * sin(k / 100)
        a[2, 2, k] = 0.08 - 0.02im * cos(k / 100)
        a[1, 2, k] = 0.6 + 0.03im
        a[2, 1, k] = 0.65 - 0.02im
    end
    return a, a .* (0.7 + 0.1im)
end

a, b = workload(count)
na, nb = Network(Frequency(collect(1:count)), a), Network(Frequency(collect(1:count)), b)
out = similar(a)
allocating_cascade(a, b) = cascade!(similar(a), a, b)
timings = [
    "cascade_allocating" => measure(() -> allocating_cascade(a, b), repeats),
    "network_cascade" => measure(() -> cascade(na, nb), repeats),
    "s2z_allocating" => measure(() -> s2z(a), repeats),
    "cascade_inplace" => measure(() -> cascade!(out, a, b), repeats),
]
open(joinpath(results, "julia.tsv"), "w") do io
    println(io, "frequency_count\t", count)
    println(io, "repeats\t", repeats)
    println(io, "julia\t", VERSION)
    println(io, "cpu\t", Sys.cpu_info()[1].model)
    println(io, "julia_threads\t", Threads.nthreads())
    println(io, "blas_threads\t", BLAS.get_num_threads())
    for (key, value) in timings
        println(io, key, '\t', value)
        @printf("Julia %s: %.3f ms\n", key, value * 1e3)
    end
end
