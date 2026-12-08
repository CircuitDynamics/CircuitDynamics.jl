using Pkg

isempty(ARGS) || error("Usage: julia benchmark/josephson_circuits/setup.jl")
Pkg.activate(joinpath(@__DIR__, "josephson_env"))
Pkg.instantiate()
