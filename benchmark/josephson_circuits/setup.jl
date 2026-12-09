using Pkg

isempty(ARGS) || error("Usage: julia benchmark/josephson_circuits/setup.jl")
# Direct JosephsonCircuits 0.5.4 (registered release) and CircuitDynamics with its
# JosephsonCircuits HB backend (pinned upstream revision), each in its own environment.
for env in ("josephson_env", "josephson_backend_env")
    Pkg.activate(joinpath(@__DIR__, env))
    Pkg.instantiate()
end
