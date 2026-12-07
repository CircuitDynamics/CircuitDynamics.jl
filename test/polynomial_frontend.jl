# Compatibility runner: load staged frontends only when production lacks them.
using Test
using LinearAlgebra
using CircuitDynamics

if !isdefined(CircuitDynamics, :VoltagePolynomial)
    @info "Loading the staged current/charge frontend for polynomial tests"
    Base.include(CircuitDynamics, joinpath(@__DIR__, "..", "src", "modeling",
        "frontend", "current_charge.jl"))
end
if !isdefined(CircuitDynamics, Symbol("@poly"))
    @info "Loading the staged polynomial syntax frontend"
    Base.include(CircuitDynamics, joinpath(@__DIR__, "..", "src", "modeling",
        "frontend", "polynomials.jl"))
end
include(joinpath(@__DIR__, "models", "polynomials.jl"))
