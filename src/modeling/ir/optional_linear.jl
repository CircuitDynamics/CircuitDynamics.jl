export SymbolicCircuit, SciMLCircuit

"""
Owned symbolic descriptor `E*dx/dt + K*x = B*u`.

`source_names` gives B's column order; state order is `circuit.nodes`, then
`circuit.branches`. `parameters` maps passive element names to scalar symbols;
`defaults` records their original positive values. Requires Symbolics.
"""
struct SymbolicCircuit{T,C<:LinearCircuit}
    circuit::C
    K::Matrix{T}
    E::Matrix{T}
    B::Matrix{T}
    source_names::Vector{String}
    parameters::Dict{String,T}
    defaults::Dict{String,Float64}
end
# Accept the sparse `LinearCircuit.K/E` (and other matrices); symbolic descriptors are dense.
SymbolicCircuit(circuit::LinearCircuit, K::AbstractMatrix, E::AbstractMatrix, B::AbstractMatrix,
                source_names, parameters::Dict{String,T}, defaults) where T =
    SymbolicCircuit{T,typeof(circuit)}(circuit, Matrix{T}(K), Matrix{T}(E), Matrix{T}(B), source_names,
        parameters, defaults)

"""
Owned constant-source index-1 model in reduced storage coordinates.

`A*z + b` is its compiled numerical ODE RHS; original MNA states are
`reconstruction*z + offset`. `basis`, `dae_E`, `dae_K`, and `dae_rhs` describe
the equivalent DAE with differential coordinates first and algebraic coordinates
last. All arrays are owned snapshots; treat them as read-only.
"""
struct SciMLCircuit{D,C<:LinearCircuit}
    circuit::C
    descriptor::D
    A::Matrix{Float64}
    b::Vector{Float64}
    reconstruction::Matrix{Float64}
    offset::Vector{Float64}
    initial::Vector{Float64}
    basis::Matrix{Float64}
    dae_E::Matrix{Float64}
    dae_K::Matrix{Float64}
    dae_rhs::Vector{Float64}
    rhs::Vector{Float64}
    sources::Dict{String,Float64}
    tspan::Tuple{Float64,Float64}
end
# Accept sparse descriptor products (e.g. `LinearCircuit.K/E`); the SciML backend is dense.
SciMLCircuit(circuit::LinearCircuit, descriptor::D, A::AbstractMatrix, b, reconstruction::AbstractMatrix,
             offset, initial, basis::AbstractMatrix, dae_E::AbstractMatrix, dae_K::AbstractMatrix,
             dae_rhs, rhs, sources, tspan) where D =
    SciMLCircuit{D,typeof(circuit)}(circuit, descriptor, Matrix{Float64}(A), b, Matrix{Float64}(reconstruction),
        offset, initial, Matrix{Float64}(basis), Matrix{Float64}(dae_E), Matrix{Float64}(dae_K),
        dae_rhs, rhs, sources, tspan)
