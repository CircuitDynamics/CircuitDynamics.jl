"""
    RFNetworks

Sampled RF network data and the operations on it: frequency grids, S/Z/Y/T
conversions and renormalization, connections and cascades, ideal media,
Touchstone 1.x files, network noise (noise-wave covariances) and vector
fitting with passivity enforcement.

The package depends only on Julia's standard libraries. CircuitDynamics
re-exports its public API and extends it with circuit-level embeddings.
"""
module RFNetworks

using LinearAlgebra
using Printf: @printf

include("validation.jl")
include("network.jl")
include("connections.jl")
include("media.jl")
include("touchstone.jl")
include("noise.jl")
include("vector_fitting.jl")

end
