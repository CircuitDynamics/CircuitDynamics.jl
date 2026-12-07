"""
Reduce a linear netlist to retained voltage nodes for the existing nodal HB solver.
Auxiliary elimination must be nonsingular at DC and every harmonic. Sources and
admittance are reduced together. Nonlinear HB branches use the retained-node order.
"""
function HBProblem(f0::Real, harmonics::Integer, circuit::LinearCircuit;
                   nodes, source_spectra=Dict(), devices=HBBranch[])
    f, h = _circuit_harmonics(f0, harmonics)
    nodes isa AbstractVector || throw(ArgumentError("nodes must be a vector of retained node names"))
    labels = _node_name.(nodes)
    isempty(labels) && throw(ArgumentError("HB reduction requires retained voltage nodes"))
    allunique(labels) || throw(ArgumentError("retained voltage nodes must be distinct"))
    retained = Int[]
    lookup = _node_lookup(circuit.nodes)
    for node in labels
        index = get(lookup, node, nothing)
        index === nothing && throw(ArgumentError("unknown retained voltage node '$node'"))
        push!(retained, index)
    end
    auxiliary = setdiff(axes(circuit.K, 1), retained)
    sources = _circuit_spectra(circuit, h, source_spectra)
    y = Array{ComplexF64,3}(undef, length(retained), length(retained), h + 1)
    source = Matrix{ComplexF64}(undef, length(retained), h + 1)
    for k in 0:h
        matrix, rhs = _circuit_matrix(circuit, k * f), _circuit_rhs(circuit, sources, k + 1)
        y[:, :, k + 1] .= matrix[retained, retained]
        source[:, k + 1] .= rhs[retained]
        if !isempty(auxiliary)
            factor = _circuit_factor(matrix[auxiliary, auxiliary], k * f,
                                    "HB auxiliary reduction (retain additional voltage nodes or use solve_harmonics)")
            reduced = factor \ hcat(Matrix(matrix[auxiliary, retained]), rhs[auxiliary])
            y[:, :, k + 1] .-= matrix[retained, auxiliary] * reduced[:, 1:length(retained)]
            source[:, k + 1] .-= matrix[retained, auxiliary] * reduced[:, end]
        end
    end
    return HBProblem(f, h, y, source; devices)
end

HBProblem(f0::Real, harmonics::Integer, netlist::Netlist; kwargs...) =
    HBProblem(f0, harmonics, compile_netlist(netlist); kwargs...)
