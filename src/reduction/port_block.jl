# `port_block(::ReducedLinearCircuit)` itself (contract W3-1) is defined with
# `LinearStateSpaceBlock` in `modeling/blocks/state_space.jl` (Agent L); this
# file provides the power-conjugate admittance realization and the
# instance helper, and does not define `port_block` to avoid a duplicate method.
export port_block_matrices, port_block_instance

"""
    port_block_matrices(r::ReducedLinearCircuit) -> NamedTuple

Descriptor port-admittance realization of a PRIMA/SPRIM-reduced linear circuit
in the convention of contract W3-1 (`LinearStateSpaceBlock`): port voltages
`v` are inputs, port currents `i` *into the block* are outputs,

    E ẋ = A x + B v,    i = C x + D v,

with `E = Cr`, `A = -Gr`, `B = Br`, `C = Brᵀ`, `D = 0` from the reduced pencil
`Cr ż + Gr z = Br u`. Every input of `r` must be an independent voltage source
(the ports, in netlist order; `u` is the port voltage, and the power-conjugate
output `Brᵀ z` is the current that source delivers into the circuit at its
positive terminal, i.e. the current into the block). The congruence projection
uses the same basis for inputs and outputs, so `Y(s) = C(sE - A)⁻¹B` matches
moments of the full port admittance at every expansion point and is passive by
construction for R/L/C/V/I circuits (`r.metadata.passivity_status`).

Returned fields: `E, A, B, C, D`, `ports` (`(positive, negative)` node pairs
of the port sources, the circuit's own names), `sources` (port source names),
`validated` (`true` when every port current `("current", name)` was a probe of
`reduce_linear`, i.e. the admittance entries were part of the sampled-band
validation; otherwise only the moment matching above holds) and `passivity`.
"""
function port_block_matrices(r::ReducedLinearCircuit)
    isempty(r.sources) && throw(ArgumentError("reduced circuit has no input ports"))
    for e in r.sources
        e.kind == :V || throw(ArgumentError("port_block needs every reduced input to be a voltage " *
            "source at a port; $(e.name) is a $(e.kind) source (reduce with V sources at the ports)"))
    end
    np = length(r.sources)
    E = copy(r.C)
    A = -copy(r.G)
    B = copy(r.B)
    C = Matrix(transpose(r.B))
    D = zeros(np, np)
    ports = [(e.positive, e.negative) for e in r.sources]
    names = [e.name for e in r.sources]
    validated = all(name -> ("current", name, "") in r.probes, names)
    return (; E, A, B, C, D, ports, sources=names, validated,
        passivity=r.metadata.passivity_status, order=size(E, 1))
end

_w31_available() = isdefined(@__MODULE__, :LinearStateSpaceBlock) &&
    isdefined(@__MODULE__, :state_space_instance) && isdefined(@__MODULE__, :port_block)

"""
    port_block_instance(name, r::ReducedLinearCircuit; ports=port_block_matrices(r).ports)

`state_space_instance(name, port_block(r); ports)`: a model instance to add to
a `ModelAssembly`'s `instances`. `ports` binds the block's ports (in the order
of the reduced circuit's port sources) to nodes of the enclosing circuit.
Needs the W3-1 API (`LinearStateSpaceBlock`, `port_block`,
`state_space_instance`); raises `ArgumentError` in builds without it.
"""
function port_block_instance(name, r::ReducedLinearCircuit; ports=port_block_matrices(r).ports)
    _w31_available() ||
        throw(ArgumentError("port_block/state_space_instance/LinearStateSpaceBlock (contract W3-1) are not available in this build"))
    length(ports) == length(r.sources) ||
        throw(DimensionMismatch("port_block_instance needs $(length(r.sources)) port node pairs"))
    block = getfield(@__MODULE__, :port_block)(r)
    instance = getfield(@__MODULE__, :state_space_instance)
    return instance(name, block; ports=collect(ports))
end
