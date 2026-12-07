export reduce_ports, compile_network, CompiledPortNetwork, evaluate_network, port_response

function _reduction_ports(retained, count; names=nothing)
    retained isa AbstractVector || retained isa Tuple ||
        throw(ArgumentError("retained ports must be a vector or tuple"))
    isempty(retained) && throw(ArgumentError("at least one port must remain"))
    result = Int[]
    for port in retained
        index = if port isa Integer && !(port isa Bool)
            Int(port)
        elseif names !== nothing && (port isa AbstractString || port isa Symbol)
            found = findfirst(==(lowercase(string(port))), names)
            found === nothing && throw(ArgumentError("unknown port '$port'"))
            found
        else
            throw(ArgumentError("ports must be 1-based indices, or netlist port names"))
        end
        1 <= index <= count || throw(ArgumentError("retained port $index is out of bounds"))
        index in result && throw(ArgumentError("retained ports must be distinct"))
        push!(result, index)
    end
    return result, setdiff(1:count, result)
end

function _reduction_validate(network)
    ports, points = _parameter_shape(network.s)
    length(network.frequency) == points ||
        throw(DimensionMismatch("frequency count does not match S data"))
    Frequency(network.frequency.hz)
    size(network.z0) == (ports, points) ||
        throw(DimensionMismatch("reference impedances must be port × frequency"))
    all(isfinite, network.s) || throw(ArgumentError("S data must be finite"))
    all(z -> isfinite(z) && real(z) > 0, network.z0) ||
        throw(ArgumentError("references must be finite with positive real parts"))
    _check_sdef(network.s_def)
    return nothing
end

function _reduction_values(value, ports, frequency; label, symbols=false)
    points = length(frequency)
    scalar(x) = x isa Number || (symbols && x isa Symbol && x in (:open, :short, :matched))
    value isa Number && !isfinite(value) &&
        throw(ArgumentError("$label entries must be finite; use :open for an open impedance"))
    result = Matrix{Any}(undef, ports, points)
    if value isa Function
        for (k, f) in enumerate(frequency.hz)
            sample = value(f)
            if scalar(sample)
                result[:, k] .= sample
            elseif sample isa AbstractVector && length(sample) == ports
                result[:, k] .= sample
            else
                throw(DimensionMismatch("$label callback must return a scalar or one value per terminated port"))
            end
        end
    elseif scalar(value)
        fill!(result, value)
    elseif value isa AbstractVector
        length(value) == ports ||
            throw(DimensionMismatch("$label vector must have one entry per terminated port"))
        for k in 1:points
            result[:, k] .= value
        end
    elseif value isa AbstractMatrix
        size(value) == (ports, points) ||
            throw(DimensionMismatch("$label matrix must be terminated port × frequency"))
        result .= value
    else
        throw(ArgumentError("$label must be a scalar, per-port vector, port × frequency matrix or function of Hz"))
    end
    for x in result
        scalar(x) || throw(ArgumentError("invalid $label entry"))
        x isa Number && !isfinite(x) && throw(ArgumentError("$label entries must be finite; use :open for an open impedance"))
    end
    return result
end

function _reduction_gamma(reflection, impedance, references, frequency, definition)
    impedance !== nothing && reflection !== nothing &&
        throw(ArgumentError("specify reflection or impedance, not both"))
    p = size(references, 1)
    value = impedance === nothing ? (reflection === nothing ? 0 : reflection) : impedance
    samples = _reduction_values(value, p, frequency;
                               label=impedance === nothing ? "reflection" : "impedance",
                               symbols=impedance !== nothing)
    gamma = Matrix{ComplexF64}(undef, size(samples))
    for k in axes(samples, 2), j in axes(samples, 1)
        x = samples[j, k]
        if impedance === nothing
            gamma[j, k] = x
        else
            va, vb, ia, ib = _vi_coeffs(references[j, k], definition)
            if x === :open
                gamma[j, k] = -ib / ia
            elseif x === :short
                gamma[j, k] = -vb / va
            elseif x === :matched
                gamma[j, k] = 0
            else
                denominator = va + x * ia
                iszero(denominator) &&
                    throw(ArgumentError("load impedance has a singular wave boundary at port $j, $(frequency[k]) Hz"))
                gamma[j, k] = -(vb + x * ib) / denominator
            end
        end
    end
    all(isfinite, gamma) || throw(ArgumentError("termination conversion produced nonfinite reflection"))
    return gamma
end

function _reduction_response(s, external, internal, gamma, frequency; transfers=false)
    see = Matrix(s[external, external])
    isempty(internal) && return see, zeros(ComplexF64, length(external), 0)
    if all(iszero, gamma)
        return see, zeros(ComplexF64, length(external), length(internal))
    end
    sei, sie, sii = s[external, internal], s[internal, external], s[internal, internal]
    feedback = Matrix{ComplexF64}(I, length(internal), length(internal)) -
               sii * Diagonal(gamma)
    all(isfinite, feedback) || throw(ArgumentError("termination feedback overflowed at $frequency Hz"))
    factor = try
        lu(feedback)
    catch error
        error isa SingularException || rethrow()
        throw(CircuitSolveError("termination feedback is singular at $frequency Hz"))
    end
    response = see + sei * Diagonal(gamma) * (factor \ sie)
    transfer = transfers ? Matrix((factor' \ (sei * Diagonal(gamma))')') :
                           zeros(ComplexF64, length(external), 0)
    all(isfinite, response) && all(isfinite, transfer) ||
        throw(CircuitSolveError("termination feedback produced nonfinite values at $frequency Hz"))
    return response, transfer
end

"""
    reduce_ports(network, retained; reflection=nothing, impedance=nothing,
                 load_temperature=nothing)

Exactly eliminate all ports except `retained`, in the requested 1-based order.
The default is noiseless matched wave loads (`a_internal = 0`). `reflection`
explicitly means `a_internal = gamma*b_internal`, NOT ohms. `impedance` is in
ohms, or `:open`, `:short`, `:matched`, and is converted using the network's
wave convention (including complex positive-real references).

Each load argument is a scalar, vector in ascending eliminated-port order,
eliminated-port × frequency matrix, or function of Hz returning a scalar/vector.
The result owns only reduced S data, references and a copied frequency grid.
Singular feedback throws; active loads are allowed without a passivity claim.

For `NoiseNetwork`, full correlated source covariance is preserved. Optional
independent load temperatures in kelvin require positive real power-wave
references and passive loads, with source PSD `k*T*(1-abs2(gamma))`.
"""
function reduce_ports(network::Network, retained; reflection=nothing, impedance=nothing,
                      load_temperature=nothing)
    load_temperature === nothing ||
        throw(ArgumentError("load_temperature requires a NoiseNetwork; explicitly supply its source covariance"))
    _reduction_validate(network)
    external, internal = _reduction_ports(retained, nports(network))
    gamma = _reduction_gamma(reflection, impedance, network.z0[internal, :],
                             network.frequency, network.s_def)
    response = Array{ComplexF64,3}(undef, length(external), length(external), length(network))
    for k in 1:length(network)
        response[:, :, k] .= first(_reduction_response(view(network.s, :, :, k),
            external, internal, view(gamma, :, k), network.frequency[k]))
    end
    return Network(Frequency(copy(network.frequency.hz)), response;
                   z0=network.z0[external, :], name=network.name, s_def=network.s_def)
end

function reduce_ports(noisy::NoiseNetwork, retained; reflection=nothing, impedance=nothing,
                      load_temperature=nothing)
    network = noisy.network
    _reduction_validate(network)
    _noise_power_references(network)
    covariance = _noise_covariance_array(noisy.covariance, nports(network), length(network))
    external, internal = _reduction_ports(retained, nports(network))
    gamma = _reduction_gamma(reflection, impedance, network.z0[internal, :],
                             network.frequency, network.s_def)
    temperatures = load_temperature === nothing ? nothing :
        _reduction_values(load_temperature, length(internal), network.frequency; label="load temperature")
    temperatures === nothing || all(t -> t isa Real && isfinite(t) && t >= 0, temperatures) ||
        throw(ArgumentError("load temperatures must be finite, real and nonnegative"))
    response = Array{ComplexF64,3}(undef, length(external), length(external), length(network))
    outcov = similar(response)
    for k in 1:length(network)
        s = view(network.s, :, :, k)
        reduced, w = _reduction_response(s, external, internal, view(gamma, :, k),
                                         network.frequency[k]; transfers=true)
        l = zeros(ComplexF64, length(external), nports(network))
        l[:, external] .= Matrix{ComplexF64}(I, length(external), length(external))
        l[:, internal] .= w
        c = propagate_covariance(l, view(covariance, :, :, k))
        if temperatures !== nothing && !isempty(internal)
            deficit = 1 .- abs2.(view(gamma, :, k))
            all(>=(-_NOISE_RTOL), deficit) ||
                throw(ArgumentError("thermal load noise requires passive terminations"))
            density = _NOISE_BOLTZMANN .* Float64.(temperatures[:, k]) .* max.(deficit, 0)
            h = s[external, internal] + w * s[internal, internal]
            c += propagate_covariance(h, Matrix(Diagonal(density)))
        end
        response[:, :, k] .= reduced
        outcov[:, :, k] .= _noise_psd_matrix(c)
    end
    deterministic = Network(Frequency(copy(network.frequency.hz)), response;
        z0=network.z0[external, :], name=network.name, s_def=network.s_def)
    return NoiseNetwork(deterministic, outcov)
end

"""Compile sampled data eagerly to an owned, smaller Network or NoiseNetwork."""
compile_network(network::Union{Network,NoiseNetwork}, retained; kwargs...) =
    reduce_ports(network, retained; kwargs...)

"""
An owned linear-circuit port boundary snapshot. Only retained excitation columns
are solved on evaluation; K/E and physical storage states are NOT truncated.
Arrays are implementation data and must not be mutated. Functions used as loads
must be deterministic and retain responsibility for their captured state.
"""
struct CompiledPortNetwork
    K::Matrix{Float64}
    E::Matrix{Float64}
    forcing::Matrix{Float64}
    output::Matrix{Float64}
    incidence::Matrix{Float64}
    references::Vector{Float64}
    terminated_references::Vector{Float64}
    port_names::Tuple{Vararg{String}}
    terminated_names::Tuple{Vararg{String}}
    name::String
    reflection::Any
    impedance::Any
    boundary::Union{Nothing,Matrix{ComplexF64}}
    shorts::Tuple{Vararg{Int}}
end

nports(model::CompiledPortNetwork) = length(model.references)

function _reduction_boundary(incidence, references, gamma)
    shorts = findall(==(-1), gamma)
    conductances = ComplexF64[g == -1 ? 0 : (1 - g) / (z * (1 + g))
                             for (g, z) in zip(gamma, references)]
    boundary = incidence * Diagonal(conductances) * incidence'
    all(isfinite, boundary) || throw(ArgumentError("termination admittance stamp overflowed"))
    return boundary, Tuple(shorts)
end

"""
    compile_network(circuit::Union{LinearCircuit,Netlist}, retained;
                    reflection=nothing, impedance=nothing)

Snapshot an unforced circuit and select .port names or 1-based indices. The
reusable model solves only retained-port forcing columns on any requested grid.
Loads follow `reduce_ports`; matrix loads are not accepted without a sampled grid.
Use `evaluate_network(model, frequency)` to cache reduced S data for repeated
responses. Ideal shorts are exact MNA constraints, not large conductances.
This extraction does not synthesize resistor or terminal noise.
"""
function compile_network(circuit::LinearCircuit, retained;
                         reflection=nothing, impedance=nothing)
    netlist = Netlist(circuit.netlist.elements; ports=circuit.netlist.ports,
                      title=circuit.netlist.title)
    ports = netlist.ports
    isempty(ports) && throw(ArgumentError("network compilation requires .port declarations"))
    any(_netlist_has_excitation, netlist.elements) &&
        throw(ArgumentError("network compilation requires explicitly zero independent source values"))
    reflection !== nothing && impedance !== nothing &&
        throw(ArgumentError("specify reflection or impedance, not both"))
    (reflection isa AbstractMatrix || impedance isa AbstractMatrix) &&
        throw(ArgumentError("compiled circuit loads must be scalars, per-port vectors or functions of Hz"))
    external, internal = _reduction_ports(retained, length(ports); names=[p.name for p in ports])
    dimension = size(circuit.K, 1)
    size(circuit.K) == size(circuit.E) == (dimension, dimension) ||
        throw(DimensionMismatch("circuit K/E matrices must be square and consistent"))
    dimension == length(circuit.nodes) + length(circuit.branches) ||
        throw(DimensionMismatch("circuit unknown labels must match K/E dimensions"))
    _all_finite(circuit.K) && _all_finite(circuit.E) ||
        throw(ArgumentError("circuit stamps must be finite"))
    incidence = hcat((_incidence(circuit.nodes, p.positive, p.negative, dimension) for p in ports)...)
    references = [ports[j].z0 for j in external]
    scale = Diagonal(inv.(sqrt.(references)))
    forcing = 2 .* incidence[:, external] * scale
    output = scale * incidence[:, external]'
    terminated_references = [ports[j].z0 for j in internal]
    boundary, shorts = if reflection isa Function || impedance isa Function
        nothing, ()
    else
        gamma = _reduction_gamma(reflection, impedance, reshape(terminated_references, :, 1),
                                 Frequency([0]), :power)
        _reduction_boundary(incidence[:, internal], terminated_references, vec(gamma))
    end
    # The compiled port network is a dense per-frequency model (O(n^2) memory).
    k = Matrix(circuit.K) + incidence[:, external] * Diagonal(inv.(references)) * incidence[:, external]'
    return CompiledPortNetwork(k, Matrix(circuit.E), forcing, output, incidence[:, internal],
        references, terminated_references, Tuple(p.name for p in ports[external]),
        Tuple(p.name for p in ports[internal]), circuit.netlist.title,
        reflection isa AbstractArray ? copy(reflection) : reflection,
        impedance isa AbstractArray ? copy(impedance) : impedance, boundary, shorts)
end

compile_network(netlist::Netlist, retained; kwargs...) =
    compile_network(compile_netlist(netlist), retained; kwargs...)

"""Evaluate an owned circuit snapshot on a new grid, returning a cacheable reduced Network."""
function evaluate_network(model::CompiledPortNetwork, frequency::Frequency)
    Frequency(frequency.hz)
    gamma = if model.boundary === nothing
        references = repeat(reshape(model.terminated_references, :, 1), 1, length(frequency))
        _reduction_gamma(model.reflection, model.impedance, references, frequency, :power)
    else
        nothing
    end
    s = Array{ComplexF64,3}(undef, nports(model), nports(model), length(frequency))
    for (k, f) in enumerate(frequency.hz)
        matrix = model.K .+ (2pi * im * f) .* model.E
        boundary, shorts = gamma === nothing ? (model.boundary, model.shorts) :
            _reduction_boundary(model.incidence, model.terminated_references, view(gamma, :, k))
        matrix .+= boundary
        forcing = model.forcing
        if !isempty(shorts)
            constraints = model.incidence[:, collect(shorts)]
            matrix = [matrix constraints; constraints' zeros(length(shorts), length(shorts))]
            forcing = [forcing; zeros(length(shorts), nports(model))]
        end
        states = _circuit_solve(matrix, forcing, f, "compiled terminated circuit")
        s[:, :, k] .= model.output * states[1:size(model.K, 1), :] -
                       Matrix{ComplexF64}(I, nports(model), nports(model))
    end
    return Network(Frequency(copy(frequency.hz)), s; z0=model.references, name=model.name)
end

"""
    port_response(network, incident)
    port_response(model::CompiledPortNetwork, frequency, incident)

Return outgoing waves `S*a`, with shape retained port × frequency. `incident`
is a per-port vector (broadcast across frequency) or port × frequency matrix.
For noisy networks this is the deterministic mean; covariance remains available
through `noise_covariance`. Reuse an evaluated Network to avoid circuit re-solves.
"""
function port_response(network::Network, incident)
    values = if incident isa AbstractVector{<:Number}
        length(incident) == nports(network) ||
            throw(DimensionMismatch("incident vector must have one entry per retained port"))
        repeat(reshape(ComplexF64.(incident), :, 1), 1, length(network))
    elseif incident isa AbstractMatrix{<:Number}
        size(incident) == (nports(network), length(network)) ||
            throw(DimensionMismatch("incident waves must be retained port × frequency"))
        incident
    else
        throw(ArgumentError("incident waves must be a numeric vector or matrix"))
    end
    all(isfinite, values) || throw(ArgumentError("incident waves must be finite"))
    response = Matrix{ComplexF64}(undef, nports(network), length(network))
    for k in 1:length(network)
        response[:, k] .= view(network.s, :, :, k) * view(values, :, k)
    end
    all(isfinite, response) || throw(ArgumentError("port response overflowed"))
    return response
end
port_response(network::NoiseNetwork, incident) = port_response(network.network, incident)
port_response(model::CompiledPortNetwork, frequency::Frequency, incident) =
    port_response(evaluate_network(model, frequency), incident)
