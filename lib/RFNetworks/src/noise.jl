export AbstractNoiseModel, ThermalNoise, CallenWeltonNoise, thermal_noise_psd,
       CovarianceNoise, WhiteNoise, ShotNoise,
       FlickerNoise, NoiseNetwork, noise_covariance, propagate_covariance,
       linearized_covariance, output_noise_psd, noise_factor, noise_figure,
       integrate_noise_psd, integrated_noise_power, shot_noise_psd,
       flicker_noise_psd

const _NOISE_BOLTZMANN = 1.380649e-23
const _NOISE_PLANCK = 6.62607015e-34
const _NOISE_ELEMENTARY_CHARGE = 1.602176634e-19
const _NOISE_RTOL = 1e-10

"""
    AbstractNoiseModel

Extend `noise_covariance(model, network)` to return a PORT × PORT × FREQ
one-sided covariance `E[b*b']` in W/Hz. Source waves are additive outgoing
power waves; different `NoiseNetwork`s are assumed statistically independent.
"""
abstract type AbstractNoiseModel end

function noise_covariance end

function _noise_nonnegative(value::Real, label)
    result = Float64(value)
    isfinite(result) && result >= 0 ||
        throw(ArgumentError("$label must be finite and nonnegative"))
    return result
end

function _noise_psd_matrix(covariance::AbstractMatrix{<:Number})
    size(covariance, 1) == size(covariance, 2) ||
        throw(DimensionMismatch("noise covariance must be square"))
    size(covariance, 1) > 0 ||
        throw(ArgumentError("noise covariance must have at least one port"))
    C = Matrix{ComplexF64}(covariance)
    all(isfinite, C) || throw(ArgumentError("noise covariance must be finite"))
    scale = maximum(abs, C)
    maximum(abs, C - C') <= _NOISE_RTOL * scale ||
        throw(ArgumentError("noise covariance must be Hermitian"))
    C = (C + C') / 2
    decomposition = eigen(Hermitian(C))
    tolerance = _NOISE_RTOL * maximum(abs, decomposition.values)
    minimum(decomposition.values) >= -tolerance ||
        throw(ArgumentError("noise covariance must be positive semidefinite"))
    if minimum(decomposition.values) < 0
        C = decomposition.vectors * Diagonal(max.(decomposition.values, 0)) *
            decomposition.vectors'
        C = (C + C') / 2
    end
    return C
end

function _noise_covariance_array(covariance::AbstractMatrix{<:Number}, ports, points)
    size(covariance) == (ports, ports) ||
        throw(DimensionMismatch("noise covariance port count does not match network"))
    C = _noise_psd_matrix(covariance)
    return repeat(reshape(C, ports, ports, 1), 1, 1, points)
end

function _noise_covariance_array(covariance::AbstractArray{<:Number,3}, ports, points)
    size(covariance) == (ports, ports, points) ||
        throw(DimensionMismatch("noise covariance must have shape PORT × PORT × FREQ"))
    result = Array{ComplexF64,3}(undef, ports, ports, points)
    for point in 1:points
        result[:, :, point] = _noise_psd_matrix(view(covariance, :, :, point))
    end
    return result
end

function _noise_power_references(network::Network)
    network.s_def == :power ||
        throw(ArgumentError("thermal noise and noise connections require power-wave S parameters"))
    all(z -> isfinite(z) && iszero(imag(z)) && real(z) > 0, network.z0) ||
        throw(ArgumentError("thermal noise and noise connections require positive real references"))
    return nothing
end

"""`ThermalNoise(temperature)` models classical passive thermal noise at temperature in kelvin."""
struct ThermalNoise <: AbstractNoiseModel
    temperature::Float64
    function ThermalNoise(temperature::Real)
        new(_noise_nonnegative(temperature, "temperature"))
    end
end

"""
    CallenWeltonNoise(temperature)

Symmetrized passive thermal noise at temperature in kelvin, with available-wave
density `(h*f/2)*coth(h*f/(2*kB*T))` in W/Hz. Includes the zero-point half photon;
this is not normally ordered emitted power or a pumped quantum-device model.
The DC limit is `kB*T`; at zero temperature the density is `h*f/2`.
"""
struct CallenWeltonNoise <: AbstractNoiseModel
    temperature::Float64
    function CallenWeltonNoise(temperature::Real)
        new(_noise_nonnegative(temperature, "temperature"))
    end
end

const _ThermalNoiseModel = Union{ThermalNoise,CallenWeltonNoise}

"""
    thermal_noise_psd(model, frequency)

Matched thermal source density in W/Hz for `ThermalNoise` (classical `kB*T`)
or `CallenWeltonNoise` (symmetrized, zero-point-inclusive). Frequency is a
finite nonnegative scalar in Hz or a `Frequency` grid, returning a scalar or
vector respectively. A passive network's covariance is this density times
`I-S*S'`; source and reference models must use the intended PSD convention.
"""
function thermal_noise_psd(model::ThermalNoise, frequency::Real)
    _noise_nonnegative(frequency, "frequency")
    return _NOISE_BOLTZMANN * model.temperature
end

function thermal_noise_psd(model::CallenWeltonNoise, frequency::Real)
    f = _noise_nonnegative(frequency, "frequency")
    thermal = _NOISE_BOLTZMANN * model.temperature
    half_quantum = (_NOISE_PLANCK / 2) * f
    iszero(f) && return thermal
    iszero(thermal) && return half_quantum
    x = half_quantum / thermal
    iszero(x) && return thermal
    # Keep the high-temperature limit accurate and avoid 0*Inf at low temperature.
    return x <= 1 ? thermal * (x / tanh(x)) : half_quantum / tanh(x)
end

thermal_noise_psd(model::_ThermalNoiseModel, frequency::Frequency) =
    [thermal_noise_psd(model, f) for f in frequency.hz]

function noise_covariance(model::_ThermalNoiseModel, network::Network)
    _noise_power_references(network)
    ports, points = nports(network), length(network)
    result = Array{ComplexF64,3}(undef, ports, ports, points)
    identity = Matrix{ComplexF64}(I, ports, ports)
    for point in 1:points
        S = view(network.s, :, :, point)
        all(isfinite, S) || throw(ArgumentError("thermal network S parameters must be finite"))
        SS = S * S'
        deficit = Hermitian(identity - SS)
        decomposition = eigen(deficit)
        # This tolerance is dimensionless, before multiplying by the tiny noise density.
        tolerance = _NOISE_RTOL * max(1.0, opnorm(SS))
        minimum(decomposition.values) >= -tolerance ||
            throw(ArgumentError("$(nameof(typeof(model))) requires a passive network at every frequency"))
        D = decomposition.vectors * Diagonal(max.(decomposition.values, 0)) *
            decomposition.vectors'
        density = thermal_noise_psd(model, network.frequency.hz[point])
        result[:, :, point] = density .* ((D + D') / 2)
    end
    return result
end

"""
    CovarianceNoise(covariance)

User-supplied Hermitian PSD b-wave covariance in W/Hz. A matrix is frequency
independent; a PORT × PORT × FREQ array must match the network frequency count.
Input data are copied and validated.
"""
struct CovarianceNoise <: AbstractNoiseModel
    covariance::Union{Matrix{ComplexF64},Array{ComplexF64,3}}
    function CovarianceNoise(covariance::AbstractMatrix{<:Number})
        new(_noise_psd_matrix(covariance))
    end
    function CovarianceNoise(covariance::AbstractArray{<:Number,3})
        new(_noise_covariance_array(covariance, size(covariance, 1), size(covariance, 3)))
    end
end

"""
    noise_covariance(model, network) / noise_covariance(noise_network)

Port noise-wave covariance `[port, port, frequency]` (W/Hz) that a noise
`model` (`ThermalNoise`, `CallenWeltonNoise`, `CovarianceNoise`, `WhiteNoise`, `ShotNoise`,
`FlickerNoise`) generates for `network`, or a copy of a `NoiseNetwork`'s
covariance.
"""
noise_covariance(model::CovarianceNoise, network::Network) =
    _noise_covariance_array(model.covariance, nports(network), length(network))

function _noise_source_values(value::Real, label)
    return _noise_nonnegative(value, label)
end

function _noise_source_values(value::AbstractVector{<:Real}, label)
    isempty(value) && throw(ArgumentError("$label cannot be empty"))
    return [_noise_nonnegative(v, label) for v in value]
end

function _noise_expand_source(value::Number, ports)
    return fill(value, ports)
end

function _noise_expand_source(value::AbstractVector, ports)
    length(value) == ports ||
        throw(DimensionMismatch("source vector must contain one value per port"))
    return value
end

"""
    WhiteNoise(density)

Independent additive b-wave sources with one-sided density in W/Hz. A scalar
applies to every port; a vector supplies one density per port.
"""
struct WhiteNoise <: AbstractNoiseModel
    density::Union{Float64,Vector{Float64}}
    function WhiteNoise(density::Union{Real,AbstractVector{<:Real}})
        new(_noise_source_values(density, "white noise density"))
    end
end

function noise_covariance(model::WhiteNoise, network::Network)
    density = _noise_expand_source(model.density, nports(network))
    return _noise_covariance_array(Matrix(Diagonal(density)), nports(network), length(network))
end

"""
    shot_noise_psd(current; charge=1.602176634e-19)

One-sided Poisson current-noise density `2*charge*abs(current)` in A²/Hz.
Current is in amperes and charge in coulombs.
"""
function shot_noise_psd(current::Real; charge::Real=_NOISE_ELEMENTARY_CHARGE)
    isfinite(current) || throw(ArgumentError("current must be finite"))
    q = _noise_nonnegative(charge, "charge")
    q > 0 || throw(ArgumentError("charge must be positive"))
    return _noise_nonnegative(2 * q * abs(Float64(current)), "shot noise density")
end

"""
    ShotNoise(current; wave_transfer)

Independent shot-current sources converted to b waves. `wave_transfer` is the
current-to-wave amplitude transfer in sqrt(ohm), so the resulting W/Hz density
is `abs2(wave_transfer) * shot_noise_psd(current)`. Each argument may be a scalar
or a per-port vector. This model does not infer a circuit impedance.
"""
struct ShotNoise <: AbstractNoiseModel
    current::Union{Float64,Vector{Float64}}
    wave_transfer::Union{ComplexF64,Vector{ComplexF64}}
    function ShotNoise(current::Union{Real,AbstractVector{<:Real}};
                       wave_transfer::Union{Number,AbstractVector{<:Number}})
        current isa AbstractVector && isempty(current) &&
            throw(ArgumentError("current vector cannot be empty"))
        wave_transfer isa AbstractVector && isempty(wave_transfer) &&
            throw(ArgumentError("wave transfer vector cannot be empty"))
        currents = current isa Real ? Float64(current) : Float64.(current)
        transfers = wave_transfer isa Number ? ComplexF64(wave_transfer) : ComplexF64.(wave_transfer)
        all(isfinite, currents isa Real ? (currents,) : currents) ||
            throw(ArgumentError("current must be finite"))
        all(isfinite, transfers isa Number ? (transfers,) : transfers) ||
            throw(ArgumentError("wave transfer must be finite"))
        new(currents, transfers)
    end
end

function noise_covariance(model::ShotNoise, network::Network)
    currents = _noise_expand_source(model.current, nports(network))
    transfers = _noise_expand_source(model.wave_transfer, nports(network))
    density = [shot_noise_psd(currents[p]) * abs2(transfers[p]) for p in 1:nports(network)]
    return noise_covariance(WhiteNoise(density), network)
end

"""
    flicker_noise_psd(frequency; coefficient, exponent=1)

One-sided density `coefficient/frequency^exponent`. Frequency must be positive
and is in Hz. For b-wave noise, coefficient has units W*Hz^(exponent-1) and
the result is W/Hz; for current noise use A²*Hz^(exponent-1) and A²/Hz.
"""
function flicker_noise_psd(frequency::Real; coefficient::Real, exponent::Real=1)
    f = _noise_nonnegative(frequency, "frequency")
    f > 0 || throw(ArgumentError("flicker noise is undefined at zero frequency"))
    c = _noise_nonnegative(coefficient, "flicker coefficient")
    alpha = _noise_nonnegative(exponent, "flicker exponent")
    return _noise_nonnegative(c / f^alpha, "flicker noise density")
end

"""Independent b-wave flicker sources; see `flicker_noise_psd` for coefficient units."""
struct FlickerNoise <: AbstractNoiseModel
    coefficient::Union{Float64,Vector{Float64}}
    exponent::Float64
    function FlickerNoise(coefficient::Union{Real,AbstractVector{<:Real}}; exponent::Real=1)
        new(_noise_source_values(coefficient, "flicker coefficient"),
            _noise_nonnegative(exponent, "flicker exponent"))
    end
end

function noise_covariance(model::FlickerNoise, network::Network)
    ports, points = nports(network), length(network)
    coefficients = _noise_expand_source(model.coefficient, ports)
    result = zeros(ComplexF64, ports, ports, points)
    for point in 1:points, port in 1:ports
        result[port, port, point] = flicker_noise_psd(network.frequency.hz[point];
            coefficient=coefficients[port], exponent=model.exponent)
    end
    return result
end

"""
    NoiseNetwork(network, model_or_covariance)

A deterministic network with a validated additive b-wave covariance in W/Hz.
Covariance data are copied; the deterministic network is retained by reference.
Do not mutate its frequency grid or S parameters after constructing this wrapper.
No thermal-model metadata is retained: source and reference PSD conventions
must be selected explicitly when evaluating output metrics.
"""
struct NoiseNetwork
    network::Network
    covariance::Array{ComplexF64,3}
    function NoiseNetwork(network::Network,
                          covariance::Union{AbstractMatrix{<:Number},AbstractArray{<:Number,3}})
        new(network, _noise_covariance_array(covariance, nports(network), length(network)))
    end
end

NoiseNetwork(network::Network, model::AbstractNoiseModel) =
    NoiseNetwork(network, noise_covariance(model, network))

noise_covariance(network::NoiseNetwork) = copy(network.covariance)
nports(network::NoiseNetwork) = nports(network.network)
Base.length(network::NoiseNetwork) = length(network.network)

"""
    propagate_covariance(H, C)

Propagate proper complex noise through `y = H*x`: `C_y = H*C*H'`.
Matrices and OUT × IN × FREQ transfer arrays are supported; either a constant
matrix transfer or a constant matrix covariance can be broadcast across frequency.
Units follow the coordinates of H and C; no RF impedance conversion is inferred.
"""
function propagate_covariance(H::AbstractMatrix{<:Number}, C::AbstractMatrix{<:Number})
    size(H, 2) == size(C, 1) ||
        throw(DimensionMismatch("transfer input count must match covariance"))
    all(isfinite, H) || throw(ArgumentError("transfer must be finite"))
    return _noise_psd_matrix(H * _noise_psd_matrix(C) * H')
end

function propagate_covariance(H::AbstractMatrix{<:Number}, C::AbstractArray{<:Number,3})
    result = Array{ComplexF64,3}(undef, size(H, 1), size(H, 1), size(C, 3))
    for point in axes(C, 3)
        result[:, :, point] = propagate_covariance(H, view(C, :, :, point))
    end
    return result
end

function propagate_covariance(H::AbstractArray{<:Number,3}, C::AbstractMatrix{<:Number})
    result = Array{ComplexF64,3}(undef, size(H, 1), size(H, 1), size(H, 3))
    for point in axes(H, 3)
        result[:, :, point] = propagate_covariance(view(H, :, :, point), C)
    end
    return result
end

function propagate_covariance(H::AbstractArray{<:Number,3}, C::AbstractArray{<:Number,3})
    size(H, 3) == size(C, 3) ||
        throw(DimensionMismatch("transfer and covariance frequency counts must match"))
    result = Array{ComplexF64,3}(undef, size(H, 1), size(H, 1), size(H, 3))
    for point in axes(H, 3)
        result[:, :, point] = propagate_covariance(view(H, :, :, point), view(C, :, :, point))
    end
    return result
end

propagate_covariance(H, network::NoiseNetwork) = propagate_covariance(H, network.covariance)

"""
    linearized_covariance(J, C)

For a nonsingular square Jacobian in `J*delta_x = eta`, return the covariance
of `delta_x`, given `C = E[eta*eta']`, using linear solves. Coordinates must be
consistent (real quadratures, or proper complex amplitudes). This is algebra
for an already supplied linearization, not a nonlinear/HB solver.
"""
function linearized_covariance(J::AbstractMatrix{<:Number}, C::AbstractMatrix{<:Number})
    size(J, 1) == size(J, 2) == size(C, 1) ||
        throw(DimensionMismatch("Jacobian must be square and match covariance"))
    all(isfinite, J) || throw(ArgumentError("Jacobian must be finite"))
    covariance = _noise_psd_matrix(C)
    return _noise_psd_matrix((J \ covariance) / J')
end

function _noise_connection_pairs(network::Network, pairs)
    _noise_power_references(network)
    used = Int[]
    for (first, second) in pairs
        1 <= first <= nports(network) && 1 <= second <= nports(network) ||
            throw(ArgumentError("connection port indices must be in bounds"))
        first != second || throw(ArgumentError("a port cannot be connected to itself"))
        (first in used || second in used) &&
            throw(ArgumentError("each port can occur in only one connection"))
        push!(used, first, second)
        for point in 1:length(network)
            isapprox(real(network.z0[first, point]), real(network.z0[second, point]);
                     rtol=1e-12, atol=0) ||
                throw(ArgumentError("noise connections require equal connected reference impedances; noise renormalization is not implemented"))
        end
    end
    length(used) < nports(network) ||
        throw(ArgumentError("a noise connection must leave at least one external port"))
    return nothing
end

"""Connect disjoint internal port pairs, preserving all covariance correlations."""
function innerconnect(network::NoiseNetwork, pairs::Vector{Tuple{Int,Int}})
    _noise_connection_pairs(network.network, pairs)
    external = setdiff(collect(1:nports(network)), [p for pair in pairs for p in pair])
    ports, points = length(external), length(network)
    S = Array{ComplexF64,3}(undef, ports, ports, points)
    C = similar(S)
    for point in 1:points
        response, transfer, indices = _connection_response(
            view(network.network.s, :, :, point), pairs)
        indices == external ||
            throw(ArgumentError("connection response returned unexpected external port ordering"))
        S[:, :, point] = response
        C[:, :, point] = propagate_covariance(transfer, view(network.covariance, :, :, point))
    end
    deterministic = Network(network.network.frequency, S;
        z0=network.network.z0[external, :], name=network.network.name, s_def=:power)
    return NoiseNetwork(deterministic, C)
end

"""Connect port k of A to port l of B. The two source covariances are independent."""
function connect(A::NoiseNetwork, k::Integer, B::NoiseNetwork, l::Integer)
    _check_frequencies(A.network, B.network)
    _noise_power_references(A.network)
    _noise_power_references(B.network)
    1 <= k <= nports(A) && 1 <= l <= nports(B) ||
        throw(ArgumentError("connection port indices must be in bounds"))
    ports, points = nports(A) + nports(B), length(A)
    S = zeros(ComplexF64, ports, ports, points)
    C = similar(S)
    fill!(C, 0)
    a, b = 1:nports(A), (nports(A) + 1):ports
    S[a, a, :] = A.network.s
    S[b, b, :] = B.network.s
    C[a, a, :] = A.covariance
    C[b, b, :] = B.covariance
    joint = Network(A.network.frequency, S; z0=vcat(A.network.z0, B.network.z0),
        name=A.network.name * " + " * B.network.name, s_def=:power)
    return innerconnect(NoiseNetwork(joint, C), [(Int(k), nports(A) + Int(l))])
end

"""Cascade two noisy two-port networks, including reflected and correlated noise."""
function cascade(A::NoiseNetwork, B::NoiseNetwork)
    nports(A) == nports(B) == 2 ||
        throw(ArgumentError("noise cascade requires two two-port networks"))
    return connect(A, 2, B, 1)
end

function _noise_port(network::NoiseNetwork, port::Integer)
    1 <= port <= nports(network) || throw(ArgumentError("noise port index must be in bounds"))
    return Int(port)
end

"""
    output_noise_psd(network, port=nports(network);
                     source_temperature=nothing, source_model=nothing, input_port=1)

One-sided output density in W/Hz at a matched port. By default only internal
noise is included. `source_temperature=T` adds one independent classical
matched input source; alternatively `source_model=ThermalNoise(T)` or
`CallenWeltonNoise(T)` specifies its convention. The two keywords are mutually
exclusive; other incident waves are noiseless. Real power-wave references are
required. Symmetrized quantum density includes zero-point noise and is not
normally ordered delivered heat or photon-counting power.
"""
function output_noise_psd(network::NoiseNetwork, port::Integer=nports(network);
                          source_temperature::Union{Nothing,Real}=nothing,
                          source_model::Union{Nothing,_ThermalNoiseModel}=nothing,
                          input_port::Integer=1)
    _noise_power_references(network.network)
    source_temperature === nothing || source_model === nothing ||
        throw(ArgumentError("specify source_temperature or source_model, not both"))
    output = _noise_port(network, port)
    result = real.(network.covariance[output, output, :])
    model = source_temperature === nothing ? source_model : ThermalNoise(source_temperature)
    if model !== nothing
        input = _noise_port(network, input_port)
        result .+= thermal_noise_psd(model, network.network.frequency) .*
                   abs2.(network.network.s[output, input, :])
    end
    return result
end

"""
    noise_factor(network; temperature=nothing, reference_model=nothing)

Matched-source/load two-port density ratio `1 + C22/(density*abs2(S21))`.
The default reference is classical 290 K; `temperature=T` selects classical
noise at positive T. Alternatively supply `reference_model=ThermalNoise(T)` or
`CallenWeltonNoise(T)`; the keywords are mutually exclusive. Reference density
must be positive at every frequency. The symmetrized quantum ratio is not a
photon-counting noise figure. Zero forward gain returns `Inf`, including a
noiseless zero-gain network, because an input SNR cannot be transmitted.
"""
function noise_factor(network::NoiseNetwork; temperature::Union{Nothing,Real}=nothing,
                      reference_model::Union{Nothing,_ThermalNoiseModel}=nothing)
    nports(network) == 2 || throw(ArgumentError("noise factor requires a two-port network"))
    _noise_power_references(network.network)
    temperature === nothing || reference_model === nothing ||
        throw(ArgumentError("specify temperature or reference_model, not both"))
    model = reference_model === nothing ?
            ThermalNoise(temperature === nothing ? 290.0 : temperature) : reference_model
    model isa ThermalNoise && iszero(model.temperature) &&
        throw(ArgumentError("reference temperature must be positive"))
    density = thermal_noise_psd(model, network.network.frequency)
    all(>(0), density) ||
        throw(ArgumentError("reference noise density must be positive at every frequency"))
    gain = abs2.(network.network.s[2, 1, :])
    return [iszero(gain[p]) ? Inf :
            1 + real(network.covariance[2, 2, p]) / (density[p] * gain[p])
            for p in 1:length(network)]
end

"""Matched two-port noise figure in dB; see `noise_factor` for assumptions."""
noise_figure(network::NoiseNetwork; temperature::Union{Nothing,Real}=nothing,
             reference_model::Union{Nothing,_ThermalNoiseModel}=nothing) =
    10 .* log10.(noise_factor(network; temperature=temperature, reference_model=reference_model))

"""
    integrate_noise_psd(frequency, density; band=nothing)

Integrate a nonnegative one-sided density with the trapezoidal rule on a
strictly increasing grid in Hz. Optional `(low, high)` endpoints are linearly
interpolated and must lie inside the measured grid. W/Hz integrates to watts.
A single-point grid or a zero-width band yields zero.
"""
function integrate_noise_psd(frequency::Frequency, density::AbstractVector{<:Real}; band=nothing)
    hz = frequency.hz
    length(hz) == length(density) ||
        throw(DimensionMismatch("PSD and frequency lengths must match"))
    isempty(hz) && throw(ArgumentError("noise integration requires a frequency sample"))
    all(isfinite, hz) && all(>=(0), hz) && all(>(0), diff(hz)) ||
        throw(ArgumentError("integration frequencies must be finite, nonnegative, and strictly increasing"))
    values = [_noise_nonnegative(v, "noise density") for v in density]
    if band === nothing
        low, high = first(hz), last(hz)
    else
        length(band) == 2 || throw(ArgumentError("band must contain low and high frequencies"))
        low, high = Float64(band[1]), Float64(band[2])
        isfinite(low) && isfinite(high) && first(hz) <= low <= high <= last(hz) ||
            throw(ArgumentError("integration band must lie inside the frequency grid"))
    end
    power = 0.0
    for point in 1:(length(hz) - 1)
        left, right = max(low, hz[point]), min(high, hz[point + 1])
        right > left || continue
        slope = (values[point + 1] - values[point]) / (hz[point + 1] - hz[point])
        yleft = values[point] + slope * (left - hz[point])
        yright = values[point] + slope * (right - hz[point])
        power += (right - left) * (yleft + yright) / 2
    end
    return power
end

"""Integrate `output_noise_psd`; the result in watts retains its classical/symmetrized convention."""
function integrated_noise_power(network::NoiseNetwork, port::Integer=nports(network);
                                band=nothing, source_temperature::Union{Nothing,Real}=nothing,
                                source_model::Union{Nothing,_ThermalNoiseModel}=nothing,
                                input_port::Integer=1)
    density = output_noise_psd(network, port; source_temperature=source_temperature,
                               source_model=source_model, input_port=input_port)
    return integrate_noise_psd(network.network.frequency, density; band=band)
end
