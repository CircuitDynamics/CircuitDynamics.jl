export solve_harmonics

function _circuit_spectra(circuit, harmonics, overrides)
    overrides isa AbstractDict || throw(ArgumentError("source_spectra must map source names to Fourier vectors"))
    sources = Dict{String,Vector{ComplexF64}}()
    for element in circuit.netlist.elements
        element.kind in (:V, :I) || continue
        values = zeros(ComplexF64, harmonics + 1)
        values[1] = element.dc
        harmonics > 0 && (values[2] = element.ac / 2)
        sources[element.name] = values
    end
    seen = Set{String}()
    for (name, spectrum) in overrides
        key = lowercase(string(name))
        key in seen && throw(ArgumentError("duplicate spectrum override '$key'"))
        push!(seen, key)
        haskey(sources, key) || throw(ArgumentError("unknown independent source '$name'"))
        spectrum isa AbstractVector{<:Number} || throw(ArgumentError("source spectrum must be a numeric vector"))
        length(spectrum) == harmonics + 1 || throw(DimensionMismatch("source spectrum must have harmonics+1 entries"))
        values = ComplexF64.(spectrum)
        _hb_validate_spectrum(values, "source $name")
        sources[key] = values
    end
    return sources
end

function _circuit_harmonics(f0, harmonics)
    f = _check_real(f0, "f0"; minimum=0, strict=true, bool=true)
    h = _hb_integer(harmonics, "harmonics")
    isfinite(2pi * f * max(h, 1)) || throw(ArgumentError("highest angular frequency must be finite"))
    return f, h
end

"""Linear harmonic solution in HB's half-peak Fourier convention, including physical DC."""
function solve_harmonics(circuit::LinearCircuit, f0::Real, harmonics::Integer;
                         source_spectra=Dict())
    f, h = _circuit_harmonics(f0, harmonics)
    sources = _circuit_spectra(circuit, h, source_spectra)
    return _solve_circuit(circuit, Frequency(collect(0:h) .* f), sources)
end
solve_harmonics(netlist::Netlist, f0::Real, harmonics::Integer; kwargs...) =
    solve_harmonics(compile_netlist(netlist), f0, harmonics; kwargs...)
