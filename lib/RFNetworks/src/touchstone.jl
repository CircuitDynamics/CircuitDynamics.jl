export read_touchstone, write_touchstone

function _touchstone_ports(path)
    m = match(r"(?i)\.s([1-9][0-9]*)p$", string(path))
    m === nothing && throw(ArgumentError("Touchstone path must end in .sNp"))
    return parse(Int, m.captures[1])
end

function _touchstone_number(token, line)
    value = tryparse(Float64, replace(token, 'D' => 'e', 'd' => 'e'))
    value === nothing && throw(ArgumentError("invalid Touchstone number at line $line: $token"))
    isfinite(value) || throw(ArgumentError("nonfinite Touchstone number at line $line"))
    return value
end

"""Read full-matrix Touchstone 1.x S data (RI/MA/DB). Unsupported sections are errors."""
function read_touchstone(io::IO; nports::Integer, name="")
    nports > 0 || throw(ArgumentError("port count must be positive"))
    unit, format, reference = :GHz, :MA, 50.0
    data = Float64[]
    header_seen = false
    for (line_number, raw) in enumerate(eachline(io))
        occursin(r"(?i)!\s*port\s+impedance", raw) &&
            throw(ArgumentError("per-frequency port impedance annotations are not supported"))
        line = strip(first(split(raw, '!'; limit=2)))
        isempty(line) && continue
        startswith(line, "[") && throw(ArgumentError("Touchstone 2.x sections are not supported"))
        if startswith(line, "#")
            isempty(data) && !header_seen || throw(ArgumentError("option line must occur once before data"))
            tokens = split(uppercase(strip(line[2:end])))
            length(tokens) == 5 || throw(ArgumentError("expected '# UNIT S RI|MA|DB R Z0'"))
            tokens[2] == "S" || throw(ArgumentError("only S-parameter Touchstone data are supported"))
            tokens[3] in ("RI", "MA", "DB") || throw(ArgumentError("unsupported Touchstone data format"))
            tokens[4] == "R" || throw(ArgumentError("expected reference impedance after R"))
            unit, format = Symbol(tokens[1]), Symbol(tokens[3])
            _frequency_scale(unit)
            reference = _touchstone_number(tokens[5], line_number)
            reference > 0 || throw(ArgumentError("reference impedance must be positive"))
            header_seen = true
        else
            tokens = split(line)
            remaining = 1 + 2nports^2 - mod(length(data), 1 + 2nports^2)
            length(tokens) <= remaining ||
                throw(ArgumentError("data line crosses a frequency record or contains legacy noise"))
            for token in tokens
                push!(data, _touchstone_number(token, line_number))
            end
        end
    end
    width = 1 + 2nports^2
    !isempty(data) && length(data) % width == 0 ||
        throw(ArgumentError("incomplete S records or unsupported legacy noise data"))
    nf = length(data) ÷ width
    frequency = Frequency(data[1:width:end]; unit)
    s = Array{ComplexF64,3}(undef, nports, nports, nf)
    for k in 1:nf, entry in 1:nports^2
        offset = (k - 1) * width + 2entry
        a, b = data[offset], data[offset + 1]
        if format == :RI
            value = complex(a, b)
        else
            format == :MA && a < 0 && throw(ArgumentError("Touchstone magnitude must be nonnegative"))
            value = (format == :DB ? 10.0^(a / 20) : a) * cis(deg2rad(b))
        end
        i, j = nports == 2 ? (mod1(entry, nports), (entry - 1) ÷ nports + 1) :
                            ((entry - 1) ÷ nports + 1, mod1(entry, nports))
        s[i, j, k] = value
    end
    return Network(frequency, s; z0=reference, name)
end

function read_touchstone(path::AbstractString)
    p = _touchstone_ports(path)
    return Base.open(io -> read_touchstone(io; nports=p, name=splitext(basename(path))[1]), path, "r")
end

"""Write full-matrix Touchstone 1.x, with one constant real reference impedance."""
function write_touchstone(io::IO, n::Network; unit=:GHz, format=:RI)
    fmt = Symbol(uppercase(string(format)))
    fmt in (:RI, :MA, :DB) || throw(ArgumentError("format must be :RI, :MA or :DB"))
    scale = _frequency_scale(unit)
    reference = first(n.z0)
    isreal(reference) && all(==(reference), n.z0) ||
        throw(ArgumentError("Touchstone 1.x writer needs a constant real z0; renormalize explicitly"))
    any(x -> x in ('\n', '\r'), n.name) && throw(ArgumentError("network name must not contain newlines"))
    fmt == :DB && any(iszero, n.s) &&
        throw(ArgumentError("DB format cannot represent zero magnitude finitely; use RI or MA"))
    println(io, "! ", n.name)
    println(io, "# ", uppercase(string(unit)), " S ", fmt, " R ", real(reference))
    p = nports(n)
    for k in 1:length(n)
        @printf(io, "%.17g", n.frequency[k] / scale)
        for entry in 1:p^2
            i, j = p == 2 ? (mod1(entry, p), (entry - 1) ÷ p + 1) :
                            ((entry - 1) ÷ p + 1, mod1(entry, p))
            value = n.s[i, j, k]
            a, b = fmt == :RI ? (real(value), imag(value)) :
                   (fmt == :MA ? abs(value) : 20log10(abs(value)), rad2deg(angle(value)))
            @printf(io, " %.17g %.17g", a, b)
        end
        println(io)
    end
    return nothing
end

function write_touchstone(path::AbstractString, n::Network; kwargs...)
    _touchstone_ports(path) == nports(n) || throw(ArgumentError("file suffix does not match network port count"))
    # Validate before opening the destination so invalid inputs cannot truncate a file.
    buffer = IOBuffer()
    write_touchstone(buffer, n; kwargs...)
    Base.open(path, "w") do io
        write(io, take!(buffer))
    end
    return path
end
