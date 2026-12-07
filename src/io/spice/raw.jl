# LTspice-compatible `.raw` waveform files: binary and ASCII writer and reader.

export RawPlot, read_raw, write_raw, raw_steps

"""
One plot of a SPICE `.raw` file. `data` is `points × variables` (`Float64`, or
`ComplexF64` for complex plots); `variables[1]` is the scale (time, frequency or
sweep variable) except for operating points. Index with `plot["V(out)"]`
(case-insensitive); `raw_steps(plot)` splits stepped (`.step`) data.
"""
struct RawPlot{T<:Number}
    title::String
    date::String
    plotname::String
    flags::Vector{String}
    command::String
    variables::Vector{String}
    types::Vector{String}
    data::Matrix{T}
end

function Base.getindex(p::RawPlot, name::AbstractString)
    key = lowercase(replace(name, r"\s+" => ""))
    k = findfirst(v -> lowercase(replace(v, r"\s+" => "")) == key, p.variables)
    k === nothing && throw(ArgumentError("no variable '$name' in raw plot; available: $(join(p.variables, ", "))"))
    return p.data[:, k]
end
Base.show(io::IO, p::RawPlot) =
    print(io, "RawPlot(\"", p.plotname, "\", ", size(p.data, 1), " points, ", length(p.variables), " variables)")

"""Index ranges of the `.step` runs in a stepped plot (one range if unstepped)."""
function raw_steps(p::RawPlot)
    n = size(p.data, 1)
    ("stepped" in p.flags && n > 1) || return [1:n]
    if p.types[1] == "param" || p.plotname == "Operating Point"
        return [k:k for k in 1:n]
    end
    x = real.(p.data[:, 1])
    starts = [1; [k for k in 2:n if x[k] == x[1]]]
    return [starts[j]:(j < length(starts) ? starts[j+1] - 1 : n) for j in eachindex(starts)]
end

# --- writer -------------------------------------------------------------------

_raw_type(name) = (n = lowercase(name); startswith(n, "v(") ? "voltage" : startswith(n, "i(") ? "device_current" :
    n == "time" ? "time" : n == "frequency" ? "frequency" : "voltage")

_raw_plotname(kind) = kind == :tran ? "Transient Analysis" : kind == :ac ? "AC Analysis" :
    kind == :dc ? "DC transfer characteristic" : "Operating Point"

function _raw_islog(x)
    length(x) >= 3 && all(>(0), x) || return false
    r = x[2] / x[1]
    return r > 1 && all(k -> isapprox(x[k+1] / x[k], r; rtol=1e-9), 1:length(x)-1)
end

"""Assemble `(variables, types, data, flags, plotname)` from analysis results (concatenated steps)."""
function _raw_table(results::AbstractVector{<:AnalysisResult})
    isempty(results) && throw(ArgumentError("no analysis results to write"))
    first_result = results[1]
    all(r -> r.kind == first_result.kind && r.names == first_result.names, results) ||
        throw(ArgumentError("stepped results must share the same analysis and vectors"))
    stepped = length(results) > 1
    variables, types = String[], String[]
    columns = Vector{Vector{ComplexF64}}()
    T = eltype(valtype(first_result.vectors))
    if first_result.kind == :op
        if stepped
            for key in sort!(collect(keys(first_result.step)))
                push!(variables, key); push!(types, "param")
                push!(columns, ComplexF64[r.step[key] for r in results])
            end
            isempty(variables) && throw(ArgumentError("stepped operating points need step parameters"))
        end
    else
        scale = first_result.kind == :tran ? "time" : first_result.kind == :ac ? "frequency" : first_result.scale_name
        push!(variables, scale)
        push!(types, first_result.kind == :tran ? "time" : first_result.kind == :ac ? "frequency" :
            startswith(scale, "i") ? "device_current" : "voltage")
        push!(columns, ComplexF64.(reduce(vcat, [r.scale for r in results])))
    end
    for name in first_result.names
        key = lowercase(replace(name, r"\s+" => ""))
        push!(variables, name)
        push!(types, _raw_type(name))
        push!(columns, ComplexF64.(reduce(vcat, [r.vectors[key] for r in results])))
    end
    flags = T <: Complex ? ["complex"] : ["real"]
    first_result.kind == :op || push!(flags, "forward")
    first_result.kind == :ac && _raw_islog(first_result.scale) && push!(flags, "log")
    stepped && push!(flags, "stepped")
    data = reduce(hcat, columns)
    data = T <: Complex ? data : real.(data)
    return variables, types, data, flags, _raw_plotname(first_result.kind)
end

function _raw_header(title, plotname, flags, variables, types, points, marker)
    io = IOBuffer()
    print(io, "Title: ", title, "\n")
    print(io, "Date: ", _raw_date(), "\n")
    print(io, "Plotname: ", plotname, "\n")
    print(io, "Flags: ", join(flags, " "), "\n")
    print(io, "No. Variables: ", length(variables), "\n")
    print(io, "No. Points: ", lpad(points, 12), "\n")
    print(io, "Offset:    0.0000000000000000e+00\n")
    print(io, "Command: CircuitDynamics.jl run_netlist\n")
    print(io, "Variables:\n")
    for (k, (v, t)) in enumerate(zip(variables, types))
        print(io, "\t", k - 1, "\t", v, "\t", t, "\n")
    end
    print(io, marker, "\n")
    return String(take!(io))
end

_raw_date() = Libc.strftime("%a %b %d %H:%M:%S %Y", time())

_raw_encode(text, encoding) = encoding == :utf16 ? reinterpret(UInt8, transcode(UInt16, text)) :
    encoding == :ascii ? Vector{UInt8}(codeunits(text)) : throw(ArgumentError("encoding must be :utf16 or :ascii"))

_raw_number(x::Real) = @sprintf("%.16e", x)
_raw_number(x::Complex) = string(_raw_number(real(x)), ",", _raw_number(imag(x)))

"""
    write_raw(path_or_io, result::AnalysisResult; format=:binary, encoding=:utf16, title=...)
    write_raw(path_or_io, run::NetlistRun, name="tran"; kwargs...)

Write an LTspice-compatible `.raw` file (UTF-16LE header, as LTspice; `encoding=:ascii`
gives an ngspice-style header). Binary real plots store every value as Float64
(`Flags: real double`); complex plots store ComplexF64. `format=:ascii` writes a
`Values:` table. With a `NetlistRun`, all `.step` runs of analysis `name` are
concatenated (`Flags: ... stepped`, as LTspice).
"""
function write_raw(io::IO, results::AbstractVector{<:AnalysisResult}; format::Symbol=:binary,
                   encoding::Symbol=:utf16, title::AbstractString="CircuitDynamics.jl")
    format in (:binary, :ascii) || throw(ArgumentError("format must be :binary or :ascii"))
    variables, types, data, flags, plotname = _raw_table(results)
    if format == :binary && eltype(data) <: Real
        insert!(flags, 2, "double")
    end
    marker = format == :binary ? "Binary:" : "Values:"
    write(io, _raw_encode(_raw_header(title, plotname, flags, variables, types, size(data, 1), marker), encoding))
    if format == :binary
        for k in axes(data, 1), j in axes(data, 2)
            x = data[k, j]
            if x isa Complex
                write(io, htol(Float64(real(x))), htol(Float64(imag(x))))
            else
                write(io, htol(Float64(x)))
            end
        end
    else
        buffer = IOBuffer()
        for k in axes(data, 1)
            print(buffer, k - 1, "\t")
            for j in axes(data, 2)
                print(buffer, j == 1 ? "\t" : "\t", _raw_number(data[k, j]), "\n")
            end
        end
        write(io, _raw_encode(String(take!(buffer)), encoding))
    end
    return io
end
write_raw(io::IO, result::AnalysisResult; kwargs...) = write_raw(io, [result]; kwargs...)
write_raw(io::IO, run::NetlistRun, name::AbstractString="tran"; kwargs...) =
    write_raw(io, run[name, :]; title=run.title, kwargs...)
function write_raw(path::AbstractString, args...; kwargs...)
    open(io -> write_raw(io, args...; kwargs...), path, "w")
    return path
end

# --- reader -------------------------------------------------------------------

function _raw_find(bytes, marker::Vector{UInt8}, start)
    n = length(marker)
    for k in start:length(bytes)-n+1
        view(bytes, k:k+n-1) == marker && return k
    end
    return nothing
end

"""
    read_raw(path_or_bytes) -> Vector{RawPlot}

Read LTspice/ngspice `.raw` files: UTF-16LE or ASCII headers, binary (`real`
with Float32 values and Float64 scale, `real double`, `complex`, `fastaccess`)
and ASCII (`Values:`) data, several plots per file. Transient time is taken as
absolute value (LTspice marks steps with the sign bit).
"""
read_raw(path::AbstractString) = read_raw(read(path))
function read_raw(bytes::AbstractVector{UInt8})
    plots = RawPlot[]
    position = 1
    while position <= length(bytes)
        all(iszero, view(bytes, position:length(bytes))) && break
        all(b -> b in (0x0a, 0x0d, 0x20, 0x00), view(bytes, position:length(bytes))) && break
        plot, position = _raw_read_plot(bytes, position)
        push!(plots, plot)
    end
    isempty(plots) && throw(ArgumentError("no plots in raw file"))
    return plots
end

function _raw_read_plot(bytes, start)
    utf16 = start + 1 <= length(bytes) && bytes[start+1] == 0x00
    encode(s) = utf16 ? reinterpret(UInt8, transcode(UInt16, s)) |> collect : Vector{UInt8}(codeunits(s))
    binary_at = _raw_find(bytes, encode("Binary:\n"), start)
    values_at = _raw_find(bytes, encode("Values:\n"), start)
    marker_at, binary = if binary_at !== nothing && (values_at === nothing || binary_at < values_at)
        binary_at, true
    elseif values_at !== nothing
        values_at, false
    else
        throw(ArgumentError("raw file lacks a Binary: or Values: section"))
    end
    header_bytes = bytes[start:marker_at-1]
    header = utf16 ? transcode(String, reinterpret(UInt16, header_bytes[1:2*(length(header_bytes)÷2)])) : String(header_bytes)
    data_start = marker_at + length(encode(binary ? "Binary:\n" : "Values:\n"))
    fields = Dict{String,String}()
    variables, types = String[], String[]
    lines = split(replace(header, "\r" => ""), '\n')
    k = 1
    while k <= length(lines)
        line = lines[k]
        if lowercase(strip(line)) == "variables:"
            k += 1
            while k <= length(lines) && !isempty(strip(lines[k]))
                parts = split(strip(lines[k]))
                length(parts) >= 3 || throw(ArgumentError("malformed raw variable line '$(lines[k])'"))
                push!(variables, parts[2]); push!(types, parts[3])
                k += 1
            end
            continue
        end
        colon = findfirst(':', line)
        colon === nothing || (fields[lowercase(strip(line[1:colon-1]))] = strip(line[colon+1:end]))
        k += 1
    end
    nvars = parse(Int, fields["no. variables"])
    npoints = parse(Int, fields["no. points"])
    length(variables) == nvars || throw(ArgumentError("raw header lists $(length(variables)) of $nvars variables"))
    flags = lowercase.(split(get(fields, "flags", "real")))
    complex = "complex" in flags
    double = "double" in flags
    T = complex ? ComplexF64 : Float64
    data = Matrix{T}(undef, npoints, nvars)
    position = data_start
    if binary
        sizes = complex ? fill(16, nvars) : double ? fill(8, nvars) : [j == 1 ? 8 : 4 for j in 1:nvars]
        readvalue(p, size) = size == 16 ? complex_at(p) : size == 8 ? ltoh(reinterpret(Float64, bytes[p:p+7])[1]) :
            Float64(ltoh(reinterpret(Float32, bytes[p:p+3])[1]))
        complex_at(p) = ComplexF64(ltoh(reinterpret(Float64, bytes[p:p+7])[1]), ltoh(reinterpret(Float64, bytes[p+8:p+15])[1]))
        total = npoints * sum(sizes)
        position + total - 1 <= length(bytes) || throw(ArgumentError("raw binary data is truncated"))
        if "fastaccess" in flags
            for j in 1:nvars, i in 1:npoints
                data[i, j] = readvalue(position, sizes[j]); position += sizes[j]
            end
        else
            for i in 1:npoints, j in 1:nvars
                data[i, j] = readvalue(position, sizes[j]); position += sizes[j]
            end
        end
    else
        # ASCII values end at the next plot header ("Title:") or end of file.
        next_plot = _raw_find(bytes, encode("Title:"), data_start)
        stop = next_plot === nothing ? length(bytes) : next_plot - 1
        chunk = bytes[data_start:stop]
        text = utf16 ? transcode(String, reinterpret(UInt16, chunk[1:2*(length(chunk)÷2)])) : String(chunk)
        tokens = split(text)
        length(tokens) >= npoints * (nvars + 1) || throw(ArgumentError("raw ASCII data is truncated"))
        t = 1
        for i in 1:npoints
            t += 1   # point index
            for j in 1:nvars
                token = tokens[t]; t += 1
                if complex
                    parts = split(token, ',')
                    data[i, j] = ComplexF64(parse(Float64, parts[1]), length(parts) > 1 ? parse(Float64, parts[2]) : 0.0)
                else
                    data[i, j] = parse(Float64, token)
                end
            end
        end
        position = next_plot === nothing ? length(bytes) + 1 : next_plot
    end
    if !isempty(types) && types[1] == "time"
        data[:, 1] .= abs.(data[:, 1])
    end
    plot = RawPlot{T}(get(fields, "title", ""), get(fields, "date", ""), get(fields, "plotname", ""),
        flags, get(fields, "command", ""), variables, types, data)
    return plot, position
end
