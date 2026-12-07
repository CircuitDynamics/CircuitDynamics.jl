export read_netlist, parse_netlist

const _SPICE_SCALES = Dict("t" => 1e12, "g" => 1e9, "meg" => 1e6, "k" => 1e3,
                           "m" => 1e-3, "u" => 1e-6, "n" => 1e-9, "p" => 1e-12, "f" => 1e-15)

function _netlist_number(token)
    m = match(r"(?i)^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[ed][+-]?[0-9]+)?)(meg|[tgkmunpf])?$", token)
    m === nothing && throw(ArgumentError("invalid numeric value '$token'"))
    base = tryparse(Float64, replace(m.captures[1], 'D' => 'e', 'd' => 'e'))
    base === nothing && throw(ArgumentError("invalid numeric value '$token'"))
    suffix = m.captures[2]
    value = base * (suffix === nothing ? 1.0 : _SPICE_SCALES[lowercase(suffix)])
    isfinite(value) || throw(ArgumentError("numeric value '$token' is outside Float64 range"))
    return value
end

function _netlist_source(tokens)
    dc, ac = 0.0, zero(ComplexF64)
    waveform = nothing
    seen_dc, seen_ac = false, false
    i = 4
    while i <= length(tokens)
        keyword = uppercase(tokens[i])
        if startswith(keyword, "PULSE")
            waveform === nothing || throw(ArgumentError("duplicate PULSE source"))
            remainder = join(tokens[i:end], " ")
            matched = match(r"(?i)^PULSE\s*\(([^()]*)\)(?:\s+(.*))?$", remainder)
            matched === nothing && throw(ArgumentError("PULSE syntax: PULSE(low high delay rise fall width period)"))
            arguments = split(replace(matched.captures[1], ',' => ' '))
            length(arguments) == 7 || throw(ArgumentError("PULSE requires exactly seven arguments"))
            waveform = PulseSource(_netlist_number.(arguments)...)
            tail = matched.captures[2]
            tokens = tail === nothing ? String[] : vcat(tokens[1:3], split(tail))
            i = 4
        elseif keyword == "DC"
            seen_dc && throw(ArgumentError("duplicate DC source value"))
            i < length(tokens) || throw(ArgumentError("DC requires a value"))
            dc = _netlist_number(tokens[i + 1])
            seen_dc = true
            i += 2
        elseif keyword == "AC"
            seen_ac && throw(ArgumentError("duplicate AC source value"))
            i < length(tokens) || throw(ArgumentError("AC requires a magnitude"))
            magnitude = _netlist_number(tokens[i + 1])
            magnitude >= 0 || throw(ArgumentError("AC magnitude must be nonnegative"))
            i += 2
            phase = 0.0
            if i <= length(tokens) && !(uppercase(tokens[i]) in ("DC", "AC")) &&
               !startswith(uppercase(tokens[i]), "PULSE")
                phase = _netlist_number(tokens[i])
                i += 1
            end
            ac = magnitude * cis(deg2rad(phase))
            seen_ac = true
        elseif i == 4 && !seen_dc
            dc = _netlist_number(tokens[i])
            seen_dc = true
            i += 1
        else
            throw(ArgumentError("unsupported source token '$(tokens[i])'"))
        end
    end
    !seen_dc && waveform !== nothing && (dc = waveform.low)
    return dc, ac, waveform
end

"""Parse a strict SPICE-like linear subset; unsupported syntax is an explicit error."""
function _read_flat_netlist(io::IO)
    elements, ports = NetlistElement[], NetlistPort[]
    title, ended = "", false
    for (line_number, raw) in enumerate(eachline(io))
        line = strip(first(split(raw, ';'; limit=2)))
        (isempty(line) || startswith(line, "*")) && continue
        ended && throw(ArgumentError("netlist line $line_number: data after .end"))
        tokens = split(line)
        directive = lowercase(tokens[1])
        try
            if directive == ".end"
                length(tokens) == 1 || throw(ArgumentError(".end takes no arguments"))
                ended = true
            elseif directive == ".title"
                length(tokens) >= 2 || throw(ArgumentError(".title requires text"))
                isempty(title) || throw(ArgumentError("duplicate .title"))
                title = join(tokens[2:end], " ")
            elseif directive == ".port"
                length(tokens) in (4, 5) || throw(ArgumentError(".port syntax: .port name positive negative [z0]"))
                z0 = length(tokens) == 5 ? _netlist_number(tokens[5]) : 50.0
                push!(ports, NetlistPort(tokens[2], tokens[3], tokens[4]; z0))
            elseif startswith(directive, ".")
                throw(ArgumentError("unsupported directive '$(tokens[1])'"))
            else
                kind = Symbol(uppercase(string(first(tokens[1]))))
                kind in _NETLIST_KINDS || throw(ArgumentError("unsupported element '$(tokens[1])'"))
                length(tokens) >= 4 || throw(ArgumentError("element requires two nodes and a value"))
                if kind in (:E, :G)
                    length(tokens) == 6 || throw(ArgumentError("$kind syntax: $(kind)name out+ out- ctrl+ ctrl- gain"))
                    push!(elements, NetlistElement(tokens[1], kind, tokens[2], tokens[3];
                        control_positive=tokens[4], control_negative=tokens[5], value=_netlist_number(tokens[6])))
                elseif kind in (:F, :H)
                    length(tokens) == 5 || throw(ArgumentError("$kind syntax: $(kind)name out+ out- Vcontrol gain"))
                    push!(elements, NetlistElement(tokens[1], kind, tokens[2], tokens[3];
                        control_source=tokens[4], value=_netlist_number(tokens[5])))
                elseif kind == :K
                    length(tokens) == 4 || throw(ArgumentError("K syntax: Kname L1 L2 coupling"))
                    push!(elements, NetlistElement(tokens[1], :K, "0", "0";
                        coupled=(tokens[2], tokens[3]), value=_netlist_number(tokens[4])))
                elseif kind in (:R, :L, :C)
                    length(tokens) == 4 || throw(ArgumentError("passive element requires exactly one value"))
                    push!(elements, NetlistElement(tokens[1], kind, tokens[2], tokens[3]; value=_netlist_number(tokens[4])))
                else
                    dc, ac, waveform = _netlist_source(tokens)
                    push!(elements, NetlistElement(tokens[1], kind, tokens[2], tokens[3]; dc, ac, waveform))
                end
            end
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError("netlist line $line_number: $(e.msg)"))
        end
    end
    return Netlist(elements; ports, title)
end

"""Read flat or hierarchical SPICE-like source. Hierarchical inputs, a component
library or parameter overrides select HierarchicalNetlist; compilation resolves
its definitions into the existing primitive descriptor."""
function read_netlist(io::IO; components=nothing, parameters=Dict())
    text = read(io, String)
    hierarchical = occursin(r"(?im)^\s*(?:\.subckt\b|\.param\b|x\S*\s)", text)
    if hierarchical || components !== nothing || !isempty(parameters)
        return HierarchicalNetlist(text; components, parameters)
    end
    return _read_flat_netlist(IOBuffer(text))
end

read_netlist(path::AbstractString; kwargs...) =
    Base.open(io -> read_netlist(io; kwargs...), path, "r")
"""
    parse_netlist(text; components=nothing, parameters=Dict())

`read_netlist` from a string: the strict linear netlist subset (R/L/C/V/I,
E/G/F/H/K, `.port`), or a `HierarchicalNetlist` when the text uses
`.subckt`/`.param`/X. For SPICE decks with devices and analyses use
`parse_spice`/`run_netlist`.
"""
parse_netlist(text::AbstractString; kwargs...) = read_netlist(IOBuffer(text); kwargs...)
