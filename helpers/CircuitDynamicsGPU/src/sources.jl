function source_laws(elements, overrides)
    overrides isa AbstractDict || throw(ArgumentError("waveforms must be a source-name mapping"))
    names = getfield.(elements, :name)
    mapping = Dict{String,Any}()
    for (name, law) in overrides
        key = lowercase(string(name))
        key in names || throw(ArgumentError("unknown source '$name'"))
        haskey(mapping, key) && throw(ArgumentError("duplicate source '$name'"))
        mapping[key] = law
    end
    return [(; name=e.name, law=get(mapping, e.name, e.waveform === nothing ? e.dc : e.waveform))
        for e in elements]
end

function source_samples(laws, time)
    return [real_number(s.law isa Real ? s.law : s.law(time), "source $(s.name) at $time") for s in laws]
end

function simulation_events(times, laws, breakpoints)
    points = [real_number(t, "breakpoint"; nonnegative=true) for t in breakpoints]
    all(t -> first(times) <= t <= last(times), points) ||
        throw(ArgumentError("breakpoints must lie inside the sample interval"))
    for source in laws
        append!(points, CircuitDynamics.source_breakpoints(source.law, first(times), last(times)))
    end
    for j in eachindex(points)
        k = searchsortedfirst(times, points[j])
        for i in (k-1, k)
            if 1 <= i <= length(times) && abs(points[j]-times[i]) <= 8eps(max(abs(points[j]), abs(times[i])))
                points[j] = times[i]
                break
            end
        end
    end
    return sort!(unique(vcat(times, points)))
end
