function catalog_rf_scene(id; parameters=Dict(), amplitudes=nothing, phases=nothing,
                          offsets=nothing, resistances=nothing, reservoir="test_supply")
    registry = load_model_catalog()
    specs = registry.definitions[(id, 1)].ports
    p = length(specs)
    amplitude = amplitudes === nothing ? vcat(2.0, zeros(p-1)) : amplitudes
    phase = phases === nothing ? zeros(p) : phases
    offset = offsets === nothing ? zeros(p) : offsets
    bindings = Dict(spec.name=>("p$j", "0") for (j, spec) in enumerate(specs))
    instance = instantiate_model(registry, id, "xdevice"; parameters, ports=bindings,
        reservoir=registry.definitions[(id, 1)].energy == :external ? reservoir : nothing)
    refs = instance.implementation.references
    r = resistances === nothing ? refs : resistances
    elements = NetlistElement[]
    for j in 1:p
        push!(elements, NetlistElement("v$j", :V, "d$j", "0";
            dc=offset[j], ac=amplitude[j]*cis(phase[j])))
        push!(elements, NetlistElement("r$j", :R, "d$j", "p$j"; value=r[j]))
    end
    base = Netlist(elements)
    assembly = ModelAssembly(registry, base; instances=[instance])
    return (; registry, instance, assembly, circuit=compile_models(assembly))
end

function model_td_residual(result)
    c = result.circuit
    rhs = zeros(size(result.state))
    for (name, stamp) in c.source_stamps
        rhs .+= stamp * transpose(result.sources[name])
    end
    return maximum(abs, c.E*result.derivative + c.K*result.state - rhs; init=0.0)
end

function model_fd_residual(result)
    c = result.circuit
    error = 0.0
    for (k, f) in enumerate(result.frequency.hz)
        rhs = zeros(ComplexF64, size(c.K, 1))
        for (name, stamp) in c.source_stamps
            rhs .+= stamp .* result.sources[name][k]
        end
        error = max(error, maximum(abs, (c.K + 2pi*im*f*c.E)*result.state[:, k] - rhs))
    end
    return error
end
