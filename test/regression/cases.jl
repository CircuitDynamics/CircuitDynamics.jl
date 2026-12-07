module GoldenCases

using CircuitDynamics

export build_case, transient_options

function build_case(reference)
    netlist = parse_netlist(reference["netlist"])
    !haskey(reference, "model") && return compile_netlist(netlist)
    model = reference["model"]
    registry = load_nonlinear_catalog()
    instance = instantiate_model(registry, model["id"], "xgold";
        parameters=model["parameters"],
        ports=Dict("branch" => ("out", "0")))
    return compile_models(ModelAssembly(registry, netlist; instances=[instance]))
end

function transient_options(reference)
    td = reference["td"]
    initial = Dict{String,Float64}(td["initial"])
    if haskey(td, "drive_amplitude")
        drive = SinusoidalSource(td["drive_amplitude"], reference["hb"]["f0"];
            offset=td["drive_offset"], phase=td["drive_phase"])
        return (; initial, maxstep=td["maxstep"],
            waveforms=Dict(reference["source"] => drive))
    end
    return (; initial, maxstep=td["maxstep"])
end

end
