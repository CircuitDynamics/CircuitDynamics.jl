module RLCResonatorCircuits

using CircuitDynamics

series_resonator_model() = SeriesRLC(5, 1e-6, 1e-12)

function netlist_resonator_circuits()
    directory = joinpath(@__DIR__, "..", "netlists")
    model = series_resonator_model()
    passive = compile_netlist(joinpath(directory, "rlc_resonator.cir"))
    driven = compile_netlist(joinpath(directory, "rlc_driven.cir"))
    return (; model, passive, driven)
end

end
