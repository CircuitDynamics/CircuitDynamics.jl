export symbolic_circuit, sciml_circuit

function _linear_extension(name, dependency)
    extension = Base.get_extension(@__MODULE__, name)
    extension === nothing && throw(ArgumentError(
        "optional linear backend requires $dependency; add it to your environment and run `using $dependency` before calling this API"))
    return extension
end

"""
    symbolic_circuit(netlist_or_circuit; parameters=Dict())

Requires `using Symbolics`. Explicitly map R/L/C element names to distinct scalar
symbolic variables. Unmapped elements keep their numeric values. The descriptor
is an owned snapshot; modified numeric stamps must be recompiled before lifting.
"""
symbolic_circuit(input::Union{Netlist,LinearCircuit}; kwargs...) =
    _linear_extension(:CircuitDynamicsSymbolicsExt, "Symbolics").symbolic_circuit(input; kwargs...)

"""
    sciml_circuit(netlist_or_circuit, tspan; sources=Dict(), initial=nothing,
                  initial_atol=0, initial_rtol=1e-10)

Requires `using SciMLBase`. Reuses the existing index-1 topology reduction and
C-voltage/L-current initialization. Sources default to netlist DC, never AC.
Overrides are finite real constants. PULSE, callables and callbacks are explicitly
unsupported, even if a constant override is supplied for a PULSE element.
"""
sciml_circuit(input::Union{Netlist,LinearCircuit}, tspan; kwargs...) =
    _linear_extension(:CircuitDynamicsSciMLBaseExt, "SciMLBase").sciml_circuit(input, tspan; kwargs...)
