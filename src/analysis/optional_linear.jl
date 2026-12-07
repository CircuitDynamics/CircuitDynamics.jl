export SymbolicResponse, SciMLCircuitResult
export symbolic_response, evaluate_symbolic, sciml_problem, sciml_state

"""
Selected transfer expressions, shaped `output × independent source`.

`outputs` contains normalized voltage/current tuples, `inputs` names sources,
and `s` is the Laplace variable. `pivot_conditions` records nonzero assumptions
used during elimination. Numerical evaluation validates the complete descriptor
and positive parameters; it never falls back to a numerical response solve.
"""
struct SymbolicResponse{T,F,D<:SymbolicCircuit{T}}
    descriptor::D
    expressions::Matrix{T}
    s::T
    outputs::Vector{Tuple}
    inputs::Vector{String}
    pivot_conditions::Vector{T}
    parameter_names::Vector{String}
    evaluator::F
end

"""Original physical MNA states, derivatives, element currents and stored energy."""
struct SciMLCircuitResult{M<:SciMLCircuit,C<:LinearCircuit}
    model::M
    circuit::C
    time::Vector{Float64}
    state::Matrix{Float64}
    derivative::Matrix{Float64}
    currents::Dict{String,Vector{Float64}}
    sources::Dict{String,Vector{Float64}}
    stored_energy::Vector{Float64}
end

"""
    symbolic_response(descriptor; outputs, inputs=descriptor.source_names, s=nothing,
                      max_unknowns=12, max_operations=10000,
                      max_expression_chars=50000)

Outputs are `(:voltage, positive[, negative])` or `(:current, element)`.
Solve selected excitation columns by bounded elimination, never a global inverse.
Limits and singular/unsupported circuits raise explicit errors, not fallbacks.
"""
symbolic_response(model::SymbolicCircuit; kwargs...) =
    _linear_extension(:CircuitDynamicsSymbolicsExt, "Symbolics").symbolic_response(model; kwargs...)

"""
    evaluate_symbolic(response, s_or_frequency; parameters=Dict())

Evaluate the expressions at a finite Laplace value, or a `Frequency` grid
(`output × input × frequency`). Parameter overrides use mapped element names
and must be finite positive real values. Singular descriptors are rejected.
"""
evaluate_symbolic(response::SymbolicResponse, value; kwargs...) =
    _linear_extension(:CircuitDynamicsSymbolicsExt, "Symbolics").evaluate_symbolic(response, value; kwargs...)

"""
    sciml_problem(model; form=:ode)

Construct an ODEProblem in reduced storage coordinates or a DAEProblem in
dynamic/algebraic basis coordinates (`form=:dae`). No singular E inversion.
Pure algebraic circuits require the DAE form. Choose a suitable solver separately.
"""
sciml_problem(model::SciMLCircuit; kwargs...) =
    _linear_extension(:CircuitDynamicsSciMLBaseExt, "SciMLBase").sciml_problem(model; kwargs...)

"""
    sciml_state(model, state_or_solution; form=:ode)

Reconstruct owned physical voltages, currents, derivatives and stored energy.
Vectors/one-column matrices are ODE coordinates unless `form=:dae`; SciML solutions
carry their problem form and must originate from this exact model.
"""
sciml_state(model::SciMLCircuit, state; kwargs...) =
    _linear_extension(:CircuitDynamicsSciMLBaseExt, "SciMLBase").sciml_state(model, state; kwargs...)

node_voltage(result::SciMLCircuitResult, positive, negative="0") =
    vec(transpose(_incidence(result.circuit.nodes, _node_name(positive),
        _node_name(negative), size(result.state, 1))) * result.state)

function branch_current(result::SciMLCircuitResult, name)
    key = lowercase(string(name))
    haskey(result.currents, key) || throw(ArgumentError("unknown circuit element '$name'"))
    return copy(result.currents[key])
end
