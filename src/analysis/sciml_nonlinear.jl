# SciML (OrdinaryDiffEq) problem construction for compiled nonlinear circuits.
# The numerical model lives in CircuitDynamicsSciMLBaseExt; this file holds the types
# and forwarders so dispatch works without SciMLBase loaded.

export SciMLNonlinearCircuit, SciMLNonlinearResult

"""
Charge-augmented SciML model of a `CompiledNonlinearCircuit`
(`d q(x)/dt + f(x) = b(t)`), using the circuit's index-1 split: `D`
(`circuit.differential`, `r × n`) and `A` (`circuit.algebraic`) are left bases
of the range and left null space of `dq`. Unknowns are `u = [x; y]` with the
`r` projected charges `y = D q(x)`; equations, in the order of `u`:

    0 = A (b(t) - f(x))          (n - r algebraic KCL combinations)
    0 = y - D q(x)               (r charge definitions)
    ẏ = D (b(t) - f(x))          (r dynamic equations)

so the mass matrix is `Diagonal(mass)` with `mass = [zeros(n); ones(r)]` and
the Jacobian `[-A·df 0; -D·dq I; -D·df 0]` is exact and sparse (prototype from
the evaluator's `jacobian_prototype`). As in nonlinear TD, the storage range
must not depend on the state (index-1 IR). Arrays are owned; treat as read-only.
"""
struct SciMLNonlinearCircuit{EV,L}
    circuit::CompiledNonlinearCircuit
    evaluator::EV
    differential::SparseMatrixCSC{Float64,Int}
    algebraic::SparseMatrixCSC{Float64,Int}
    laws::L
    values::Vector{Float64}
    rhs::Vector{Float64}
    work::Vector{Float64}
    initial::Vector{Float64}
    initial_rate::Vector{Float64}
    jac_prototype::SparseMatrixCSC{Float64,Int}
    mass::Vector{Float64}
    tspan::Tuple{Float64,Float64}
end

"""Physical MNA states `state` (unknowns × time) and storage-row charges of a SciML run."""
struct SciMLNonlinearResult
    model::SciMLNonlinearCircuit
    circuit::CompiledNonlinearCircuit
    time::Vector{Float64}
    state::Matrix{Float64}
    charge::Matrix{Float64}
end

"""
    sciml_circuit(circuit::CompiledNonlinearCircuit, tspan; waveforms=Dict(),
                  initial=nothing, initial_atol=1e-9)

Requires `using SciMLBase`. Build a `SciMLNonlinearCircuit` (see its docstring)
for any SciML integrator (`sciml_problem(model; form=:mass_matrix|:dae)`).
Sources follow nonlinear `solve_transient`: netlist DC/PULSE laws, or
`waveforms` overrides (constants, source laws or callables `law(t)`). The
initial state defaults to the DC operating point with the sources at
`tspan[1]`; an explicit `initial` (`NonlinearOperatingPoint` or full MNA vector)
must satisfy the algebraic equations at `t0` within `initial_atol` (row-scaled).
"""
sciml_circuit(c::CompiledNonlinearCircuit, tspan; kwargs...) =
    _linear_extension(:CircuitDynamicsSciMLBaseExt, "SciMLBase").sciml_nonlinear_circuit(c, tspan; kwargs...)

sciml_problem(model::SciMLNonlinearCircuit; kwargs...) =
    _linear_extension(:CircuitDynamicsSciMLBaseExt, "SciMLBase").sciml_nonlinear_problem(model; kwargs...)

sciml_state(model::SciMLNonlinearCircuit, state; kwargs...) =
    _linear_extension(:CircuitDynamicsSciMLBaseExt, "SciMLBase").sciml_nonlinear_state(model, state; kwargs...)

node_voltage(result::SciMLNonlinearResult, positive, negative="0") =
    vec(transpose(_incidence(result.circuit.nodes, _node_name(positive),
        _node_name(negative), size(result.state, 1))) * result.state)
