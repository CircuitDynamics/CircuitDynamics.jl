using CircuitDynamics
using Symbolics
using SciMLBase
using OrdinaryDiffEqRosenbrock
using Printf

include(joinpath(@__DIR__, "..", "circuits", "optional_linear_backends.jl"))
using .OptionalLinearCircuits: optional_linear_circuit

function optional_linear_demo()
    netlist = optional_linear_circuit()
    @variables R L C s
    symbolic = symbolic_circuit(netlist;
        parameters=Dict("r1" => R, "l1" => L, "c1" => C))
    response = symbolic_response(symbolic;
        outputs=[(:voltage, "cap"), (:current, "l1")], inputs=["v1"], s=s)
    frequency = Frequency(0, 10, 101; unit=:kHz)
    transfer = evaluate_symbolic(response, frequency)
    ac = solve_ac(netlist, frequency)
    ac_error = maximum(abs, transfer[1, 1, :] - node_voltage(ac, "cap"))
    @assert ac_error < 1e-10
    println("Capacitor transfer expression: ", response.expressions[1, 1])
    @printf("Symbolic versus native AC maximum error: %.3g V\n", ac_error)

    times = collect(range(0, 1e-3; length=201))
    initial = Dict("c1" => 0.0, "l1" => 0.0)
    model = sciml_circuit(netlist, (first(times), last(times)); initial)
    problem = sciml_problem(model)
    solution = solve(problem, Rodas5P(); saveat=times, reltol=1e-10, abstol=1e-12)
    physical = sciml_state(model, solution)
    native = solve_transient(netlist, times; initial, maxstep=2.5e-7)
    td_error = maximum(abs, physical.state - native.state)
    @assert td_error < 2e-5
    forcing = zeros(size(physical.state))
    for (name, stamp) in physical.circuit.source_stamps
        forcing .+= stamp * transpose(physical.sources[name])
    end
    residual = physical.circuit.E * physical.derivative +
               physical.circuit.K * physical.state - forcing
    residual_error = maximum(abs, residual)
    @assert residual_error < 1e-10
    @assert maximum(abs, branch_current(physical, "v1") +
                         branch_current(physical, "l1")) < 1e-10
    @printf("Reduced ODE states: %d; original MNA unknowns: %d\n",
        length(model.initial), size(physical.state, 1))
    @printf("SciML versus native TD maximum state error: %.3g\n", td_error)
    @printf("Full physical descriptor residual: %.3g\n", residual_error)
    println("No matched-solver speed claim; optional backend supports constant sources only.")
    return (; netlist, symbolic, response, transfer, model, problem, solution, physical)
end

if abspath(PROGRAM_FILE) == @__FILE__
    optional_linear_demo()
end
