solve_dc(hierarchy::HierarchicalNetlist) = solve_dc(compile_netlist(hierarchy))
solve_ac(hierarchy::HierarchicalNetlist, frequency::Frequency) = solve_ac(compile_netlist(hierarchy), frequency)
solve_harmonics(hierarchy::HierarchicalNetlist, f0::Real, harmonics::Integer; kwargs...) =
    solve_harmonics(compile_netlist(hierarchy), f0, harmonics; kwargs...)
solve_transient(hierarchy::HierarchicalNetlist, times; kwargs...) =
    solve_transient(compile_netlist(hierarchy), times; kwargs...)
netlist_network(hierarchy::HierarchicalNetlist, frequency::Frequency) =
    netlist_network(compile_netlist(hierarchy), frequency)
HBProblem(f0::Real, harmonics::Integer, hierarchy::HierarchicalNetlist; kwargs...) =
    HBProblem(f0, harmonics, compile_netlist(hierarchy); kwargs...)
compile_network(hierarchy::HierarchicalNetlist, retained; kwargs...) =
    compile_network(compile_netlist(hierarchy), retained; kwargs...)
symbolic_circuit(hierarchy::HierarchicalNetlist; kwargs...) =
    symbolic_circuit(flatten_netlist(hierarchy); kwargs...)
sciml_circuit(hierarchy::HierarchicalNetlist, tspan; kwargs...) =
    sciml_circuit(flatten_netlist(hierarchy), tspan; kwargs...)
