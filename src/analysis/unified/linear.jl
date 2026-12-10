# Unification entry points (additive only):
# one DAE type for every circuit input and the legacy linear TD routed through
# the adaptive nonlinear engine.

export CircuitDAE, compile_dae, solve_transient_unified

"""
    CircuitDAE

Alias of `CompiledNonlinearCircuit`, the one assembled MNA DAE
`d q(x)/dt + f(x) = B u(t)` behind DC, AC, adaptive TD, HB, sweeps and the
SciML extension. Build it with `compile_dae`.
"""
const CircuitDAE = CompiledNonlinearCircuit

"""
    compile_dae(input; registry=nothing, parameters=Dict()) -> CircuitDAE

Compile any circuit description into the unified DAE (`CompiledNonlinearCircuit`):

- `CircuitDAE`: returned unchanged;
- `ModelAssembly`: `compile_nonlinear(assembly)`;
- `Netlist` / `HierarchicalNetlist`: an assembly without model instances
  (all linear elements, including E/G/F/H/K, stamped as in `compile_netlist`);
- `LinearCircuit`: its netlist (same node/branch unknown ordering, so states
  map one to one);
- `SpiceCircuit`: `spice_compile(circuit; registry, engine=:nonlinear)`;
- `SpiceDeck`, SPICE deck text or a deck path: elaborated with
  `spice_circuit(deck; parameters)` first.

`registry`/`parameters` apply to SPICE inputs only.
"""
compile_dae(c::CompiledNonlinearCircuit) = c
compile_dae(a::ModelAssembly) = compile_nonlinear(a)
compile_dae(n::Union{Netlist,HierarchicalNetlist}) = compile_nonlinear(ModelAssembly(ModelRegistry(), n))
compile_dae(c::LinearCircuit) = compile_dae(c.netlist)
compile_dae(sc::SpiceCircuit; registry=nothing) = spice_compile(sc; registry, engine=:nonlinear)
compile_dae(deck::SpiceDeck; registry=nothing, parameters=Dict()) =
    compile_dae(spice_circuit(deck; parameters); registry)
compile_dae(text::AbstractString; registry=nothing, parameters=Dict()) =
    compile_dae(_spice_deck(text); registry, parameters)
compile_dae(input) = throw(ArgumentError("compile_dae needs a netlist, hierarchy, LinearCircuit, ModelAssembly, " *
    "SPICE circuit/deck/text or a compiled DAE, got $(typeof(input))"))

const _UNIFIED_KINDS = (:R, :L, :C, :V, :I, :E, :G, :F, :H, :K)

"""
    solve_transient_unified(circuit::LinearCircuit, times; waveforms=Dict(),
        initial=nothing, method=:trapezoidal, maxstep=nothing, breakpoints=[],
        maxsteps=1_000_000, energy=true, kwargs...) -> TransientResult

The legacy linear `solve_transient` contract run on the unified adaptive engine
(`compile_dae` + nonlinear `solve_transient`), returning the same
`TransientResult` (states in the `LinearCircuit` unknown order, element
currents, source values, stored energy and balance). Planned dispatch:
`solve_transient(::LinearCircuit, times; engine=:unified)`; the legacy engine
stays the default.

Semantics kept from the legacy engine: `initial=nothing` starts from DC
equilibrium at the first time; an `initial` dictionary sets capacitor voltages
and inductor currents by element name with omitted storage values zero (passed
as an exact storage initialization, inconsistent loops are rejected);
`waveforms` overrides source laws; `breakpoints` and source corners are never
stepped over; `energy=true` integrates source power over every step for
`energy_balance`.

Differences: steps are adaptive with local-error control (`reltol`, `abstol`,
`vntol`, `chgtol`, `trtol`, `adaptive`, `force_output_steps`, … are passed to
the nonlinear `solve_transient`), `maxstep` is only a cap, outputs between steps
use dense output, and `method` may also be `:bdf2` or `:trbdf2`. Keywords of the
legacy hotspot adapter (`rtol`, `atol`, `resistance_atol`, `maxiters`,
`initial_atol`, `initial_rtol`, unused by the legacy linear branch as well) are
accepted and ignored; `minstep` is passed through when given. Nanowire
attachments and element kinds outside R/L/C/V/I/E/G/F/H/K raise
`ArgumentError`.
"""
function solve_transient_unified(circuit::LinearCircuit, times; waveforms=Dict(), initial=nothing,
                                 method::Symbol=:trapezoidal, maxstep=nothing, breakpoints=Float64[],
                                 maxsteps=1_000_000, energy::Bool=true, nanowires=Dict(),
                                 minstep=nothing, initial_atol=0, initial_rtol=1e-10, rtol=nothing,
                                 atol=nothing, resistance_atol=nothing, maxiters=nothing, kwargs...)
    nanowires isa AbstractDict || throw(ArgumentError("nanowires must be a branch-to-attachment dictionary"))
    isempty(nanowires) || throw(ArgumentError("the unified TD engine does not support nanowire attachments; " *
        "use the legacy hotspot engine"))
    for e in circuit.netlist.elements
        e.kind in _UNIFIED_KINDS || throw(ArgumentError("the unified TD engine does not support " *
            "$(e.kind) elements ($(e.name)) yet; use the legacy engine"))
    end
    dae = compile_dae(circuit)
    storage = nothing
    if initial !== nothing
        values = _transient_overrides(initial, dae.storage_names, "initial storage")
        storage = Dict{String,Float64}(name => _check_real(get(values, name, 0.0), "initial $name")
            for name in dae.storage_names)
    end
    options = minstep === nothing ? (;) : (; minstep)
    r = solve_transient(dae, times; waveforms, initial=storage, method, maxstep, breakpoints, maxsteps,
        energy, options..., kwargs...)
    names = vcat(["v:$node" for node in circuit.nodes], ["i:$b" for b in circuit.branches])
    state = if dae.unknown_names == names
        r.state
    else
        lookup = Dict(name => k for (k, name) in enumerate(dae.unknown_names))
        all(name -> haskey(lookup, name), names) ||
            throw(CircuitSolveError("unified DAE unknowns do not cover the linear circuit unknowns"))
        r.state[[lookup[name] for name in names], :]
    end
    currents = Dict{String,Vector{Float64}}(e.name => copy(r.currents[e.name])
        for e in circuit.netlist.elements if _reports_current(e) && haskey(r.currents, e.name))
    return TransientResult(circuit, copy(r.time), state, currents, copy(r.sources), copy(r.stored_energy),
        copy(r.energy_balance), r.method, r.steps, Dict{String,Vector{Float64}}(),
        Dict{String,Vector{Bool}}(), AbstractTransientEvent[])
end

solve_transient_unified(netlist::Union{Netlist,HierarchicalNetlist}, times; kwargs...) =
    solve_transient_unified(compile_netlist(netlist), times; kwargs...)
