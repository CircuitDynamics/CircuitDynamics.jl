export compile_models

function _meta_model_instance(instance)
    bindings = Dict{String,String}()
    for (declared, actual) in zip(instance.definition.ports, instance.ports)
        for (pin, node) in ((declared.positive, actual.positive), (declared.negative, actual.negative))
            haskey(bindings, pin) && bindings[pin] != node &&
                throw(ArgumentError("inconsistent shared meta pin binding"))
            bindings[pin] = node
        end
    end
    return ComponentInstance(instance.name, instance.implementation, bindings;
        parameters=instance.parameters,
        reduce=instance.definition.reducible && instance.implementation.reducible ? instance.reduce : false)
end

"""
    compile_models(assembly; simplify=false, keep=String[])

Compile an assembly with the unified compiler (`compile_nonlinear`). Assemblies
with nonlinear devices return the `CompiledNonlinearCircuit`; linear model
assemblies (meta primitives and real multiports) return a
`CompiledModelCircuit` view of the same DAE with linear-model metadata.
`simplify=true` (opt-in, contract W2-3) first applies the exact
[`simplify_netlist`](@ref) to the base netlist, keeping every node bound to a
model instance plus the `keep` nodes/elements; nodes and elements removed by
the simplification are then absent from the compiled circuit (use
`simplify_netlist` + `reconstruct` directly to recover them).
"""
function compile_models(assembly::ModelAssembly; simplify::Bool=false, keep=String[])
    simplify && return compile_models(_simplified_assembly(assembly, keep))
    isempty(keep) || throw(ArgumentError("keep is only meaningful with simplify=true"))
    (!isempty(assembly.linear_blocks) ||
        any(m -> m.implementation isa Union{BranchConstitutive,TerminalDevice}, assembly.instances)) &&
        return compile_nonlinear(assembly)
    dae = _compile_nonlinear(assembly, true)
    nn, nb = length(dae.nodes), length(dae.branches)
    ports = sum(length(b.currents) for b in dae.multiports; init=0)
    states = sum(length(b.states) for b in dae.multiports; init=0)
    kinds = vcat(fill(:voltage, nn), fill(:branch_current, nb), fill(:port_current, ports),
        fill(:model_state, states))
    length(kinds) == length(dae.unknown_names) ||
        throw(ArgumentError("linear model assembly lowered unexpected unknowns"))
    circuit = CompiledModelCircuit(dae, kinds,
        all(b -> b.instance.implementation.dissipation !== nothing, dae.multiports), nothing)
    # Solvability of the linear descriptor (floating/redundant constraints,
    # unsupported higher-index topologies) is checked at compile time, as are
    # the poles of circuits with multiports or few unknowns.
    if !isempty(dae.multiports) || length(kinds) <= _DENSE_DESCRIPTOR_LIMIT
        _model_poles!(circuit)
    else
        _structural_descriptor(dae, _transient_branches(dae))
    end
    return circuit
end

function _model_poles!(c::CompiledModelCircuit)
    cached = getfield(c, :poles_cache)
    cached === nothing || return cached
    dae = getfield(c, :dae)
    descriptor = _descriptor_split(dae, Matrix(dae.storage))
    dynamics = _descriptor_dynamics(dae, descriptor)
    poles = ComplexF64.(eigvals(dynamics.A))
    setfield!(c, :poles_cache, poles)
    return poles
end

function _model_stationarity(poles)
    tolerance = 128eps(Float64) * max(1, maximum(abs, poles; init=0.0))
    any(p -> real(p) > tolerance, poles) && return :unstable
    any(p -> real(p) >= -tolerance, poles) && return :marginal
    return :stable
end

# Passive lumped circuits (no multiports or controlled sources) cannot be
# unstable; their poles are not computed unless requested.
_model_unstable(c::CompiledModelCircuit) =
    (!isempty(c.blocks) || any(e -> e.kind in (:E, :G, :F, :H), c.netlist.elements)) &&
    c.stationarity == :unstable
