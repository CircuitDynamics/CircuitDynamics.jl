struct GPUCompileError <: Exception
    reason::Symbol
    message::String
end
Base.showerror(io::IO, e::GPUCompileError) = print(io, "GPU compilation ", e.reason, ": ", e.message)

struct GPUSimulationError <: Exception
    reason::Symbol
    message::String
end
Base.showerror(io::IO, e::GPUSimulationError) = print(io, "GPU simulation ", e.reason, ": ", e.message)

abstract type AbstractBackend end
struct CPUBackend <: AbstractBackend end
execution_backend(::CPUBackend) = KernelAbstractions.CPU()
backend_name(::CPUBackend) = :cpu
backend_array(::CPUBackend, x) = copy(x)
synchronize_backend(b::AbstractBackend) = KernelAbstractions.synchronize(execution_backend(b))
select_backend(::Val{:cpu}) = CPUBackend()
select_backend(::Val{B}) where B =
    throw(GPUCompileError(:backend, "backend $B is unavailable; load Metal or CUDA explicitly, or select :cpu"))

abstract type AbstractSimulationAdapter end

struct GPUCircuit{A<:AbstractSimulationAdapter,B<:AbstractBackend}
    adapter::A
    backend::B
    report::NamedTuple
end

"""Host-owned selected probes. Internal integration arrays stay on the selected device."""
struct SimulationResult{A<:AbstractSimulationAdapter}
    adapter::A
    backend::Symbol
    time::Vector{Float64}
    node_names::Vector{String}
    voltage::Matrix{Float64}
    branch_names::Vector{String}
    current::Matrix{Float64}
    state::Matrix{Float64}
    stored_energy::Vector{Float64}
    steps::Int
    method::Symbol
    metadata::NamedTuple
end

function real_number(value, label; positive=false, nonnegative=false)
    value isa Real && !(value isa Bool) || throw(ArgumentError("$label must be real"))
    x = Float64(value)
    isfinite(x) && (!positive || x > 0) && (!nonnegative || x >= 0) ||
        throw(ArgumentError("$label must be finite$(positive ? " and positive" : nonnegative ? " and nonnegative" : "")"))
    return x
end

function positive_integer(value, label)
    value isa Integer && !(value isa Bool) && 0 < value <= typemax(Int) ||
        throw(ArgumentError("$label must be a positive representable integer"))
    return Int(value)
end

function checked_times(times)
    t = [real_number(v, "sample time"; nonnegative=true) for v in times]
    length(t) >= 2 && all(>(0), diff(t)) ||
        throw(ArgumentError("sample times must be strictly increasing and contain at least two entries"))
    return t
end

function checked_cast(::Type{T}, x, label; positive=false) where T
    y = T(x)
    isfinite(y) && (iszero(x) || !iszero(y)) && (!positive || y > zero(T)) ||
        throw(GPUCompileError(:precision, "$label is not representable in $T"))
    return y
end

function probe_indices(adapter, probes)
    nn, nb = length(adapter.node_names), length(adapter.branch_names)
    if probes === nothing
        nodes = nn <= 64 ? collect(1:nn) : unique([1, nn])
        branches = nb <= 64 ? collect(1:nb) : Int[]
        return (; nodes, branches)
    end
    probes isa NamedTuple && all(k -> k in (:nodes, :branches), keys(probes)) ||
        throw(ArgumentError("probes must be (nodes=[...], branches=[...])"))
    function indices(names, requests, label)
        result = Int[]
        for name in requests
            key = lowercase(string(name))
            j = findfirst(==(key), names)
            j === nothing && throw(ArgumentError("unknown $label probe '$name'"))
            j in result && throw(ArgumentError("duplicate $label probe '$name'"))
            push!(result, j)
        end
        return result
    end
    nodes = indices(adapter.node_names, get(probes, :nodes, String[]), "node")
    branches = indices(adapter.branch_names, get(probes, :branches, String[]), "branch")
    isempty(nodes) && isempty(branches) && throw(ArgumentError("select at least one probe"))
    return (; nodes, branches)
end

function snapshot_input(input::CircuitDynamics.Netlist)
    return (; elements=copy(input.elements), instances=CircuitDynamics.ModelInstance[],
        ports=copy(input.ports), title=input.title)
end
snapshot_input(input::CircuitDynamics.HierarchicalNetlist) = snapshot_input(CircuitDynamics.flatten_netlist(input))
snapshot_input(input::CircuitDynamics.LinearCircuit) = snapshot_input(input.netlist)
snapshot_input(input::AbstractString) = snapshot_input(CircuitDynamics.read_netlist(input))

function snapshot_input(input::CircuitDynamics.ModelAssembly)
    elements = input.base === nothing ? CircuitDynamics.NetlistElement[] : copy(input.base.elements)
    ports = input.base === nothing ? CircuitDynamics.NetlistPort[] : copy(input.base.ports)
    instances = CircuitDynamics.ModelInstance[]
    for instance in input.instances
        :td in instance.definition.capabilities ||
            throw(GPUCompileError(:capability, "$(instance.name) does not declare TD support"))
        implementation = instance.implementation
        if implementation isa CircuitDynamics.MetaComponent
            hierarchy = CircuitDynamics.HierarchicalNetlist([CircuitDynamics._meta_model_instance(instance)];
                components=input.registry.components)
            append!(elements, CircuitDynamics.flatten_netlist(hierarchy).elements)
        elseif implementation isa CircuitDynamics.BranchConstitutive
            push!(instances, CircuitDynamics._copy_model_instance(instance))
        else
            throw(GPUCompileError(:model, "$(instance.name): RF wave realizations are not finite-state electrical GPU models"))
        end
    end
    names = vcat(getfield.(elements, :name), getfield.(instances, :name))
    allunique(names) || throw(GPUCompileError(:names, "duplicate primitive/model instance names"))
    return (; elements, instances, ports, title="GPU model assembly")
end

function snapshot_input(input::CircuitDynamics.CompiledNonlinearCircuit)
    for instance in input.instances
        :td in instance.definition.capabilities ||
            throw(GPUCompileError(:capability, "$(instance.name) does not declare TD support"))
    end
    instances = filter(m -> m.implementation isa CircuitDynamics.BranchConstitutive, input.instances)
    return (; elements=copy(input.netlist.elements),
        instances=CircuitDynamics._copy_model_instance.(instances),
        ports=copy(input.netlist.ports), title=input.netlist.title)
end
snapshot_input(input) = throw(GPUCompileError(:input,
    "expected a netlist, hierarchy, ModelAssembly, LinearCircuit or CompiledNonlinearCircuit, got $(typeof(input))"))
