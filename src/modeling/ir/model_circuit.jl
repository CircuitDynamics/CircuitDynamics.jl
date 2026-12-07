export CompiledModelCircuit

struct _ModelPrimitiveData
    elements::Vector{NetlistElement}
    ports::Vector{NetlistPort}
    title::String
end
struct _ModelBlock
    instance::ModelInstance
    currents::Vector{Int}
    states::Vector{Int}
    incoming::Matrix{Float64}
    outgoing::Matrix{Float64}
end

"""
Canonical real linear descriptor shared by DC, peak AC, exact LTI harmonic balance
and TD. Unknowns are nodes, primitive L/V currents, model port currents, then model
states. Storage names/units preserve C voltages, L currents and declared model
coordinates. Port wave constraints are retained even when I±D is singular.
"""
struct CompiledModelCircuit
    netlist::_ModelPrimitiveData
    nodes::Vector{String}
    branches::Vector{String}
    K::Matrix{Float64}
    E::Matrix{Float64}
    source_stamps::Dict{String,Vector{Float64}}
    instances::Vector{ModelInstance}
    blocks::Vector{_ModelBlock}
    unknown_names::Vector{String}
    unknown_kinds::Vector{Symbol}
    storage::Matrix{Float64}
    storage_names::Vector{String}
    storage_units::Vector{Symbol}
    energy_supported::Bool
    poles::Vector{ComplexF64}
    stationarity::Symbol
end
