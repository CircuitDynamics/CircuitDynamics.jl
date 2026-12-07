struct _ModelPrimitiveData
    elements::Vector{NetlistElement{Float64}}
    ports::Vector{NetlistPort}
    title::String
end
"""Power-wave multiport lowered in its own coordinates: port-current unknowns
`currents`, state unknowns `states`, and the incident/outgoing wave maps
(`a = incoming*x`, `b = outgoing*x`)."""
struct _ModelBlock
    instance::ModelInstance
    currents::Vector{Int}
    states::Vector{Int}
    incoming::Matrix{Float64}
    outgoing::Matrix{Float64}
end

