export ModelPort

"""Named oriented terminal pair; reference is nothing, an ohmic value, or a parameter name."""
struct ModelPort
    name::String
    positive::String
    negative::String
    reference::Union{Nothing,String,Float64}
    function ModelPort(name, positive, negative; reference=nothing)
        label = _meta_name(name, "model port")
        p, n = _node_name(_netlist_name(positive, "positive terminal")),
               _node_name(_netlist_name(negative, "negative terminal"))
        p != n || throw(ArgumentError("port $label must have distinct oriented terminals"))
        ref = reference isa AbstractString ? lowercase(String(reference)) :
            reference === nothing ? nothing : _transient_real(reference, "wave reference"; minimum=0, strict=true)
        new(label, p, n, ref)
    end
end
