# Output selection: which results a caller will read (`save` keyword of
# `solve_transient` and `run_netlist`, SPICE `.save`), and the keep set an
# output-driven optimizer works from.

export OutputSelection, selection_keep_set

const _OUTPUT_CLASSES = (:nodes, :currents, :derivatives, :energy)

"""
    OutputSelection(save=:all)

Parsed output selection. `save` is `:all` (everything; LTspice semantics) or
a vector of selectors (case-insensitive):

- `"V(n)"` — node voltage; `"V(a,b)"` — voltage between two nodes;
- `"I(R1)"`, `"I(V1)"` — element current (branch current of sources);
- `"I(xm1.d)"` — terminal current of a device instance (`instance.terminal`);
  `"I(xm1)"` selects all terminals of the instance;
- `"Ic(Q1)"`-style SPICE terminal currents are kept as given (`prefix`
  `"ic"`, name `"q1"`) for `run_netlist` vector names;
- symbols `:nodes` (every node voltage), `:currents` (every current),
  `:derivatives` (the state derivatives), `:energy` (stored energy and
  balance); `:all` inside a vector selects everything.

Fields: `all::Bool`, `voltages::Vector{Tuple{String,String}}` (positive,
negative; ground `"0"`), `currents::Vector{Tuple{String,String}}` (prefix,
name), `classes::Vector{Symbol}`.
"""
struct OutputSelection
    all::Bool
    voltages::Vector{Tuple{String,String}}
    currents::Vector{Tuple{String,String}}
    classes::Vector{Symbol}
end
OutputSelection(s::OutputSelection) = s
function OutputSelection(save=:all)
    save === :all && return OutputSelection(true, Tuple{String,String}[], Tuple{String,String}[], Symbol[])
    save isa Symbol && return OutputSelection([save])
    save isa AbstractString && return OutputSelection([save])
    save isa Union{AbstractVector,Tuple} ||
        throw(ArgumentError("save must be :all or a vector of selectors (\"V(n)\", \"I(R1)\", :nodes, ...)"))
    all = false
    voltages, currents, classes = Tuple{String,String}[], Tuple{String,String}[], Symbol[]
    for item in save
        if item isa Symbol
            if item === :all
                all = true
            elseif item in _OUTPUT_CLASSES
                item in classes || push!(classes, item)
            else
                throw(ArgumentError("save: unknown output class :$item (use $(join(string.(":", _OUTPUT_CLASSES), ", ")) or :all)"))
            end
            continue
        end
        item isa AbstractString || throw(ArgumentError("save: selector $item is neither a string nor a symbol"))
        _output_selector!(voltages, currents, String(item)::String)
    end
    return OutputSelection(all, unique!(voltages), unique!(currents), classes)
end

# One `V(...)`/`I(...)` selector (a concrete `String`: the selectors are often a
# `Vector{Any}`, and this parsing then compiles once).
function _output_selector!(voltages, currents, item::String)
    m = match(r"^\s*([A-Za-z]+)\s*\(\s*([^()]*?)\s*\)\s*$", item)
    m === nothing && throw(ArgumentError("save: cannot parse selector \"$item\" (expected V(n), V(a,b) or I(name))"))
    kind, args = lowercase(m[1]), [strip(a) for a in split(m[2], ',')]
    any(isempty, args) && throw(ArgumentError("save: empty name in \"$item\""))
    if kind == "v"
        length(args) in (1, 2) || throw(ArgumentError("save: \"$item\" needs one or two nodes"))
        push!(voltages, (_node_name(args[1]), length(args) == 2 ? _node_name(args[2]) : "0"))
    elseif startswith(kind, "i") && length(args) == 1
        push!(currents, (kind, lowercase(args[1])))
    else
        throw(ArgumentError("save: cannot parse selector \"$item\" (expected V(n), V(a,b) or I(name))"))
    end
    return nothing
end

_selects_all(s::OutputSelection) = s.all
_selects_all_nodes(s::OutputSelection) = s.all || :nodes in s.classes || :energy in s.classes
_selects_all_currents(s::OutputSelection) = s.all || :currents in s.classes || :energy in s.classes

# Node names (no ground), element names, instance names and `instance.terminal`
# names of a circuit or netlist (all lowercase).
function _selection_names(x)
    nodes, elements, instances, terminals = Set{String}(), Set{String}(), Set{String}(), Set{String}()
    netlist = x isa Netlist ? x : x isa Union{LinearCircuit,CompiledNonlinearCircuit} ? x.netlist :
        x isa ModelAssembly ? x.base : throw(ArgumentError(
            "selection_keep_set needs a Netlist, LinearCircuit, ModelAssembly or CompiledNonlinearCircuit"))
    if netlist !== nothing
        netlist isa HierarchicalNetlist && (netlist = _selection_netlist(netlist))
        for e in netlist.elements
            push!(elements, lowercase(e.name))
            union!(nodes, _element_nodes(e))
        end
    end
    if x isa Union{LinearCircuit,CompiledNonlinearCircuit}
        union!(nodes, lowercase.(x.nodes))
    end
    if x isa CompiledNonlinearCircuit
        for b in x.blocks
            push!(instances, lowercase(b.instance.name))
        end
        if _nl_has_terminal_devices(x)
            for b in x.devices
                name = lowercase(b.instance.name)
                push!(instances, name)
                foreach(t -> push!(terminals, name * "." * lowercase(t)), b.instance.implementation.terminals)
            end
        end
    elseif x isa ModelAssembly
        for inst in x.instances
            push!(instances, lowercase(inst.name))
            union!(nodes, lowercase.(inst.terminals))
        end
    end
    delete!(nodes, "0")
    return nodes, elements, instances, terminals
end

"""
    selection_keep_set(selection, circuit_or_netlist) -> (nodes::Vector{String}, elements::Vector{String})

Keep set of an output selection (`OutputSelection` or anything its
constructor accepts) on a `Netlist`, `LinearCircuit`, `ModelAssembly` or
`CompiledNonlinearCircuit`: the nodes whose voltages and the elements or
model/device instances whose currents are requested. Contract (stable; used
by `optimize_for_selection`-style optimizers):

- names are lowercase, sorted and unique; ground (`"0"`) is never listed;
- `V(n)` adds `n`, `V(a,b)` adds both nodes;
- `I(name)` adds the element or instance `name`; `I(inst.terminal)` and SPICE
  `Ic(inst)`-style selectors add the instance;
- `:all`, `:energy` (stored energy involves every storage element) → every
  node and every element/instance; `:nodes` → every node; `:currents` →
  every element/instance; `:derivatives` adds nothing (derivatives of the
  kept quantities need the same keep set);
- nodes of a selected element are not added (an optimizer keeps an element's
  terminals itself);
- an unknown node, element, instance or terminal raises `ArgumentError`.
"""
function selection_keep_set(selection, circuit)
    s = OutputSelection(selection)
    nodes, elements, instances, terminals = _selection_names(circuit)
    keep_nodes = _selects_all_nodes(s) ? collect(nodes) : String[]
    keep_elements = _selects_all_currents(s) ? collect(union(elements, instances)) : String[]
    for (p, n) in s.voltages, x in (p, n)
        x == "0" && continue
        x in nodes || throw(ArgumentError("save: unknown node '$x'"))
        push!(keep_nodes, x)
    end
    for (prefix, name) in s.currents
        if name in elements || name in instances
            push!(keep_elements, name)
        elseif (k = findlast('.', name)) !== nothing && name[1:prevind(name, k)] in instances
            base = name[1:prevind(name, k)]
            isempty(terminals) || name in terminals || !any(t -> startswith(t, base * "."), terminals) ||
                throw(ArgumentError("save: instance '$base' has no terminal '$(name[nextind(name, k):end])'"))
            push!(keep_elements, base)
        else
            throw(ArgumentError("save: unknown element or instance '$name'"))
        end
    end
    return sort!(unique!(keep_nodes)), sort!(unique!(keep_elements))
end

const _OUTPUT_OPTIMIZE_LEVELS = (:none, :exact, :reduced)

# `optimize` keyword of `run_netlist`/`solve_transient`: validated here and
# handed to the output-driven optimizer (`optimize_for_selection`,
# `src/reduction/selection.jl`). Returns `(input, nothing)` when nothing is
# optimized (`:none`, or a selection of everything).
function _output_optimize(input, selection, optimize::Symbol; tolerance=nothing, bandwidth=nothing,
                          pin_nodes=String[], pin_elements=String[])
    optimize in _OUTPUT_OPTIMIZE_LEVELS ||
        throw(ArgumentError("optimize must be one of $(join(string.(":", _OUTPUT_OPTIMIZE_LEVELS), ", "))"))
    optimize === :none && return input, nothing
    optimize === :reduced && !(tolerance isa ReductionOptions) && bandwidth === nothing &&
        throw(ArgumentError("optimize=:reduced needs a validation band: pass bandwidth=<Hz> (and tolerance=<rtol>) " *
            "or tolerance=ReductionOptions(rtol=..., bandwidth=...)"))
    s = OutputSelection(selection)
    (_selects_all_nodes(s) && _selects_all_currents(s)) && return input, nothing
    nodes, elements = selection_keep_set(s, input)
    isempty(nodes) && isempty(elements) && return input, nothing
    return optimize_for_selection(input, nodes, elements; level=optimize, tolerance, bandwidth,
        pin_nodes, pin_elements)
end

_unknown_names(c::CompiledNonlinearCircuit) = c.unknown_names
_unknown_names(c::LinearCircuit) = vcat(["v:$n" for n in c.nodes], ["i:$b" for b in c.branches])

# Pins from initial conditions/guesses: names they refer to must survive exact
# simplification (they still may be pruned when they cannot influence the
# selection, where their value is irrelevant to the saved outputs).
function _output_pins(input, values...)
    nodes, elements = String[], String[]
    for v in values
        v === nothing && continue
        names = v isa AbstractDict ? [lowercase(string(k)) for k in keys(v)] :
            v isa AbstractVector ? _unknown_names(input) : String[]
        for name in names
            if startswith(name, "v:")
                push!(nodes, name[3:end])
            elseif startswith(name, "i:")
                push!(elements, name[3:end])
            elseif occursin('.', name)
                push!(elements, name[1:prevind(name, findfirst('.', name))])
            else
                push!(elements, name)
            end
        end
    end
    return nodes, elements
end

# Restrict a name-keyed dictionary or an unknown vector to the optimized circuit:
# entries naming quantities of `full` that the optimization removed are dropped
# (they cannot influence the saved outputs); other keys pass through unchanged.
function _output_restrict(value, full, optimized; names=nothing)
    value === nothing && return nothing
    if value isa AbstractDict
        before, after = names === nothing ? (Set(_unknown_names(full)), Set(_unknown_names(optimized))) : names
        return Dict(k => v for (k, v) in value
            if !(lowercase(string(k)) in before) || lowercase(string(k)) in after)
    elseif value isa AbstractVector
        index = Dict(n => k for (k, n) in enumerate(_unknown_names(full)))
        target = _unknown_names(optimized)
        all(n -> haskey(index, n), target) || throw(ArgumentError(
            "an initial/guess/tolerance vector cannot be mapped onto the optimized circuit (it has new unknowns, " *
            "e.g. PRIMA block states); pass a name-keyed Dict or use optimize=:exact"))
        return [value[index[n]] for n in target]
    end
    return value
end

_source_names(c) = Set(e.name for e in c.netlist.elements if e.kind in (:V, :I))
_storage_names(c::LinearCircuit) = Set(e.name for e in c.netlist.elements if e.kind in (:C, :L))

"""
Transient of the circuit optimized for `save` (`optimize = :exact | :reduced`):
solves the optimized input with the same options and wraps the result as a
`SelectedResult` (original names). Returns `nothing` when nothing is optimized.
"""
function _optimized_transient(input, times, save, optimize, tolerance, bandwidth; options...)
    options = Dict{Symbol,Any}(options)
    isempty(get(options, :nanowires, Dict())) ||
        throw(ArgumentError("optimize is not supported together with nanowires; use optimize=:none"))
    pins = _output_pins(input, get(options, :initial, nothing), get(options, :guess, nothing))
    optimized, rec = _output_optimize(input, save, optimize; tolerance, bandwidth,
        pin_nodes=pins[1], pin_elements=pins[2])
    rec === nothing && return nothing
    haskey(options, :waveforms) &&
        (options[:waveforms] = _output_restrict(options[:waveforms], input, optimized;
            names=(_source_names(input), _source_names(optimized))))
    if input isa LinearCircuit && optimized isa LinearCircuit
        haskey(options, :initial) && options[:initial] isa AbstractDict &&
            (options[:initial] = _output_restrict(options[:initial], input, optimized;
                names=(_storage_names(input), _storage_names(optimized))))
    elseif input isa LinearCircuit
        # optimize=:reduced turns a linear circuit into one with PRIMA blocks:
        # the general engine integrates it on the same fixed step grid.
        get(options, :initial, nothing) === nothing ||
            throw(ArgumentError("optimize=:reduced on the linear engine supports initial=nothing (DC start) only"))
        keep = (:waveforms, :method, :maxstep, :breakpoints, :maxsteps)
        options = Dict{Symbol,Any}(k => v for (k, v) in options if k in keep)
        options[:adaptive] = false
    else
        for key in (:initial, :guess, :xtol_abs, :signal_magnitudes)
            haskey(options, key) && (options[key] = _output_restrict(options[key], input, optimized))
        end
    end
    result = solve_transient(optimized, times; options..., save, optimize=:none)
    return reconstruct(rec, result)
end
