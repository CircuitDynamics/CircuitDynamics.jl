# run_netlist: executes SPICE analysis directives (.op .dc .ac .tran), .step
# sweeps and .meas, returning named results.

export NetlistRun, AnalysisResult, run_netlist, measurement

# `_LazyVectors` (lazily computed result vectors): src/core/lazy_vectors.jl.

"""
One analysis of a `NetlistRun`: `kind` is `:op`, `:dc`, `:ac` or `:tran`; `scale`
holds time (s), frequency (Hz) or the swept source value (empty for `.op`).
`names` lists the saved vectors in output order (`V(node)`, `I(element)`);
index with `result["V(out)"]`, `result["v(a,b)"]`, `result["I(R1)"]` or any
expression such as `result["V(out)/V(in)"]`. `solution` is the underlying API
result (`CircuitResult`, `TransientResult`, `NonlinearOperatingPoint`, ...).
`step` holds the `.step` values of this run point.
"""
struct AnalysisResult{T<:Number}
    name::String
    kind::Symbol
    scale_name::String
    scale::Vector{Float64}
    names::Vector{String}
    vectors::AbstractDict{String,Vector{T}}
    solution::Any
    step::Dict{String,Float64}
end

"""
Result of `run_netlist`: the parsed `deck`, the elaborated `circuit` and compiled
`compiled` circuit of the first step, the `.step` points (`steps`), all
`results` (one `AnalysisResult` per analysis and step, in execution order) and
`.meas` values per step. `run["tran"]` returns the transient result (unstepped
runs), `run["tran", k]` that of step `k`, `run["tran", :]` all steps.
"""
struct NetlistRun
    title::String
    deck::SpiceDeck
    circuit::SpiceCircuit
    compiled::Any
    steps::Vector{Dict{String,Float64}}
    results::Vector{AnalysisResult}
    measurements::Dict{String,Vector{Any}}
    measurement_errors::Dict{String,Vector{String}}
end

function Base.show(io::IO, run::NetlistRun)
    names = unique(r.name for r in run.results)
    print(io, "NetlistRun(\"", run.title, "\"; analyses=", join(names, ", "),
        length(run.steps) > 1 ? "; $(length(run.steps)) steps" : "", ")")
end
Base.show(io::IO, r::AnalysisResult) =
    print(io, "AnalysisResult(", r.name, ", ", length(r.scale), " points, ", length(r.names), " vectors)")

function Base.getindex(run::NetlistRun, name::AbstractString)
    matches = [r for r in run.results if r.name == lowercase(name)]
    isempty(matches) && throw(ArgumentError("no analysis named '$name'; available: $(join(unique(r.name for r in run.results), ", "))"))
    length(matches) == 1 || throw(ArgumentError("analysis '$name' has $(length(matches)) steps; use run[\"$name\", step]"))
    return only(matches)
end
function Base.getindex(run::NetlistRun, name::AbstractString, step::Integer)
    matches = [r for r in run.results if r.name == lowercase(name)]
    1 <= step <= length(matches) || throw(BoundsError(matches, step))
    return matches[step]
end
Base.getindex(run::NetlistRun, name::AbstractString, ::Colon) =
    [r for r in run.results if r.name == lowercase(name)]

"""
    measurement(run, name; step=nothing)

Value of `.meas name`: a scalar for unstepped runs (or with `step`), else a
vector over steps. Failed measurements (condition never met) raise `ArgumentError`.
"""
function measurement(run::NetlistRun, name::AbstractString; step=nothing)
    key = lowercase(name)
    haskey(run.measurements, key) || throw(ArgumentError("no measurement named '$name'"))
    values = run.measurements[key]
    check(k) = values[k] === missing ?
        throw(ArgumentError("measurement '$name' failed$(length(values) > 1 ? " at step $k" : ""): $(run.measurement_errors[key][k])")) : values[k]
    step === nothing || return check(step)
    length(values) == 1 && return check(1)
    return [check(k) for k in eachindex(values)]
end

# --- vector access ------------------------------------------------------------

function _result_probe(r::AnalysisResult, kind, args)
    if kind == 'V'
        get_node(n) = n == "0" ? zeros(eltype(valtype(r.vectors)), length(r.scale) == 0 ? 1 : length(r.scale)) :
            haskey(r.vectors, "v($n)") ? r.vectors["v($n)"] : throw(ArgumentError("no saved voltage V($n) in $(r.name)"))
        return length(args) == 1 ? get_node(args[1]) : get_node(args[1]) .- get_node(args[2])
    end
    key = "i($(args[1]))"
    haskey(r.vectors, key) || throw(ArgumentError("no saved current I($(args[1])) in $(r.name)"))
    return r.vectors[key]
end

function Base.getindex(r::AnalysisResult, expression::AbstractString)
    key = lowercase(replace(expression, r"\s+" => ""))
    haskey(r.vectors, key) && return copy(r.vectors[key])
    env = _SpiceEnv(name -> throw(ArgumentError("unknown name '$name' in result expression")),
        (k, a) -> _result_probe(r, k, a), Dict{String,_SpiceFunction}())
    value = _spice_eval(_spice_parse_expression(expression), env)
    return value isa AbstractArray ? collect(value) : value
end
Base.keys(r::AnalysisResult) = copy(r.names)

# --- options ------------------------------------------------------------------

const _SPICE_METHODS = Dict("trap" => :trapezoidal, "trapezoidal" => :trapezoidal, "gear" => :gear,
    "bdf2" => :bdf2, "euler" => :backward_euler, "be" => :backward_euler, "trbdf2" => :trbdf2,
    "modtrap" => :trapezoidal)
const _SPICE_IGNORED_OPTIONS = Set(["plotwinsize", "numdgt", "nomarch", "measdgt", "noopiter",
    "plotreltol", "plotvntol", "plotabstol"])

"""`.options` → solver keywords (`dc`, `tran`) plus TD `method`/`maxstep`."""
function _spice_options_cards(deck, scope)
    dc, tran = Dict{Symbol,Any}(), Dict{Symbol,Any}()
    # Set inside the closure below: `Ref`s, not reassigned (boxed) variables.
    method, maxstep = Ref{Union{Nothing,Symbol}}(nothing), Ref{Union{Nothing,Float64}}(nothing)
    for card in deck.cards
        _spice_directive(card.tokens) in (".options", ".option", ".opt", ".opts") || continue
        _spice_located(card) do
            tokens = card.tokens[2:end]
            i = 1
            while i <= length(tokens)
                key = lowercase(tokens[i])
                if i + 2 <= length(tokens) && tokens[i+1] == "="
                    text = tokens[i+2]
                    i += 3
                else
                    key in _SPICE_IGNORED_OPTIONS || throw(ArgumentError("unsupported .options flag '$key'"))
                    i += 1
                    continue
                end
                if key == "method"
                    m = get(_SPICE_METHODS, lowercase(text), nothing)
                    m === nothing && throw(ArgumentError("unsupported integration method '$text'"))
                    method[] = m
                    # SPICE gear defaults to maxord = 2 (ngspice).
                    m === :gear && (tran[:maxorder] = get(tran, :maxorder, 2))
                elseif key in _SPICE_IGNORED_OPTIONS
                    continue
                elseif key in ("temp", "tnom")
                    _spice_value(text, scope) == 27 || throw(ArgumentError("$key must be 27 °C (temperature scaling is unsupported)"))
                else
                    value = _spice_value(text, scope)
                    if key in ("reltol", "abstol", "vntol")
                        dc[Symbol(key)] = value
                        tran[Symbol(key)] = value
                    elseif key in ("chgtol", "trtol")
                        tran[Symbol(key)] = value
                    elseif key == "gmin"
                        dc[:gmin_min] = value
                    elseif key == "itl1"
                        dc[:maxiter] = round(Int, value)
                    elseif key == "itl4"
                        tran[:maxiter] = round(Int, value)
                    elseif key == "maxord"   # variable-order gear
                        tran[:maxorder] = round(Int, value)
                    elseif key == "maxstep"
                        maxstep[] = value
                    else
                        throw(ArgumentError("unsupported .options parameter '$key'"))
                    end
                end
            end
        end
    end
    return (; dc, tran, method=method[], maxstep=maxstep[])
end

# --- sweeps -------------------------------------------------------------------

function _spice_sweep_values(kind, start, stop, increment)
    if kind == "lin"
        increment == 0 && throw(ArgumentError("sweep increment must be nonzero"))
        count = (stop - start) / increment
        count >= -1e-9 || throw(ArgumentError("sweep increment points away from the stop value"))
        n = floor(Int, count + 1e-9)
        n <= 10_000_000 || throw(ArgumentError("sweep has too many points"))
        values = [start + k * increment for k in 0:n]
        abs(values[end] - stop) > 1e-9 * max(abs(stop), abs(increment)) && push!(values, stop)
        values[end] = abs(values[end] - stop) <= 1e-9 * max(abs(stop), abs(increment)) ? stop : values[end]
        return values
    end
    kind in ("dec", "oct") || throw(ArgumentError("unknown sweep type '$kind'"))
    points = round(Int, increment)
    points >= 1 && points == increment || throw(ArgumentError("$kind sweeps need a positive integer point count"))
    start > 0 && stop > 0 || throw(ArgumentError("$kind sweeps need positive start and stop values"))
    base = kind == "dec" ? 10.0 : 2.0
    span = log(base, stop / start) * points
    n = floor(Int, abs(span) + 1e-9)
    n <= 10_000_000 || throw(ArgumentError("sweep has too many points"))
    return [start * base^(sign(span) * k / points) for k in 0:n]
end

"""`.step` cards → nested sweep points (first card varies fastest)."""
function _spice_steps(deck, scope)
    sweeps = Tuple{Symbol,String,Vector{Float64}}[]
    for card in deck.cards
        _spice_directive(card.tokens) == ".step" || continue
        _spice_located(card) do
            t = card.tokens[2:end]
            i, kind = 1, "lin"
            if i <= length(t) && lowercase(t[i]) in ("lin", "dec", "oct")
                kind = lowercase(t[i]); i += 1
            end
            i <= length(t) || throw(ArgumentError(".step requires a parameter or source"))
            head = lowercase(t[i])
            target, name = if head == "param"
                i + 1 <= length(t) || throw(ArgumentError(".step param requires a name"))
                i += 2
                (:param, lowercase(t[i-1]))
            elseif head == "temp"
                throw(ArgumentError(".step temp is unsupported (temperature scaling)"))
            elseif head[1] in ('v', 'i')
                i += 1
                (:source, head)
            else
                throw(ArgumentError(".step target must be 'param name' or a V/I source"))
            end
            if i <= length(t) && lowercase(t[i]) in ("lin", "dec", "oct")
                kind = lowercase(t[i]); i += 1
            end
            rest = t[i:end]
            values = if !isempty(rest) && lowercase(rest[1]) == "list"
                length(rest) >= 2 || throw(ArgumentError(".step list requires values"))
                [_spice_value(x, scope) for x in rest[2:end]]
            else
                length(rest) == 3 || throw(ArgumentError(".step syntax: .step [lin|dec|oct] param name start stop increment"))
                _spice_sweep_values(kind, (_spice_value(x, scope) for x in rest)...)
            end
            any(s -> s[2] == name, sweeps) && throw(ArgumentError(".step sweeps '$name' twice"))
            push!(sweeps, (target, name, values))
        end
    end
    isempty(sweeps) && return [(Dict{String,Float64}(), Dict{String,Float64}())]
    points = Tuple{Dict{String,Float64},Dict{String,Float64}}[]
    for index in CartesianIndices(Tuple(length(s[3]) for s in sweeps))
        parameters, sources = Dict{String,Float64}(), Dict{String,Float64}()
        for (k, (target, name, values)) in enumerate(sweeps)
            (target == :param ? parameters : sources)[name] = values[index[k]]
        end
        push!(points, (parameters, sources))
    end
    return points
end

# --- circuit helpers ------------------------------------------------------------

_spice_display(node::AbstractString) = "V($node)"
_spice_element_display(name::AbstractString) = "I($(uppercase(name)))"

function _spice_device_currents(compiled, sc)
    compiled isa CompiledNonlinearCircuit || return Pair{String,Int}[]
    lookup = Dict(d.instance => d.name for d in sc.devices)
    result = Pair{String,Int}[]
    for b in compiled.blocks
        hasproperty(b, :current) && hasproperty(b, :instance) || continue
        name = get(lookup, b.instance.name, nothing)
        name === nothing || push!(result, name => b.current)
    end
    return result
end

function _spice_vector_set(compiled, sc, state::AbstractMatrix{T}, currents::Dict; lazy::Bool=false) where {T}
    lazy = lazy || any(v -> v isa Function, values(currents))
    names, vectors = String[], lazy ? _LazyVectors{T}() : Dict{String,Vector{T}}()
    for (k, node) in enumerate(compiled.nodes)
        push!(names, _spice_display(node))
        vectors["v($node)"] = vec(state[k, :])
    end
    for e in compiled.netlist.elements
        e.kind == :K && continue
        haskey(currents, e.name) || continue
        push!(names, _spice_element_display(e.name))
        current = currents[e.name]
        if current isa Function
            vectors.pending["i($(e.name))"] = current
        else
            vectors["i($(e.name))"] = convert(Vector{T}, current)
        end
    end
    for (name, row) in _spice_device_currents(compiled, sc)
        push!(names, _spice_element_display(name))
        vectors["i($name)"] = vec(state[row, :])
    end
    _spice_terminal_currents!(names, vectors, compiled, sc, state, currents)
    return names, vectors
end

# Terminal currents of N-terminal devices: `I(D1)` for two-terminal
# devices, switches and B sources (current into the first terminal), `I<terminal>(Q1)` (e.g. `Ic`, `Ib`,
# `Ie`; `Id`, `Ig`, `Is` for FETs) otherwise, flowing from the node into the
# device. Transient results carry them (`<instance>.<terminal>`); operating
# points use the static device currents. AC phasors are not reported.
function _spice_terminal_currents!(names, vectors::AbstractDict{String,Vector{T}}, compiled, sc, state,
                                   currents) where {T}
    compiled isa CompiledNonlinearCircuit && T <: Real || return nothing
    lookup = Dict(d.instance => d for d in sc.devices)
    for b in compiled.devices
        d = get(lookup, b.instance.name, nothing)
        d === nothing && continue
        name = d.name
        # Concrete (the implementation is stored type-erased): the code below
        # then compiles once instead of dispatching per call at run time.
        terminals = collect(String, b.instance.implementation.terminals)::Vector{String}
        values = if all(t -> haskey(currents, "$(b.instance.name).$t"), terminals)
            [currents["$(b.instance.name).$t"] for t in terminals]
        elseif vectors isa _LazyVectors
            # Static terminal currents from the states, computed when read
            # (one pass per device shared by its terminals).
            cache = Ref{Any}(nothing)
            instance = b.instance.name
            device_columns = () -> (cache[] === nothing && (cache[] = [device_currents(compiled, instance,
                view(state, :, k)) for k in axes(state, 2)]); cache[])
            Function[() -> [col[j] for col in device_columns()] for j in eachindex(terminals)]
        else
            columns = [device_currents(compiled, b.instance.name, view(state, :, k)) for k in axes(state, 2)]
            [[col[j] for col in columns] for j in eachindex(terminals)]
        end
        branch = length(terminals) == 2 || d.id in ("behavioral", "spice.vswitch")
        selected = branch ? [(1, "")] : [(j, lowercase(t)) for (j, t) in enumerate(terminals)]
        for (j, suffix) in selected
            key = "i$(suffix)($(lowercase(name)))"
            haskey(vectors, key) && continue
            push!(names, "I$(suffix)($(uppercase(name)))")
            value = values[j]
            if value isa Function
                vectors.pending[key] = value
            else
                vectors[key] = convert(Vector{T}, value)
            end
        end
    end
    return nothing
end

"""Element currents from states (columns), with C currents `C*s*v` (`s = nothing`: DC, zero)."""
function _spice_state_currents(compiled, X::AbstractMatrix{T}, sources, s) where {T}
    currents = Dict{String,Vector{T}}()
    for b in _transient_branches(compiled)
        e = b.element
        e.kind == :K && continue
        currents[e.name] = if e.kind == :C
            s === nothing ? zeros(T, size(X, 2)) : e.value .* s .* vec(transpose(b.incidence) * X)
        elseif e.kind == :I
            convert(Vector{T}, sources[e.name])
        else
            T[_algebraic_branch_current(b, view(X, :, k)) for k in axes(X, 2)]
        end
    end
    return currents
end

"""
Lazy variant of `_spice_state_currents`: each element current is a function that
computes it from `X` when first requested, so large sweeps do not pay for
currents nobody reads.
"""
function _spice_state_currents_lazy(compiled, X::AbstractMatrix{T}, sources, s) where {T}
    currents = Dict{String,Function}()
    for b in _transient_branches(compiled)
        e = b.element
        e.kind == :K && continue
        currents[e.name] = if e.kind == :C
            () -> e.value .* s .* vec(transpose(b.incidence) * X)
        elseif e.kind == :I
            () -> convert(Vector{T}, sources[e.name])
        else
            () -> T[_algebraic_branch_current(b, view(X, :, k)) for k in axes(X, 2)]
        end
    end
    return currents
end

# --- analyses -------------------------------------------------------------------

struct _SpiceSetup
    deck::SpiceDeck
    circuit::SpiceCircuit
    compiled::Any
    scope::_SpiceScope
    options::NamedTuple
    registry::Any
    engine::Symbol
    step::Dict{String,Float64}
    overrides::NamedTuple
    instances::Any          # device instances of `circuit` (reused by the `.ic` hold circuit)
end

_spice_nonlinear(setup) = setup.compiled isa CompiledNonlinearCircuit

function _spice_guess(setup)
    isempty(setup.circuit.nodeset) && return nothing
    c = setup.compiled
    known = Set(c.unknown_names)
    guess = Dict{String,Float64}()
    for (node, value) in setup.circuit.nodeset
        key = "v:$node"
        key in known || throw(ArgumentError(".nodeset refers to unknown node '$node'"))
        guess[key] = value
    end
    return guess
end

function _spice_dc_keywords(setup)
    kw = Dict{Symbol,Any}(setup.options.dc)
    merge!(kw, Dict{Symbol,Any}(pairs(setup.overrides.dc)))
    return kw
end

function _spice_op(setup, name)
    c = setup.compiled
    if _spice_nonlinear(setup)
        op = solve_dc(c; initial=_spice_guess(setup), _spice_dc_keywords(setup)...)
        X = reshape(copy(op.state), :, 1)
        sources = Dict(k => [v] for (k, v) in op.sources)
        names, vectors = _spice_vector_set(c, setup.circuit, X, _spice_state_currents(c, X, sources, nothing))
        return AnalysisResult{Float64}(name, :op, "", Float64[], names, vectors, op, setup.step)
    end
    result = solve_dc(c)
    X = real.(result.state)
    sources = Dict(k => real.(v) for (k, v) in result.sources)
    names, vectors = _spice_vector_set(c, setup.circuit, X, _spice_state_currents(c, X, sources, nothing))
    return AnalysisResult{Float64}(name, :op, "", Float64[], names, vectors, result, setup.step)
end

function _spice_source_names(c)
    elements = c.netlist.elements
    return Dict(e.name => e for e in elements if e.kind in (:V, :I))
end

function _spice_dc(setup, card, name)
    t = card.tokens[2:end]
    kind = "lin"
    if !isempty(t) && lowercase(t[1]) in ("lin", "dec", "oct")
        kind = lowercase(t[1])
        t = t[2:end]
    end
    length(t) in (4, 8) || throw(ArgumentError(".dc syntax: .dc [lin|dec|oct] source start stop increment [source2 start2 stop2 increment2]"))
    c = setup.compiled
    sources = _spice_source_names(c)
    sweeps = Tuple{String,Vector{Float64}}[]
    for k in 1:4:length(t)
        source = lowercase(t[k])
        haskey(sources, source) || throw(ArgumentError(".dc sweeps a top-level V or I source; '$(t[k])' is not one"))
        values = _spice_sweep_values(k == 1 ? kind : "lin", (_spice_value(x, setup.scope) for x in t[k+1:k+3])...)
        push!(sweeps, (source, values))
    end
    length(sweeps) == 2 && sweeps[1][1] == sweeps[2][1] && throw(ArgumentError(".dc sweeps a source twice"))
    inner, outer = sweeps[1], length(sweeps) == 2 ? sweeps[2] : ("", [NaN])
    npoints = length(inner[2]) * length(outer[2])
    m = size(c.K, 1)
    X = zeros(m, npoints)
    point_values = Dict(e => zeros(npoints) for e in keys(sources))
    scale = zeros(npoints)
    second = zeros(npoints)
    column = 0
    if _spice_nonlinear(setup)
        previous = _spice_guess(setup)
        keywords = _spice_dc_keywords(setup)
        for o in outer[2], v in inner[2]
            column += 1
            overrides = Dict(inner[1] => v)
            isempty(outer[1]) || (overrides[outer[1]] = o)
            op = solve_dc(c; sources=overrides, initial=previous, keywords...)
            previous = op
            X[:, column] .= op.state
            for (k, value) in op.sources
                point_values[k][column] = value
            end
            scale[column], second[column] = v, o
        end
    else
        _check_circuit_references(c, Frequency([0.0]))
        cache = LinearSolveCache(; context="DC sweep")
        try
            factorize!(cache, c.K)
        catch e
            e isa CircuitSolveError || rethrow()
            throw(CircuitSolveError("DC sweep circuit is singular; check floating nodes, ideal source conflicts or DC paths"))
        end
        rhs = zeros(m)
        for o in outer[2], v in inner[2]
            column += 1
            fill!(rhs, 0.0)
            for (key, e) in sources
                value = key == inner[1] ? v : key == outer[1] ? o : e.dc
                point_values[key][column] = value
                rhs .+= c.source_stamps[key] .* value
            end
            solve!(view(X, :, column), cache, rhs)
            scale[column], second[column] = v, o
        end
    end
    names, vectors = _spice_vector_set(c, setup.circuit, X, _spice_state_currents(c, X, point_values, nothing))
    if !isempty(outer[1])
        pushfirst!(names, outer[1])
        vectors[outer[1]] = second
    end
    return AnalysisResult{Float64}(name, :dc, inner[1], scale, names, vectors, nothing, setup.step)
end

function _spice_ac_frequencies(t, scope)
    length(t) == 4 || throw(ArgumentError(".ac syntax: .ac dec|oct|lin points fstart fstop"))
    kind = lowercase(t[1])
    n = _spice_value(t[2], scope)
    f1, f2 = _spice_value(t[3], scope), _spice_value(t[4], scope)
    f1 <= f2 || throw(ArgumentError(".ac fstart must not exceed fstop"))
    if kind == "lin"
        n >= 1 && isinteger(n) || throw(ArgumentError(".ac lin needs a positive integer point count"))
        return n == 1 ? [f1] : collect(range(f1, f2; length=Int(n)))
    end
    kind in ("dec", "oct") || throw(ArgumentError(".ac sweep type must be dec, oct or lin"))
    return _spice_sweep_values(kind, f1, f2, n)
end

function _spice_ac(setup, card, name)
    frequency = Frequency(_spice_ac_frequencies(card.tokens[2:end], setup.scope))
    c = setup.compiled
    s = 2pi * im .* frequency.hz
    result, sources = if _spice_nonlinear(setup)
        op = solve_dc(c; initial=_spice_guess(setup), _spice_dc_keywords(setup)...)
        r = solve_ac(c, frequency; operating_point=op)
        r, r.sources
    else
        r = solve_ac(c, frequency)
        r, r.sources
    end
    X = result.state
    names, vectors = _spice_vector_set(c, setup.circuit, X, _spice_state_currents_lazy(c, X, sources, s))
    return AnalysisResult{ComplexF64}(name, :ac, "frequency", copy(frequency.hz), names, vectors, result, setup.step)
end

function _spice_tran_arguments(t, scope)
    uic = any(x -> lowercase(x) == "uic", t)
    args = filter(x -> lowercase(x) != "uic", t)
    for x in args
        lowercase(x) in ("startup", "steady", "nodiscard", "step", "dtmin") &&
            throw(ArgumentError(".tran option '$x' is unsupported"))
    end
    values = [_spice_value(x, scope) for x in args]
    1 <= length(values) <= 4 || throw(ArgumentError(".tran syntax: .tran tstep tstop [tstart [tmax]] [uic]"))
    tstep, tstop = length(values) == 1 ? (0.0, values[1]) : (values[1], values[2])
    tstart = length(values) >= 3 ? values[3] : 0.0
    tmax = length(values) == 4 ? values[4] : nothing
    tstop > 0 || throw(ArgumentError(".tran tstop must be positive"))
    tstep >= 0 || throw(ArgumentError(".tran tstep must be nonnegative"))
    0 <= tstart < tstop || throw(ArgumentError(".tran tstart must lie in [0, tstop)"))
    tmax === nothing || tmax > 0 || throw(ArgumentError(".tran tmax must be positive"))
    return (; tstep, tstop, tstart, tmax, uic)
end

"""Output grid: multiples of `step` up to `tstop`, plus `tstart` and `tstop`."""
function _spice_time_grid(step, tstart, tstop)
    n = floor(Int, tstop / step + 1e-9)
    n <= 50_000_000 || throw(ArgumentError(".tran has too many output points; increase tstep"))
    times = collect((0:n) .* step)
    times[end] >= tstop * (1 - 1e-12) ? (times[end] = tstop) : push!(times, tstop)
    tstart > 0 && !any(t -> abs(t - tstart) <= 1e-12 * tstop, times) && push!(times, tstart)
    return sort!(unique!(times))
end

"""Storage initial values implied by UIC or held `.ic`/element `ic=` constraints."""
function _spice_initial(setup, uic)
    sc = setup.circuit
    !uic && isempty(sc.ic) && isempty(sc.element_ic) && return nothing
    c = setup.compiled
    elements = sc.netlist === nothing ? NetlistElement[] : sc.netlist.elements
    held = if uic
        nothing
    else
        _spice_held_state(setup, elements)
    end
    value_of(name, default) = held === nothing ? default : get(held, name, default)
    node_voltage(node) = node == "0" ? 0.0 : value_of("v:$node", get(sc.ic, node, 0.0))
    if c isa LinearCircuit
        initial = Dict{String,Float64}()
        present = Set(e.name for e in c.netlist.elements)
        for e in elements
            e.name in present || continue
            if e.kind == :C
                initial[e.name] = get(sc.element_ic, e.name, node_voltage(e.positive) - node_voltage(e.negative))
            elseif e.kind == :L
                initial[e.name] = get(sc.element_ic, e.name, value_of("i:$(e.name)", 0.0))
            end
        end
        return initial
    end
    x = zeros(length(c.unknown_names))
    for (k, name) in enumerate(c.unknown_names)
        if startswith(name, "v:")
            x[k] = node_voltage(name[3:end])
        else
            element = startswith(name, "i:") ? name[3:end] : ""
            x[k] = get(sc.element_ic, element, value_of(name, 0.0))
        end
    end
    storage = c.storage * x
    initial = Dict{String,Float64}(name => storage[k] for (k, name) in enumerate(c.storage_names))
    for e in elements
        e.kind in (:C, :L) && haskey(sc.element_ic, e.name) && (initial[e.name] = sc.element_ic[e.name])
    end
    return initial
end

"""DC solution with `.ic` nodes and `ic=` capacitors/inductors held (SPICE without UIC)."""
function _spice_held_state(setup, elements)
    sc = setup.circuit
    held = NetlistElement[]
    for e in elements
        if e.kind == :C && haskey(sc.element_ic, e.name)
            push!(held, NetlistElement("v#ic#$(e.name)", :V, e.positive, e.negative; dc=sc.element_ic[e.name]))
        elseif e.kind == :L && haskey(sc.element_ic, e.name)
            push!(held, NetlistElement("i#ic#$(e.name)", :I, e.positive, e.negative; dc=sc.element_ic[e.name]))
        else
            push!(held, e)
        end
    end
    for (node, value) in sort!(collect(sc.ic))
        push!(held, NetlistElement("v#ic#$node", :V, node, "0"; dc=value))
    end
    # Sources take their value at t = 0 (waveforms included), as in the transient OP.
    held = [e.kind in (:V, :I) && e.waveform !== nothing ?
        NetlistElement(e.name, e.kind, e.positive, e.negative; dc=e.waveform(0.0), ac=e.ac) : e for e in held]
    circuit = SpiceCircuit(sc.title, Netlist(held; title=sc.title), sc.devices, sc.parameters,
        Dict{String,Float64}(), Dict{String,Float64}(), sc.nodeset)
    compiled = _spice_compile(circuit, setup.registry,
        setup.compiled isa CompiledNonlinearCircuit ? :nonlinear : :linear, setup.instances)
    values = Dict{String,Float64}()
    if compiled isa LinearCircuit
        x = real.(vec(solve_dc(compiled).state))
        for (k, node) in enumerate(compiled.nodes)
            values["v:$node"] = x[k]
        end
        for (k, branch) in enumerate(compiled.branches)
            values["i:$branch"] = x[length(compiled.nodes) + k]
        end
    else
        op = solve_dc(compiled; initial=_spice_guess(setup), _spice_dc_keywords(setup)...)
        for (k, name) in enumerate(compiled.unknown_names)
            values[name] = op.state[k]
        end
    end
    return values
end

function _spice_tran(setup, card, name)
    a = _spice_tran_arguments(card.tokens[2:end], setup.scope)
    c = setup.compiled
    overrides = Dict{Symbol,Any}(pairs(setup.overrides.tran))
    output_step = a.tstep > 0 ? a.tstep : a.tstop / 1000
    times = _spice_time_grid(output_step, a.tstart, a.tstop)
    method = pop!(overrides, :method, something(setup.options.method, :trapezoidal))
    maxstep = pop!(overrides, :maxstep, something(setup.options.maxstep, a.tmax, Some(nothing)))
    initial = pop!(overrides, :initial, _spice_initial(setup, a.uic))
    # A restricting `.save` (no `.meas`): the engines keep only the saved
    # outputs (currents of saved elements/devices; projection screening).
    save = _spice_td_save(setup)
    selection = save === nothing ? (;) : (; save)
    result = if _spice_nonlinear(setup)
        keywords = merge(Dict{Symbol,Any}(pairs(selection)), Dict{Symbol,Any}(setup.options.tran), overrides)
        # SPICE-like step floor: picosecond junction modes must not hit the solver's
        # default minstep (1e-9 * maxstep) on millisecond decks.
        haskey(keywords, :minstep) || (keywords[:minstep] = 1e-14 * a.tstop)
        guess = _spice_guess(setup)
        guess === nothing || (keywords[:guess] = guess)
        solve_transient(c, times; method, maxstep, initial, keywords...)
    else
        method in (:trapezoidal, :backward_euler) || throw(ArgumentError(
            "the linear engine integrates with trap/euler; use engine=:nonlinear for method $(method)"))
        extra = setdiff(keys(setup.options.tran), (:maxiter,))
        isempty(extra) || throw(ArgumentError(
            "the linear engine is not tolerance controlled ($(join(extra, ", ")) have no effect); " *
            "refine tstep/tmax or use engine=:nonlinear"))
        solve_transient(c, times; method, maxstep, initial, selection..., overrides...)
    end
    keep = findall(t -> t >= a.tstart * (1 - 1e-12), result.time)
    X = length(keep) == length(result.time) ? result.state : result.state[:, keep]
    # Lazy: a current (and the rates it needs) is computed only when its vector
    # is read (`.save`, `.meas`, result access; all of them without `.save`).
    currents = Dict{String,Any}(k => (() -> result.currents[k][keep]) for k in keys(result.currents))
    names, vectors = _spice_vector_set(c, setup.circuit, X, currents; lazy=true)
    return AnalysisResult{Float64}(name, :tran, "time", result.time[keep], names, vectors, result, setup.step)
end

# Engine selection (`save` selectors with device instance names) behind the
# vectors a restricting `.save`/`save` keeps; `nothing` (everything) without
# one, with `all`, with `.meas` (which may read any vector) or for a vector
# that cannot be resolved.
function _spice_td_save(setup)
    saved = setup.overrides.saved::Vector{String}
    (isempty(saved) || "all" in saved || !isempty(_spice_measures(setup.deck))) && return nothing
    return _spice_td_selectors(saved, setup.compiled, setup)
end

# Behind a function barrier: specialized on the compiled circuit's type.
function _spice_td_selectors(saved::Vector{String}, c, setup)
    nodes = Set(lowercase.(c.nodes))
    elements = Set(lowercase(e.name) for e in c.netlist.elements)
    devices = Dict(lowercase(d.name) => d.instance for d in setup.circuit.devices)
    selectors = Any[]
    for v in saved
        v in (":nodes", ":currents", ":derivatives", ":energy") && (push!(selectors, Symbol(v[2:end])); continue)
        m = match(r"^([a-z]+)\((.*)\)$", v)
        m === nothing && return nothing
        args = split(m[2], ',')
        if m[1] == "v"
            all(n -> n == "0" || n in nodes, args) || return nothing
            push!(selectors, "V(" * join(args, ",") * ")")
        elseif startswith(m[1], "i") && length(args) == 1 && args[1] in elements
            push!(selectors, "I(" * args[1] * ")")
        elseif startswith(m[1], "i") && length(args) == 1 && haskey(devices, args[1])
            push!(selectors, "I(" * devices[args[1]] * ")")
        else
            return nothing
        end
    end
    return selectors
end

# `OutputSelection` of `.save`-style keys (entries that do not parse, e.g.
# `.save` tokens without a vector, are skipped as `.save` skips them).
function _spice_output_selection(saved)
    "all" in saved && return OutputSelection(:all)
    items = Any[]
    for v in saved
        if startswith(v, ":")
            push!(items, Symbol(v[2:end]))
        else
            try
                OutputSelection([v])
                push!(items, v)
            catch err
                err isa ArgumentError || rethrow()
            end
        end
    end
    return OutputSelection(items)
end

# Selection for `optimize`: the saved vectors plus those referenced by `.meas`,
# mapped to circuit names (SPICE device names → model instances); selectors that
# match nothing are ignored, as for `.save`.
function _spice_optimize_selection(saved, deck, sc, compiled)
    "all" in saved && return OutputSelection(:all)
    keys = copy(saved)
    for card in deck.cards
        _spice_directive(card.tokens) in (".meas", ".measure") || continue
        for m in eachmatch(r"\b([vi][a-z]*)\s*\(([^()]*)\)"i, join(card.tokens, " "))
            push!(keys, lowercase(m[1]) * "(" * lowercase(replace(m[2], r"\s+" => "")) * ")")
        end
    end
    nodes = Set(compiled.nodes)
    elements = Set(e.name for e in compiled.netlist.elements)
    devices = Dict(lowercase(d.name) => lowercase(d.instance) for d in sc.devices)
    instances = compiled isa CompiledNonlinearCircuit ?
        Set(lowercase(b.instance.name) for b in vcat(compiled.devices, compiled.blocks)) : Set{String}()
    items = Any[]
    for key in keys
        if startswith(key, ":")
            push!(items, Symbol(key[2:end]))
            continue
        end
        m = match(r"^([a-z]+)\((.*)\)$", key)
        m === nothing && continue
        kind, args = m[1], split(m[2], ',')
        if kind == "v"
            all(a -> a == "0" || a in nodes, args) || continue
            push!(items, "V(" * join(args, ",") * ")")
        elseif startswith(kind, "i") && length(args) == 1
            name = String(args[1])
            name in elements || name in instances || (name = get(devices, name, name))
            name in elements || name in instances || continue
            push!(items, "I($name)")
        end
    end
    return OutputSelection(items)
end

# `.save`-style vector keys of an `OutputSelection` (classes as `:nodes`, ...).
function _spice_saved(s)
    s.all && return ["all"]
    saved = String[]
    for (p, n) in s.voltages
        push!(saved, n == "0" ? "v($p)" : "v($p,$n)")
    end
    for (prefix, name) in s.currents
        push!(saved, "$prefix($name)")
    end
    append!(saved, string.(":", s.classes))
    return saved
end

const _SPICE_ANALYSES = Dict(".op" => :op, ".dc" => :dc, ".ac" => :ac, ".tran" => :tran)
const _SPICE_CONTROL = Set([".options", ".option", ".opt", ".opts", ".ic", ".nodeset", ".step",
    ".meas", ".measure", ".save", ".probe", ".print", ".plot", ".port", ".backanno", ".temp", ".end"])

function _spice_check_directives(deck)
    for card in deck.cards
        d = _spice_directive(card.tokens)
        startswith(d, ".") || continue
        haskey(_SPICE_ANALYSES, d) || d in _SPICE_CONTROL ||
            throw(_spice_error(card, "unsupported directive $(card.tokens[1])"))
        d == ".temp" && _spice_located(card) do
            length(card.tokens) == 2 && _spice_value(card.tokens[2], _SpiceScope()) == 27 ||
                throw(ArgumentError(".temp supports only 27 °C (no temperature scaling)"))
        end
    end
end

function _spice_save(deck)
    saved = String[]
    for card in deck.cards
        _spice_directive(card.tokens) in (".save", ".probe", ".print", ".plot") || continue
        # One binding (not reassigned): the closure below captures it unboxed.
        text = replace(join(card.tokens[2:end], " "), r"(?i)^\s*(tran|ac|dc|op)\b" => "")
        _spice_located(card) do
            for m in eachmatch(r"(?i)\b([vi])\s*\(\s*([^()]*?)\s*\)|(\S+)", text)
                if m.captures[1] !== nothing
                    args = [strip(x) for x in split(m.captures[2], ' ') if !isempty(strip(x))]
                    push!(saved, lowercase(m.captures[1]) * "(" * join(lowercase.(args), ",") * ")")
                elseif lowercase(m.captures[3]) == "all"
                    push!(saved, "all")
                else
                    push!(saved, "v(" * _node_name(m.captures[3]) * ")")
                end
            end
        end
    end
    return saved
end

function _spice_apply_save(r::AnalysisResult{T}, saved) where {T}
    (isempty(saved) || "all" in saved) && return r
    # Output classes of an `OutputSelection`.
    ":nodes" in saved && (saved = vcat(saved, sort!([k for k in keys(r.vectors) if startswith(k, "v(")])))
    ":currents" in saved && (saved = vcat(saved, sort!([k for k in keys(r.vectors) if startswith(k, "i")])))
    names, vectors = String[], Dict{String,Vector{T}}()
    for key in saved
        haskey(r.vectors, key) || continue
        index = findfirst(n -> lowercase(replace(n, r"\s+" => "")) == key, r.names)
        push!(names, index === nothing ? key : r.names[index])
        vectors[key] = r.vectors[key]
    end
    # Keep sweep companion vectors (nested .dc).
    for n in r.names
        k = lowercase(n)
        !occursin('(', k) && haskey(r.vectors, k) && !haskey(vectors, k) && (pushfirst!(names, n); vectors[k] = r.vectors[k])
    end
    return AnalysisResult{T}(r.name, r.kind, r.scale_name, r.scale, names, vectors, r.solution, r.step)
end

"""
    run_netlist(path_or_text; parameters=Dict(), registry=nothing, engine=:auto,
                dc=(;), tran=(;)) -> NetlistRun

Parse (`read_spice`/`parse_spice`), elaborate and simulate a SPICE deck,
executing `.op`, `.dc`, `.ac` and `.tran` in deck order for every `.step` point,
then evaluating `.meas`. Linear decks use the exact linear engines (`solve_dc`,
`solve_ac`, fixed-grid `solve_transient` with steps at the `.tran` output step,
bounded by `tmax`); decks with devices, or `engine=:nonlinear`, use the nonlinear
DC/AC and adaptive TD solvers with `.options` tolerances. `parameters` override
`.param` values; `dc`/`tran` keyword tuples override solver settings (e.g.
`tran=(; reltol=1e-6)`). Results are named `op`, `dc`, `ac`, `tran` (`tran2`, ...
for repeats); see `NetlistRun` and `AnalysisResult`.
Named/vector `xtol_abs`, `signal_magnitudes` and `tolerance_fraction` in `dc`
or `tran`, and `residual_abstol` in `tran`, select the nonlinear engine when
`engine=:auto`, including for otherwise linear decks.
`save` ([`OutputSelection`](@ref): `:all` = the deck's `.save`, or LTspice's
save-everything without one; or a vector of selectors `"V(n)"`, `"V(a,b)"`,
`"I(R1)"`, `"Ic(Q1)"`, and `:nodes`, `:currents`, ...) replaces the deck's
`.save`; as with `.save`, selectors that match no vector are ignored. The
selection is passed to the TD engines (unless the deck has `.meas`), which
then keep only the selected currents.

`optimize` (`:none` default, `:exact`, `:reduced`) optimizes each compiled
circuit for the saved vectors and the vectors referenced by `.meas`
([`optimize_for_selection`](@ref), [Output selection](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/reduction/#Output-selection)): `:exact`
removes what cannot influence them and simplifies exactly; `:reduced` also
replaces unobserved linear subnetworks by PRIMA blocks validated to
`tolerance` (relative, default 1e-3, or a `ReductionOptions`) over `bandwidth`
Hz (required). Saved vectors keep their names; vectors of removed quantities
are absent (as for unsaved ones). Without a selection (`save=:all` and no
`.save`) nothing is optimized.
"""
function run_netlist(source::Union{AbstractString,SpiceDeck}; parameters=Dict(), registry=nothing,
                     engine::Symbol=:auto, dc=NamedTuple(), tran=NamedTuple(), save=:all,
                     optimize::Symbol=:none, tolerance=nothing, bandwidth=nothing)
    optimize in _OUTPUT_OPTIMIZE_LEVELS ||
        throw(ArgumentError("optimize must be one of $(join(string.(":", _OUTPUT_OPTIMIZE_LEVELS), ", "))"))
    optimize === :reduced && !(tolerance isa ReductionOptions) && bandwidth === nothing &&
        throw(ArgumentError("optimize=:reduced needs a validation band: pass bandwidth=<Hz> (and tolerance=<rtol>) " *
            "or tolerance=ReductionOptions(rtol=..., bandwidth=...)"))
    deck = source isa SpiceDeck ? source : _spice_deck(source)
    _spice_check_directives(deck)
    base_scope = _spice_global_scope(deck, parameters)
    points = _spice_steps(deck, base_scope)
    analyses = [card for card in deck.cards if haskey(_SPICE_ANALYSES, _spice_directive(card.tokens))]
    isempty(analyses) && throw(ArgumentError("deck has no analysis directive (.op, .dc, .ac or .tran)"))
    measures = _spice_measures(deck)
    # Output selection: `save` (an `OutputSelection`) replaces the deck's `.save`.
    saved = save === :all ? _spice_save(deck) : _spice_saved(OutputSelection(save))
    results = AnalysisResult[]
    steps = Dict{String,Float64}[]
    measurements = Dict{String,Vector{Any}}(m.name => Any[] for m in measures)
    errors = Dict{String,Vector{String}}(m.name => String[] for m in measures)
    first_circuit, first_compiled = nothing, nothing
    registry = registry === nothing ? _default_model_catalog() : registry
    engine in (:auto, :linear, :nonlinear) || throw(ArgumentError("engine must be :auto, :linear or :nonlinear"))
    deck_options = _spice_options_cards(deck, base_scope)
    signal_tolerance_keys = (:xtol_abs, :signal_magnitudes, :tolerance_fraction)
    tolerance_keys = (:reltol, :abstol, :vntol, :chgtol, :trtol, :adaptive,
        signal_tolerance_keys..., :residual_abstol)
    if engine == :auto && (!(something(get(tran, :method, nothing), deck_options.method, :trapezoidal) in
            (:trapezoidal, :backward_euler)) || any(k -> haskey(deck_options.tran, k), tolerance_keys) ||
            any(k -> haskey(tran, k), tolerance_keys) ||
            any(k -> haskey(dc, k), signal_tolerance_keys))
        # Tolerance-controlled or BDF integration is only available in the adaptive engine.
        engine = :nonlinear
    end
    for (step_parameters, step_sources) in points
        merged = merge(Dict{String,Any}(lowercase(string(k)) => v for (k, v) in parameters), step_parameters)
        sc = spice_circuit(deck; parameters=merged, sources=step_sources)
        # `.options gmin` also sets the junction GMIN of
        # SPICE devices whose model card does not set it (SPICE semantics).
        haskey(deck_options.dc, :gmin_min) && _spice_device_gmin!(sc.devices, deck_options.dc[:gmin_min], registry)
        instances = !isempty(sc.devices) && engine != :linear ? _spice_instances(registry, sc) : nothing
        compiled = _spice_compile(sc, registry, engine, instances)
        # Output-driven optimization of the compiled circuit for the saved and
        # measured vectors (`optimize_for_selection`); vector names are unchanged.
        if optimize !== :none
            selection = _spice_optimize_selection(saved, deck, sc, compiled)
            compiled, _ = _output_optimize(compiled, selection, optimize; tolerance, bandwidth,
                pin_nodes=collect(union(keys(sc.ic), keys(sc.nodeset))), pin_elements=collect(keys(sc.element_ic)))
        end
        scope = _spice_global_scope(deck, merged)
        step = merge(Dict{String,Float64}(step_parameters), step_sources)
        setup = _SpiceSetup(deck, sc, compiled, scope, _spice_options_cards(deck, scope), registry, engine,
            step, (; dc, tran, saved), instances)
        if first_circuit === nothing
            first_circuit, first_compiled = sc, compiled
        end
        push!(steps, step)
        counts = Dict{Symbol,Int}()
        step_results = AnalysisResult[]
        for card in analyses
            kind = _SPICE_ANALYSES[_spice_directive(card.tokens)]
            counts[kind] = get(counts, kind, 0) + 1
            name = counts[kind] == 1 ? string(kind) : "$(kind)$(counts[kind])"
                result = _spice_located(card) do
                if kind == :op
                    length(card.tokens) == 1 || throw(ArgumentError(".op takes no arguments"))
                    _spice_op(setup, name)
                elseif kind == :dc
                    _spice_dc(setup, card, name)
                elseif kind == :ac
                    _spice_ac(setup, card, name)
                else
                    _spice_tran(setup, card, name)
                end
            end
            push!(step_results, result)
        end
        values = _spice_evaluate_measures(measures, step_results, scope)
        for m in measures
            value, message = values[m.name]
            push!(measurements[m.name], value)
            push!(errors[m.name], message)
        end
        append!(results, AnalysisResult[_spice_apply_save(r, saved) for r in step_results])
    end
    return NetlistRun(deck.title, deck, first_circuit, first_compiled, steps, results, measurements, errors)
end
