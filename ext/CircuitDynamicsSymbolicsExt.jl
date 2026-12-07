module CircuitDynamicsSymbolicsExt

using CircuitDynamics
using Symbolics
using LinearAlgebra

function scalar_symbol(value, label)
    value isa Num || throw(ArgumentError("$label must be a scalar Symbolics variable"))
    variables = Symbolics.get_variables(value)
    length(variables) == 1 && isequal(Num(only(variables)), value) ||
        throw(ArgumentError("$label must be a scalar variable, not an expression"))
    return value
end

function symbolic_circuit(input; parameters=Dict())
    circuit = CircuitDynamics._linear_snapshot(input)
    passives = filter(e -> e.kind in (:R, :L, :C), circuit.netlist.elements)
    mapping = CircuitDynamics._transient_overrides(parameters, [e.name for e in passives], "parameter")
    symbols = Dict{String,Num}(name => scalar_symbol(value, "parameter $name") for (name, value) in mapping)
    length(unique(collect(values(symbols)))) == length(symbols) ||
        throw(ArgumentError("each mapped element must use a distinct parameter symbol"))
    defaults = Dict{String,Float64}(e.name => e.value for e in passives if haskey(symbols, e.name))
    m = size(circuit.K, 1)
    K, E = Num.(zeros(Int, m, m)), Num.(zeros(Int, m, m))
    for element in circuit.netlist.elements
        a = Int.(CircuitDynamics._incidence(circuit.nodes, element.positive, element.negative, m))
        value = get(symbols, element.name, Num(element.value))
        if element.kind == :R
            K .+= (a * transpose(a)) ./ value
        elseif element.kind == :C
            E .+= value .* (a * transpose(a))
        elseif element.kind in (:L, :V)
            row = length(circuit.nodes) + findfirst(==(element.name), circuit.branches)
            K[:, row] .+= a
            K[row, :] .+= a
            element.kind == :L && (E[row, row] = -value)
        end
    end
    names = [e.name for e in circuit.netlist.elements if e.kind in (:V, :I)]
    B = Num.(isempty(names) ? zeros(Int, m, 0) :
        hcat([Int.(circuit.source_stamps[name]) for name in names]...))
    return SymbolicCircuit(circuit, K, E, B, names, symbols, defaults)
end

function limit(value, name, maximum)
    value isa Integer && !(value isa Bool) && 0 < value <= maximum ||
        throw(ArgumentError("$name must be an integer between 1 and $maximum"))
    return Int(value)
end

mutable struct ExpressionBudget
    operations::Int
    max_operations::Int
    max_chars::Int
end

function checked(expression, budget; operation=true)
    budget.operations += operation
    budget.operations <= budget.max_operations ||
        throw(ArgumentError("symbolic response exceeded max_operations; select fewer inputs or a smaller circuit"))
    length(string(expression)) <= budget.max_chars ||
        throw(ArgumentError("symbolic response exceeded max_expression_chars"))
    return expression
end

symbolic_zero(expression) = iszero(Symbolics.simplify(expression))

function selected_solve(A, B, budget)
    A, B = copy(A), copy(B)
    n, inputs = size(B)
    conditions = Num[]
    for k in 1:n
        candidates = [row for row in k:n if !symbolic_zero(A[row, k])]
        isempty(candidates) && throw(CircuitDynamics.CircuitSolveError("symbolic descriptor is singular"))
        numeric_row = findfirst(row -> isempty(Symbolics.get_variables(A[row, k])), candidates)
        row = numeric_row === nothing ? first(candidates) : candidates[numeric_row]
        if row != k
            A[k, :], A[row, :] = copy(A[row, :]), copy(A[k, :])
            B[k, :], B[row, :] = copy(B[row, :]), copy(B[k, :])
        end
        pivot = checked(Symbolics.simplify(A[k, k]), budget; operation=false)
        push!(conditions, pivot)
        for row in (k + 1):n
            symbolic_zero(A[row, k]) && continue
            factor = checked(A[row, k] / pivot, budget)
            A[row, k] = 0
            for column in (k + 1):n
                A[row, column] = checked(A[row, column] - factor * A[k, column], budget)
            end
            for column in 1:inputs
                B[row, column] = checked(B[row, column] - factor * B[k, column], budget)
            end
        end
    end
    X = Num.(zeros(Int, n, inputs))
    for column in 1:inputs, row in n:-1:1
        value = B[row, column]
        for k in (row + 1):n
            value = checked(value - A[row, k] * X[k, column], budget)
        end
        X[row, column] = checked(Symbolics.simplify(value / A[row, row]), budget)
    end
    return X, conditions
end

function output_spec(circuit, output)
    output isa Tuple && !isempty(output) || throw(ArgumentError(
        "outputs must contain (:voltage, positive[, negative]) or (:current, element) tuples"))
    if output[1] == :voltage && length(output) in (2, 3)
        positive = CircuitDynamics._node_name(string(output[2]))
        negative = length(output) == 3 ? CircuitDynamics._node_name(string(output[3])) : "0"
        CircuitDynamics._incidence(circuit.nodes, positive, negative, size(circuit.K, 1))
        return (:voltage, positive, negative)
    elseif output[1] == :current && length(output) == 2
        name = lowercase(string(output[2]))
        any(e -> e.name == name, circuit.netlist.elements) ||
            throw(ArgumentError("unknown current-output element '$name'"))
        return (:current, name)
    end
    throw(ArgumentError("unsupported symbolic output $output"))
end

function symbolic_response(model; outputs, inputs=model.source_names, s=nothing,
                           max_unknowns=12, max_operations=10000,
                           max_expression_chars=50000)
    unknown_limit = limit(max_unknowns, "max_unknowns", 32)
    budget = ExpressionBudget(0, limit(max_operations, "max_operations", 1_000_000),
        limit(max_expression_chars, "max_expression_chars", 1_000_000))
    n = size(model.K, 1)
    n <= unknown_limit || throw(ArgumentError("circuit exceeds max_unknowns=$unknown_limit"))
    inputs isa AbstractVector || inputs isa Tuple || throw(ArgumentError("inputs must be source names"))
    names = lowercase.(string.(collect(inputs)))
    !isempty(names) && length(unique(names)) == length(names) ||
        throw(ArgumentError("select at least one input with no duplicate source names"))
    all(name -> name in model.source_names, names) || throw(ArgumentError("unknown independent source input"))
    outputs isa AbstractVector || outputs isa Tuple || throw(ArgumentError("outputs must be a collection"))
    specs = Tuple[output_spec(model.circuit, output) for output in outputs]
    !isempty(specs) || throw(ArgumentError("select at least one output"))
    n * length(names) * length(specs) <= budget.max_operations ||
        throw(ArgumentError("selected response exceeds max_operations"))
    laplace = s === nothing ? Num(Symbolics.variable(:s)) : scalar_symbol(s, "s")
    any(value -> isequal(value, laplace), values(model.parameters)) &&
        throw(ArgumentError("Laplace variable cannot also be an element parameter"))
    CircuitDynamics._check_circuit_reference(model.circuit, 1.0)
    columns = [findfirst(==(name), model.source_names) for name in names]
    A = model.K .+ laplace .* model.E
    for expression in A
        checked(expression, budget; operation=false)
    end
    X, conditions = selected_solve(A, model.B[:, columns], budget)
    expressions = Num.(zeros(Int, length(specs), length(names)))
    for (row, output) in enumerate(specs)
        if output[1] == :voltage
            a = CircuitDynamics._incidence(model.circuit.nodes, output[2], output[3], n)
            expressions[row, :] .= vec(transpose(Int.(a)) * X)
        else
            name = output[2]
            element = only(filter(e -> e.name == name, model.circuit.netlist.elements))
            if element.kind in (:L, :V)
                index = length(model.circuit.nodes) + findfirst(==(name), model.circuit.branches)
                expressions[row, :] .= X[index, :]
            elseif element.kind == :I
                expressions[row, :] .= Num.(names .== name)
            else
                a = Int.(CircuitDynamics._incidence(model.circuit.nodes, element.positive, element.negative, n))
                value = get(model.parameters, name, Num(element.value))
                scale = element.kind == :R ? 1 / value : laplace * value
                expressions[row, :] .= scale .* vec(transpose(a) * X)
            end
        end
    end
    for i in eachindex(expressions)
        expressions[i] = checked(Symbolics.simplify(expressions[i]), budget)
    end
    parameter_names = sort!(collect(keys(model.parameters)))
    parameters = [model.parameters[name] for name in parameter_names]
    evaluator = first(Symbolics.build_function(expressions, laplace, parameters; expression=Val{false}))
    return SymbolicResponse(model, expressions, laplace, specs, names, conditions,
        parameter_names, evaluator)
end

function parameter_values(response, overrides)
    model = response.descriptor
    normalized = CircuitDynamics._transient_overrides(overrides, response.parameter_names, "parameter")
    values = Dict(name => CircuitDynamics._transient_real(get(normalized, name, model.defaults[name]),
        "parameter $name"; minimum=0, strict=true) for name in response.parameter_names)
    substitutions = Dict(model.parameters[name] => value for (name, value) in values)
    numeric(expression) = Float64(Symbolics.unwrap_const(Symbolics.unwrap(
        Symbolics.substitute(expression, substitutions))))
    return [values[name] for name in response.parameter_names], numeric.(model.K), numeric.(model.E)
end

function evaluate_symbolic(response, s::Number; parameters=Dict())
    isfinite(s) || throw(ArgumentError("Laplace value must be finite"))
    values, K, E = parameter_values(response, parameters)
    CircuitDynamics._check_circuit_reference(response.descriptor.circuit, iszero(s) ? 0.0 : 1.0)
    matrix = K .+ s .* E
    all(isfinite, matrix) || throw(ArgumentError("symbolic descriptor evaluation overflowed"))
    CircuitDynamics._circuit_factor(matrix, s, "symbolic response")
    result = ComplexF64.(response.evaluator(s, values))
    all(isfinite, result) || throw(CircuitDynamics.CircuitSolveError(
        "symbolic expression is nonfinite at s=$s; a pole or elimination condition may be violated"))
    return result
end

function evaluate_symbolic(response, frequency::Frequency; parameters=Dict())
    result = Array{ComplexF64}(undef, length(response.outputs), length(response.inputs), length(frequency))
    for (column, hz) in enumerate(frequency.hz)
        result[:, :, column] .= evaluate_symbolic(response, 2pi * im * hz; parameters)
    end
    return result
end

evaluate_symbolic(response, value; kwargs...) =
    throw(ArgumentError("evaluation requires a finite Laplace number or Frequency"))

end
