export @poly

_poly_has_variable(expression, variable::Symbol) =
    expression == variable || (expression isa Expr &&
        any(arg -> _poly_has_variable(arg, variable), expression.args))

function _poly_product(left, right)
    left === 1 && return right
    right === 1 && return left
    return Expr(:call, :*, left, right)
end

function _poly_monomial(expression, variable::Symbol)
    expression == variable && return (1, 1)
    !_poly_has_variable(expression, variable) && return (0, expression)
    expression isa Expr && expression.head == :call ||
        throw(ArgumentError("@poly requires explicit monomials in $variable"))
    operator, arguments = first(expression.args), expression.args[2:end]
    if operator == :^ && length(arguments) == 2 && arguments[1] == variable
        degree = arguments[2]
        degree isa Integer && !(degree isa Bool) && 0 <= degree <= 15 ||
            throw(ArgumentError("@poly powers must be literal integers from 0 through 15"))
        return (Int(degree), 1)
    elseif operator == :*
        count(arg -> _poly_has_variable(arg, variable), arguments) == 1 ||
            throw(ArgumentError("@poly requires powers such as $variable^3, not products of variable-dependent expressions"))
        degree, coefficient = 0, 1
        for argument in arguments
            power, factor = _poly_monomial(argument, variable)
            degree += power
            coefficient = _poly_product(coefficient, factor)
        end
        return (degree, coefficient)
    elseif operator == :/ && length(arguments) == 2
        !_poly_has_variable(arguments[2], variable) ||
            throw(ArgumentError("@poly denominators must not depend on $variable"))
        degree, coefficient = _poly_monomial(arguments[1], variable)
        return (degree, Expr(:call, :/, coefficient, arguments[2]))
    elseif operator in (:+, :-) && length(arguments) == 1
        degree, coefficient = _poly_monomial(only(arguments), variable)
        return (degree, operator == :+ ? coefficient : Expr(:call, :-, coefficient))
    end
    throw(ArgumentError("@poly supports sums of coefficient*$variable^n terms, not $expression"))
end

function _poly_collect_terms!(terms, expression, variable::Symbol, negative=false)
    if _poly_has_variable(expression, variable) && expression isa Expr &&
            expression.head == :call && first(expression.args) in (:+, :-)
        operator, arguments = first(expression.args), expression.args[2:end]
        isempty(arguments) && throw(ArgumentError("@poly requires an operand"))
        for (index, argument) in enumerate(arguments)
            negate = operator == :- && (length(arguments) == 1 || index > 1)
            _poly_collect_terms!(terms, argument, variable, xor(negative, negate))
        end
    else
        degree, coefficient = _poly_monomial(expression, variable)
        push!(terms[degree+1], negative ? Expr(:call, :-, coefficient) : coefficient)
    end
    return terms
end

const _POLY_INPUT_VARIABLES = (voltage=:v, current=:i)

function _poly_backend(mapping)
    mapping isa Expr && mapping.head == :call && length(mapping.args) == 3 &&
        mapping.args[1] == :(=>) ||
        throw(ArgumentError("@poly requires an explicit input => output mapping, such as :voltage => :charge"))
    input, output = mapping.args[2:3]
    input isa QuoteNode && input.value isa Symbol &&
        output isa QuoteNode && output.value isa Symbol ||
        throw(ArgumentError("@poly input and output quantities must be literal symbols"))
    input.value == :voltage && output.value in (:current, :charge) ||
        throw(ArgumentError("@poly mapping $(input.value) => $(output.value) is unsupported; supported mappings are :voltage => :current and :voltage => :charge"))
    return (; constructor=GlobalRef(@__MODULE__, :VoltagePolynomial),
        input=input.value, output=output.value, scale_keyword=:voltage_scale,
        variable=getproperty(_POLY_INPUT_VARIABLES, input.value))
end

"""
    @poly (:voltage => :charge, v) C*v + (alpha/3)*v^3
    @poly (:voltage => :current, v, input_scale=Vs) (G*Vs)*v
    @poly(:voltage => :charge, v, C*v + (alpha/3)*v^3)

Specify the input and output quantities with literal symbols. Currently supports
`:voltage => :current` and `:voltage => :charge`; other mappings are rejected at
macro expansion until their numerical backends exist.

Expand an explicit polynomial in the placeholder `v = input/input_scale`
directly to the selected constructor with a coefficient tuple. For the supported
voltage-input mappings this is
`VoltagePolynomial(output, (constant, linear, ...); voltage_scale=input_scale)`.
The input scale is positive, in volts, and defaults to 1 V. Coefficients have
the output units: amperes for current or coulombs for charge.
Coefficients are ordinary caller-scope Julia expressions, evaluated at
construction, not callbacks. The placeholder is never read or bound.
The conventional placeholder is `v` for voltage input and `i` for future current
input. Other bare symbols remain valid but produce a warning at macro expansion,
not during construction or numerical evaluation.

Supports sums, subtraction, scalar multiplication/division, and literal powers
of the placeholder from 0 through 15. Write `b*v`, not `bv`. Products of
variable-dependent expressions, powers of sums, and variable-dependent calls
or denominators are not supported. Coefficient arithmetic uses normal Julia
operations; a unit-tagged coefficient can be written `SIValue(C, :coulomb)*v`.

The existing constructor still enforces nonnegative odd-power coefficients and
a positive linear charge coefficient. This syntax does not broaden that subset.
There is no runtime expression tree, symbolic dependency, or new solver kernel.
Julia requires a space before a tuple header when the body follows it; otherwise
put all three arguments inside the macro's parentheses.
"""
macro poly(arguments...)
    if length(arguments) == 2 && arguments[1] isa Expr &&
            arguments[1].head == :tuple
        header, body = arguments
        length(header.args) in (2, 3) ||
            throw(ArgumentError("@poly header must contain mapping, variable, and optionally input_scale"))
        mapping, variable = header.args[1:2]
        option = length(header.args) == 3 ? header.args[3] : nothing
    elseif length(arguments) in (3, 4)
        mapping, variable, body = arguments[1:3]
        option = length(arguments) == 4 ? arguments[4] : nothing
    else
        throw(ArgumentError("use @poly (:voltage => :charge, v) C*v or @poly(:voltage => :charge, v, C*v)"))
    end
    backend = _poly_backend(mapping)
    variable isa Symbol || throw(ArgumentError("@poly variable must be a bare symbol"))
    if option !== nothing
        option isa Expr && option.head == :(=) && length(option.args) == 2 &&
            option.args[1] == :input_scale ||
            throw(ArgumentError("@poly only accepts the input_scale=... option"))
    end
    if variable != backend.variable
        @warn "@poly conventional placeholder for $(backend.input) is $(backend.variable); using $variable instead" _file=string(__source__.file) _line=__source__.line
    end
    terms = _poly_collect_terms!([Any[] for _ in 0:15], body, variable)
    degree = findlast(term -> !isempty(term), terms)
    coefficients = [isempty(term) ? 0 : length(term) == 1 ? only(term) :
        Expr(:call, :+, term...) for term in terms[1:degree]]
    call = Expr(:call, backend.constructor)
    option === nothing || push!(call.args,
        Expr(:parameters, Expr(:kw, backend.scale_keyword, esc(option.args[2]))))
    push!(call.args, QuoteNode(backend.output), Expr(:tuple, esc.(coefficients)...))
    return call
end
