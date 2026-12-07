export nonlinear_values, nonlinear_residual

function _validate_nonlinear_vector(values, count, description)
    values isa AbstractVector ||
        throw(ArgumentError("$description must be a vector"))
    length(values) == count || throw(DimensionMismatch("$description size mismatch"))
    all(value -> value isa Real && !(value isa Bool), values) ||
        throw(ArgumentError("$description must contain non-Boolean real SI values"))
    all(isfinite, values) || throw(DomainError(values, "nonfinite $description"))
    return nothing
end

"""
    nonlinear_values(circuit::CompiledNonlinearCircuit, state; check_index=false)

Evaluate the original assembled `q`, `f`, `dq` and `df` at one physical MNA
state. The state must be a finite real vector in `circuit.unknown_names` order,
using the declared SI units. Returned vectors and (dense) Jacobians are owned
values; this is not a batched-state or complex AC-phasor evaluator. Solvers
should use the allocation-free `NonlinearEvaluator` instead.

The index-1 property (algebraic rows annihilate `dq(state)`) is proven at
compile time for every algebraic row without support on state-dependent storage
rows; the remaining rows are checked here. `check_index=true` re-checks all
algebraic rows as an explicit diagnostic.
"""
function nonlinear_values(c::CompiledNonlinearCircuit,x;check_index::Bool=false)
    _validate_nonlinear_vector(x, length(c.unknown_names), "MNA state")
    ev = NonlinearEvaluator(c)
    evaluate!(ev, x)
    dq, df = Matrix(ev.dq), Matrix(ev.df)
    A = check_index ? c.algebraic : c.assembly.index_check
    if size(A, 1) > 0
        cancellation = abs.(A)*abs.(dq)
        all(abs.(A*dq) .<= 256eps()*max(length(x),1).*cancellation) ||
            throw(ArgumentError("state-dependent storage range is unsupported by this index-1 IR"))
    end
    return (;q=ev.q,f=ev.f,dq,df)
end

"""
    nonlinear_residual(circuit::CompiledNonlinearCircuit, state, derivative,
                       rhs=zeros(length(circuit.unknown_names)))

Return `dq(state)*derivative + f(state) - rhs` from one constitutive evaluation.
All arguments are physical real vectors of the circuit's MNA size; derivatives
use each state unit per second, and `rhs` uses the declared equation units.
Malformed, Boolean, non-real or nonfinite inputs are rejected. Arithmetic
overflow raises `DomainError`, rather than returning an invalid residual.
"""
function nonlinear_residual(c::CompiledNonlinearCircuit,x,xdot,
                            rhs=zeros(length(c.unknown_names)))
    values = nonlinear_values(c,x)
    _validate_nonlinear_vector(xdot, length(c.unknown_names), "MNA derivative")
    _validate_nonlinear_vector(rhs, length(c.unknown_names), "MNA forcing")
    residual = values.dq*xdot+values.f-rhs
    all(isfinite, residual) || throw(DomainError(x, "nonlinear MNA residual overflow"))
    return residual
end
