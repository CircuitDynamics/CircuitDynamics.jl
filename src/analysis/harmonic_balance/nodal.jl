export HBBranch,
       HBProblem, HBWorkspace, HBResult, HBConvergenceError, solve_hb,
       hb_coordinates, hb_coefficients, hb_waveform, hb_residual, hb_jacobian,
       hb_small_signal, hb_covariance

"""
    HBBranch(device, positive, negative=0)

Stamp a two-terminal nonlinear device between numbered nodes. Node zero is
ground, and unknown nodes are numbered `1:n`. The nodes must be distinct.
"""
struct HBBranch{D<:AbstractNonlinearDevice}
    device::D
    positive::Int
    negative::Int
    function HBBranch(device::D, positive, negative=0) where {D<:AbstractNonlinearDevice}
        p = _hb_integer(positive, "positive node")
        n = _hb_integer(negative, "negative node")
        p != n || throw(ArgumentError("a branch must connect distinct nodes"))
        new{D}(device, p, n)
    end
end

function _hb_validate_spectrum(a, name)
    all(isfinite, a) || throw(ArgumentError("$name must contain only finite coefficients"))
    all(isreal, selectdim(a, ndims(a), 1)) ||
        throw(ArgumentError("$name DC coefficients must be exactly real"))
    return nothing
end

"""
    HBProblem(f0, harmonics, Y, source; devices=HBBranch[])

Single-fundamental nodal harmonic balance. `f0` is positive in Hz, `harmonics`
is a nonnegative integer, `Y` has shape `(n,n,harmonics+1)`, and `source` has
shape `(n,harmonics+1)`. Alternatively `Y(frequency_hz)` returns an `n × n`
matrix and is sampled once at construction. The first slice/column is DC.
All data must be finite and DC data exactly real. Positive source current is
injected into a node. The voltage convention is
`v(t) = V0 + 2real(sum(Vk*exp(2π*im*k*f0*t), k=1:harmonics))`.
Input arrays are copied; sampled admittances need not be passive or symmetric.
"""
struct HBProblem
    f0::Float64
    harmonics::Int
    Y::Array{ComplexF64,3}
    source::Matrix{ComplexF64}
    devices::Vector{HBBranch}
    function HBProblem(f0, harmonics, Y, source; devices=HBBranch[])
        f = _check_real(f0, "f0"; minimum=0, strict=true, bool=true)
        h = _hb_integer(harmonics, "harmonics")
        h <= (typemax(Int)-1) ÷ 8 ||
            throw(ArgumentError("harmonics is too large"))
        isfinite(2π*f*max(h, 1)) ||
            throw(ArgumentError("highest angular frequency must be finite"))
        source isa AbstractMatrix{<:Number} ||
            throw(ArgumentError("source must be a numeric node-by-harmonic matrix"))
        n = size(source, 1)
        n >= 1 || throw(ArgumentError("at least one unknown node is required"))
        size(source, 2) == h+1 ||
            throw(DimensionMismatch("source must have harmonics+1 columns"))
        s = Matrix{ComplexF64}(source)
        _hb_validate_spectrum(s, "source")
        y = if Y isa AbstractArray
            Y isa AbstractArray{<:Number,3} ||
                throw(ArgumentError("Y must be a numeric three-dimensional array or callback"))
            size(Y) == (n, n, h+1) ||
                throw(DimensionMismatch("Y must have shape (nodes,nodes,harmonics+1)"))
            Array{ComplexF64,3}(Y)
        else
            applicable(Y, 0.0) || throw(ArgumentError("Y must be an array or frequency callback"))
            tensor = Array{ComplexF64}(undef, n, n, h+1)
            for k in 0:h
                matrix = Y(k*f)
                matrix isa AbstractMatrix{<:Number} ||
                    throw(ArgumentError("Y(f) must return a numeric matrix"))
                size(matrix) == (n, n) ||
                    throw(DimensionMismatch("Y(f) must return a nodes-by-nodes matrix"))
                tensor[:, :, k+1] .= matrix
            end
            tensor
        end
        _hb_validate_spectrum(y, "Y")
        applicable(iterate, devices) ||
            throw(ArgumentError("devices must be an iterable collection of HBBranch objects"))
        branches = HBBranch[]
        for branch in devices
            branch isa HBBranch || throw(ArgumentError("devices must contain HBBranch objects"))
            max(branch.positive, branch.negative) <= n ||
                throw(ArgumentError("branch node exceeds the number of unknown nodes"))
            push!(branches, branch)
        end
        new(f, h, y, s, branches)
    end
end

"""
    hb_coordinates(coefficients)

Pack an `n × (H+1)` complex Fourier matrix into real harmonic coordinates:
`[Vdc; real(V1); imag(V1); real(V2); imag(V2); ...]`, each block containing
all nodes. DC must be exactly real. These are coefficient coordinates, not
peak sinusoidal amplitudes and not RMS/power-normalized coordinates.
"""
function hb_coordinates(coefficients::AbstractMatrix{<:Number})
    n, columns = size(coefficients)
    n > 0 && columns > 0 || throw(ArgumentError("coefficient matrix must not be empty"))
    _hb_validate_spectrum(coefficients, "coefficients")
    x = Vector{Float64}(undef, n*(2columns-1))
    _hb_pack!(x, coefficients)
    all(isfinite, x) || throw(ArgumentError("coefficients must be representable as Float64"))
    return x
end

function _hb_pack!(x, coefficients)
    n, columns = size(coefficients)
    for node in 1:n
        x[node] = real(coefficients[node, 1])
        for k in 1:(columns-1)
            x[(2k-1)*n+node] = real(coefficients[node, k+1])
            x[2k*n+node] = imag(coefficients[node, k+1])
        end
    end
    return x
end

"""
    hb_coefficients(coordinates, nodes, harmonics)

Inverse of `hb_coordinates`, returning a complex node-by-harmonic matrix.
"""
function hb_coefficients(coordinates::AbstractVector{<:Real}, nodes, harmonics)
    n = _hb_integer(nodes, "nodes"; minimum=1)
    h = _hb_integer(harmonics, "harmonics")
    length(coordinates) == big(n)*(2big(h)+1) ||
        throw(DimensionMismatch("coordinate vector length must be nodes*(2harmonics+1)"))
    x = [_check_real(v, "coordinates"; bool=true) for v in coordinates]
    coefficients = Matrix{ComplexF64}(undef, n, h+1)
    for node in 1:n
        coefficients[node, 1] = x[node]
        for k in 1:h
            coefficients[node, k+1] = complex(x[(2k-1)*n+node], x[2k*n+node])
        end
    end
    return coefficients
end

"""
    HBWorkspace(problem; samples=8problem.harmonics+1)

Reusable nodal HB workspace: the uniform sample grid (`samples ≥ 2H+1`), its
direct DFT/collocation bases (`synthesis`, `analysis`; kept for inspection and
the reference path) and the FFT harmonic-balance engine built for the current
problem. The default `8H+1` exceeds the `4H+1` requirement for alias-free
projection of cubic devices. Workspaces can be reused for problems with the
same node and harmonic counts, even with changed frequencies, admittances,
sources or devices (the engine is rebuilt for each problem). They are mutable
and not thread-safe; results own copies of their voltages, residual and Jacobian.
"""
mutable struct HBWorkspace
    nodes::Int
    harmonics::Int
    samples::Int
    phases::Vector{Float64}
    synthesis::Matrix{Float64}
    analysis::Matrix{Float64}
    source::Vector{Float64}
    x::Vector{Float64}
    residual::Vector{Float64}
    engine::Any
end

function HBWorkspace(problem::HBProblem; samples=8problem.harmonics+1)
    n, h = size(problem.source, 1), problem.harmonics
    ns = _hb_integer(samples, "samples"; minimum=2h+1)
    d, m = 2h+1, n*(2h+1)
    phases = [2π*(s-1)/ns for s in 1:ns]
    synthesis, analysis = zeros(ns, d), zeros(d, ns)
    for s in 1:ns
        synthesis[s, 1], analysis[1, s] = 1.0, 1.0/ns
        for k in 1:h
            sine, cosine = sincos(k*phases[s])
            synthesis[s, 2k], synthesis[s, 2k+1] = 2cosine, -2sine
            analysis[2k, s], analysis[2k+1, s] = cosine/ns, -sine/ns
        end
    end
    return HBWorkspace(n, h, ns, phases, synthesis, analysis, zeros(m), zeros(m), zeros(m), nothing)
end

"""
Device side of the nodal frontend: the `HBBranch` devices as two-terminal
`TerminalDevice`s (`TerminalDevice(::AbstractNonlinearDevice)`) on the shared
`NonlinearEvaluator`; the linear part is the frequency-domain `Y`, so the
evaluator's constant `E`/`K` are empty.
"""
function _hb_branch_assembly(branches::Vector{HBBranch}, n::Int)
    blocks = _TerminalBlock[]
    for (k, b) in enumerate(branches)
        instance = device_instance(TerminalDevice(b.device), "xhb$k"; terminals=["p", "n"],
            reservoir="nodal")
        push!(blocks, _TerminalBlock(instance, [b.positive, b.negative], [b.positive, b.negative], Int[]))
    end
    Z = spzeros(n, n)
    return _nl_assembly(Z, Z, n, spzeros(0, n), blocks), Z
end

_hb_branch_evaluator(assembly, Z) = _nonlinear_evaluator(nothing, Z, Z, assembly)

# Nodal HB on the shared FFT engine: devices as the sample-domain side and the
# full nodal admittance `Y(kf₀)` as one exact frequency-domain linear term.
function _hb_nodal_engine(problem::HBProblem, ws::HBWorkspace; threads=:auto)
    n, h = ws.nodes, ws.harmonics
    branches = problem.devices
    assembly, Z = _hb_branch_assembly(branches, n)
    ev = _hb_branch_evaluator(assembly, Z)
    entries = Tuple{Int,Int}[]
    for b in branches, i in (b.positive, b.negative), j in (b.positive, b.negative)
        i != 0 && j != 0 && push!(entries, (i, j))
    end
    side = _HBDeviceSide(nothing, n, ev, () -> _hb_branch_evaluator(assembly, Z),
        jacobian_prototype(ev), true, entries, ones(n), ones(n))
    admittance = [Matrix{ComplexF64}(problem.Y[:, :, k+1]) for k in 0:h]
    term = _HBLinearTerm(sparse(1.0I, n, n), admittance)
    return _HBEngine(side, [ws.samples], [[k] for k in 1:h], [2π*problem.f0*k for k in 1:h],
        copy(ws.source); terms=[term], threads)
end

function _hb_prepare!(ws::HBWorkspace, problem::HBProblem; threads=:auto)
    n, h = size(problem.source, 1), problem.harmonics
    (ws.nodes, ws.harmonics) == (n, h) ||
        throw(DimensionMismatch("workspace node/harmonic counts do not match the problem"))
    size(problem.source) == (n, h+1) && size(problem.Y) == (n, n, h+1) ||
        throw(DimensionMismatch("problem arrays have been resized inconsistently"))
    _hb_validate_spectrum(problem.source, "source")
    _hb_validate_spectrum(problem.Y, "Y")
    for branch in problem.devices
        max(branch.positive, branch.negative) <= n ||
            throw(ArgumentError("branch node exceeds the number of unknown nodes"))
    end
    _hb_pack!(ws.source, problem.source)
    ws.engine = _hb_nodal_engine(problem, ws; threads)
    return ws
end

function _hb_workspace(problem, workspace; threads=:auto)
    ws = workspace === nothing ? HBWorkspace(problem) : workspace
    ws isa HBWorkspace || throw(ArgumentError("workspace must be an HBWorkspace"))
    return _hb_prepare!(ws, problem; threads)
end

"""
    _hb_reference_evaluate(problem, x; samples=8H+1, jacobian=true) -> (residual, J)

Pre-unification nodal HB evaluation (direct DFT matrices, dense real-coordinate
Jacobian with explicit `samples × d²` sums). Kept as the independent reference
for parity tests of the FFT engine frontend; not used by `solve_hb`.
"""
function _hb_reference_evaluate(problem::HBProblem, x::AbstractVector; samples=8problem.harmonics+1,
                                jacobian::Bool=true)
    ws = HBWorkspace(problem; samples)
    n, h, ns = ws.nodes, ws.harmonics, ws.samples
    d, omega, m = 2h+1, 2π*problem.f0, n*(2h+1)
    length(x) == m || throw(DimensionMismatch("HB coordinate count mismatch"))
    linear, source = zeros(m, m), zeros(m)
    _hb_pack!(source, problem.source)
    for b in 1:n, a in 1:n
        linear[a, b] = real(problem.Y[a, b, 1])
        for k in 1:h
            y = problem.Y[a, b, k+1]
            ar, ai = (2k-1)*n+a, 2k*n+a
            br, bi = (2k-1)*n+b, 2k*n+b
            linear[ar, br], linear[ar, bi] = real(y), -imag(y)
            linear[ai, br], linear[ai, bi] = imag(y), real(y)
        end
    end
    residual = linear*x - source
    J = jacobian ? copy(linear) : nothing
    voltage_samples = reshape(x, n, d)*transpose(ws.synthesis)
    current, charge = zeros(ns), zeros(ns)
    conductance, capacitance = zeros(ns), zeros(ns)
    branch_jacobian = zeros(d, d)
    for branch in problem.devices
        p, q, device = branch.positive, branch.negative, branch.device
        for s in 1:ns
            v = (p == 0 ? 0.0 : voltage_samples[p, s]) - (q == 0 ? 0.0 : voltage_samples[q, s])
            current[s] = _hb_device_value(device_current(device, v), "device_current")
            charge[s] = _hb_device_value(device_charge(device, v), "device_charge")
            if jacobian
                conductance[s] = _hb_device_value(device_conductance(device, v), "device_conductance")
                capacitance[s] = _hb_device_value(device_capacitance(device, v), "device_capacitance")
            end
        end
        current_coefficients = ws.analysis*current
        charge_coefficients = ws.analysis*charge
        for k in 1:h
            current_coefficients[2k] -= k*omega*charge_coefficients[2k+1]
            current_coefficients[2k+1] += k*omega*charge_coefficients[2k]
        end
        for r in 1:d
            p == 0 || (residual[(r-1)*n+p] += current_coefficients[r])
            q == 0 || (residual[(r-1)*n+q] -= current_coefficients[r])
        end
        jacobian || continue
        for c in 1:d, r in 1:d
            value = 0.0
            for s in 1:ns
                weight = ws.analysis[r, s]*conductance[s]
                if r > 1
                    k = r ÷ 2
                    weight += (iseven(r) ? -k*omega*ws.analysis[r+1, s] :
                        k*omega*ws.analysis[r-1, s])*capacitance[s]
                end
                value += weight*ws.synthesis[s, c]
            end
            branch_jacobian[r, c] = value
        end
        for c in 1:d, r in 1:d
            value = branch_jacobian[r, c]
            if p != 0
                J[(r-1)*n+p, (c-1)*n+p] += value
                q == 0 || (J[(r-1)*n+p, (c-1)*n+q] -= value)
            end
            if q != 0
                J[(r-1)*n+q, (c-1)*n+q] += value
                p == 0 || (J[(r-1)*n+q, (c-1)*n+p] -= value)
            end
        end
    end
    all(isfinite, residual) || throw(DomainError(x, "harmonic-balance residual is not finite"))
    J === nothing || all(isfinite, J) || throw(DomainError(x, "harmonic-balance Jacobian is not finite"))
    return residual, J
end

"""
    HBConvergenceError(reason, iterations, residual_norm, message)

Raised when a nodal `HBProblem` solve fails: `reason` (`:maxiter`,
`:line_search`, `:singular_jacobian`, `:nonfinite`, ...) classifies the
failure, `residual_norm` is the last residual infinity norm. No partial
solution is returned. The general MNA HB raises `NonlinearConvergenceError(:hb, ...)`.
"""
struct HBConvergenceError <: Exception
    reason::Symbol
    iterations::Int
    residual_norm::Float64
    message::String
end

function Base.showerror(io::IO, error::HBConvergenceError)
    print(io, "Harmonic balance failed (", error.reason, ") after ",
          error.iterations, " iterations; residual infinity norm = ",
          error.residual_norm, ": ", error.message)
end

mutable struct _HBLazyJacobian{F} <: AbstractMatrix{Float64}
    dimension::Int
    builder::Union{Nothing,F}
    cache::Union{Nothing,Matrix{Float64},SparseMatrixCSC{Float64,Int}}
    lock::ReentrantLock
end

_HBLazyJacobian(dimension, builder) = _HBLazyJacobian(dimension, builder, nothing, ReentrantLock())

function _hb_materialize(J::_HBLazyJacobian)
    lock(J.lock) do
        if J.cache === nothing
            J.cache = J.builder()
            J.builder = nothing
        end
        return J.cache
    end
end

Base.size(J::_HBLazyJacobian) = (J.dimension, J.dimension)
Base.getindex(J::_HBLazyJacobian, i::Int, j::Int) = getindex(_hb_materialize(J), i, j)
Base.setindex!(J::_HBLazyJacobian, value, i::Int, j::Int) =
    setindex!(_hb_materialize(J), value, i, j)
Base.copy(J::_HBLazyJacobian) = copy(_hb_materialize(J))
Base.Matrix(J::_HBLazyJacobian) = Matrix(_hb_materialize(J))
Base.Matrix{T}(J::_HBLazyJacobian) where {T} = Matrix{T}(_hb_materialize(J))
Base.:(\)(J::_HBLazyJacobian, rhs::AbstractVecOrMat) = _hb_materialize(J) \ rhs
Base.:*(J::_HBLazyJacobian, rhs::AbstractVector) = _hb_materialize(J) * rhs
Base.all(f::Function, J::_HBLazyJacobian; dims=:) = all(f, _hb_materialize(J); dims)
LinearAlgebra.mul!(y::AbstractVector, J::_HBLazyJacobian, x::AbstractVector) =
    mul!(y, _hb_materialize(J), x)
LinearAlgebra.mul!(y::AbstractVector, J::_HBLazyJacobian, x::AbstractVector,
                   alpha::Number, beta::Number) =
    mul!(y, _hb_materialize(J), x, alpha, beta)
LinearAlgebra.lu(J::_HBLazyJacobian; kwargs...) = lu(_hb_materialize(J); kwargs...)
LinearAlgebra.factorize(J::_HBLazyJacobian) = factorize(_hb_materialize(J))
LinearAlgebra.norm(J::_HBLazyJacobian, p::Real=2) = norm(_hb_materialize(J), p)
SparseArrays.sparse(J::_HBLazyJacobian) = copy(sparse(_hb_materialize(J)))
SparseArrays.nnz(J::_HBLazyJacobian) = nnz(sparse(_hb_materialize(J)))

"""
Result of a converged solve. `voltage` and `residual` are complex Fourier
matrices, `residual_norm` is the real-coordinate infinity norm, `iterations`
counts accepted Newton steps, and `jacobian` is the retained real-coordinate
derivative of nodal current residual with respect to voltage. `converged` is
true only when the residual satisfies `tolerance`; failed solves throw.

For `n` nodes and `H` harmonics, `jacobian` is a real
`n*(2H+1) × n*(2H+1)` matrix, lazy by default. Both its current-residual rows
and voltage columns use `[DC(all nodes); real(harmonic 1)(all nodes);
imag(harmonic 1)(all nodes); real(harmonic 2)(all nodes); ...]`.
Use `hb_coordinates`/`hb_coefficients` to pack/unpack this layout, and
`hb_jacobian(result)` for an owned materialized matrix.
An injected current perturbation satisfies `jacobian * δvoltage = δsource`.
Coordinates are Fourier coefficients, not peak/RMS or power-wave amplitudes.
"""
struct HBResult{J<:AbstractMatrix{Float64}}
    f0::Float64
    voltage::Matrix{ComplexF64}
    residual::Matrix{ComplexF64}
    residual_norm::Float64
    iterations::Int
    converged::Bool
    tolerance::Float64
    samples::Int
    jacobian::J
end

function _hb_voltage!(ws, voltage)
    voltage isa AbstractMatrix{<:Number} ||
        throw(ArgumentError("voltage must be a numeric node-by-harmonic matrix"))
    size(voltage) == (ws.nodes, ws.harmonics+1) ||
        throw(DimensionMismatch("voltage shape does not match the problem"))
    _hb_validate_spectrum(voltage, "voltage")
    _hb_pack!(ws.x, voltage)
    all(isfinite, ws.x) || throw(ArgumentError("voltage must be representable as Float64"))
    return ws.x
end

"""
    solve_hb(problem; initial=nothing, workspace=nothing, atol=1e-10,
             rtol=1e-8, maxiter=80, max_backtracks=40, armijo=1e-4,
             solver=:auto, direct_limit=2000, gmres_memory=50, gmres_itmax=500,
             continuation=:none, continuation_steps=200, threads=:auto,
             store_jacobian=:lazy, dense_jacobian_limit=2000)

Damped Newton with an analytic real-coordinate Jacobian and backtracking, on
the shared FFT harmonic-balance engine (the nodal admittance is an exact
per-harmonic linear term, `HBBranch` devices are evaluated per sample).
The default initial voltage is zero; `initial` may be a Fourier matrix or a
previous `HBResult`. Convergence requires
`norm(real_coordinate_residual, Inf) <= atol + rtol*norm(source_coordinates, Inf)`.
Small steps alone never establish convergence. Failed line searches, singular
Jacobians, nonfinite initial evaluations, and exhausted iterations throw
`HBConvergenceError`. Domain errors at trial points trigger backtracking;
other errors in custom device code propagate without being hidden.

`solver=:direct` factors the sparse HB Jacobian, `:krylov` runs preconditioned
GMRES (see `solve_hb(::NonlinearHBProblem)`), `:auto` picks direct when
`nodes*(2H+1) <= direct_limit`. `continuation=:auto|:always` enables source-
amplitude continuation (off by default for the nodal frontend). `threads`
controls threaded per-sample device evaluation (`:auto` above a size threshold).
The returned `jacobian` is a lazy real-coordinate matrix by default.
`store_jacobian=:auto|:dense|:sparse` requests eager storage; `:auto` stores
dense up to `dense_jacobian_limit`, sparse above. `hb_jacobian(result)` always
returns an owned materialized matrix.
"""
function solve_hb(problem::HBProblem; initial=nothing, workspace=nothing,
                  atol=1e-10, rtol=1e-8, maxiter=80, max_backtracks=40, armijo=1e-4,
                  solver=:auto, direct_limit=2000, gmres_memory=50, gmres_itmax=500,
                  continuation=:none, continuation_steps=200, threads=:auto,
                  store_jacobian=:lazy, dense_jacobian_limit=2000)
    limit = _hb_jacobian_options(store_jacobian, dense_jacobian_limit)
    absolute = _check_real(atol, "atol"; minimum=0, bool=true)
    relative = _check_real(rtol, "rtol"; minimum=0, bool=true)
    iterations = _hb_integer(maxiter, "maxiter")
    backtracks = _hb_integer(max_backtracks, "max_backtracks")
    decrease = _check_real(armijo, "armijo"; minimum=0, strict=true, bool=true)
    decrease < 1 || throw(ArgumentError("armijo must be less than one"))
    ws = _hb_workspace(problem, workspace; threads)
    tolerance = absolute + relative*norm(ws.source, Inf)
    isfinite(tolerance) || throw(ArgumentError("combined convergence tolerance is not finite"))
    initial === nothing ? fill!(ws.x, 0) :
        _hb_voltage!(ws, initial isa HBResult ? initial.voltage : initial)
    run = try
        _hb_drive!(ws.engine, copy(ws.x); solver, continuation, tolerance, maxiter=iterations,
            max_backtracks=backtracks, direct_limit, gmres_memory, gmres_itmax,
            continuation_steps, armijo=decrease)
    catch err
        err isa NonlinearConvergenceError || rethrow()
        throw(HBConvergenceError(_hb_nodal_reason(err.reason), err.iterations,
            err.residual_norm, _hb_nodal_message(err)))
    end
    copyto!(ws.x, run.x)
    copyto!(ws.residual, run.residual)
    return HBResult(problem.f0, hb_coefficients(run.x, ws.nodes, ws.harmonics),
                    hb_coefficients(run.residual, ws.nodes, ws.harmonics),
                    run.residual_norm, run.iterations, true, tolerance, ws.samples,
                    _hb_store_jacobian(ws.engine, store_jacobian, limit))
end

_hb_nodal_reason(reason::Symbol) = reason === :singular ? :singular_jacobian :
    reason === :domain ? :nonfinite : reason
function _hb_nodal_message(err::NonlinearConvergenceError)
    err.reason === :singular &&
        return "Newton Jacobian is singular; check grounding and initial voltage ($(err.message))"
    err.reason === :domain && return "nonfinite/device-domain evaluation at the current iterate"
    err.reason === :line_search && return "no finite sufficient-decrease Newton step was found"
    err.reason === :maxiter && return "residual tolerance was not reached"
    return err.message
end

solve_hb(problem::HBProblem, workspace::HBWorkspace; kwargs...) =
    solve_hb(problem; workspace=workspace, kwargs...)

"""
    hb_residual(problem, voltage; workspace=HBWorkspace(problem))

Evaluate `Y*V + nonlinear_current + ikω*nonlinear_charge - source` using the
workspace sample grid, returning a complex Fourier matrix. No solve is performed.
"""
function hb_residual(problem::HBProblem, voltage; workspace=nothing)
    ws = _hb_workspace(problem, workspace)
    _hb_voltage!(ws, voltage)
    _hb_residual!(ws.residual, ws.engine, ws.x; jacobian=false)
    return hb_coefficients(ws.residual, ws.nodes, ws.harmonics)
end

"""
    hb_jacobian(problem, voltage; workspace=HBWorkspace(problem))
    hb_jacobian(result)

Return an owned copy of the analytic real-coordinate residual Jacobian.
It includes inter-harmonic mixing and nonlinear displacement current.
Rows are current-residual coordinates; columns are voltage coordinates.
Both use the exported `hb_coordinates` layout:
`[DC(all nodes); real(V1)(all nodes); imag(V1)(all nodes); ...]`.
The matrix has shape `(nodes*(2H+1), nodes*(2H+1))`; injected-source response
obeys `J*δvoltage_coordinates = δsource_coordinates`.
"""
function hb_jacobian(problem::HBProblem, voltage; workspace=nothing)
    ws = _hb_workspace(problem, workspace)
    _hb_voltage!(ws, voltage)
    _hb_residual!(ws.residual, ws.engine, ws.x; jacobian=true)
    return Matrix(_hb_assemble!(ws.engine))
end

hb_jacobian(result::HBResult) = copy(result.jacobian)

"""
    hb_waveform(result, times)
    hb_waveform(coefficients, f0, times)

Evaluate the physical real voltage at a vector of times in seconds.
Returns a node-by-time real matrix.
"""
function hb_waveform(coefficients::AbstractMatrix{<:Number}, f0, times::AbstractVector{<:Real})
    f = _check_real(f0, "f0"; minimum=0, strict=true, bool=true)
    hb_coordinates(coefficients)
    time = [_check_real(t, "times"; bool=true) for t in times]
    n, columns = size(coefficients)
    waveform = zeros(n, length(time))
    for j in eachindex(time), node in 1:n
        value = Float64(real(coefficients[node, 1]))
        for k in 1:(columns-1)
            phase = 2π*k*f*time[j]
            isfinite(phase) || throw(ArgumentError("waveform phase must be finite"))
            value += 2real(coefficients[node, k+1]*cis(phase))
        end
        waveform[node, j] = _hb_device_value(value, "waveform")
    end
    return waveform
end

hb_waveform(result::HBResult, times::AbstractVector{<:Real}) =
    hb_waveform(result.voltage, result.f0, times)
