export BranchConstitutive

"""
Bounded smooth branch/internal-state IR. Local coordinates are `[v, i, states...]`;
the branch current is positive-to-negative. There are `length(coordinates)-1`
equations `d q(y)/dt + f(y)=0`, with analytic `dq/dy`, `df/dy`.
Storage indices declare the physical coordinates on which q depends, with fixed
rank/topology. Callbacks receive only y: events, input-dependent storage, delays
and RF wave mixing are deliberately unsupported. Callbacks must be deterministic.

Kernel protocol: `kernel(y) -> (q, f, dq, df)` with `length(rows)` entries in
`q`/`f` and `length(rows)×length(coordinates)` Jacobians. `y` is an
`AbstractVector{Float64}` (the hot-path evaluator passes an `SVector`). Kernels
returning `StaticArrays` (`SVector`/`SMatrix`) are evaluated without allocation;
kernels returning ordinary `Vector`/`Matrix` values remain supported.
Optional backend lowering traces kernels with another `Real` number type:
generic arithmetic permits equation inspection without additional model inputs.
State-dependent branches or concrete numeric conversions may prevent lowering,
but do not change the native numerical kernel contract.

`limit_kernel` (optional, default `nothing`) is a Newton step limiter
`limit_kernel(y_new, y_old) -> y_limited` on local coordinates, e.g. SPICE
`pnjlim` for junction voltages; see `limit_step!`.
"""
struct BranchConstitutive{K,EK,LK,LM} <: AbstractConstitutiveModel
    coordinates::Vector{ConstitutiveQuantity}
    rows::Vector{ConstitutiveQuantity}
    storage_rows::Vector{ConstitutiveQuantity}
    storage_indices::Vector{Int}
    kernel::K
    energy_kernel::EK
    loss_kernel::LK
    energy::Symbol
    validity::Symbol
    limit_kernel::LM
    function BranchConstitutive(coordinates, rows, storage_rows, storage_indices,
            kernel::Function; energy_kernel::Function=_zero_constitutive_callback,
            loss_kernel::Function=_zero_constitutive_callback,
            energy=:unverified, validity=:smooth, events=nothing, input_storage=false,
            limit_kernel::Union{Nothing,Function}=nothing)
        events === nothing && input_storage === false ||
            throw(ArgumentError("events and input-dependent storage are unsupported"))
        c, r, s = collect(ConstitutiveQuantity, coordinates),
            collect(ConstitutiveQuantity, rows), collect(ConstitutiveQuantity, storage_rows)
        length(c) >= 2 && length(r) == length(s) == length(c)-1 ||
            throw(DimensionMismatch("branch IR needs voltage/current and one equation per remaining unknown"))
        c[1].quantity == :voltage && c[2].quantity == :current ||
            throw(ArgumentError("first branch coordinates must be voltage and current"))
        allunique(getfield.(c, :name)) && allunique(getfield.(r, :name)) ||
            throw(ArgumentError("duplicate coordinate/equation names"))
        for (a,b) in zip(r,s)
            (a.quantity,b.quantity) in ((:current,:charge),(:voltage,:flux)) ||
                throw(ArgumentError("static/storage rows must be current/charge or voltage/flux"))
        end
        indices = [_hb_integer(i, "storage index"; minimum=1) for i in storage_indices]
        allunique(indices) && all(i->i<=length(c), indices) ||
            throw(ArgumentError("invalid storage coordinates"))
        energy in (:passive,:lossless,:unverified) && validity in (:smooth,:librating_phase) ||
            throw(ArgumentError("unsupported constitutive contract"))
        validity == :librating_phase &&
            !(length(c)==3 && c[3].quantity==:phase && r[1].quantity==:current && r[2].quantity==:voltage) &&
            throw(ArgumentError("librating_phase validity requires the RCSJ voltage/current/phase equation layout"))
        new{typeof(kernel),typeof(energy_kernel),typeof(loss_kernel),typeof(limit_kernel)}(
            copy(c),copy(r),copy(s),indices,kernel,energy_kernel,loss_kernel,energy,validity,
            limit_kernel)
    end
end

_zero_constitutive_callback(y) = 0.0

# Domain hooks of branch models: analyses call these for every
# branch instead of testing for particular models; the defaults accept
# everything. Restricted domains (`validity=:librating_phase`, e.g. the RCSJ
# junction of SuperconductingDevices) implement them below.
_branch_stationary_check(m, b, x) = _branch_domain_check(Val(m.validity), :stationary, m, b, x)
_branch_hb_problem_check(m, c, b, values) = _branch_domain_check(Val(m.validity), :hb_problem, m, c, b, values)
_branch_hb_solution_check(m, b, state, samples) = _branch_domain_check(Val(m.validity), :hb_solution, m, b, state, samples)
_branch_multitone_check(m) = _branch_domain_check(Val(m.validity), :multitone, m)
_branch_domain_check(::Val{:smooth}, kind, args...) = nothing

# Librating-phase domain of a `[v, i, phase]` branch with a sinusoidal
# current-phase relation (the `:librating_phase` layout check above):
# stationary DC/AC and periodic HB select the stable zero-well branch, whose
# critical current is the zero-phase `di/dphase`.
function _branch_domain_check(::Val{:librating_phase}, kind::Symbol, m, args...)
    if kind == :stationary
        b, x = args
        y = b.map*x
        critical = constitutive_values(m,zeros(3)).df[1,3]
        abs(y[1]) <= 1e-12 && abs(y[3]) < π/2 && abs(y[2]) < critical*(1-128eps()) ||
            throw(ArgumentError("junction $(b.instance.name) requires zero voltage and stable zero-well phase |delta|<pi/2; specify a subcritical bias/guess"))
    elseif kind == :hb_problem
        c, b, values = args
        for e in c.netlist.elements
            e.kind == :V || continue
            a = _incidence(c.nodes,e.positive,e.negative,length(c.unknown_names))
            (a == b.map[1,:] || a == -b.map[1,:]) && !iszero(real(values[e.name][1])) &&
                throw(ArgumentError("imposed mean junction voltage requires phase winding; librating HB cannot represent it"))
        end
    elseif kind == :hb_solution
        b, state, samples = args
        y = b.map*samples
        critical = constitutive_values(m,zeros(3)).df[1,3]
        abs(real(dot(b.map[1,:],state[:,1]))) <= 1e-12 && maximum(abs,y[3,:]) < π &&
            abs(real(dot(b.map[2,:],state[:,1]))) < critical*(1-128eps()) ||
            throw(ArgumentError("HB junction trajectory leaves the zero phase well or has mean voltage; winding/running states unsupported"))
        abs(real(dot(b.map[3,:],state[:,1]))) < π/2 ||
            throw(ArgumentError("HB junction mean phase is on an unstable/out-of-well branch"))
    elseif kind == :multitone
        throw(ArgumentError("phase (Josephson) blocks are unsupported in multi-tone HB"))
    end
    return nothing
end

_copy_constitutive(m::BranchConstitutive) = BranchConstitutive(m.coordinates,m.rows,
    m.storage_rows,m.storage_indices,m.kernel; energy_kernel=m.energy_kernel,
    loss_kernel=m.loss_kernel,energy=m.energy,validity=m.validity,
    limit_kernel=m.limit_kernel)
