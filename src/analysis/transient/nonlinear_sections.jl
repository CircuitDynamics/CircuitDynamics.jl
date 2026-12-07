export SectionReductionOptions, SectionReductionError, SectionTransientResult
export train_reduced_section, validate_section_reduction

"""
    SectionReductionError(reason, error, tolerance, message)

A section reduction or its validation did not meet the requested tolerance:
`reason` is `:pod` (POD truncation above `pod_rtol` at `max_order`),
`:sampling` (empirical cubature could not reach `sampling_rtol` within
`max_samples`) or `:waveform` (`validate_section_reduction(...;
throw_on_failure=true)` exceeded its tolerance); `error` and `tolerance` are
the measured value and the limit. Nothing unvalidated is returned.
"""
struct SectionReductionError <: Exception
    reason::Symbol
    error::Float64
    tolerance::Float64
    message::String
end
Base.showerror(io::IO,e::SectionReductionError) =
    print(io,"section reduction $(e.reason): $(e.message) (error $(e.error), tolerance $(e.tolerance))")

"""Offline POD and nonnegative empirical-cubature tolerances, not TD local error
or a universal nonlinear trajectory bound. max_order counts internal spatial
modes; each adds a flux and momentum coordinate. Ports are never truncated."""
struct SectionReductionOptions
    pod_rtol::Float64
    sampling_rtol::Float64
    max_order::Int
    max_samples::Int
    function SectionReductionOptions(;pod_rtol=1e-4,sampling_rtol=1e-3,
                                     max_order=16,max_samples=64)
        p = _transient_real(pod_rtol,"POD tolerance";minimum=0,strict=true)
        s = _transient_real(sampling_rtol,"sampling tolerance";minimum=0,strict=true)
        p<1 && s<1 || throw(ArgumentError("section approximation tolerances must be below one"))
        new(p,s,_hb_integer(max_order,"maximum POD order";minimum=0),
            _hb_integer(max_samples,"maximum sampled branches";minimum=1))
    end
end

"""
Result of `solve_transient` on an `LCSection`, `ReducedLCSection` or section
chain: `outputs` are the junction (port) voltages, one row per junction
(two for a single section, `section_count + 1` for a chain), by sample `time`;
`flux` and `voltage` hold the model's internal flux/voltage coordinates when
`save_state=true` (empty otherwise); `stored_energy` and `energy_balance` use
the model's own Hamiltonian (driven/damped balance, not a proof of reduced
energy accuracy); `steps`, `refinements` (Newton-failure halvings) and
`nonlinear_evaluations` (kinetic branch evaluations) are solver counters.
`model` is the assembled chain that was integrated.
"""
struct SectionTransientResult
    model::LCSectionChain
    time::Vector{Float64}
    outputs::Matrix{Float64}
    flux::Matrix{Float64}
    voltage::Matrix{Float64}
    stored_energy::Vector{Float64}
    energy_balance::Vector{Float64}
    steps::Int
    refinements::Int
    nonlinear_evaluations::Int
end

function _section_force(model,flux,counter)
    branches = model.incidence*flux
    currents,slopes = zeros(length(branches)),zeros(length(branches))
    energy = dot(flux,model.stiffness*flux)/2
    for j in eachindex(branches)
        values = _kinetic_from_flux(model.kernels[j],branches[j])
        currents[j] = model.weights[j]*values.current
        slopes[j] = model.weights[j]*values.slope
        energy += model.weights[j]*values.energy
    end
    counter[]+=length(branches)
    force = model.stiffness*flux+model.incidence'*currents
    jacobian = model.stiffness+model.incidence'*spdiagm(0=>slopes)*model.incidence
    return (;force,jacobian,energy)
end

function _section_factor(matrix)
    scaling = sqrt.(Vector(diag(matrix)))
    all(v->isfinite(v) && v>0,scaling) ||
        throw(CircuitSolveError("section Newton Jacobian has invalid diagonal"))
    scaled = spdiagm(0=>inv.(scaling))*matrix*spdiagm(0=>inv.(scaling))
    factor = try
        cholesky(Symmetric(scaled))
    catch e
        e isa PosDefException || rethrow()
        throw(CircuitSolveError("section Newton Jacobian is not positive definite"))
    end
    return (;factor,rows=scaling,columns=scaling)
end

_section_source(law,t) = _transient_real(law isa Real ? law : law(t),"section port voltage")

"""
    solve_transient(section_or_chain,times; waveforms=Dict(),resistances=(50,50),
                    maxstep=nothing,breakpoints=[],save_state=false)

Zero-initial-state nodal-flux solve with sparse analytic implicit midpoint.
External left/right Thevenin sources supply actual port voltages through the
specified resistances. Shared junctions obey the assembled KCL, in both
directions. Newton failure halves a step; accuracy adaptation is not inferred.
"""
function solve_transient(model::LCSectionChain,times;waveforms=Dict(),resistances=(50,50),
        maxstep=nothing,minstep=nothing,breakpoints=[],save_state::Bool=false,
        method=:implicit_midpoint,maxsteps=1_000_000,atol=1e-12,rtol=1e-10,maxiter=40)
    method == :implicit_midpoint ||
        throw(ArgumentError("LC sections currently support implicit_midpoint only"))
    t = [_transient_real(v,"section sample time";minimum=0) for v in times]
    length(t)>=2 && all(>(0),diff(t)) ||
        throw(ArgumentError("section times must be strictly increasing"))
    length(resistances)==2 || throw(ArgumentError("provide left and right termination resistances"))
    resistors = [_transient_real(v,"port resistance";minimum=0,strict=true) for v in resistances]
    laws = _transient_overrides(waveforms,["left","right"],"section port waveform")
    drives = [get(laws,name,0.0) for name in ("left","right")]
    for law in drives
        law isa Real || applicable(law,t[1]) ||
            throw(ArgumentError("port waveforms must be real constants or callable"))
        _section_source(law,t[1])
    end
    corners = [_transient_real(v,"section breakpoint";minimum=t[1]) for v in breakpoints]
    all(<=(last(t)),corners) || throw(ArgumentError("section breakpoints must lie inside the sample interval"))
    for law in drives
        append!(corners,source_breakpoints(law,t[1],t[end]))
    end
    events = sort!(unique(vcat(t,corners)))
    limit = maxstep===nothing ? minimum(diff(t)) :
        _transient_real(maxstep,"section maxstep";minimum=0,strict=true)
    floorstep = minstep===nothing ? limit/2^20 :
        _transient_real(minstep,"section minstep";minimum=0,strict=true)
    floorstep<=limit || throw(ArgumentError("section minstep exceeds maxstep"))
    budget = _hb_integer(maxsteps,"section maxsteps";minimum=1)
    n,nt = size(model.C,1),length(t)
    indices = [1,length(model.sections)+1]
    loss = copy(model.G)
    for (j,r) in zip(indices,resistors)
        loss[j,j]+=inv(r)
    end
    function forcing(time)
        rhs = zeros(n)
        for (j,law,r) in zip(indices,drives,resistors)
            rhs[j] = _section_source(law,time)/r
        end
        return rhs
    end
    flux,voltage = zeros(n),zeros(n)
    savedflux = save_state ? zeros(n,nt) : zeros(0,nt)
    savedvoltage = save_state ? zeros(n,nt) : zeros(0,nt)
    output = zeros(length(model.output_names),nt)
    energy,balance = zeros(nt),zeros(nt)
    counter = Ref(0)
    steps,refinements,nextoutput = 0,0,2
    work = 0.0
    for e in 2:length(events)
        current,stop = events[e-1],events[e]
        pieces = max(1,ceil(Int,(stop-current)/limit))
        nominal = (stop-current)/pieces
        while current<stop
            steps<budget ||
                throw(NonlinearConvergenceError(:section_td,:maxsteps,steps,Inf,"step budget exhausted"))
            h = min(nominal,stop-current)
            nextvoltage = voltage
            midflux,midvoltage,rhs = flux,voltage,zeros(n)
            while true
                rhs = forcing(current+h/2)
                evaluate = z->begin
                    vm = (voltage+z)/2
                    ph = flux+h*vm/2
                    f = _section_force(model,ph,counter)
                    residual = model.C*((z-voltage)/h)+loss*vm+f.force-rhs
                    jacobian = model.C/h+loss/2+(h/4)*f.jacobian
                    return residual,jacobian
                end
                try
                    nextvoltage = _nl_newton(evaluate,voltage,ones(n);
                        analysis=:section_td,atol,rtol,maxiter,
                        reference=norm(rhs,Inf),factorizer=_section_factor).x
                    midvoltage = (voltage+nextvoltage)/2
                    midflux = flux+h*midvoltage/2
                    break
                catch err
                    err isa NonlinearConvergenceError || rethrow()
                    h/=2; refinements+=1
                    h>=floorstep && current+h>current ||
                        throw(NonlinearConvergenceError(:section_td,:minstep,steps,
                            err.residual_norm,"Newton failed after refinement: $(err.message)"))
                end
            end
            work+=h*(dot(midvoltage,rhs)-dot(midvoltage,loss*midvoltage))
            flux+=h*midvoltage
            voltage=nextvoltage
            current+=h; steps+=1
            abs(current-stop)<=8eps(max(abs(current),abs(stop))) && (current=stop)
        end
        if nextoutput<=nt && stop==t[nextoutput]
            output[:,nextoutput] .= voltage[1:length(model.output_names)]
            if save_state
                savedflux[:,nextoutput] .= flux
                savedvoltage[:,nextoutput] .= voltage
            end
            energy[nextoutput] = dot(voltage,model.C*voltage)/2+
                _section_force(model,flux,counter).energy
            balance[nextoutput] = energy[nextoutput]-work
            nextoutput+=1
        end
    end
    return SectionTransientResult(model,t,output,savedflux,savedvoltage,energy,balance,
        steps,refinements,counter[])
end
solve_transient(section::_AbstractLCSection,times;kwargs...) =
    solve_transient(assemble_section_chain([section]),times;kwargs...)

function node_voltage(result::SectionTransientResult,node,negative="0")
    function lookup(name)
        name == "0" && return zeros(length(result.time))
        index = findfirst(==(name),result.model.output_names)
        index===nothing && throw(ArgumentError("section output $name was not retained"))
        return vec(copy(result.outputs[index,:]))
    end
    return lookup(_node_name(node))-lookup(_node_name(negative))
end

function _section_stiffness(section)
    slopes = [inv(k.geometric+k.kinetic) for k in section.kernels]
    return section.stiffness+section.incidence'*spdiagm(0=>slopes)*section.incidence
end

function _section_snapshots(section,training)
    results = training isa SectionTransientResult ? [training] : collect(training)
    !isempty(results) && all(r->r isa SectionTransientResult,results) ||
        throw(ArgumentError("training needs saved full-section transient results"))
    for r in results
        length(r.model.sections)==1 && r.model.sections[1]===section ||
            throw(ArgumentError("training must come from this one original section, not the assembled line or a reduced model"))
        size(r.flux,1)==size(section.C,1) && size(r.voltage)==size(r.flux) ||
            throw(ArgumentError("training requires solve_transient(...; save_state=true)"))
    end
    flux = reduce(hcat,[r.flux[only(r.model.maps),:] for r in results])
    voltage = reduce(hcat,[r.voltage[only(r.model.maps),:] for r in results])
    all(isfinite,flux) && all(isfinite,voltage) ||
        throw(ArgumentError("training states must be finite"))
    return flux,voltage
end

function _section_pod(section,flux,voltage,options)
    n = size(section.C,1)
    ports = section.ports
    interior = setdiff(1:n,ports)
    lift = zeros(n,2)
    lift[ports,:] .= Matrix{Float64}(I,2,2)
    if isempty(interior)
        return lift,0,0.0
    end
    stiffness = _section_stiffness(section)
    factor = _section_spd(stiffness[interior,interior],"interior inductive stiffness")
    lift[interior,:] .= -(factor\Matrix(stiffness[interior,ports]))
    f = flux[interior,:]-lift[interior,:]*flux[ports,:]
    v = voltage[interior,:]-lift[interior,:]*voltage[ports,:]
    fn,vn = norm(f),norm(v)
    max(fn,vn)>0 || throw(ArgumentError("zero snapshots cannot train internal dynamics"))
    fn>0 && (f./=fn)
    vn>0 && (v./=vn)
    root = cholesky(Symmetric(Matrix(section.C[interior,interior]))).U
    decomposition = svd(root*hcat(f,v);full=false)
    squared = decomposition.S.^2
    total = sum(squared)
    tails = vcat(reverse(cumsum(reverse(squared))),0.0)
    order = length(squared)
    tail = 0.0
    for r in 0:length(squared)
        tail=tails[r+1]
        if sqrt(tail/total)<=options.pod_rtol
            order=r
            break
        end
    end
    order<=options.max_order ||
        throw(SectionReductionError(:pod,sqrt(sum(squared[options.max_order+1:end])/total),
            options.pod_rtol,"increase max_order or expand the permitted POD error"))
    modes = order==0 ? zeros(length(interior),0) :
        Matrix(qr(root\decomposition.U[:,1:order]).Q)[:,1:order]
    basis = hcat(lift,zeros(n,order))
    basis[interior,3:end] .= modes
    return basis,order,sqrt(tail/total)
end

function _section_cubature_features(section,basis,flux)
    A = Matrix(section.incidence*basis)
    count,d = size(A)
    data = zeros(d*size(flux,2),count)
    branchflux = section.incidence*flux
    for j in 1:count, k in axes(flux,2)
        current = _kinetic_from_flux(section.kernels[j],branchflux[j,k]).current
        data[(k-1)*d+1:k*d,j] .= A[j,:].*current
    end
    upper = [(i,j) for j in 1:d for i in 1:j]
    stiffness = zeros(length(upper),count)
    for b in 1:count, (k,(i,j)) in enumerate(upper)
        stiffness[k,b] = A[b,i]*A[b,j]/(section.kernels[b].geometric+section.kernels[b].kinetic)
    end
    force_target,stiffness_target = vec(sum(data;dims=2)),vec(sum(stiffness;dims=2))
    fn,sn = norm(force_target),norm(stiffness_target)
    sn>0 || throw(ArgumentError("nonlinear branch stiffness cannot be zero"))
    fn>0 && (data./=fn; force_target./=fn)
    stiffness./=sn; stiffness_target./=sn
    return vcat(data,stiffness),vcat(force_target,stiffness_target),size(data,1)
end

function _section_nonnegative_cubature(A,b,options,split)
    n = size(A,2)
    weights = zeros(n)
    active = falses(n)
    norms = vec(sqrt.(sum(abs2,A;dims=1)))
    norms[norms .== 0] .= 1
    tolerance = options.sampling_rtol
    function errors(w)
        residual = A*w-b
        return norm(view(residual,1:split))/max(norm(view(b,1:split)),eps()),
            norm(view(residual,split+1:length(b)))/norm(view(b,split+1:length(b)))
    end
    for _ in 1:8n
        ferr,serr = errors(weights)
        max(ferr,serr)<=tolerance && return findall(>(0),weights),weights[weights .> 0],ferr,serr
        count(active)<options.max_samples || break
        gradient = (A'*(b-A*weights))./norms
        gradient[active] .= -Inf
        index = argmax(gradient)
        gradient[index]>32eps()*norm(b) || break
        active[index]=true
        for _ in 1:4n
            indices = findall(active)
            candidate = zeros(n)
            candidate[indices] .= A[:,indices]\b
            all(isfinite,candidate) ||
                throw(SectionReductionError(:sampling,Inf,tolerance,
                    "nonnegative cubature least-squares solve produced nonfinite weights"))
            if all(>(0),candidate[indices])
                weights=candidate
                break
            end
            bad = [j for j in indices if candidate[j]<=0]
            alpha = minimum(weights[j]/(weights[j]-candidate[j]) for j in bad)
            weights .+= alpha.*(candidate-weights)
            for j in indices
                if weights[j]<=64eps()*max(1.0,maximum(weights))
                    weights[j]=0; active[j]=false
                end
            end
        end
    end
    ferr,serr = errors(weights)
    throw(SectionReductionError(:sampling,max(ferr,serr),tolerance,
        "nonnegative cubature did not meet training-force and reference-stiffness tolerances; increase max_samples"))
end

"""
    train_reduced_section(section, training; options=SectionReductionOptions(),
                          hyperreduce=true)

Train only this section. Static boundary lifting retains ports; a capacitive
POD metric selects interior modes. Variational projection gives C_r=T'CT.
Nonnegative empirical cubature samples *complete* kinetic branch energies,
so their gradients and Hessians define the same convex reduced Hamiltonian.
hyperreduce=false is a POD-only reference evaluating every nonlinear branch.
"""
function train_reduced_section(section::LCSection,training;
        options=SectionReductionOptions(),hyperreduce::Bool=true)
    section.reducible || throw(ArgumentError("section or an internal definition/instance forbids reduction"))
    options isa SectionReductionOptions || throw(ArgumentError("invalid section reduction options"))
    flux,voltage = _section_snapshots(section,training)
    basis,order,pod_error = _section_pod(section,flux,voltage,options)
    indices = collect(eachindex(section.kernels))
    weights = ones(length(indices))
    sampling_error,stiffness_error = 0.0,0.0
    if hyperreduce && !isempty(indices)
        features,target,split = _section_cubature_features(section,basis,flux)
        indices,weights,sampling_error,stiffness_error =
            _section_nonnegative_cubature(features,target,options,split)
    end
    C = sparse(basis'*section.C*basis)
    _section_spd(C,"projected capacitance")
    metadata = (;full_coordinates=size(section.C,1),reduced_coordinates=size(basis,2),
        internal_order=order,full_nonlinear_branches=length(section.kernels),
        sampled_nonlinear_branches=length(indices),pod_error,sampling_error,stiffness_error,
        method=hyperreduce ? :pod_ecsw : :pod,
        training_samples=size(flux,2),validation_status=:training_only)
    return ReducedLCSection(deepcopy(section),basis,C,sparse(basis'*section.G*basis),
        sparse(basis'*section.stiffness*basis),sparse(section.incidence[indices,:]*basis),
        section.kernels[indices],section.branch_names[indices],weights,[1,2],metadata)
end

"""Held-out, per-output peak-normalized waveform test. Supplying both baseline
runs validates the incremental response (e.g. pump+signal minus pump-only),
so pump amplitude cannot mask a weak-response error. Success is evidence for
this run only, not a guarantee at untrained biases/amplitudes/layouts."""
function validate_section_reduction(reference::SectionTransientResult,candidate::SectionTransientResult;
        rtol=0.005,atol=1e-6,throw_on_failure::Bool=true,
        reference_baseline=nothing,candidate_baseline=nothing)
    reference.time==candidate.time &&
        reference.model.output_names==candidate.model.output_names &&
        size(reference.outputs)==size(candidate.outputs) ||
        throw(DimensionMismatch("section validation requires identical times and retained outputs"))
    r = _transient_real(rtol,"waveform rtol";minimum=0)
    a = _transient_real(atol,"waveform atol";minimum=0)
    a+r>0 || throw(ArgumentError("waveform validation requires positive tolerance"))
    (reference_baseline===nothing)==(candidate_baseline===nothing) ||
        throw(ArgumentError("incremental validation requires both full and reduced baseline runs"))
    refwave,candwave = reference.outputs,candidate.outputs
    incremental = reference_baseline!==nothing
    if incremental
        for (run,base) in ((reference,reference_baseline),(candidate,candidate_baseline))
            base isa SectionTransientResult && run.time==base.time &&
                run.model.output_names==base.model.output_names &&
                size(run.outputs)==size(base.outputs) ||
                throw(DimensionMismatch("baseline validation requires matching times and retained outputs"))
        end
        refwave = refwave-reference_baseline.outputs
        candwave = candwave-candidate_baseline.outputs
    end
    all(isfinite,refwave) && all(isfinite,candwave) ||
        throw(ArgumentError("validation waveforms must be finite"))
    errors = vec(maximum(abs.(candwave-refwave);dims=2))
    peaks = vec(maximum(abs.(refwave);dims=2))
    tolerances = a .+ r.*peaks
    ratios = [iszero(t) ? (iszero(e) ? 0.0 : Inf) : e/t for (e,t) in zip(errors,tolerances)]
    passed = maximum(ratios)<=1
    if !passed && throw_on_failure
        throw(SectionReductionError(:waveform,maximum(ratios),1.0,
            "held-out waveform tolerance failed; expand training or tighten reduction tolerances"))
    end
    peak = maximum(peaks)
    return (;passed,max_error=maximum(errors),
        relative_error=iszero(peak) ? maximum(errors) : maximum(errors)/peak,
        errors,ratios,tolerances,observable=incremental ? :incremental_voltage : :voltage)
end
