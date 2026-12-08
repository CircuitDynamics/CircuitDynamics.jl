module CircuitDynamicsJosephsonCircuitsExt

import CircuitDynamics as CD
import JosephsonCircuits as JC
using LinearAlgebra
using SparseArrays

const _JC_REVISION = "0e7bb92f174f82b434e6834dd24fedda407c3f54"

function _required_api()
    required = (:Circuit, :Port, :NoPortTermination, :NonlinearHB, :Newton,
        :NewtonKrylov, :Backtracking, :Staged, :hbnlsolve, :phi0, :compile,
        :Resistor, :Inductor, :Capacitor, :MutualInductor, :JosephsonJunction,
        :NonlinearInductor, :PolynomialCPR,
        :CompiledCircuit, :CircuitTopology)
    if !all(name -> isdefined(JC, name), required) ||
            !hasfield(JC.NonlinearHB, :solverinfo) ||
            !hasfield(JC.NonlinearHB, :dcnodevoltage) ||
            !hasfield(JC.CompiledCircuit, :topology) ||
            !hasfield(JC.CircuitTopology, :Rbn) ||
            !hasfield(JC.CircuitTopology, :edge2indexdict)
        throw(ArgumentError("backend=:josephson requires the typed, unloaded-port " *
            "JosephsonCircuits API (the registered 0.5.4 release is too old). " *
            "Install the tested revision with " *
            "Pkg.add(url=\"https://github.com/kpobrien/JosephsonCircuits.jl\", " *
            "rev=\"$_JC_REVISION\"); see test/josephson/Project.toml."))
    end
    return nothing
end

_unsupported(message) = throw(ArgumentError("backend=:josephson: " * message))

function _approximation_options(p, options)
    approximate = get(options,:approximate,true)
    approximate isa Bool || _unsupported("backend_options.approximate must be true or false")
    names = [b.instance.name for b in vcat(p.circuit.blocks,p.circuit.devices)]
    overrides = CD._transient_overrides(get(options,:model_approximations,Dict()),
        names,"model approximation")
    all(v -> v isa Bool,values(overrides)) ||
        _unsupported("backend_options.model_approximations must map model names to true or false")
    degree = CD._hb_integer(get(options,:approximation_order,5),"approximation_order";minimum=1)
    degree <= CD._HB_LOWERING_ORDER ||
        _unsupported("approximation_order must be between 1 and $(CD._HB_LOWERING_ORDER)")
    if !haskey(options,:approximate)
        @warn "backend=:josephson enables finite constitutive approximations by default; pass backend_options=(approximate=true,) to acknowledge and suppress this warning, or approximate=false for exact-only lowering."
    end
    return (;approximate,overrides,degree)
end

function _translation(p, approximation)
    c = p.circuit
    isempty(p.linear_blocks) && isempty(p.terms) && isempty(c.multiports) ||
        _unsupported("frequency-domain blocks and multiports are not supported")
    models = map(vcat(c.blocks,c.devices)) do b
        d = try
            CD._hb_lower_constitutive(b.instance.implementation)
        catch err
            err isa ArgumentError || rethrow()
            _unsupported("model $(b.instance.name): $(sprint(showerror,err))")
        end
        branch = b isa CD._ConstitutiveBlock
        pins = branch ? only(b.instance.ports) :
            (;positive=b.instance.terminals[1],negative=b.instance.terminals[2])
        current = branch ? b.current : d.kind === :inductive ? only(b.states) : nothing
        phase = d.phase_index === nothing ? nothing : b.rows[d.phase_index-1]
        (;descriptor=d,pins,current,phase,total_current=branch,name=b.instance.name)
    end
    phases = [m.descriptor.phi_bar for m in models if m.phase !== nothing]
    phi = isempty(phases) ? JC.phi0 : first(phases)
    all(==(phi),phases) ||
        _unsupported("junctions with different phi_bar values cannot share the upstream flux basis")
    models = map(models) do m
        permitted = get(approximation.overrides,m.name,approximation.approximate)
        cpr = if m.descriptor.kind === :inductive
            try
                CD._hb_polynomial_cpr(m.descriptor,phi;
                    degree=approximation.degree,allow_approximation=permitted)
            catch err
                err isa ArgumentError || rethrow()
                _unsupported("model $(m.name): $(sprint(showerror,err))")
            end
        else
            nothing
        end
        (;m...,cpr)
    end

    # A common frequency conversion preserves physical voltages, currents
    # and phases without changing any resistor or source:
    # omega_JC=lambda*omega, L_JC=L/lambda, C_JC=C/lambda.
    lambda = phi / JC.phi0
    entries = Tuple[]
    sources = NamedTuple{(:mode, :port, :current),Tuple{Tuple{Int},Int,ComplexF64}}[]
    source_elements = CD.NetlistElement{Float64}[]
    element_names = Dict(e.name => "cd_e$i" for (i,e) in enumerate(c.netlist.elements))
    inductors = filter(e -> e.kind === :L, c.netlist.elements)
    roots = Dict(node => node for node in vcat(["0"],c.nodes))
    function root(node)
        while roots[node] != node
            roots[node] = roots[roots[node]]
            node = roots[node]
        end
        return node
    end
    for (a,b) in vcat([(e.positive,e.negative) for e in inductors],
            [(m.pins.positive,m.pins.negative) for m in models
                if m.descriptor.kind === :inductive])
        ra,rb = root(a),root(b)
        ra != rb || _unsupported("inductor/Josephson loops with independent trapped flux are not supported")
        roots[ra] = rb
    end
    for e in c.netlist.elements
        e.kind === :R || continue
        roots[root(e.positive)] = root(e.negative)
    end
    for m in models
        m.descriptor.conductance > 0 || continue
        roots[root(m.pins.positive)] = root(m.pins.negative)
    end
    all(node -> root(node) == root("0"),c.nodes) ||
        _unsupported("every node needs a DC R/L/Josephson path to ground; floating DC voltage gauges are not supported")
    branch_indices = [findfirst(==("i:$(e.name)"), c.unknown_names) for e in inductors]
    all(!isnothing, branch_indices) || _unsupported("unrecognized primitive inductor coordinates")
    li = Int[i for i in branch_indices]
    L = -c.E[li, li]
    if !isempty(li)
        try
            cholesky(Symmetric(L))
        catch err
            err isa PosDefException || rethrow()
            _unsupported("the coupled inductance matrix must be positive definite")
        end
    end
    port = 0
    for e in c.netlist.elements
        name = element_names[e.name]
        component = if e.kind === :R
            JC.Resistor(e.value)
        elseif e.kind === :C
            JC.Capacitor(e.value / lambda)
        elseif e.kind === :L
            JC.Inductor(e.value / lambda)
        elseif e.kind === :K
            push!(entries, (name, element_names[e.coupled[1]], element_names[e.coupled[2]],
                JC.MutualInductor(e.value)))
            continue
        elseif e.kind === :I
            port += 1
            push!(source_elements,e)
            for k in 0:p.harmonics
                current = p.sources[e.name][k+1]
                iszero(current) || push!(sources, (;mode=(k,), port, current))
            end
            JC.Port(port; termination=nothing)
        else
            _unsupported("primitive $(e.name) ($(e.kind)) is not supported; use R/L/C/K and current sources")
        end
        push!(entries, (name, e.positive, e.negative, component))
    end
    for (i,m) in enumerate(models)
        d,pins = m.descriptor,m.pins
        if d.kind === :inductive
            component = m.cpr.sinusoidal ? JC.JosephsonJunction(d.inductance/lambda) :
                JC.NonlinearInductor(d.inductance/lambda,JC.PolynomialCPR(m.cpr.coefficients))
            push!(entries, ("cd_j$i", pins.positive, pins.negative, component))
        end
        iszero(d.conductance) || push!(entries, ("cd_j$(i)_r", pins.positive, pins.negative,
            JC.Resistor(inv(d.conductance))))
        iszero(d.capacitance) || push!(entries, ("cd_j$(i)_c", pins.positive, pins.negative,
            JC.Capacitor(d.capacitance/lambda)))
    end
    isempty(entries) && _unsupported("the circuit has no supported components")
    compiled = JC.compile(JC.Circuit(entries))
    # Upstream calcsources stamps the canonical graph branch, not the
    # written port orientation. Its incidence therefore determines the
    # current polarity, including a source whose first terminal is ground.
    nodeindices = Dict(node => i for (i,node) in enumerate(compiled.nodenames))
    signs = map(source_elements) do e
        a,b = nodeindices[e.positive],nodeindices[e.negative]
        branch = compiled.topology.edge2indexdict[(a,b)]
        b == 1 ? -compiled.topology.Rbn[branch,a-1] : compiled.topology.Rbn[branch,b-1]
    end
    sources = [(;source.mode,source.port,current=signs[source.port]*source.current) for source in sources]
    return (;compiled, sources, phi, lambda, models, inductors, li, L)
end

function _constitutive_flux_spectrum(p,d,current)
    samples = reshape(CD.hb_coordinates(reshape(current,1,:)),1,:)*p.synthesis'
    values = CD._hb_constitutive_flux.(Ref(d),samples)
    return CD.hb_coefficients(vec(values*p.analysis'),1,p.harmonics)[1,:]
end

function _initial_flux(p, t, X;check_initial=false)
    c, h = p.circuit, p.harmonics
    nodeindex = Dict(node => i for (i,node) in enumerate(c.nodes))
    n = length(c.nodes)
    flux = zeros(ComplexF64,n,h+1)
    for k in 1:h
        flux[:,k+1] .= X[1:n,k+1] ./ (im*2π*p.f0*k*t.phi)
    end
    if check_initial
        for m in t.models
            m.descriptor.kind === :inductive || continue
            a,b = get(nodeindex,m.pins.positive,0),get(nodeindex,m.pins.negative,0)
            voltage = (a == 0 ? zeros(ComplexF64,h+1) : X[a,:]) .-
                (b == 0 ? zeros(ComplexF64,h+1) : X[b,:])
            abs(voltage[1]) <= 1e-12 ||
                _unsupported("initial inductive states must have zero mean voltage (no phase winding)")
            phase = m.phase === nothing ?
                _constitutive_flux_spectrum(p,m.descriptor,vec(X[m.current,:]))./t.phi :
                vec(X[m.phase,:])
            for k in 1:h
                isapprox(voltage[k+1],im*2π*p.f0*k*t.phi*phase[k+1];
                    atol=1e-12,rtol=1e-7) ||
                    _unsupported("initial inductive fluxes/phases and node voltages must satisfy the AC flux-voltage relation")
            end
        end
    end
    # Integrate the static inductor fluxes and Josephson phases. A graph
    # traversal fixes one arbitrary flux gauge per inductive island.
    graph = [Tuple{Int,Float64}[] for _ in 0:n]
    edge(a,b,v) = begin
        ia,ib = get(nodeindex,a,0),get(nodeindex,b,0)
        push!(graph[ia+1],(ib,-v))
        push!(graph[ib+1],(ia,v))
    end
    dcflux = t.L * real.(X[t.li,1]) ./ t.phi
    for (e,v) in zip(t.inductors,dcflux)
        edge(e.positive,e.negative,v)
    end
    for m in t.models
        m.descriptor.kind === :inductive || continue
        phase = m.phase === nothing ?
            real(first(_constitutive_flux_spectrum(p,m.descriptor,vec(X[m.current,:]))))/t.phi :
            real(X[m.phase,1])
        edge(m.pins.positive,m.pins.negative,phase)
    end
    visited = falses(n+1)
    values = zeros(n+1)
    for root in 0:n
        visited[root+1] && continue
        visited[root+1] = true
        queue = [root]
        while !isempty(queue)
            a = pop!(queue)
            for (b,difference) in graph[a+1]
                value = values[a+1]+difference
                if visited[b+1]
                    isapprox(values[b+1],value;atol=1e-9,rtol=1e-9) ||
                        _unsupported("the initial DC phases/inductor currents have incompatible flux around a loop")
                else
                    visited[b+1] = true
                    values[b+1] = value
                    push!(queue,b)
                end
            end
        end
    end
    flux[:,1] .= values[2:end]
    order = [nodeindex[node] for node in t.compiled.nodenames[2:end]]
    return vec(permutedims(flux[order,:]))
end

function _state(p,t,out)
    c, h = p.circuit,p.harmonics
    nm = length(out.modes)
    F = reshape(out.nodeflux,nm,:)
    all(isfinite,F) || throw(CD.NonlinearConvergenceError(:hb,:nonfinite,0,Inf,
        "JosephsonCircuits returned nonfinite node fluxes"))
    modes = Dict(only(mode) => i for (i,mode) in enumerate(out.modes))
    all(k -> haskey(modes,k),0:h) || _unsupported("upstream did not return every retained harmonic")
    nodes = Dict(node => i for (i,node) in enumerate(out.nodes[2:end]))
    if out.dcnodevoltage !== nothing
        all(isfinite,out.dcnodevoltage) && all(isreal,out.dcnodevoltage) ||
            _unsupported("upstream returned nonfinite or complex DC node voltages")
    end
    flux = zeros(ComplexF64,length(c.nodes),h+1)
    state = zeros(ComplexF64,length(c.unknown_names),h+1)
    for (i,node) in enumerate(c.nodes)
        for k in 0:h
            flux[i,k+1] = F[modes[k],nodes[node]]
        end
        abs(imag(flux[i,1])) <= 1e-12*max(1,abs(real(flux[i,1]))) ||
            _unsupported("upstream returned a complex DC flux")
        flux[i,1] = real(flux[i,1])
        for k in 1:h
            state[i,k+1] = im*2π*p.f0*k*t.phi*flux[i,k+1]
        end
        out.dcnodevoltage === nothing ||
            (state[i,1] = real(out.dcnodevoltage[nodes[node]]))
    end
    nodeindex = Dict(node => i for (i,node) in enumerate(c.nodes))
    difference(a,b) = (a == "0" ? zeros(ComplexF64,h+1) : flux[nodeindex[a],:]) .-
        (b == "0" ? zeros(ComplexF64,h+1) : flux[nodeindex[b],:])
    if !isempty(t.li)
        branchflux = reduce(vcat,[permutedims(difference(e.positive,e.negative))
            for e in t.inductors])
        state[t.li,:] .= t.L \ (t.phi .* branchflux)
    end
    for m in t.models
        d,pins = m.descriptor,m.pins
        phase = difference(pins.positive,pins.negative)
        m.phase === nothing || (state[m.phase,:] .= phase)
        current = zeros(ComplexF64,h+1)
        if d.kind === :inductive
            samples = reshape(CD.hb_coordinates(reshape(phase,1,:)),1,:)*p.synthesis'
            relation = m.cpr.sinusoidal ? sin.(samples) :
                evalpoly.(samples,Ref(vcat(0.0,m.cpr.coefficients)))
            projected = vec(relation*p.analysis')
            current .= CD.hb_coefficients(projected,1,h)[1,:] .* (t.phi/d.inductance)
        end
        if m.total_current
            voltage = (pins.positive == "0" ? zeros(ComplexF64,h+1) : state[nodeindex[pins.positive],:]) .-
                (pins.negative == "0" ? zeros(ComplexF64,h+1) : state[nodeindex[pins.negative],:])
            for k in 0:h
                current[k+1] += (d.conductance+im*2π*p.f0*k*d.capacitance)*voltage[k+1]
            end
        end
        m.current === nothing || (state[m.current,:] .= current)
    end
    state[:,1] .= real.(state[:,1])
    return state
end

_linear_iterations(stage) = hasproperty(stage,:krylov) ?
    sum(record.iterations for record in stage.krylov;init=0) :
    hasproperty(stage,:inner) ? sum(_linear_iterations(s) for s in stage.inner;init=0) : 0

"""
Translate compatible constitutive equations to JC's unloaded typed circuit.
`backend_options=(method=JC.Newton(...), atol=..., rtol=...)` configures only
the upstream nonlinear method and its dimensionless stopping tests. The
ordinary `atol`/`rtol` always check the original full-MNA scaled residual.
The upstream FFT uses `problem.samples` points when odd, otherwise one more.
A result must also solve the original grid at the unmodified CD tolerance;
otherwise it is rejected. Increase `samples` or choose an odd sample count
when the two sine projections differ appreciably.
"""
function CD._solve_hb_backend(::Val{:josephson},p::CD.NonlinearHBProblem;
        initial=nothing,operating_point=nothing,atol=1e-10,rtol=1e-8,maxiter=80,
        max_backtracks=40,solver=:auto,continuation=:auto,direct_limit=2000,
        gmres_memory=50,gmres_itmax=500,        continuation_steps=200,store_jacobian=:lazy,
        dense_jacobian_limit=2000,harmonic_steps=nothing,threads=:auto,
        backend_options=NamedTuple())
    _required_api()
    solver === :auto || _unsupported("set the upstream solver with backend_options.method, not solver")
    continuation in (:auto,:none) || _unsupported("continuation must be :auto or :none")
    direct_limit == 2000 && gmres_memory == 50 && gmres_itmax == 500 &&
        continuation_steps == 200 || _unsupported("native linear-solver/continuation tuning is not applicable; configure backend_options.method")
    harmonic_steps === nothing || _unsupported("harmonic_steps is native-only")
    threads === :auto || _unsupported("threads is native-only; use Julia's thread configuration for JosephsonCircuits")
    backend_options isa NamedTuple || _unsupported("backend_options must be a NamedTuple")
    all(k -> k in (:method,:atol,:rtol,:approximate,:model_approximations,
            :approximation_order),keys(backend_options)) ||
        _unsupported("backend_options accepts only method, atol, rtol, approximate, " *
            "model_approximations and approximation_order")
    CD._hb_jacobian_options(store_jacobian,dense_jacobian_limit)
    max_backtracks = CD._hb_integer(max_backtracks,"max_backtracks")
    haskey(backend_options,:method) && max_backtracks != 40 &&
        _unsupported("configure linesearch in backend_options.method instead of also setting max_backtracks")
    method = get(backend_options,:method,
        JC.NewtonKrylov(;linesearch=JC.Backtracking(;maxbacktracks=max_backtracks)))
    method isa Union{JC.Newton,JC.NewtonKrylov} ||
        _unsupported("backend_options.method must be JosephsonCircuits.Newton or NewtonKrylov")
    approximation = _approximation_options(p,backend_options)
    t = _translation(p,approximation)
    c,h = p.circuit,p.harmonics
    scales = repeat(c.row_scales,2h+1)
    options = CD._hb_newton_options(atol,rtol,maxiter,max_backtracks,
        norm(CD.hb_coordinates(p.source)./scales,Inf))
    X = CD._hb_initial(c,h+1,initial,operating_point,p.sources,CD.NonlinearHBResult;
        terms=p.terms,pad=true)
    CD._hb_validate_spectrum(X,"JosephsonCircuits HB initial state")
    jc_atol = CD._check_real(get(backend_options,:atol,min(1e-12,options.tolerance*1e-3)),
        "JosephsonCircuits atol";minimum=0,strict=true)
    jc_rtol = CD._check_real(get(backend_options,:rtol,0.0),
        "JosephsonCircuits rtol";minimum=0)
    settings = (;iterations=options.maxiter,atol=jc_atol,rtol=jc_rtol,
        dc=true,odd=true,even=true,Nevaluationharmonics=(p.samples÷2,),
        keyedarrays=false,warnnotconverged=false,assemblejacobian=false)
    frequencies = (2π*p.f0*t.lambda,)
    out = JC.hbnlsolve(frequencies,(h,),t.sources,t.compiled;
        settings...,method,x0=_initial_flux(p,t,X;check_initial=initial !== nothing))
    iterations = sum(stage.iterations for stage in out.solverinfo.stages;init=0)
    linear_iterations = sum(_linear_iterations(s) for s in out.solverinfo.stages;init=0)
    stages = 0
    if !out.solverinfo.converged && continuation === :auto && options.maxiter > 0
        out = JC.hbnlsolve(frequencies,(h,),t.sources,t.compiled;
            settings...,method=JC.Staged(;inner=method,interioriterations=options.maxiter))
        iterations += sum(stage.iterations for stage in out.solverinfo.stages;init=0)
        linear_iterations += sum(_linear_iterations(s) for s in out.solverinfo.stages;init=0)
        stages = length(out.solverinfo.stages)
    end
    out.solverinfo.converged || throw(CD.NonlinearConvergenceError(:hb,:iterations,
        iterations,out.solverinfo.finalresidual,"JosephsonCircuits did not converge at the requested drive"))
    state = _state(p,t,out)
    e = CD._hb_engine(p;threads=false)
    residual = zeros(length(scales))
    CD._hb_residual!(residual,e,CD.hb_coordinates(state);jacobian=true)
    residual_norm = norm(residual./scales,Inf)
    isfinite(residual_norm) && residual_norm <= options.tolerance ||
        throw(CD.NonlinearConvergenceError(:hb,:residual,iterations,residual_norm,
            "JosephsonCircuits result fails the original CircuitDynamics scaled MNA residual; " *
            "tighten backend_options.atol, increase approximation_order for a finite CPR, " *
            "or increase problem.samples (an odd sample count matches the upstream grid exactly)"))
    samples = reshape(CD.hb_coordinates(state),length(c.unknown_names),2h+1)*p.synthesis'
    for b in c.blocks
        CD._branch_hb_solution_check(b.instance.implementation,b,state,samples)
    end
    # Match the native sparse-factorization/matrix-free nonsingularity policy.
    # Reuse a matrix required by that check without materializing a lazy result.
    kind = length(residual) <= direct_limit ? :direct : :krylov
    linear = CD._HBLinearSolver(kind;memory=gmres_memory,itmax=gmres_itmax,
        fallback_limit=4direct_limit)
    check = (;solver=kind,linear,iterations,residual_norm)
    assembled = CD._hb_check_converged!(e,check)
    J = CD._hb_store_jacobian(e,store_jacobian,dense_jacobian_limit;assembled)
    return CD.NonlinearHBResult(c,p,p.f0,state,
        CD.hb_coefficients(residual,length(c.unknown_names),h),residual_norm,
        iterations,true,options.tolerance,p.samples,J,:josephson,linear_iterations,stages)
end

end
