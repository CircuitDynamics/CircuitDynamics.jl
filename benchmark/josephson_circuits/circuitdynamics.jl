struct _CDPrepared
    case::CaseSpec
    circuit::Any
    problem::Any
end

function _cd_linear_netlist(c)
    p, lines = c.parameters, String[]
    n, r = c.cells, p["port_resistance_ohm"]
    # netlist_network adds these matched loads internally for both excitations.
    push!(lines,".port p1 1 0 $r", ".port p2 $(n+1) 0 $r")
    for j in 1:n
        a, b = string(j), string(j+1)
        if p["series_resistance_ohm"] > 0
            mid = "r$j"
            push!(lines,"R$j $a $mid $(p["series_resistance_ohm"])")
            a = mid
        end
        push!(lines,"L$j $a $b $(p["series_inductance_h"])",
                    "C$j $b 0 $(p["shunt_capacitance_f"])")
    end
    return join(lines,"\n")
end

function _cd_junction_circuit(c)
    CD, p = _BACKEND_MODULE[], c.parameters
    registry = CD.ModelRegistry()
    model = _DEVICES_MODULE[].JosephsonJunction(critical_current=p["critical_current_a"],
        resistance=p["junction_resistance_ohm"], capacitance=p["junction_capacitance_f"],
        phi_bar=p["phi_bar_wb"])
    CD.register_model!(registry, CD.ModelDefinition("benchmark.matched_jj", 1, _->model;
        description="Finite-R RCSJ with exact JosephsonCircuits v0.5.4 phi0",
        ports=[CD.ModelPort("branch","p","n")], capabilities=[:dc,:ac,:td,:hb],
        validity="subcritical stationary or librating zero-well phase", energy=:passive))
    lines = ["Iinput 0 1 DC $(p["dc_current_a"])"]
    instances = CD.ModelInstance[]
    if c.family == :single_jj
        push!(instances, CD.instantiate_model(registry,"benchmark.matched_jj","xjj1";
            ports=Dict("branch"=>("1","0"))))
    else
        r, n = p["port_resistance_ohm"], c.cells
        push!(lines,"Rport1 1 0 $r", "Rport2 $(n+2) 0 $r",
                    "Ccouple 1 2 $(p["coupling_capacitance_f"])")
        for j in 1:n
            push!(instances, CD.instantiate_model(registry,"benchmark.matched_jj","xjj$j";
                ports=Dict("branch"=>(string(j+1),string(j+2)))))
        end
        for node in 2:n+2
            push!(lines,"Cg$node $node 0 $(p["ground_capacitance_f"])")
        end
    end
    return CD.compile_models(CD.ModelAssembly(registry,CD.parse_netlist(join(lines,"\n")); instances))
end

function _prepare_circuitdynamics(c::CaseSpec)
    CD = _BACKEND_MODULE[]
    if c.analysis == :ac
        return _CDPrepared(c,CD.compile_netlist(CD.parse_netlist(_cd_linear_netlist(c))),nothing)
    end
    circuit = _cd_junction_circuit(c)
    c.analysis == :dc && return _CDPrepared(c,circuit,nothing)
    spectrum = zeros(ComplexF64,c.harmonics+1)
    spectrum[1], spectrum[2] = c.parameters["dc_current_a"], c.parameters["peak_current_a"]/2
    problem = CD.NonlinearHBProblem(circuit,only(c.frequencies_hz),c.harmonics;
        source_spectra=Dict("iinput"=>spectrum),oversample=2)
    return _CDPrepared(c,circuit,problem)
end

function _solve_circuitdynamics(prepared::_CDPrepared, tolerance; hb_backend=:native)
    CD, c = _BACKEND_MODULE[], prepared.case
    hb_backend in (:native, :josephson) || throw(ArgumentError("unknown HB backend $hb_backend"))
    hb_backend == :josephson && c.analysis != :hb &&
        throw(ArgumentError("the CircuitDynamics JosephsonCircuits backend is HB-only"))
    p, m = c.parameters, Dict{String,Any}(
        "backend"=>hb_backend == :native ? "circuitdynamics" : "circuitdynamics_josephson",
        "package_version"=>string(Base.pkgversion(CD)), "retained_modes"=>_modes(c),
        "analysis"=>String(c.analysis),
        "axis_units"=>c.analysis == :hb ? "harmonic number" : "Hz",
        "axis_frequency_hz"=>_axis_hz(c))
    if c.analysis == :ac
        result = CD.netlist_network(prepared.circuit,CD.Frequency(c.frequencies_hz))
        values = reshape(copy(result.s),4,length(c.frequencies_hz))
        m["method"] = "netlist_network; both matched input-port RHS; full same-frequency two-port S"
        m["excited_input_ports"], m["output_ports"] = [1,2],[1,2]
        m["scattering_entries"] = _names(c)
        m["port_load_handling"] = "matched loads added by netlist_network; no duplicate explicit port resistors"
        m["fft_samples"] = 0
    else
        m["source_positive_coefficient_a"] = p["peak_current_a"]/2
        m["source_dc_coefficient_a"] = p["dc_current_a"]
        # The package scales KCL rows by 1 μA; scale tolerances, not physical quantities.
        control = tolerance * 1e-2
        if c.analysis == :dc
            result = CD.solve_dc(prepared.circuit; atol=control,rtol=control,homotopy=:none,
                                 reltol=control,vntol=control,abstol=control*1e-6)
            values = reshape(ComplexF64[CD.model_state(result,"xjj1.phase"),
                                         CD.node_voltage(result,"1")],2,1)
            m["method"], m["fft_samples"] = "solve_dc; stable RCSJ phase", 0
        else
            initial = zeros(ComplexF64,length(prepared.circuit.unknown_names),c.harmonics+1)
            # Package defaults otherwise, including the lazy result Jacobian; neither
            # JosephsonCircuits call returns a full Jacobian either.
            options = hb_backend == :native ? (; threads=false) :
                (; backend=:josephson, backend_options=(approximate=false,))
            result = CD.solve_hb(prepared.problem; initial,atol=control,rtol=control,
                continuation=:none,options...)
            result.converged || error("CircuitDynamics returned unconverged HB")
            m["hb_backend"] = String(hb_backend)
            m["jacobian_storage"] = "lazy (package default)"
            if hb_backend == :josephson
                m["josephson_revision"] = JC_BACKEND_REVISION
                m["backend_options"] = "approximate=false (exact lowering); default upstream method"
                m["josephson_linear_iterations"] = result.linear_iterations
            end
            values = zeros(ComplexF64,length(_names(c)),c.harmonics+1)
            for j in 1:c.cells
                values[j,:] = CD.model_state(result,"xjj$j.phase")
                a,b = c.family == :single_jj ? ("1","0") : (string(j+1),string(j+2))
                values[c.cells+j,:] = CD.node_voltage(result,a,b)
            end
            if c.family == :jj_ladder
                values[end-1,:] = CD.node_voltage(result,"1")
                values[end,:] = CD.node_voltage(result,string(c.cells+2))
                dcphase = maximum(abs,values[1:c.cells,1])
                dcvolt = maximum(abs,values[c.cells+1:end,1])
                dcphase <= 1e-9 && dcvolt <= 1e-12 ||
                    error("unbiased ladder violates the zero-mean symmetry required by JC dc=false")
                m["cd_omitted_dc_phase_max_rad"], m["cd_omitted_dc_voltage_max_v"] = dcphase,dcvolt
                m["internally_retained_modes"] = collect(0:c.harmonics)
                values = values[:,2:end]
            end
            m["method"], m["fft_samples"] = "solve_hb; librating pump only, no linearization",result.samples
            m["initial_guess"] = "fresh zero Fourier state; no converged-state reuse"
            m["linear_solver"] = String(result.solver)
            m["continuation_steps"] = result.continuation_steps
        end
        m["newton_atol"], m["newton_rtol"] = control,control
        m["iterations"], m["residual_norm"] = result.iterations,result.residual_norm
        m["solver_reported_tolerance"] = result.tolerance
    end
    return Solution(_axis(c),_names(c),values,_floors(c),m)
end
