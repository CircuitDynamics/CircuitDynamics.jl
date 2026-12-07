module CircuitBenchmarkFixtures

using CircuitDynamics
using LinearAlgebra

export CircuitOperation, CircuitVariant, CircuitFixture, ValidationCheck,
       circuit_fixtures, fixture_operations, evaluate_variant, validate_fixture,
       solver_statistics

"""An available analysis, its actual method, and closures for execution and validation."""
struct CircuitOperation
    analysis::Symbol
    method::String
    run::Function
    validate::Function
end

"""One numerical realization of a fixture, with explicit unavailable analysis methods."""
struct CircuitVariant
    name::String
    compile::Function
    validate_compilation::Function
    operations::Function
    unavailable::Dict{String,String}
end

"""A physical workload and backend variants, validated independently of measurement."""
struct CircuitFixture
    name::String
    description::String
    parameters::NamedTuple
    frequency::Frequency
    times::Vector{Float64}
    variants::Vector{CircuitVariant}
    validate::Function
end

"""Measured physical/numerical error, its explicit acceptance tolerance, and units."""
struct ValidationCheck
    name::String
    error::Float64
    tolerance::Float64
    units::String
    function ValidationCheck(name, measured, tolerance, units)
        isfinite(measured) && measured >= 0 || throw(ArgumentError("$name has an invalid error"))
        isfinite(tolerance) && tolerance > 0 || throw(ArgumentError("$name has an invalid tolerance"))
        measured <= tolerance || error("$name: error $measured $units exceeds $tolerance $units")
        new(name, measured, tolerance, units)
    end
end

function finite_compilation(circuit)
    all(isfinite, circuit.K) && all(isfinite, circuit.E) ||
        error("compiled descriptor contains nonfinite values")
    return nothing
end

function finite_solution(result)
    all(isfinite, result.state) || error("analysis returned a nonfinite state")
    return nothing
end

function converged_hb(result)
    finite_solution(result)
    result.converged && result.residual_norm <= result.tolerance ||
        error("nonlinear Newton HB did not meet its residual tolerance")
    return nothing
end

"""Construct available analysis closures without solving or changing library thread settings."""
fixture_operations(variant::CircuitVariant, circuit) = variant.operations(circuit)

function parameters(; resistance=100.0, inductance=0.0, conductance=0.0,
        cubic=0.0, bias=0.1, amplitude=0.2, f0=1000.0, harmonics=5,
        subdivisions=512, saturation_current=1e-6, thermal_voltage=0.1,
        transit_time=0.0)
    return (; resistance, inductance, capacitance=1e-6, conductance, cubic,
        bias, amplitude, f0, harmonics, cycles=6, samples_per_period=64,
        maxstep=1/(subdivisions*f0), rtol=1e-9, atol=1e-11,
        saturation_current, thermal_voltage, transit_time)
end

function grids(p)
    frequency = Frequency(p.f0 .* 10.0 .^ collect(range(-1, 1; length=81)))
    times = collect(range(0, p.cycles/p.f0;
        length=p.cycles*p.samples_per_period+1))
    return frequency, times
end

function base_netlist(p; inductor=false, leakage=false, capacitor=false)
    text = "V1 s 0 DC $(p.bias) AC $(p.amplitude)\n"
    text *= inductor ? "R1 s b $(p.resistance)\nL1 b a $(p.inductance)" :
                       "R1 s a $(p.resistance)"
    leakage && (text *= "\nRleak a 0 $(1/p.conductance)")
    capacitor && (text *= "\nC1 a 0 $(p.capacitance)")
    return parse_netlist(text)
end

function branch_assembly(p, factory)
    registry = ModelRegistry()
    model = factory()
    definition = ModelDefinition("benchmark.branch", 1, _ -> model;
        description="Existing constitutive law in a benchmark fixture",
        ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb],
        validity="Fixture-specific finite smooth current/charge law",
        energy=model.energy)
    register_model!(registry, definition)
    instance = instantiate_model(registry, "benchmark.branch", "xdevice";
        ports=Dict("branch"=>("a", "0")))
    return ModelAssembly(registry, base_netlist(p); instances=[instance])
end

function authored_loss(p)
    law = CurrentChargeLaw(
        current=VoltagePolynomial(:current, [0.0, p.conductance]),
        charge=VoltagePolynomial(:charge, [0.0, p.capacitance]))
    return compile_current_charge(law)
end

function analysis_operations(p, frequency, times, circuit;
        dc_solve, dc_method, ac_run, ac_method, periodic_run,
        periodic_method, periodic_validate, initial)
    operating_point = Ref{Any}()
    dc_run = () -> begin
        result = dc_solve()
        operating_point[] = result
        return result
    end
    waveforms = Dict("v1"=>SinusoidalSource(p.amplitude, p.f0; offset=p.bias))
    return [
        CircuitOperation(:dc, dc_method, dc_run, finite_solution),
        CircuitOperation(:ac, ac_method,
            () -> ac_run(operating_point[]), finite_solution),
        CircuitOperation(:td, "implicit_trapezoidal",
            () -> solve_transient(circuit, times; waveforms, initial,
                maxstep=p.maxstep, rtol=p.rtol, atol=p.atol,
                (circuit isa CompiledNonlinearCircuit ? (; adaptive=false) : (;))...), finite_solution),
        CircuitOperation(:periodic, periodic_method,
            () -> periodic_run(operating_point[]), periodic_validate),
    ]
end

function native_variant(name, p, frequency, times, make; initial)
    return CircuitVariant(name, () -> compile_netlist(make()), finite_compilation,
        circuit -> analysis_operations(p, frequency, times, circuit;
            dc_solve=() -> solve_dc(circuit),
            dc_method="direct_linear_dc", ac_method="linear_peak_phasor_ac",
            ac_run=_ -> solve_ac(circuit, frequency),
            periodic_run=_ -> solve_harmonics(circuit, p.f0, p.harmonics;
                source_spectra=Dict("v1"=>vcat([p.bias, p.amplitude/2],
                                             zeros(p.harmonics-1)))),
            periodic_method="exact_linear_harmonics",
            periodic_validate=finite_solution, initial),
        Dict("nonlinear_newton_hb"=>
             "This native descriptor has no nonlinear devices; use exact linear harmonics."))
end

function nonlinear_variant(name, p, frequency, times, factory)
    return CircuitVariant(name, () -> compile_models(branch_assembly(p, factory)),
        finite_compilation,
        circuit -> analysis_operations(p, frequency, times, circuit;
            dc_solve=() -> solve_dc(circuit;rtol=p.rtol,atol=p.atol),
            dc_method="nonlinear_newton_dc", ac_method="biased_peak_phasor_ac",
            ac_run=op -> solve_ac(circuit, frequency; operating_point=op),
            periodic_run=op -> solve_hb(NonlinearHBProblem(circuit, p.f0, p.harmonics;
                source_spectra=Dict("v1"=>vcat([p.bias, p.amplitude/2],
                                             zeros(p.harmonics-1))));
                operating_point=op, rtol=p.rtol, atol=p.atol),
            periodic_method="nonlinear_newton_hb",
            periodic_validate=converged_hb,
            initial=Dict("xdevice.voltage"=>0.0)),
        Dict("exact_linear_harmonics"=>
             "This constitutive circuit is evaluated through nonlinear Newton HB."))
end

"""Evaluate one variant once, without timing, for fixture-only correctness tests."""
function evaluate_variant(variant::CircuitVariant)
    circuit = variant.compile()
    variant.validate_compilation(circuit)
    results = Dict{Symbol,Any}()
    operations = fixture_operations(variant, circuit)
    for operation in operations
        result = operation.run()
        operation.validate(result)
        results[operation.analysis] = result
    end
    return (; circuit, results, operations)
end

"""Run all same-physics variants once and enforce the fixture's independent checks."""
function validate_fixture(fixture::CircuitFixture)
    runs = [evaluate_variant(variant) for variant in fixture.variants]
    checks = fixture.validate(runs)
    isempty(checks) && error("fixture $(fixture.name) has no correctness checks")
    return (; fixture, runs, checks)
end

"""
Report actual descriptor/solver dimensions and counts from a completed variant.
Prefer the compiled independent-storage basis when available; otherwise report
the numerical descriptor E rank, labelled explicitly. Optional result fields
remain missing with a method-specific explanation, never fabricated zero values.
The analysis methods come from the supplied operation metadata, not model IDs.
"""
function solver_statistics(fixture::CircuitFixture, variant::CircuitVariant, run)
    circuit = run.circuit
    dc, ac, td, periodic = (run.results[k] for k in (:dc,:ac,:td,:periodic))
    dc_method = only(op.method for op in run.operations if op.analysis == :dc)
    periodic_method = only(op.method for op in run.operations if op.analysis == :periodic)
    unavailable = String[]
    optional(result, field, reason) = if hasproperty(result, field)
        getproperty(result, field)
    else
        push!(unavailable, "$(field): $reason")
        missing
    end
    storage_rank, rank_basis = if hasproperty(circuit, :dynamic)
        (size(circuit.dynamic,2), "compiled_independent_storage_basis")
    elseif hasproperty(circuit, :E)
        (rank(circuit.E), "numerical_descriptor_E_rank")
    else
        push!(unavailable, "independent_storage_rank: no storage basis or descriptor E")
        (missing, "missing")
    end
    td_steps = optional(td,:steps,"not reported by the TD backend")
    td_refinements = optional(td,:refinements,"not reported by the TD backend")
    dc_iterations = optional(dc,:iterations,"not applicable/reported for $dc_method")
    hb_iterations = optional(periodic,:iterations,"not applicable/reported for $periodic_method")
    hb_residual = optional(periodic,:residual_norm,"not applicable/reported for $periodic_method")
    hb_tolerance = optional(periodic,:tolerance,"not applicable/reported for $periodic_method")
    hb_samples = optional(periodic,:samples,"not applicable/reported for $periodic_method")
    return (; case=fixture.name, backend=variant.name,
        descriptor_unknowns=size(circuit.K,1),
        independent_storage_rank=storage_rank, storage_rank_basis=rank_basis,
        ac_requested_points=length(fixture.frequency.hz),
        ac_returned_points=size(ac.state,2),
        td_requested_samples=length(fixture.times), td_returned_samples=length(td.time),
        td_accepted_steps=td_steps, td_refinements,
        periodic_method, requested_harmonics=fixture.parameters.harmonics,
        returned_harmonic_coefficients=size(periodic.state,2),
        dc_iterations, hb_iterations, hb_residual_norm=hb_residual,
        hb_residual_tolerance=hb_tolerance, hb_collocation_samples=hb_samples,
        unavailable_fields=join(unavailable,"; "))
end

voltage(result) = node_voltage(result, "a")
voltage_samples(result) = vec(collect(voltage(result)))
dc_voltage(result) = real(voltage(result)[1])

function linear_transfer(p, frequencies)
    omega = 2pi .* frequencies
    return inv.(1 .+ p.resistance*p.conductance .-
        p.inductance*p.capacitance .* omega.^2 .+
        im .* omega .* p.resistance*p.capacitance)
end

function rc_time_reference(p, times)
    H = only(linear_transfer(p, [p.f0]))
    dc = p.bias/(1+p.resistance*p.conductance)
    decay = (1+p.resistance*p.conductance)/(p.resistance*p.capacitance)
    return dc .+ p.amplitude .* real.(H .* cis.(2pi*p.f0 .* times)) .-
        (dc+p.amplitude*real(H)) .* exp.(-decay .* times)
end

function rlc_time_reference(p, times)
    H = only(linear_transfer(p, [p.f0]))
    alpha = p.resistance/(2p.inductance)
    omega0 = inv(sqrt(p.inductance*p.capacitance))
    omega0 > alpha || throw(ArgumentError("RLC fixture reference requires underdamping"))
    damped = sqrt(omega0^2-alpha^2)
    B = -p.bias-p.amplitude*real(H)
    D = (alpha*B+p.amplitude*2pi*p.f0*imag(H))/damped
    return p.bias .+ p.amplitude .* real.(H .* cis.(2pi*p.f0 .* times)) .+
        exp.(-alpha .* times) .* (B .* cos.(damped .* times) .+
                                 D .* sin.(damped .* times))
end

function linear_checks(p, frequency, times, run, time_reference; prefix="")
    dc, ac, td, periodic = (run.results[k] for k in (:dc, :ac, :td, :periodic))
    expected_dc = p.bias/(1+p.resistance*p.conductance)
    expected_ac = p.amplitude .* linear_transfer(p, frequency.hz)
    expected_harmonics = zeros(ComplexF64, p.harmonics+1)
    expected_harmonics[1] = expected_dc
    expected_harmonics[2] = p.amplitude*only(linear_transfer(p, [p.f0]))/2
    return [
        ValidationCheck(prefix*"analytic_dc", abs(dc_voltage(dc)-expected_dc), 1e-10, "V"),
        ValidationCheck(prefix*"analytic_ac", maximum(abs, voltage(ac)-expected_ac), 1e-10, "V"),
        ValidationCheck(prefix*"analytic_td", maximum(abs, voltage(td)-time_reference(p,times)), 2e-5, "V"),
        ValidationCheck(prefix*"half_peak_harmonics",
            maximum(abs, voltage(periodic)-expected_harmonics), 1e-9, "V"),
    ]
end

function jacobian_checks(circuit, state)
    exact = nonlinear_values(circuit, state)
    qfd, ffd = zeros(size(exact.dq)), zeros(size(exact.df))
    for j in eachindex(state)
        step = 1e-5*max(abs(state[j]), circuit.state_scales[j])
        plus, minus = copy(state), copy(state)
        plus[j] += step
        minus[j] -= step
        vp, vm = nonlinear_values(circuit, plus), nonlinear_values(circuit, minus)
        qfd[:,j] .= (vp.q-vm.q)/(2step)
        ffd[:,j] .= (vp.f-vm.f)/(2step)
    end
    scale = transpose(circuit.state_scales)
    return [
        ValidationCheck("storage_jacobian",
            norm((qfd-exact.dq).*scale, Inf)/max(norm(exact.dq.*scale, Inf), 1e-30),
            2e-8, "relative"),
        ValidationCheck("static_jacobian",
            norm((ffd-exact.df).*scale, Inf)/max(norm(exact.df.*scale, Inf), 1e-30),
            2e-8, "relative"),
    ]
end

function nonlinear_checks(p, frequency, times, run, dc_reference, ac_reference)
    circuit = run.circuit
    dc, ac, td, hb = (run.results[k] for k in (:dc, :ac, :td, :periodic))
    checks = [
        ValidationCheck("analytic_dc", abs(dc_voltage(dc)-dc_reference), 1e-9, "V"),
        ValidationCheck("differential_ac",
            maximum(abs, voltage(ac)-ac_reference(dc_reference,frequency.hz)), 1e-9, "V"),
    ]
    append!(checks, jacobian_checks(circuit, dc.state))
    final = (length(times)-p.samples_per_period+1):length(times)
    row = findfirst(==("v:a"), circuit.unknown_names)
    periodic = hb_waveform(hb, times[final])[row,:]
    push!(checks, ValidationCheck("settled_td_hb",
        maximum(abs, voltage(td)[final]-periodic), 2e-5, "V"))
    refined_h = p.harmonics+4
    refined = solve_hb(NonlinearHBProblem(circuit, p.f0, refined_h;
        source_spectra=Dict("v1"=>vcat([p.bias,p.amplitude/2],zeros(refined_h-1))));
        operating_point=dc, rtol=p.rtol, atol=p.atol)
    converged_hb(refined)
    push!(checks, ValidationCheck("harmonic_refinement",
        maximum(abs, periodic-hb_waveform(refined,times[final])[row,:]), 2e-6, "V"))
    finer = solve_transient(circuit, times;
        waveforms=Dict("v1"=>SinusoidalSource(p.amplitude,p.f0;offset=p.bias)),
        initial=Dict("xdevice.voltage"=>0.0), maxstep=p.maxstep/2,
        rtol=p.rtol, atol=p.atol, adaptive=false)
    push!(checks, ValidationCheck("timestep_refinement",
        maximum(abs, voltage(td)-voltage(finer)), 3e-6, "V"))
    return checks
end

function diode_dc_reference(p)
    low, high = 0.0, p.bias
    for _ in 1:80
        middle = (low+high)/2
        current = p.saturation_current*expm1(middle/p.thermal_voltage)
        if middle+p.resistance*current > p.bias
            high = middle
        else
            low = middle
        end
    end
    return (low+high)/2
end

"""
Return five modest physical workloads using existing public circuit/model APIs.
The lossy fixture has authored-current-law and primitive R||C variants with
identical R/C/G, source amplitudes, frequency/output grids and maximum TD step.
Native periodic results are exact linear harmonics, not nonlinear Newton HB.
"""
function circuit_fixtures()
    fixtures = CircuitFixture[]
    rc = parameters(; subdivisions=256)
    rf, rt = grids(rc)
    rv = native_variant("native_mna", rc, rf, rt,
        () -> base_netlist(rc; capacitor=true); initial=Dict("c1"=>0.0))
    push!(fixtures, CircuitFixture("native_rc", "Series R, grounded C; zero initial capacitor voltage",
        rc, rf, rt, [rv], runs -> linear_checks(rc,rf,rt,only(runs),rc_time_reference)))

    rlc = parameters(; resistance=20.0, inductance=1e-3, f0=5000.0)
    lf, lt = grids(rlc)
    lv = native_variant("native_mna", rlc, lf, lt,
        () -> base_netlist(rlc; inductor=true,capacitor=true);
        initial=Dict("c1"=>0.0,"l1"=>0.0))
    push!(fixtures, CircuitFixture("native_rlc", "Series R-L, grounded C; zero initial Vc and IL",
        rlc, lf, lt, [lv], runs -> linear_checks(rlc,lf,lt,only(runs),rlc_time_reference)))

    lossy = parameters(; conductance=0.002)
    cf, ct = grids(lossy)
    cv = nonlinear_variant("compiled_current_law",lossy,cf,ct,() -> authored_loss(lossy))
    primitive = native_variant("native_parallel_rc",lossy,cf,ct,
        () -> base_netlist(lossy;leakage=true,capacitor=true); initial=Dict("c1"=>0.0))
    check_lossy = runs -> begin
        checks = ValidationCheck[]
        for (index, run) in enumerate(runs)
            append!(checks, linear_checks(lossy,cf,ct,run,rc_time_reference;
                prefix="$(index)_"))
        end
        for analysis in (:dc,:ac,:td,:periodic)
            push!(checks, ValidationCheck("same_physics_$(analysis)",
                maximum(abs, voltage_samples(runs[1].results[analysis])-
                             voltage_samples(runs[2].results[analysis])), 1e-9, "V"))
        end
        return checks
    end
    push!(fixtures,CircuitFixture("lossy_capacitor","I(v)=Gv, Q(v)=Cv versus primitive parallel R||C",
        lossy,cf,ct,[cv,primitive],check_lossy))

    nonlinear = parameters(; cubic=2e-5, amplitude=0.1, harmonics=7)
    nf, nt = grids(nonlinear)
    nv = nonlinear_variant("compiled_constitutive",nonlinear,nf,nt,
        () -> NonlinearCapacitor(capacitance=nonlinear.capacitance,cubic=nonlinear.cubic))
    ncheck = runs -> nonlinear_checks(nonlinear,nf,nt,only(runs),nonlinear.bias,
        (v,f) -> nonlinear.amplitude ./ (1 .+ 2pi*im .* f .* nonlinear.resistance .*
            (nonlinear.capacitance+nonlinear.cubic*v^2)))
    push!(fixtures,CircuitFixture("nonlinear_capacitor","Q(v)=Cv+alpha*v^3/3; no leakage",
        nonlinear,nf,nt,[nv],ncheck))

    diode = parameters(; bias=0.2,amplitude=0.04,harmonics=7,transit_time=1e-4)
    df, dt = grids(diode)
    dv = nonlinear_variant("compiled_constitutive",diode,df,dt,
        () -> DiodeModel(Diode(saturation_current=diode.saturation_current,
            thermal_voltage=diode.thermal_voltage);
            capacitance=diode.capacitance,transit_time=diode.transit_time))
    dcheck = runs -> nonlinear_checks(diode,df,dt,only(runs),diode_dc_reference(diode),
        (v,f) -> begin
            g = diode.saturation_current*exp(v/diode.thermal_voltage)/diode.thermal_voltage
            capacitance = diode.capacitance+diode.transit_time*g
            diode.amplitude ./ (1 .+ diode.resistance .* (g .+ 2pi*im .* f .* capacitance))
        end)
    push!(fixtures,CircuitFixture("diode_diffusion","Exponential diode plus geometric and diffusion charge",
        diode,df,dt,[dv],dcheck))
    return fixtures
end

end
