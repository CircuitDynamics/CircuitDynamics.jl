module NonlinearSectionTests

using Test, LinearAlgebra, CircuitDynamics, SuperconductingDevices

function fixture(n;nonlinear=true,reducible=true)
    elements = [NetlistElement("c0",:C,"n0","0";value=0.5e-12)]
    replacements = Dict{String,BranchConstitutive}()
    for j in 1:n
        push!(elements,NetlistElement("l$j",:L,"n$(j-1)","n$j";value=2e-9,reducible))
        push!(elements,NetlistElement("c$j",:C,"n$j","0";value=(j==n ? 0.5 : 1.0)*1e-12))
        nonlinear && (replacements["l$j"]=KineticInductor(
            geometric_inductance=1e-9,kinetic_inductance=1e-9,current_scale=1e-3))
    end
    netlist = Netlist(elements)
    return compile_lc_section(netlist;ports=["n0","n$n"],kinetic_inductors=replacements),netlist
end

@testset "Kinetic Hamiltonian is the original flux law" begin
    model = KineticInductor(geometric_inductance=1e-9,kinetic_inductance=2e-9,current_scale=1e-3)
    for i in (-0.004,-1e-6,0.0,1e-6,0.004)
        original = constitutive_values(model,[0.0,i])
        inverse = CircuitDynamics._kinetic_from_flux(CircuitDynamics._section_flux_law(model),only(original.q))
        @test inverse.current ≈ i atol=1e-18 rtol=1e-12
        @test inverse.slope ≈ inv(original.dq[1,2])
        @test inverse.energy ≈ constitutive_energy(model,[0.0,i])
    end
    phi = 4e-12
    h = 1e-17
    inverse = CircuitDynamics._kinetic_from_flux(CircuitDynamics._section_flux_law(model),phi)
    ep = CircuitDynamics._kinetic_from_flux(CircuitDynamics._section_flux_law(model),phi+h).energy
    em = CircuitDynamics._kinetic_from_flux(CircuitDynamics._section_flux_law(model),phi-h).energy
    @test (ep-em)/(2h) ≈ inverse.current rtol=1e-8
end

@testset "Supported netlist extraction and explicit eligibility" begin
    section,netlist = fixture(8)
    @test size(section.C)==(9,9)
    @test isposdef(Symmetric(Matrix(section.C)))
    @test section.reducible
    @test length(section.kernels)==8
    @test section.incidence*ones(9)==zeros(8)
    @test_throws ArgumentError compile_lc_section(netlist;ports=["n0","unknown"])
    @test_throws ArgumentError compile_lc_section(parse_netlist("V1 a 0 1\nC1 a 0 1p");ports=["a","b"])
    @test_throws ArgumentError compile_lc_section(parse_netlist("C1 a b 1p\nL1 a b 1n");ports=["a","b"])
    @test_throws ArgumentError compile_lc_section(netlist;ports=["n0","n8"],
        kinetic_inductors=Dict("l1"=>compile_current_charge(
            CurrentChargeLaw(charge=VoltagePolynomial(:charge,[0.0,1e-12])))))
    @test_throws ArgumentError compile_lc_section(netlist;ports=["n0","n8"],
        kinetic_inductors=Dict("l1"=>KineticInductor(kinetic_inductance=5e-9)))
    @test_throws ArgumentError compile_lc_section(netlist;ports=["n0","n8"],
        kinetic_inductors=Dict("missing"=>KineticInductor()))
    @test_throws ArgumentError assemble_section_chain([])
    @test_throws ArgumentError assemble_section_chain([section];reduction=[true,false])
    @test_throws ArgumentError SectionReductionOptions(pod_rtol=0)
    @test_throws ArgumentError SectionReductionOptions(sampling_rtol=1)
    @test_throws ArgumentError SectionReductionOptions(max_order=-1)
    @test_throws ArgumentError SectionReductionOptions(max_samples=0)
    text = ".subckt cell a b\nC1 a 0 1p\nC2 b 0 1p\nL1 a b 2n\n.ends cell\nX1 a b cell"
    @test size(compile_lc_section(text;ports=["a","b"]).C)==(2,2)
    component = MetaComponent("cell",["a","b"],
        "C1 a 0 1p\nC2 b 0 1p\nL1 a b 2n";reducible=false)
    hierarchy = HierarchicalNetlist([ComponentInstance("x1",component,["a","b"])];
        components=ComponentLibrary([component]))
    @test !compile_lc_section(hierarchy;ports=["a","b"]).reducible
end

@testset "Full section TD matches existing linear MNA and energy" begin
    section,netlist = fixture(4;nonlinear=false)
    drive = SinusoidalSource(0.02,200e6;phase=-pi/2)
    times = collect(0:2e-12:2e-9)
    full = solve_transient(section,times;waveforms=Dict("left"=>drive),save_state=true)
    base = Netlist(vcat(netlist.elements,
        [NetlistElement("vdrive",:V,"source","0"),
         NetlistElement("rsource",:R,"source","n0";value=50),
         NetlistElement("rload",:R,"n4","0";value=50)]))
    standard = solve_transient(base,times;initial=Dict(),waveforms=Dict("vdrive"=>drive))
    error = maximum(maximum(abs,node_voltage(standard,node)-full.outputs[j,:])
        for (j,node) in enumerate(("n0","n4")))
    fine = solve_transient(section,times;waveforms=Dict("left"=>drive),maxstep=0.5e-12)
    standardfine = solve_transient(base,times;initial=Dict(),
        waveforms=Dict("vdrive"=>drive),maxstep=0.5e-12)
    fineerror = maximum(maximum(abs,node_voltage(standardfine,node)-fine.outputs[j,:])
        for (j,node) in enumerate(("n0","n4")))
    @test error<3e-7
    @test fineerror<error/8
    @test fineerror<2e-8
    @test maximum(abs,full.energy_balance)<1e-23
    @test node_voltage(full,"right")==vec(full.outputs[end,:])
    @test size(full.flux)==(5,length(times))
    @test full.nonlinear_evaluations==0
    @test_throws ArgumentError node_voltage(full,"n2")
    @test_throws ArgumentError solve_transient(section,[0.0,0.0])
    @test_throws ArgumentError solve_transient(section,[0.0,1e-9];maxstep=0)
    @test_throws ArgumentError solve_transient(section,[0.0,1e-9];waveforms=Dict("unknown"=>drive))
    @test_throws ArgumentError solve_transient(section,[0.0,1e-9];resistances=(0,50))
    @test_throws ArgumentError solve_transient(section,[0.0,1e-9];method=:trapezoidal)
    @test_throws ArgumentError solve_transient(section,[0.0,1e-9];breakpoints=[2e-9])
    @test_throws ArgumentError solve_transient(section,[0.0,1e-9];
        waveforms=Dict("left"=>t->Inf))
end

@testset "Kinetic model assembly agrees with original nonlinear charge/flux TD" begin
    _,netlist = fixture(4)
    registry = load_model_catalog()
    definition = registry.definitions[("nonlinear.kinetic_inductor",1)]
    allowed = ModelDefinition("test.section_kinetic",1,definition.factory;
        description=definition.description,parameters=definition.parameters,
        ports=definition.ports,capabilities=definition.capabilities,
        validity=definition.validity,energy=definition.energy,reducible=true)
    register_model!(registry,allowed)
    instances = [instantiate_model(registry,allowed.id,"x$j";
        parameters=Dict("geometric_inductance"=>1e-9,"kinetic_inductance"=>1e-9,
            "current_scale"=>1e-3),ports=Dict("branch"=>("n$(j-1)","n$j"))) for j in 1:4]
    capacitors = filter(e->e.kind==:C,netlist.elements)
    assembly = ModelAssembly(registry,Netlist(capacitors);instances)
    section = compile_lc_section(assembly;ports=["n0","n4"])
    @test section.reducible
    @test length(section.kernels)==4
    drive = SinusoidalSource(0.04,200e6;phase=-pi/2)
    times = collect(0:4e-12:1e-9)
    elements = vcat(capacitors,[NetlistElement("vdrive",:V,"source","0"),
        NetlistElement("rsource",:R,"source","n0";value=50),
        NetlistElement("rload",:R,"n4","0";value=50)])
    native = compile_nonlinear(ModelAssembly(registry,Netlist(elements);instances))
    circuit = solve_transient(native,times;waveforms=Dict("vdrive"=>drive),maxstep=0.5e-12)
    full = solve_transient(section,times;waveforms=Dict("left"=>drive),maxstep=0.5e-12)
    for (j,node) in enumerate(("n0","n4"))
        @test maximum(abs,node_voltage(circuit,node)-full.outputs[j,:])<3e-8
    end
    passive_return = vcat(elements,[NetlistElement("rleak$j",:R,"n$j","0";value=1e6) for j in 0:4])
    generic = compile_reduced_td(ModelAssembly(registry,Netlist(passive_return);instances);
        probes=[("voltage","n4","0")],options=ReductionOptions(max_order=16,bandwidth=500e6))
    @test generic.metadata.full_state_count==generic.metadata.reduced_state_count
    forbidden = instantiate_model(registry,allowed.id,"xdisabled";
        parameters=instances[1].parameters,ports=Dict("branch"=>("n0","n1")),reduction=false)
    disabled = compile_lc_section(ModelAssembly(registry,Netlist(capacitors);
        instances=vcat([forbidden],instances[2:end]));ports=["n0","n4"])
    @test !disabled.reducible
    ports = [NetlistPort("loaded","n0","0")]
    @test_throws ArgumentError compile_lc_section(
        ModelAssembly(registry,Netlist(capacitors;ports);instances);ports=["n0","n4"])
    @test_throws ArgumentError compile_lc_section(native;ports=["n0","n4"])
end

@testset "Train a short nonlinear section, assemble and validate a longer line" begin
    section,_ = fixture(24)
    dt = ldexp(1.0,-38)
    times = collect(0:ceil(Int,5e-9/dt)).*dt
    pulse(t) = 0.04exp(-((t-1e-9)/0.5e-9)^2)
    pulse2(t) = 0.055exp(-((t-1.2e-9)/0.65e-9)^2)
    training = [
        solve_transient(section,times;waveforms=Dict("left"=>pulse),save_state=true),
        solve_transient(section,times;waveforms=Dict("right"=>pulse2),resistances=(100,35),save_state=true)]
    coarse = solve_transient(section,times;waveforms=Dict("left"=>pulse),atol=1e-15,rtol=1e-13)
    fine = solve_transient(section,times;waveforms=Dict("left"=>pulse),maxstep=dt/4,atol=1e-15,rtol=1e-13)
    @test maximum(abs,fine.energy_balance)<maximum(abs,coarse.energy_balance)/8
    options = SectionReductionOptions(pod_rtol=0.01,sampling_rtol=0.01,max_order=20,max_samples=24)
    pod = train_reduced_section(section,training;options,hyperreduce=false)
    sampled = train_reduced_section(section,training;options)
    @test sampled.metadata.internal_order<23
    @test sampled.metadata.sampled_nonlinear_branches<24
    @test sampled.metadata.pod_error<=options.pod_rtol
    @test sampled.metadata.sampling_error<=options.sampling_rtol
    @test sampled.metadata.stiffness_error<=options.sampling_rtol
    @test sampled.metadata.validation_status==:training_only
    @test all(>(0),sampled.weights)
    @test pod.basis≈sampled.basis
    @test pod.metadata.sampled_nonlinear_branches==24
    @test sampled.basis[section.ports,1:2]≈Matrix{Float64}(I,2,2)
    @test sampled.basis[section.ports,3:end]==zeros(2,sampled.metadata.internal_order)
    @test sampled.C≈sampled.basis'*section.C*sampled.basis
    counter = Ref(0)
    z = sin.(collect(1:size(sampled.C,1))).*1e-12
    force = CircuitDynamics._section_force(sampled,z,counter)
    @test minimum(eigvals(Symmetric(Matrix(force.jacobian))))>-1e-5
    h = 1e-17
    zp,zm = copy(z),copy(z)
    zp[1]+=h; zm[1]-=h
    ep = CircuitDynamics._section_force(sampled,zp,counter).energy
    em = CircuitDynamics._section_force(sampled,zm,counter).energy
    @test (ep-em)/(2h)≈force.force[1] rtol=1e-7
    heldout(t) = 0.036exp(-((t-0.9e-9)/0.6e-9)^2)
    fullchain = assemble_section_chain(fill(section,3))
    reducedchain = assemble_section_chain(fill(sampled,3))
    full = solve_transient(fullchain,times;waveforms=Dict("left"=>heldout),resistances=(40,90))
    reduced = solve_transient(reducedchain,times;waveforms=Dict("left"=>heldout),resistances=(40,90))
    validation = validate_section_reduction(full,reduced;rtol=0.05,atol=1e-6)
    @test validation.passed
    @test reduced.nonlinear_evaluations<full.nonlinear_evaluations
    @test size(reducedchain.C,1)<size(fullchain.C,1)
    @test size(full.flux,1)==0
    @test length(fullchain.output_names)==4
    @test maximum(abs,full.outputs[end,:])>0.001
    explicit = assemble_section_chain(fill(sampled,3);reduction=false)
    mixed = assemble_section_chain(fill(sampled,3);reduction=[true,false,true])
    @test explicit.C≈fullchain.C
    @test explicit.incidence≈fullchain.incidence
    @test size(reducedchain.C,1)<size(mixed.C,1)<size(fullchain.C,1)
    @test_throws SectionReductionError train_reduced_section(section,training;
        options=SectionReductionOptions(pod_rtol=1e-9,max_order=1))
    @test_throws SectionReductionError train_reduced_section(section,training;
        options=SectionReductionOptions(pod_rtol=0.01,sampling_rtol=1e-8,max_order=20,max_samples=1))
    @test_throws ArgumentError train_reduced_section(section,full)
    @test_throws ArgumentError train_reduced_section(section,
        solve_transient(section,times;waveforms=Dict("left"=>pulse)))
    disabled,_ = fixture(4;reducible=false)
    @test_throws ArgumentError train_reduced_section(disabled,training)
    @test_throws DimensionMismatch validate_section_reduction(full,training[1])
    @test validate_section_reduction(full,reduced;rtol=1e-12,atol=1e-15,throw_on_failure=false).passed==false
    @test_throws SectionReductionError validate_section_reduction(full,reduced;rtol=1e-12,atol=1e-15)
    @test_throws ArgumentError validate_section_reduction(full,full;rtol=0,atol=0)
    signal = deepcopy(full)
    signal.outputs .*= 1.001
    inaccurate = deepcopy(signal)
    inaccurate.outputs .+= 2e-6
    @test validate_section_reduction(signal,inaccurate).passed
    incremental = validate_section_reduction(signal,inaccurate;
        reference_baseline=full,candidate_baseline=full,throw_on_failure=false)
    @test !incremental.passed
    @test incremental.observable==:incremental_voltage
    @test_throws ArgumentError validate_section_reduction(full,reduced;reference_baseline=full)
end

end
