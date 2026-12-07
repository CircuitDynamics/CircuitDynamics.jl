using SparseArrays

function _mor_rc_chain(n; source_dc=0.0)
    elements = NetlistElement[
        NetlistElement("v1",:V,"s","0";dc=source_dc,ac=1),
        NetlistElement("rs",:R,"s","a0";value=100)]
    for j in 1:n
        push!(elements,NetlistElement("r$j",:R,"a$(j-1)","a$j";value=100),
            NetlistElement("c$j",:C,"a$j","0";value=1e-6))
    end
    push!(elements,NetlistElement("rl",:R,"a$n","0";value=1000))
    return Netlist(elements)
end

@testset "Generic sparse full/reduced TD" begin
    @testset "Explicit selection, sampled-band tolerance and pulse" begin
        netlist = _mor_rc_chain(20)
        probes = [("voltage","a20","0"),("current","rl")]
        options = ReductionOptions(rtol=1e-4,atol=1e-8,max_order=12,bandwidth=1000)
        full = compile_td(netlist;probes,mode=TD())
        reduced = compile_reduced_td(netlist;probes,options)
        selected = compile_td(netlist;probes,mode=ReducedTD(),options)
        @test full.K isa SparseMatrixCSC
        @test full.metadata.mode == :full_td
        @test reduced.metadata.mode == :reduced_td
        @test selected.metadata.chosen_order == reduced.metadata.chosen_order
        @test reduced.metadata.reduced_state_count < reduced.metadata.full_state_count == 20
        @test reduced.metadata.validation_status == :passed
        @test reduced.metadata.validation_ratio <= 1
        fs = reduced.metadata.frequencies
        Hf,Hr = td_transfer(full,fs),td_transfer(reduced,fs)
        limits = options.atol .+ options.rtol .* maximum(abs.(Hf);dims=3)
        @test all(abs.(Hf-Hr) .<= limits)
        original = compile_netlist(netlist)
        reference = solve_ac(original,Frequency([0.0,100.0,1000.0]))
        @test vec(td_transfer(full,[0.0,100.0,1000.0])[1,1,:]) ≈
            node_voltage(reference,"a20") rtol=2e-10
        @test only(td_transfer(full,0.0)[1,1,:]) ≈ 1000/(1000+2100)
        times = range(0,0.04;length=401)
        waveforms = Dict("v1"=>PulseSource(0,1,0.001,0.001,0.001,0.02,0.05))
        f = solve_transient(full,times;waveforms,maxstep=2e-5)
        r = solve_transient(reduced,times;waveforms,maxstep=2e-5)
        @test maximum(abs.(node_voltage(f,"a20")-node_voltage(r,"a20"))) < 1e-4
        @test branch_current(r,"rl") ≈ node_voltage(r,"a20")./1000
        @test node_voltage(r,"0","a20") == -node_voltage(r,"a20")
        @test size(r.state,1) == reduced.metadata.dimension
        @test_throws ArgumentError node_voltage(r,"a10")
        @test_throws ArgumentError branch_current(r,"r5")
        probes_only = solve_transient(reduced,times;waveforms,maxstep=2e-5,save_state=false)
        @test size(probes_only.state,2) == 0
        @test probes_only.outputs == r.outputs
        @test all(>=(0),r.stored_energy)
        @test occursin("not a global",r.metadata.limitations)
        @test_throws ReductionToleranceError compile_reduced_td(netlist;probes,
            options=ReductionOptions(rtol=1e-8,atol=1e-12,max_order=1,bandwidth=1000))
        @test_throws ReductionToleranceError compile_reduced_td(netlist;probes,
            options=ReductionOptions(rtol=0,atol=1e-25,max_order=12,bandwidth=1000))
        @test_throws ArgumentError ReductionOptions(rtol=0,atol=0)
        @test_throws ArgumentError ReductionOptions(rtol=NaN)
        @test_throws ArgumentError ReductionOptions(bandwidth=0)
        @test_throws ArgumentError compile_td(netlist;probes,mode=:reduced)
        @test compile_netlist(netlist) isa LinearCircuit
    end

    @testset "Multiple inputs and differential probes" begin
        netlist = parse_netlist("""
        V1 s 0 DC 0 AC 1
        R1 s a 100
        C1 a 0 1u
        R2 a b 200
        C2 b 0 2u
        I1 b 0 DC 0 AC 0.001
        R3 b 0 300
        """)
        probes = [("voltage","a","b"),("voltage","b","0"),("current","i1")]
        full = compile_td(netlist;probes)
        reduced = compile_reduced_td(netlist;probes,
            options=ReductionOptions(bandwidth=1e4,max_order=2,rtol=1e-10,atol=1e-12))
        @test td_transfer(reduced,[0,100,1000]) ≈ td_transfer(full,[0,100,1000]) rtol=1e-10 atol=1e-11
        times = range(0,0.001;length=101)
        laws = Dict("v1"=>SinusoidalSource(0.02,100),
            "i1"=>SinusoidalSource(1e-4,200;phase=0.3))
        f,r = solve_transient(full,times;waveforms=laws),solve_transient(reduced,times;waveforms=laws)
        @test r.outputs ≈ f.outputs rtol=1e-10 atol=1e-12
        @test branch_current(r,"i1") ≈ [laws["i1"](t) for t in times]
        @test_throws ArgumentError solve_transient(reduced,times;waveforms=Dict("missing"=>1))
    end

    @testset "Eligibility and owned hierarchy/model snapshots" begin
        component = MetaComponent("chain",["p","n"],"""
        R1 p a 100
        C1 a n 1u
        R2 a b 100
        C2 b n 1u
        R3 b c 100
        C3 c n 1u
        R4 c d 100
        C4 d n 1u
        R5 d n 100
        """)
        library = ComponentLibrary([component])
        cards = [NetlistElement("v1",:V,"s","0";dc=1),
            ComponentInstance("x1",component,["s","0"];reduction=false)]
        hierarchy = HierarchicalNetlist(cards;components=library)
        flat = flatten_netlist(hierarchy)
        @test all(e -> e.kind == :V || !e.reducible,flat.elements)
        r = compile_reduced_td(hierarchy;probes=[("voltage","x1:d","0")],
            options=ReductionOptions(max_order=4,bandwidth=1e3))
        @test r.metadata.reduced_state_count == r.metadata.full_state_count == 4
        @test r.metadata.mandatory_passive_states == 4
        @test !isempty(r.metadata.retained_elements)
        @test_throws ReductionToleranceError compile_reduced_td(hierarchy;
            probes=[("voltage","x1:d","0")],options=ReductionOptions(max_order=3,bandwidth=1e3))
        forbidden = MetaComponent("forbidden",["p","n"],"R1 p a 1\nC1 a n 1u";reduction=false)
        @test_throws ArgumentError ComponentInstance("xb",forbidden,Dict("p"=>"s","n"=>"0");reduce=true)
        bad = HierarchicalNetlist([NetlistElement("v1",:V,"s","0"),
            ComponentInstance("xb","forbidden",["s","0"];reduce=true)];
            components=ComponentLibrary([forbidden]))
        @test_throws ArgumentError flatten_netlist(bad)
        registry = ModelRegistry()
        register_model!(registry,ModelDefinition("test.mor_forbidden",1,p->forbidden;
            description="Retained passive block",ports=[ModelPort("branch","p","n")],
            validity="finite passive RLC",energy=:lumped_passive,reduction=false))
        @test !registry.definitions[("test.mor_forbidden",1)].reducible
        @test_throws ArgumentError instantiate_model(registry,"test.mor_forbidden","xm";
            ports=Dict("branch"=>("s","0")),reduce=true)
        m = instantiate_model(registry,"test.mor_forbidden","xm";
            ports=Dict("branch"=>("s","0")),reduction=false)
        @test_throws ArgumentError ComponentInstance("xc",component,["s","0"];
            reduce=false,reduction=true)
        @test_throws ArgumentError instantiate_model(registry,"test.mor_forbidden","xf";
            ports=Dict("branch"=>("s","0")),reduction=true)
        assembly = ModelAssembly(registry,parse_netlist("V1 s 0 DC 1");instances=[m])
        retained = compile_reduced_td(assembly;probes=[("voltage","xm:a","0")],
            options=ReductionOptions(max_order=1,bandwidth=1000))
        @test retained.metadata.mandatory_passive_states == 1
        expected = td_transfer(r,100.0)
        empty!(hierarchy.components.components)
        empty!(hierarchy.reduction_overrides)
        empty!(flat.elements)
        @test td_transfer(r,100.0) == expected
        @test solve_transient(r,[0.0,0.001]).outputs[1,end] ≈ 0.2
    end

    @testset "Initialization, events, physical signs and unsupported topology" begin
        circuit = parse_netlist("V1 s 0 DC 1\nR1 s a 100\nL1 a b 1m\nC1 b 0 1u\nR2 b 0 100")
        full = compile_td(circuit;probes=[("voltage","b","0"),("current","l1")])
        @test minimum(eigvals(Symmetric(Matrix(full.M)))) > 0
        @test full.metadata.algebraic_eliminated == 1
        @test only(td_transfer(full,0.0)[1,1,:]) ≈ 0.5
        dc = solve_transient(full,[0.0,1e-3])
        @test node_voltage(dc,"b") ≈ [0.5,0.5]
        @test branch_current(dc,"l1") ≈ [0.005,0.005]
        @test_throws ArgumentError solve_transient(full,[0.0,1e-3];initial=Dict("c1"=>0))
        zero = solve_transient(full,[0.0,1e-3];initial=:zero,maxstep=1e-6)
        @test first(node_voltage(zero,"b")) == 0
        @test last(node_voltage(zero,"b")) ≈ 0.5 atol=1e-6
        pulse = PulseSource(0,1,0.0001,0.0001,0.0001,0.0002,0.001)
        coarse = solve_transient(full,[0.0,0.0008];waveforms=Dict("v1"=>pulse),initial=:zero)
        @test coarse.steps == 5
        aligned = solve_transient(full,vcat(0.0,source_breakpoints(pulse,0,0.0008),0.0008) |> unique;
            waveforms=Dict("v1"=>pulse),initial=:zero,maxstep=0.0008)
        @test coarse.outputs[:,end] ≈ aligned.outputs[:,end]
        @test_throws ArgumentError compile_td(parse_netlist("V1 a b DC 1\nR1 b 0 100\nC1 a 0 1u");
            probes=[("voltage","a","0")])
        @test_throws ArgumentError compile_td(parse_netlist("V1 a 0 DC 1\nC1 a b 1u\nR1 b 0 100");
            probes=[("voltage","b","0")])
        @test_throws ArgumentError compile_td(parse_netlist("V1 s 0 DC 1\nR1 s a 100\nC1 a b 1u\nR2 b 0 100");
            probes=[("voltage","b","0")])
        @test_throws CircuitSolveError compile_td(parse_netlist("V1 s 0 DC 0\nR1 s a 100\nC1 b 0 1u\nR2 c d 100");
            probes=[("voltage","b","0")])
        @test_throws ArgumentError compile_td(circuit;probes=[("current","c1")])
    end

    @testset "Self-consistent retained nonlinear charge/diode interfaces" begin
        registry = load_nonlinear_catalog()
        # Authored i=I(v)+dQ(v)/dt through the shared constitutive IR.
        authored = BranchConstitutive(
            [ConstitutiveQuantity("v",:voltage,:volt),ConstitutiveQuantity("i",:current,:ampere)],
            [ConstitutiveQuantity("i",:current,:ampere)],
            [ConstitutiveQuantity("q",:charge,:coulomb)],[1],
            y->([1e-6*y[1]+5e-6*y[1]^3],[1e-4*y[1]+2e-3*y[1]^3-y[2]],
                reshape([1e-6+15e-6*y[1]^2,0.0],1,2),
                reshape([1e-4+6e-3*y[1]^2,-1.0],1,2));
            energy=:passive,energy_kernel=y->1e-6*y[1]^2/2+15e-6*y[1]^4/4,
            loss_kernel=y->1e-4*y[1]^2+2e-3*y[1]^4)
        register_model!(registry,ModelDefinition("test.mor_charge",1,p->authored;
            description="Authored nonlinear charge branch",ports=[ModelPort("branch","p","n")],
            capabilities=[:dc,:ac,:td,:hb],validity="finite passive polynomial",energy=:passive))
        raw = _mor_rc_chain(20;source_dc=0.2)
        base = Netlist(filter(e -> e.name != "c20",raw.elements))
        for id in ("nonlinear.diode","test.mor_charge")
            parameters = id == "nonlinear.diode" ?
                Dict("saturation_current"=>1e-6,"thermal_voltage"=>0.1,"capacitance"=>1e-6,"transit_time"=>1e-4) : Dict()
            instance = instantiate_model(registry,id,"xn";parameters,ports=Dict("branch"=>("a20","0")))
            assembly = ModelAssembly(registry,base;instances=[instance])
            probes = [("voltage","a20","0"),("current","xn")]
            full = compile_td(assembly;probes)
            reduced = compile_reduced_td(assembly;probes,
                options=ReductionOptions(bandwidth=1000,max_order=12,rtol=1e-3,atol=1e-8))
            @test reduced.metadata.reduced_state_count < reduced.metadata.full_state_count
            @test reduced.metadata.retained_nonlinear == ["xn"]
            @test reduced.devices[1].instance.implementation.coordinates == instance.implementation.coordinates
            @test reduced.metadata.validation_ratio <= 1
            @test_throws ArgumentError td_transfer(reduced,100)
            times = range(0,0.01;length=101)
            laws = Dict("v1"=>SinusoidalSource(0.02,100;offset=0.2))
            f = solve_transient(full,times;waveforms=laws,maxstep=2e-5)
            r = solve_transient(reduced,times;waveforms=laws,maxstep=2e-5)
            @test maximum(abs.(node_voltage(f,"a20")-node_voltage(r,"a20"))) < 2e-5
            @test maximum(abs.(branch_current(f,"xn")-branch_current(r,"xn"))) < 2e-8
            old = compile_models(assembly)
            op = solve_dc(old)
            reference = solve_transient(old,times;waveforms=laws,maxstep=2e-5)
            @test maximum(abs.(node_voltage(reference,"a20")-node_voltage(r,"a20"))) < 2e-5
            steady = solve_transient(reduced,[0.0,1e-4])
            @test first(node_voltage(steady,"a20")) ≈ node_voltage(op,"a20") atol=1e-7
            @test first(branch_current(steady,"xn")) ≈ branch_current(op,"xn") atol=1e-10
            # Every device equation is solved on the reduced trajectory itself.
            device = only(reduced.devices)
            for k in 2:length(times)
                @test isfinite(norm(constitutive_values(device.instance.implementation,
                    device.map*r.state[:,k]).f))
            end
            nonlinear_pulse = solve_transient(reduced,range(0,0.002;length=21);
                waveforms=Dict("v1"=>PulseSource(0,0.2,0,1e-4,1e-4,0.001,0.003)),
                initial=:zero,maxstep=2e-5)
            @test all(isfinite,nonlinear_pulse.outputs)
        end
        rf_registry = load_model_catalog()
        rf = instantiate_model(rf_registry,"rf.attenuator","xrf";
            ports=Dict("input"=>("a","0"),"output"=>("b","0")))
        @test_throws ArgumentError compile_reduced_td(ModelAssembly(rf_registry,base;instances=[rf]);
            probes=[("voltage","a20","0")])
    end

    @testset "Retained internal constitutive flux/phase states" begin
        registry = load_nonlinear_catalog()
        raw = _mor_rc_chain(6)
        base = Netlist(filter(e -> e.name != "c6",raw.elements))
        for (id,parameters) in (
            ("nonlinear.kinetic_inductor",Dict("geometric_inductance"=>1e-3,
                "kinetic_inductance"=>2e-3,"current_scale"=>1e-3)),
            ("nonlinear.josephson_rcsj",Dict("critical_current"=>1e-5,
                "capacitance"=>1e-6,"resistance"=>1000.0)))
            instance = instantiate_model(registry,id,"xn";parameters,ports=Dict("branch"=>("a6","0")))
            assembly = ModelAssembly(registry,base;instances=[instance])
            probes = [("voltage","a6","0"),("current","xn")]
            full = compile_td(assembly;probes)
            reduced = compile_reduced_td(assembly;probes,
                options=ReductionOptions(bandwidth=100,max_order=6,rtol=1e-4,atol=1e-8))
            b = only(reduced.devices)
            @test length(b.rows) == length(instance.implementation.rows)
            @test size(b.map,1) == length(instance.implementation.coordinates)
            @test reduced.metadata.retained_nonlinear == ["xn"]
            if id == "nonlinear.josephson_rcsj"
                @test length(b.rows) == 2
                @test b.map[3,last(b.rows)] == 1
                times = range(0,1e-9;length=21)
                laws = Dict("v1"=>SinusoidalSource(1e-7,1e8;phase=-pi/2))
            else
                times = range(0,0.001;length=21)
                laws = Dict("v1"=>SinusoidalSource(0.02,100;phase=-pi/2))
            end
            f = solve_transient(full,times;waveforms=laws)
            r = solve_transient(reduced,times;waveforms=laws)
            @test maximum(abs.(f.outputs-r.outputs)) < 1e-5
            @test all(isfinite,r.state)
        end
    end

    @testset "Thousand-cell sparse compilation, no dense full spectral decomposition" begin
        elements = NetlistElement[NetlistElement("v1",:V,"src","0"),
            NetlistElement("rs",:R,"src","n0";value=50)]
        for j in 1:1000
            push!(elements,NetlistElement("l$j",:L,"n$(j-1)","n$j";value=1e-9),
                NetlistElement("c$j",:C,"n$j","0";value=1e-12))
        end
        push!(elements,NetlistElement("rl",:R,"n1000","0";value=50))
        netlist = Netlist(elements)
        full = compile_td(netlist;probes=[("voltage","n1000","0")])
        reduced = compile_reduced_td(netlist;probes=[("voltage","n1000","0")],
            options=ReductionOptions(bandwidth=1e8,max_order=64))
        @test full.metadata.full_state_count == 2000
        @test full.M isa SparseMatrixCSC && full.K isa SparseMatrixCSC
        @test nnz(full.K) < 10_000
        @test reduced.metadata.reduced_state_count < 64
        @test reduced.metadata.validation_ratio <= 1
        @test td_transfer(reduced,[0.0,1e7,1e8]) ≈ td_transfer(full,[0.0,1e7,1e8]) atol=1e-3
        times = range(0,1e-7;length=501)
        laws = Dict("v1"=>PulseSource(0,1,1e-9,5e-9,5e-9,40e-9,100e-9))
        f = solve_transient(full,times;waveforms=laws,save_state=false)
        r = solve_transient(reduced,times;waveforms=laws,save_state=false)
        @test maximum(abs.(f.outputs-r.outputs)) < 0.03
        @test size(r.state) == (reduced.metadata.dimension,0)
    end
end
