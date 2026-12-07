using TOML

function nonlinear_fixture(id, text; parameters=Dict(), positive="a",negative="0",name="xmodel")
    registry=load_nonlinear_catalog()
    model=instantiate_model(registry,id,name;parameters,ports=Dict("branch"=>(positive,negative)))
    circuit=compile_models(ModelAssembly(registry,parse_netlist(text);instances=[model]))
    return circuit,model
end

function check_constitutive_jacobian(model,y,scales)
    v=constitutive_values(model,y)
    qfd,ffd=zeros(size(v.dq)),zeros(size(v.df))
    for j in eachindex(y)
        h=1e-5*max(abs(y[j]),scales[j])
        yp,ym=copy(y),copy(y)
        yp[j]+=h; ym[j]-=h
        vp,vm=constitutive_values(model,yp),constitutive_values(model,ym)
        qfd[:,j].=(vp.q-vm.q)/(2h)
        ffd[:,j].=(vp.f-vm.f)/(2h)
    end
    @test norm((qfd-v.dq).*transpose(scales),Inf) <= 2e-8*max(norm(v.dq.*transpose(scales),Inf),1e-30)
    @test norm((ffd-v.df).*transpose(scales),Inf) <= 2e-8*max(norm(v.df.*transpose(scales),Inf),1e-30)
end

function check_global_jacobian(c,x)
    v=nonlinear_values(c,x)
    qfd,ffd=zeros(size(v.dq)),zeros(size(v.df))
    for j in eachindex(x)
        h=1e-5*max(abs(x[j]),c.state_scales[j])
        xp,xm=copy(x),copy(x)
        xp[j]+=h; xm[j]-=h
        vp,vm=nonlinear_values(c,xp),nonlinear_values(c,xm)
        qfd[:,j].=(vp.q-vm.q)/(2h)
        ffd[:,j].=(vp.f-vm.f)/(2h)
    end
    @test norm((qfd-v.dq).*transpose(c.state_scales),Inf) <= 2e-8*max(norm(v.dq.*transpose(c.state_scales),Inf),1e-30)
    @test norm((ffd-v.df).*transpose(c.state_scales),Inf) <= 2e-8*norm(v.df.*transpose(c.state_scales),Inf)
end

function check_hb_jacobian(p,result)
    x=hb_coordinates(result.state)
    J=hb_jacobian(p,result.state)
    fd=zeros(size(J))
    scales=repeat(p.circuit.state_scales,2p.harmonics+1)
    for j in eachindex(x)
        h=1e-5*max(abs(x[j]),scales[j])
        xp,xm=copy(x),copy(x)
        xp[j]+=h; xm[j]-=h
        n=length(p.circuit.unknown_names)
        rp=hb_coordinates(hb_residual(p,hb_coefficients(xp,n,p.harmonics)))
        rm=hb_coordinates(hb_residual(p,hb_coefficients(xm,n,p.harmonics)))
        fd[:,j].=(rp-rm)/(2h)
    end
    rows=repeat(p.circuit.row_scales,2p.harmonics+1)
    @test norm((fd-J).*transpose(scales)./rows,Inf) < 2e-6*norm(J.*transpose(scales)./rows,Inf)
end

@testset "Shared nonlinear constitutive foundation" begin
    @testset "Catalog, units, derivatives, physical storage" begin
        registry=load_nonlinear_catalog()
        @test length(model_ids(registry))==4
        for (id,version) in model_ids(registry)
            definition=registry.definitions[(id,version)]
            @test definition.capabilities==[:dc,:ac,:td,:hb]
            @test definition.noise==:unsupported
            @test length(definition.ports)==1
            @test !isempty(definition.validity)
        end
        @test_throws ArgumentError instantiate_model(registry,"nonlinear.kinetic_inductor","xk";
            parameters=Dict("geometric_inductance"=>SIValue(1,:farad)),ports=Dict("branch"=>("a","0")))
        @test_throws ArgumentError instantiate_model(registry,"nonlinear.diode","xd";
            parameters=Dict("saturation_current"=>0),ports=Dict("branch"=>("a","0")))
        @test_throws ArgumentError instantiate_model(registry,"nonlinear.capacitor","xc";
            parameters=Dict("unknown"=>1),ports=Dict("branch"=>("a","0")))
        @test_throws ArgumentError ConstitutiveQuantity("bad",:phase,:volt)
        @test_throws ArgumentError KineticInductor(geometric_inductance=0,kinetic_inductance=0)
        @test_throws ArgumentError NonlinearCapacitor(cubic=-1)
        @test_throws ArgumentError JosephsonJunction(critical_current=0)
        data=TOML.parsefile(joinpath(@__DIR__,"..","..","models","catalog.toml"))
        filter!(entry->startswith(entry["id"],"nonlinear."),data["models"])
        data["unknown"]=1
        @test_throws ArgumentError CircuitDynamics._load_model_catalog(data;definitions=CircuitDynamics.BUILTIN_NONLINEAR_FACTORIES)
        diode=Diode(saturation_current=1e-6,thermal_voltage=0.1)
        charge_diode=DiodeModel(diode;capacitance=1e-6,transit_time=1e-4)
        check_constitutive_jacobian(charge_diode,[0.2,2e-6],[1.0,1e-3])
        @test constitutive_values(charge_diode,[0.2,0.0]).dq[1,1] ≈ 1e-6+1e-4*device_conductance(diode,0.2)
        h=1e-5
        @test (constitutive_energy(charge_diode,[0.2+h,0])-constitutive_energy(charge_diode,[0.2-h,0]))/(2h) ≈
            0.2*constitutive_values(charge_diode,[0.2,0]).dq[1,1] rtol=2e-9
        @test_throws DomainError constitutive_values(charge_diode,[1000.0,0.0])
        diffusion=DiodeModel(diode;transit_time=1e-4)
        for v in (-1e-9,1e-9)
            @test constitutive_energy(diffusion,[v,0])>0
            @test constitutive_energy(diffusion,[v,0])≈1e-4*1e-6*v^2/(2*0.1) rtol=1e-7
        end
        capacitor=NonlinearCapacitor(capacitance=1e-6,cubic=2e-5)
        check_constitutive_jacobian(capacitor,[0.3,1e-3],[1.0,1e-3])
        @test constitutive_values(capacitor,[0.3,0.0]).dq[1,1] ≈ 2.8e-6
        @test (constitutive_energy(capacitor,[0.3+h,0])-constitutive_energy(capacitor,[0.3-h,0]))/(2h) ≈
            0.3*constitutive_values(capacitor,[0.3,0]).dq[1,1] rtol=2e-9
        kinetic=KineticInductor(geometric_inductance=2e-6,kinetic_inductance=3e-6,current_scale=1e-3)
        check_constitutive_jacobian(kinetic,[0.01,1.2e-3],[1.0,1e-3])
        for current in (-2e-3,-1e-3,0.0,1e-3,2e-3)
            h=1e-8
            dE=(constitutive_energy(kinetic,[0,current+h])-constitutive_energy(kinetic,[0,current-h]))/(2h)
            diffL=constitutive_values(kinetic,[0,current]).dq[1,2]
            @test diffL ≈ 2e-6+3e-6*(1+(current/1e-3)^2)
            @test dE ≈ current*diffL rtol=2e-9 atol=1e-20
            @test constitutive_energy(kinetic,[0,current])>=0
        end
        jj=JosephsonJunction(critical_current=1e-6,capacitance=1e-12,resistance=1000)
        check_constitutive_jacobian(jj,[1e-6,2e-7,0.2],[1e-3,1e-6,1.0])
        phase=0.3; h=1e-5
        @test (constitutive_energy(jj,[0,0,phase+h])-constitutive_energy(jj,[0,0,phase-h]))/(2h) ≈
            REDUCED_FLUX_QUANTUM*1e-6*sin(phase) rtol=1e-9
        @test constitutive_dissipation(jj,[2e-6,0,0]) ≈ 4e-15
        @test_throws ArgumentError BranchConstitutive(jj.coordinates,jj.rows,jj.storage_rows,
            jj.storage_indices,jj.kernel;events=[])
        @test_throws ArgumentError BranchConstitutive(jj.coordinates,jj.rows,jj.storage_rows,
            jj.storage_indices,jj.kernel;input_storage=true)
        custom=BranchConstitutive([ConstitutiveQuantity("v",:voltage,:volt),ConstitutiveQuantity("i",:current,:ampere)],
            [ConstitutiveQuantity("kcl",:current,:ampere)],[ConstitutiveQuantity("q",:charge,:coulomb)],Int[],
            y->([0.0],[y[1]^3-y[2]],zeros(1,2),reshape([3y[1]^2,-1.0],1,2));
            energy=:passive,loss_kernel=y->y[1]^4)
        register_model!(registry,ModelDefinition("test.authored_branch",1,p->custom;
            description="Trusted smooth authored cubic resistor",ports=[ModelPort("branch","p","n")],
            capabilities=[:dc,:ac,:td,:hb],validity="finite real cubic law",energy=:passive))
        authored=instantiate_model(registry,"test.authored_branch","xa";ports=Dict("branch"=>("a","0")))
        ca=compile_models(ModelAssembly(registry,parse_netlist("V1 a 0 DC 0.2");instances=[authored]))
        opa=solve_dc(ca)
        @test branch_current(opa,"xa")≈0.008
        @test only(branch_current(solve_ac(ca,1000;operating_point=opa,sources=Dict("v1"=>0.01)),"xa"))≈0.0012
        qbad=BranchConstitutive(custom.coordinates,custom.rows,custom.storage_rows,Int[],
            y->([y[1]],[y[1]-y[2]],reshape([1.0,0.0],1,2),reshape([1.0,-1.0],1,2)))
        @test_throws ArgumentError constitutive_values(qbad,[0.,0.])
    end

    @testset "One diode circuit in DC/AC/TD/HB" begin
        pars=Dict("saturation_current"=>1e-6,"thermal_voltage"=>0.1,
            "capacitance"=>1e-6,"transit_time"=>1e-4)
        c,m=nonlinear_fixture("nonlinear.diode","V1 s 0 DC 0.2 AC 0.01\nR1 s a 100";parameters=pars)
        @test c isa CompiledNonlinearCircuit
        @test c.unknown_names==["v:s","v:a","i:v1","i:xmodel"]
        @test c.row_units==[:ampere,:ampere,:volt,:ampere]
        @test c.storage_names==["xmodel.voltage"]
        op=solve_dc(c)
        diode=Diode(saturation_current=1e-6,thermal_voltage=0.1)
        v=node_voltage(op,"a")
        @test (0.2-v)/100 ≈ device_current(diode,v) rtol=1e-7
        @test branch_current(op,"xmodel") ≈ (0.2-v)/100 rtol=1e-7
        @test branch_current(op,"v1") ≈ -branch_current(op,"xmodel") rtol=1e-7
        check_global_jacobian(c,op.state)
        @test_throws UndefKeywordError solve_ac(c,1000)
        ac=solve_ac(c,1000;operating_point=op)
        g=device_conductance(diode,v)
        cap=1e-6+1e-4*g
        expected=0.01/(1+100*(g+2π*im*1000*cap))
        @test only(node_voltage(ac,"a")) ≈ expected rtol=1e-10
        f=1000.0; drive=0.04
        p=NonlinearHBProblem(c,f,7;source_spectra=Dict("v1"=>vcat([0.2,drive/2],zeros(6))))
        hb=solve_hb(p;operating_point=op,atol=1e-12,rtol=1e-10)
        @test hb.converged && hb.residual_norm<=hb.tolerance
        @test branch_current(hb,"v1")≈-branch_current(hb,"r1") rtol=1e-8
        @test maximum(abs,hb.residual./c.row_scales)<2e-8
        check_hb_jacobian(p,hb)
        oversampled=solve_hb(NonlinearHBProblem(c,f,7;source_spectra=Dict("v1"=>vcat([0.2,drive/2],zeros(6))),samples=113);
            initial=hb,atol=1e-12,rtol=1e-10)
        @test norm(oversampled.state-hb.state,Inf)<1e-10
        dc_hb=solve_hb(NonlinearHBProblem(c,f,0);operating_point=op)
        @test real.(dc_hb.state[:,1])≈op.state
        time=collect(range(0,12/f;length=1921))
        td=solve_transient(c,time;waveforms=Dict("v1"=>SinusoidalSource(drive,f;offset=0.2)),maxstep=1/(320*f),adaptive=false)
        @test td.method==:trapezoidal
        @test td.steps>=3840
        @test norm(node_voltage(td,"a")[end-159:end]-hb_waveform(hb,time[end-159:end])[2,:],Inf)<2e-6
        for k in (1,10,100,1000,1921)
            rhs=c.source_stamps["v1"]*td.sources["v1"][k]
            @test norm(nonlinear_residual(c,td.state[:,k],td.derivative[:,k],rhs)./c.row_scales,Inf)<1e-6
            @test td.currents["r1"][k]+td.currents["v1"][k] ≈ 0 atol=1e-11
        end
        @test maximum(abs,td.energy_balance)<1e-11
        small=solve_hb(NonlinearHBProblem(c,f,3;source_spectra=Dict("v1"=>[0.2,5e-7,0,0]));operating_point=op)
        weakac=solve_ac(c,f;operating_point=op,sources=Dict("v1"=>1e-6))
        @test node_voltage(small,"a")[2] ≈ only(node_voltage(weakac,"a"))/2 rtol=1e-7
        @test_throws ArgumentError solve_hb(p)
        @test_throws ArgumentError NonlinearHBProblem(c,f,3;samples=7)
        @test_throws NonlinearConvergenceError solve_hb(p;operating_point=op,maxiter=0)
        @test_throws NonlinearConvergenceError solve_dc(c;initial=fill(1000.0,length(op.state)))
        # Callable laws are accepted (rate by ForwardDiff); non-real values are rejected.
        @test node_voltage(solve_transient(c,[0.,1e-3];waveforms=Dict("v1"=>t->0.2)),"a")[end] ≈ v rtol=1e-6
        @test_throws ArgumentError solve_transient(c,[0.,1.];waveforms=Dict("v1"=>t->"0.2"))
        @test_throws ArgumentError model_waves(td,"xmodel","branch")
        @test_throws ArgumentError model_noise(m)
    end

    @testset "Nonlinear charge Phase-2 gate and linear limit" begin
        c,_=nonlinear_fixture("nonlinear.capacitor","V1 s 0 DC 0.1\nR1 s a 100";
            parameters=Dict("capacitance"=>1e-6,"cubic"=>2e-5))
        op=solve_dc(c)
        ac=solve_ac(c,1000;operating_point=op,sources=Dict("v1"=>1))
        @test only(node_voltage(ac,"a")) ≈ 1/(1+2π*im*1000*100*1.2e-6)
        f=1000.0
        hb=solve_hb(NonlinearHBProblem(c,f,17;source_spectra=Dict("v1"=>vcat([0.1,0.15],zeros(16))));operating_point=op)
        @test abs(node_voltage(hb,"a")[3])>1e-4
        @test abs(node_voltage(hb,"a")[4])>1e-4
        times=collect(range(0,10/f;length=1601))
        td=solve_transient(c,times;waveforms=Dict("v1"=>SinusoidalSource(0.3,f;offset=0.1)),maxstep=1/(640*f))
        @test norm(node_voltage(td,"a")[end-159:end]-hb_waveform(hb,times[end-159:end])[2,:],Inf)<1e-5
        @test maximum(abs,td.energy_balance)<2e-10
        cl,_=nonlinear_fixture("nonlinear.capacitor","V1 s 0 DC 0.1 AC 0.3\nR1 s a 100";
            parameters=Dict("capacitance"=>1e-6,"cubic"=>0.0))
        linear=compile_netlist(parse_netlist("V1 s 0 DC 0.1 AC 0.3\nR1 s a 100\nC1 a 0 1u"))
        opl=solve_dc(cl)
        @test node_voltage(opl,"a")≈only(node_voltage(solve_dc(linear),"a"))
        @test node_voltage(solve_ac(cl,f;operating_point=opl),"a")≈node_voltage(solve_ac(linear,Frequency([f])),"a")
        hbl=solve_hb(NonlinearHBProblem(cl,f,3;source_spectra=Dict("v1"=>[0.1,0.15,0,0]));operating_point=opl)
        @test node_voltage(hbl,"a")≈node_voltage(solve_harmonics(linear,f,3;source_spectra=Dict("v1"=>[0.1,0.15,0,0])),"a")
        tl=[0.,1e-5,2e-5,3e-5]
        nltd=solve_transient(cl,tl;initial=Dict("xmodel.voltage"=>0.1),
            waveforms=Dict("v1"=>0.3),maxstep=1e-6,adaptive=false)
        ltd=solve_transient(linear,tl;initial=Dict("c1"=>0.1),waveforms=Dict("v1"=>0.3),maxstep=1e-6)
        @test node_voltage(nltd,"a")≈node_voltage(ltd,"a") rtol=1e-9
        @test_throws ArgumentError initialize_nonlinear(cl;initial=Dict())
        @test_throws CircuitSolveError initialize_nonlinear(cl;initial=zeros(length(cl.unknown_names)))
        state=initialize_nonlinear(cl;initial=Dict("xmodel.voltage"=>0.15))
        @test state.state[2]≈0.15
        @test norm(nonlinear_residual(cl,state.state,state.derivative,cl.source_stamps["v1"]*0.1),Inf)<1e-12
    end

    @testset "RCSJ DC bias, resonator, nonlinear periodic/TD" begin
        c,_=nonlinear_fixture("nonlinear.josephson_rcsj","I1 0 a DC 0.3u")
        op=solve_dc(c)
        phase=asin(0.3)
        @test model_state(op,"xmodel.phase")≈phase rtol=1e-9
        @test node_voltage(op,"a")==0
        @test branch_current(op,"xmodel")≈3e-7
        @test c.unknown_units==[:volt,:ampere,:radian]
        @test c.storage_units==[:volt,:radian]
        check_global_jacobian(c,op.state)
        phi=REDUCED_FLUX_QUANTUM
        for bias in (0.0,0.3e-6,0.8e-6)
            b=solve_dc(c;sources=Dict("i1"=>bias),rtol=1e-11)
            l=phi/(1e-6*cos(asin(bias/1e-6)))
            ac=solve_ac(c,1e9;operating_point=b,sources=Dict("i1"=>1e-9))
            @test only(node_voltage(ac,"a"))≈1e-9/(1/1000+2π*im*1e9*1e-12+1/(2π*im*1e9*l)) rtol=1e-9
        end
        f=3e9; amplitude=0.18e-6
        p=NonlinearHBProblem(c,f,11;source_spectra=Dict("i1"=>vcat([0.3e-6,amplitude/2],zeros(10))))
        hb=solve_hb(p;operating_point=op)
        @test abs(model_state(hb,"xmodel.phase")[3])>1e-4
        @test branch_current(hb,"i1")[1:2]≈[0.3e-6,amplitude/2]
        check_hb_jacobian(p,hb)
        times=collect(range(0,100/f;length=16001))
        td=solve_transient(c,times;waveforms=Dict("i1"=>SinusoidalSource(amplitude,f;offset=0.3e-6)),
            maxstep=1/(1280*f),rtol=1e-10,atol=1e-12)
        periodic=hb_waveform(hb,times[end-159:end])
        @test norm(model_state(td,"xmodel.phase")[end-159:end]-periodic[3,:],Inf)<3e-5
        @test norm(node_voltage(td,"a")[end-159:end]-periodic[1,:],Inf)<1e-10
        @test maximum(abs,td.energy_balance)<2e-26
        for k in (1,100,1000,16001)
            @test abs(td.derivative[3,k]*phi-td.state[1,k])<1e-18
            @test norm(nonlinear_residual(c,td.state[:,k],td.derivative[:,k],
                c.source_stamps["i1"]*td.sources["i1"][k])./c.row_scales,Inf)<1e-6
        end
        weak=2e-9
        hbw=solve_hb(NonlinearHBProblem(c,f,3;source_spectra=Dict("i1"=>[0.3e-6,weak/2,0,0]));operating_point=op)
        acw=solve_ac(c,f;operating_point=op,sources=Dict("i1"=>weak))
        @test node_voltage(hbw,"a")[2]≈only(node_voltage(acw,"a"))/2 rtol=5e-6
        weaktd=solve_transient(c,times;waveforms=Dict("i1"=>SinusoidalSource(weak,f;offset=0.3e-6)),
            maxstep=1/(640*f),rtol=1e-10,atol=1e-12)
        @test norm(node_voltage(weaktd,"a")[end-159:end]-hb_waveform(hbw,times[end-159:end])[1,:],Inf) <
            2e-4*norm(hb_waveform(hbw,times[end-159:end])[1,:],Inf)
        @test_throws NonlinearConvergenceError solve_dc(c;sources=Dict("i1"=>1.1e-6))
        @test_throws ArgumentError solve_dc(c;sources=Dict("i1"=>1e-6))
        @test_throws ArgumentError solve_dc(c;initial=[0,3e-7,π-phase])
        @test_throws ArgumentError NonlinearHBProblem(c,f,3;winding=1)
        imposed,_=nonlinear_fixture("nonlinear.josephson_rcsj","V1 a 0 DC 1u")
        @test_throws ArgumentError NonlinearHBProblem(imposed,f,3)
        @test_throws NonlinearConvergenceError solve_dc(imposed)
        unstable=copy(hb.state); unstable[3,1]=π-phase
        @test_throws ArgumentError solve_hb(p;initial=unstable)
        massless,_=nonlinear_fixture("nonlinear.josephson_rcsj","I1 0 a DC 0.3u";
            parameters=Dict("capacitance"=>0.0))
        massop=solve_dc(massless)
        @test massless.storage_names==["xmodel.phase"]
        massinit=initialize_nonlinear(massless;initial=Dict("xmodel.phase"=>phase))
        @test norm(nonlinear_residual(massless,massinit.state,massinit.derivative,
            massless.source_stamps["i1"]*0.3e-6),Inf)<1e-14
    end

    @testset "Kinetic biased differential flux and harmonic convergence" begin
        c,_=nonlinear_fixture("nonlinear.kinetic_inductor","V1 s 0 DC 0.001\nR1 s a 2";
            parameters=Dict("geometric_inductance"=>1e-6,"kinetic_inductance"=>1e-6,"current_scale"=>1e-3))
        op=solve_dc(c)
        @test branch_current(op,"xmodel")≈0.5e-3
        check_global_jacobian(c,op.state)
        f=1e5
        ac=solve_ac(c,f;operating_point=op,sources=Dict("v1"=>1e-6))
        ldiff=2.25e-6
        @test only(branch_current(ac,"xmodel"))≈1e-6/(2+2π*im*f*ldiff)
        @test only(node_voltage(ac,"a"))≈2π*im*f*ldiff*only(branch_current(ac,"xmodel"))
        spectrum(h)=vcat([0.001,0.001],zeros(h-1))
        hb5=solve_hb(NonlinearHBProblem(c,f,5;source_spectra=Dict("v1"=>spectrum(5)));operating_point=op)
        hb9=solve_hb(NonlinearHBProblem(c,f,9;source_spectra=Dict("v1"=>spectrum(9)));operating_point=op)
        hb13=solve_hb(NonlinearHBProblem(c,f,13;source_spectra=Dict("v1"=>spectrum(13)));operating_point=op)
        @test abs(branch_current(hb9,"xmodel")[3])>1e-6
        @test abs(branch_current(hb9,"xmodel")[4])>1e-6
        check_hb_jacobian(hb5.problem,hb5)
        t=collect(range(0,10/f;length=1601))
        drive=Dict("v1"=>SinusoidalSource(0.002,f;offset=0.001))
        coarse=solve_transient(c,t;waveforms=drive,maxstep=1/(160*f),adaptive=false)
        fine=solve_transient(c,t;waveforms=drive,maxstep=1/(320*f),adaptive=false)
        finer=solve_transient(c,t;waveforms=drive,maxstep=1/(640*f),adaptive=false)
        # Compare a settled final cycle to an independently integrated trajectory.
        reference=hb_waveform(hb13,t[end-159:end])[4,:]
        ec=norm(branch_current(coarse,"xmodel")[end-159:end]-reference,Inf)
        ef=norm(branch_current(fine,"xmodel")[end-159:end]-reference,Inf)
        eff=norm(branch_current(finer,"xmodel")[end-159:end]-reference,Inf)
        println("NONLINEAR_KINETIC_TD_ERRORS coarse=",ec," fine=",ef," finer=",eff)
        @test ef<ec/3
        @test eff<ef/3
        @test eff<2e-8
        grid=t[end-159:end]
        e5=norm(hb_waveform(hb5,grid)-hb_waveform(hb13,grid),Inf)
        e9=norm(hb_waveform(hb9,grid)-hb_waveform(hb13,grid),Inf)
        println("NONLINEAR_KINETIC_HB_ERRORS H5=",e5," H9=",e9)
        @test e9<e5/10
        @test maximum(abs,fine.energy_balance)<1e-16
        @test_throws NonlinearConvergenceError solve_transient(c,t;waveforms=drive,maxsteps=1)
        @test_throws NonlinearConvergenceError solve_transient(c,t;waveforms=drive,maxiter=0,minstep=1/(160*f),maxstep=1/(160*f))
        refined=solve_transient(c,[0.,2e-6,4e-6];waveforms=Dict("v1"=>SinusoidalSource(0.02,f;offset=0.001)),
            maxstep=2e-6,maxiter=2,adaptive=false)
        @test refined.refinements>0
        @test refined.steps>2
        println("NONLINEAR_NEWTON_REFINEMENT steps=",refined.steps," rejected=",refined.refinements)
        @test norm(nonlinear_residual(c,refined.state[:,end],refined.derivative[:,end],
            c.source_stamps["v1"]*refined.sources["v1"][end])./c.row_scales,Inf)<1e-6
        linearc,_=nonlinear_fixture("nonlinear.kinetic_inductor","V1 s 0 DC 0.001 AC 0.002\nR1 s a 2";
            parameters=Dict("geometric_inductance"=>2e-6,"kinetic_inductance"=>0,"current_scale"=>1e-3))
        lin=compile_netlist(parse_netlist("V1 s 0 DC 0.001 AC 0.002\nR1 s a 2\nL1 a 0 2u"))
        linop=solve_dc(linearc)
        @test branch_current(linop,"xmodel")≈only(branch_current(solve_dc(lin),"l1"))
        @test node_voltage(solve_ac(linearc,f;operating_point=linop),"a")≈node_voltage(solve_ac(lin,Frequency([f])),"a")
        hblin=solve_hb(NonlinearHBProblem(linearc,f,3;source_spectra=Dict("v1"=>[0.001,0.001,0,0]));operating_point=linop)
        @test node_voltage(hblin,"a")≈node_voltage(solve_harmonics(lin,f,3;source_spectra=Dict("v1"=>[0.001,0.001,0,0])),"a")
        tl=[0.,1e-7,2e-7,3e-7]
        nlt=solve_transient(linearc,tl;initial=Dict("xmodel.current"=>0.5e-3),
            waveforms=drive,maxstep=1e-8,adaptive=false)
        lt=solve_transient(lin,tl;initial=Dict("l1"=>0.5e-3),waveforms=drive,maxstep=1e-8)
        @test branch_current(nlt,"xmodel")≈branch_current(lt,"l1") rtol=1e-9
    end

    @testset "Oriented composition, invalid topology and initialization" begin
        registry=load_nonlinear_catalog()
        a=instantiate_model(registry,"nonlinear.capacitor","xc";
            parameters=Dict("capacitance"=>1e-6,"cubic"=>1e-5),ports=Dict("branch"=>("a","b")))
        b=instantiate_model(registry,"nonlinear.kinetic_inductor","xk";
            parameters=Dict("geometric_inductance"=>1e-6,"kinetic_inductance"=>1e-6),
            ports=Dict("branch"=>("a","b")))
        c=compile_models(ModelAssembly(registry,parse_netlist("V1 s b DC 0.002\nR1 s a 2\nV0 b 0 DC 0.1");instances=[a,b]))
        op=solve_dc(c)
        @test node_voltage(op,"a","b")≈0 atol=1e-14
        @test node_voltage(op,"b")≈0.1
        @test branch_current(op,"xk")≈1e-3
        @test branch_current(op,"xc")≈0 atol=1e-14
        check_global_jacobian(c,op.state)
        ac=solve_ac(c,1e5;operating_point=op,sources=Dict("v1"=>1e-3))
        @test node_voltage(ac,"a","b")≈node_voltage(ac,"a")-node_voltage(ac,"b")
        floating,_=nonlinear_fixture("nonlinear.capacitor","R1 a b 10";positive="a",negative="b")
        @test_throws NonlinearConvergenceError solve_dc(floating)
        loop,_=nonlinear_fixture("nonlinear.capacitor","V1 a 0 DC 0.1")
        @test_throws NonlinearConvergenceError initialize_nonlinear(loop;initial=Dict("xmodel.voltage"=>0.2))
        shared,_=nonlinear_fixture("nonlinear.capacitor","V1 s 0 DC 0.1\nR1 s a 10\nC1 a 0 1u")
        @test_throws CircuitSolveError initialize_nonlinear(shared;initial=Dict("c1"=>0.1,"xmodel.voltage"=>0.2))
        linearregistry=load_model_catalog()
        rf=instantiate_model(linearregistry,"rf.attenuator","xrf";ports=Dict("input"=>("a","0"),"output"=>("b","0")))
        # RF multiports in nonlinear assemblies are lowered as exact state-space
        # blocks (TODO/17 step 3; formerly rejected).
        rfbase=parse_netlist("V1 s 0 DC 1\nRS s a 50\nRL b 0 50")
        rfc=compile_models(ModelAssembly(linearregistry,rfbase;instances=[a,rf]))
        explicit=compile_models(ModelAssembly(linearregistry,rfbase;instances=[a,state_space_instance(rf)]))
        @test rfc.E==explicit.E && rfc.K==explicit.K && rfc.unknown_names==explicit.unknown_names
        rfop=solve_dc(rfc)
        @test rfop.state==solve_dc(explicit).state
        @test node_voltage(rfop,"a")≈0.5 rtol=1e-12
        @test node_voltage(rfop,"b")≈0.5*rf.parameters["amplitude"] rtol=1e-12
        register_model!(registry,linearregistry.definitions[("electrical.resistor",1)])
        resistor=instantiate_model(registry,"electrical.resistor","xr";parameters=Dict("r"=>2.0),
            ports=Dict("branch"=>("a","0")))
        grounded=instantiate_model(registry,"nonlinear.capacitor","xg";ports=Dict("branch"=>("a","0")))
        mixed=compile_models(ModelAssembly(registry,parse_netlist("V1 a 0 DC 0.1");instances=[grounded,resistor]))
        mixedop=solve_dc(mixed)
        @test node_voltage(mixedop,"a")≈0.1
        @test solve_hb(NonlinearHBProblem(mixed,1000,0);operating_point=mixedop).converged
    end
end
