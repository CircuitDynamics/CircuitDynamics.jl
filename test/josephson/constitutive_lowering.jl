CD.@device HBEquationInductor(p,n; L=2e-9,alpha=1e-9/(3e-6),G=0.0,C=0.0) energy=:passive begin
    i = state(:i,:current)
    I(p,n) <= i+G*V(p,n)
    Q(p,n) <= C*V(p,n)
    Q(i) <= L*i+alpha*i^3
    I(i) <= -V(p,n)
end

CD.@device HBEquationRC(p,n; R=1000.0,C=1e-12) energy=:passive begin
    I(p,n) <= V(p,n)/R
    Q(p,n) <= C*V(p,n)
end

function equation_circuit(model,text;name="xlaw",pins=("a","0"))
    registry = CD.ModelRegistry()
    CD.register_model!(registry,CD.ModelDefinition("test.equation",1,_->model;
        description="Generic user equation with no backend-specific definition",
        ports=[CD.ModelPort("branch","p","n")],capabilities=[:dc,:ac,:td,:hb],
        energy=model.energy,validity="Generic constitutive lowering fixture"))
    instance = CD.instantiate_model(registry,"test.equation",name;
        ports=Dict("branch"=>pins))
    return CD.compile_models(CD.ModelAssembly(registry,CD.parse_netlist(text);instances=[instance]))
end

function flux_equation(;linear=2e-9,quadratic=0.0,cubic=0.0,quintic=0.0)
    kernel = y -> begin
        v,i = y
        q = linear*i+quadratic*i^2+cubic*i^3+quintic*i^5
        slope = linear+2quadratic*i+3cubic*i^2+5quintic*i^4
        CD.SVector(q),CD.SVector(-v),CD.SMatrix{1,2}(0.0,slope),
            CD.SMatrix{1,2}(-1.0,0.0)
    end
    return CD.BranchConstitutive([CD._nl_v(),CD._nl_i()],[CD._nl_v()],
        [CD._nl_flux()],[2],kernel;energy=:lossless)
end

function phase_equation(;phi=SD.REDUCED_FLUX_QUANTUM,linear=2e-6,
        quadratic=0.0,cubic=0.0,conductance=0.001,capacitance=1e-12)
    kernel = y -> begin
        v,i,phase = y
        current = linear*phase+quadratic*phase^2+cubic*phase^3
        slope = linear+2quadratic*phase+3cubic*phase^2
        CD.SVector(capacitance*v,phi*phase),
            CD.SVector(current+conductance*v-i,-v),
            CD.SMatrix{2,3}(capacitance,0.0,0.0,0.0,0.0,phi),
            CD.SMatrix{2,3}(conductance,-1.0,-1.0,0.0,slope,0.0)
    end
    phase = CD.ConstitutiveQuantity("phase",:phase,:radian)
    return CD.BranchConstitutive([CD._nl_v(),CD._nl_i(),phase],
        [CD._nl_i(),CD._nl_v()],[CD._nl_q(),CD._nl_flux()],[1,3],kernel;
        energy=:passive)
end

function check_equation_backends(c;spectrum=ComplexF64[2e-5,1e-5-3e-6im,0,0],
        backend_options=(approximate=true,),kwargs...)
    p = CD.NonlinearHBProblem(c,1e9,length(spectrum)-1;
        source_spectra=Dict("iinput"=>spectrum),samples=65)
    native = CD.solve_hb(p;operating_point=:auto,continuation=:none,atol=1e-10,rtol=1e-9)
    result = CD.solve_hb(p;backend=:josephson,operating_point=:auto,continuation=:none,
        atol=1e-10,rtol=1e-9,backend_options,kwargs...)
    @test result.converged && result.solver === :josephson
    @test result.residual_norm <= result.tolerance
    @test norm((result.state-native.state)./c.state_scales,Inf) < 2e-6
    residual = CD.hb_coordinates(CD.hb_residual(p,result.state))
    @test norm(residual./repeat(c.row_scales,2p.harmonics+1),Inf) <= result.tolerance
    @test Matrix(result.jacobian) ≈ CD.hb_jacobian(p,result.state) rtol=1e-12 atol=1e-12
    return p,result,native
end

@testset "Generic constitutive JC lowering and approximation policy" begin
    @testset "Exact polynomial CPR is not a built-in model whitelist" begin
        model = phase_equation(;quadratic=0.3e-6,cubic=0.2e-6,
            phi=1.03SD.REDUCED_FLUX_QUANTUM)
        c = equation_circuit(model,"Iinput 0 a DC 1e-7")
        spectrum = ComplexF64[1e-7,1e-8-0.4e-8im,0,0]
        p,result,native = check_equation_backends(c;spectrum,
            backend_options=(approximate=false,approximation_order=1,))
        @test CD.model_state(result,"xlaw.phase") ≈ CD.model_state(native,"xlaw.phase")
        @test CD.branch_current(result,"xlaw") ≈ spectrum atol=1e-15
        warm = CD.solve_hb(p;backend=:josephson,initial=native,continuation=:none,
            backend_options=(approximate=false,))
        @test warm.state ≈ result.state atol=1e-10
    end
    @testset "Analytic current-phase equation uses an acknowledged finite expansion" begin
        base = phase_equation()
        kernel = y -> begin
            v,i,phase = y
            CD.SVector(1e-12*v,SD.REDUCED_FLUX_QUANTUM*phase),
                CD.SVector(2e-6*expm1(phase)+0.001v-i,-v),
                CD.SMatrix{2,3}(1e-12,0.0,0.0,0.0,0.0,SD.REDUCED_FLUX_QUANTUM),
                CD.SMatrix{2,3}(0.001,-1.0,-1.0,0.0,2e-6*exp(phase),0.0)
        end
        model = CD.BranchConstitutive(base.coordinates,base.rows,base.storage_rows,
            base.storage_indices,kernel;energy=:passive)
        c = equation_circuit(model,"Iinput 0 a DC 1e-7")
        p,result,native = check_equation_backends(c;
            spectrum=ComplexF64[1e-7,1e-8-0.4e-8im,0,0],
            backend_options=(approximate=true,))
        @test CD.model_state(result,"xlaw.phase") ≈ CD.model_state(native,"xlaw.phase")
        @test_throws ArgumentError CD.solve_hb(p;backend=:josephson,
            operating_point=:auto,backend_options=(approximate=false,))
    end
    @testset "Generic flux inversion includes, but is not specific to, kinetic inductance" begin
        kinetic = SD.KineticInductor(;geometric_inductance=1e-9,
            kinetic_inductance=1e-9,current_scale=1e-3)
        generic = flux_equation(;cubic=1e-9/(3e-6))
        for model in (kinetic,generic),pins in (("a","0"),("0","a"))
            c = equation_circuit(model,"Iinput 0 a DC 2e-5";pins)
            p,result,native = check_equation_backends(c;
                backend_options=(approximate=false,model_approximations=Dict("XLAW"=>true),))
            @test CD.branch_current(result,"xlaw") ≈
                (pins[1] == "a" ? 1 : -1).*p.sources["iinput"] atol=1e-14
            warm = CD.solve_hb(p;backend=:josephson,initial=native,continuation=:none,
                backend_options=(approximate=true,))
            @test warm.state ≈ result.state atol=1e-10
            @test_throws ArgumentError CD.solve_hb(p;backend=:josephson,
                operating_point=:auto,backend_options=(approximate=false,))
            @test_throws ArgumentError CD.solve_hb(p;backend=:josephson,
                operating_point=:auto,backend_options=(approximate=true,
                    model_approximations=Dict("xlaw"=>false),))
        end
        asymmetric = flux_equation(;quadratic=5e-7,cubic=2e-4,quintic=1.0)
        c = equation_circuit(asymmetric,"Iinput 0 a DC 2e-5")
        check_equation_backends(c;backend_options=(approximate=true,approximation_order=9,))
        linear = equation_circuit(flux_equation(),"Iinput 0 a DC 2e-5")
        check_equation_backends(linear;backend_options=(approximate=false,))
    end
    @testset "Permission warnings and invalid controls" begin
        c = equation_circuit(flux_equation(),"Iinput 0 a DC 2e-5")
        p = CD.NonlinearHBProblem(c,1e9,1;source_spectra=Dict("iinput"=>[2e-5,1e-5]))
        @test_logs (:warn,r"approximate=true.*suppress") CD.solve_hb(p;
            backend=:josephson,operating_point=:auto)
        @test_logs CD.solve_hb(p;backend=:josephson,operating_point=:auto,
            backend_options=(approximate=true,))
        @test_logs CD.solve_hb(p;backend=:josephson,operating_point=:auto,
            backend_options=(approximate=false,))
        @test_logs CD.solve_hb(p;backend=:josephson,operating_point=:auto,
            backend_options=(approximate=true,approximation_order=64,))
        for options in ((approximate=1,), (approximate=:auto,),
                (approximate=true,approximation_order=0,),
                (approximate=true,approximation_order=65,),
                (approximate=true,approximation_order=true,),
                (approximate=true,model_approximations=Dict("absent"=>true),),
                (approximate=true,model_approximations=Dict("xlaw"=>1),),
                (approximate=true,model_approximations=Dict("xlaw"=>true,"XLAW"=>false),))
            @test_throws ArgumentError CD.solve_hb(p;backend=:josephson,
                operating_point=:auto,backend_options=options)
        end
        @testset "Existing @device equations lower without a second definition" begin
            registry = CD.ModelRegistry()
            instances = [
                CD.device_instance(HBEquationInductor(;G=0.002,C=5e-13),"xcoil";terminals=["a","0"]),
                CD.device_instance(HBEquationRC(),"xrc";terminals=["a","0"])]
            c = CD.compile_models(CD.ModelAssembly(registry,
                CD.parse_netlist("Iinput 0 a DC 2e-5");instances))
            p,result,native = check_equation_backends(c;
                backend_options=(approximate=false,model_approximations=Dict("xcoil"=>true),))
            @test CD.model_state(result,"xcoil.i") ≈ CD.model_state(native,"xcoil.i") atol=1e-14
            warm = CD.solve_hb(p;backend=:josephson,initial=native,
                backend_options=(approximate=true,))
            @test warm.state ≈ result.state atol=1e-10
        end
        @testset "Mixed exact junction and approximated flux law share physical units" begin
            registry = CD.load_nonlinear_catalog()
            junction = CD.instantiate_model(registry,"nonlinear.josephson_rcsj","xjj";
                parameters=Dict("critical_current"=>1e-6),
                ports=Dict("branch"=>("b","0")))
            coil = CD.instantiate_model(registry,"nonlinear.kinetic_inductor","xki";
                ports=Dict("branch"=>("a","b")))
            c = CD.compile_models(CD.ModelAssembly(registry,
                CD.parse_netlist("Iinput 0 a DC 1e-7");instances=[junction,coil]))
            p,result,native = check_equation_backends(c;
                spectrum=ComplexF64[1e-7,1e-8-0.3e-8im,0,0],
                backend_options=(approximate=false,model_approximations=Dict("xki"=>true),))
            @test CD.branch_current(result,"xki") ≈ CD.branch_current(native,"xki") atol=1e-15
            @test CD.model_state(result,"xjj.phase") ≈ CD.model_state(native,"xjj.phase")
        end
    end
    @testset "Finite approximations cannot bypass the original residual" begin
        c = equation_circuit(flux_equation(;cubic=1e-9/(3e-6)),
            "Iinput 0 a DC 1e-4")
        p = CD.NonlinearHBProblem(c,1e9,3;
            source_spectra=Dict("iinput"=>ComplexF64[1e-4,5e-5,0,0]),samples=65)
        err = try
            CD.solve_hb(p;backend=:josephson,operating_point=:auto,
                continuation=:none,backend_options=(approximate=true,approximation_order=1,))
        catch exception
            exception
        end
        @test err isa CD.NonlinearConvergenceError
        @test err.reason === :residual
        @test occursin("approximation_order",sprint(showerror,err))
        result = CD.solve_hb(p;backend=:josephson,operating_point=:auto,
            continuation=:none,backend_options=(approximate=true,approximation_order=9,))
        @test result.residual_norm <= result.tolerance
    end
end
