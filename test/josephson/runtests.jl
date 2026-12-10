using Test
using LinearAlgebra
using SparseArrays

if get(ENV,"CD_JC_IMPORT_ORDER","cd-first") == "jc-first"
    using JosephsonCircuits
    using CircuitDynamics
else
    using CircuitDynamics
    using JosephsonCircuits
end
using SuperconductingDevices
const CD = CircuitDynamics
const JC = JosephsonCircuits
const SD = SuperconductingDevices

function junction_circuit(text; pins=[("a","0")],phi_bar=SD.REDUCED_FLUX_QUANTUM,
        critical_current=1e-6,resistance=1000.0,capacitance=1e-12)
    registry = CD.ModelRegistry()
    model = SD.JosephsonJunction(;critical_current,resistance,capacitance,phi_bar)
    CD.register_model!(registry,CD.ModelDefinition("test.outside_catalog",1,_->model;
        description="Built-in RCSJ instantiated outside the catalog",
        ports=[CD.ModelPort("branch","p","n")],capabilities=[:dc,:ac,:td,:hb],
        energy=:passive,validity="Stable stationary or librating zero-well phase"))
    instances = [CD.instantiate_model(registry,"test.outside_catalog","xjj$i";
        ports=Dict("branch"=>pin)) for (i,pin) in enumerate(pins)]
    return CD.compile_models(CD.ModelAssembly(registry,CD.parse_netlist(text);instances))
end

function compare_backends(c,spectra;f0=1e9,h=3,samples=nothing,kwargs...)
    p = CD.NonlinearHBProblem(c,f0,h;source_spectra=spectra,samples)
    native = CD.solve_hb(p;operating_point=:auto,continuation=:none,atol=1e-10,rtol=1e-9)
    jc = CD.solve_hb(p;backend=:josephson,operating_point=:auto,continuation=:none,
        atol=1e-10,rtol=1e-9,kwargs...)
    @test jc isa CD.NonlinearHBResult
    @test jc.converged && jc.solver === :josephson
    @test jc.problem === p && jc.circuit === c
    @test jc.residual_norm <= jc.tolerance
    @test all(isreal,jc.state[:,1])
    @test norm((jc.state-native.state)./c.state_scales,Inf) < 2e-6
    residual = CD.hb_residual(p,jc.state)
    @test norm(CD.hb_coordinates(residual)./repeat(c.row_scales,2h+1),Inf) <= jc.tolerance
    @test CD.hb_coordinates(residual) ≈ CD.hb_coordinates(jc.residual) atol=1e-18 rtol=1e-6
    dimension = length(c.unknown_names)*(2h+1)
    @test size(jc.jacobian) == (dimension,dimension)
    @test Matrix(jc.jacobian) ≈ CD.hb_jacobian(p,jc.state) rtol=1e-12 atol=1e-12
    for (i,b) in enumerate(c.blocks)
        name = b.instance.name
        @test CD.model_state(jc,"$name.phase") ≈ CD.model_state(native,"$name.phase") atol=2e-7
        pins = only(b.instance.ports)
        @test CD.node_voltage(jc,pins.positive,pins.negative) ≈
            CD.node_voltage(native,pins.positive,pins.negative) atol=1e-12
        # Independent Fourier projection of the RCSJ current, not MNA assembly.
        phase = CD.model_state(jc,"$name.phase")
        voltage = CD.node_voltage(jc,pins.positive,pins.negative)
        current = CD.branch_current(jc,name)
        descriptor = CD.hb_backend_descriptor(b.instance.implementation)
        for k in 0:h
            ns = p.samples
            sine = sum(sin(real(phase[1])+sum(2real(phase[m+1]*cis(2π*m*s/ns))
                for m in 1:h))*cis(-2π*k*s/ns) for s in 0:ns-1)/ns
            expected = descriptor.critical_current*sine +
                (1/descriptor.resistance+im*2π*f0*k*descriptor.capacitance)*voltage[k+1]
            @test current[k+1] ≈ expected atol=1e-17 rtol=1e-10
            @test voltage[k+1] ≈ im*2π*f0*k*descriptor.phi_bar*phase[k+1] atol=1e-17
        end
    end
    return p,jc,native
end

@testset "Automatic JosephsonCircuits HB backend" begin
    @test Base.get_extension(CD,:CircuitDynamicsJosephsonCircuitsExt) !== nothing
    @testset "Unloaded single JJ, default phi_bar, DC and complex modes" begin
        c = junction_circuit("Iinput 0 a DC 1e-7")
        spectra = Dict("iinput"=>ComplexF64[1e-7,1e-8-0.7e-8im,0.2e-8im,0])
        p,r,native = compare_backends(c,spectra;store_jacobian=:lazy)
        @test CD.branch_current(r,"xjj1") ≈ spectra["iinput"] atol=1e-15
        @test real(CD.model_state(r,"xjj1.phase")[1]) > 0
        @test !(r.jacobian isa Union{Matrix,SparseMatrixCSC})
        @test r.iterations > 0
        v = collect(range(-0.2,0.3;length=size(r.jacobian,2)))
        @test r.jacobian*v ≈ Matrix(r.jacobian)*v rtol=1e-12 atol=1e-12
        warm = CD.solve_hb(p;backend=:josephson,initial=native,continuation=:none)
        @test warm.state ≈ r.state atol=1e-8
        op = CD.solve_dc(c)
        @test CD.solve_hb(p;backend=:josephson,operating_point=op).state ≈ r.state atol=1e-8
    end
    @testset "Custom flux unit, polarity and odd sample parity" begin
        c = junction_circuit("Iinput a 0 DC -1e-7";phi_bar=1.03*SD.REDUCED_FLUX_QUANTUM)
        compare_backends(c,Dict("iinput"=>ComplexF64[-1e-7,-1e-8im,0,0]);samples=25,
            backend_options=(method=JC.Newton(),))
        p = CD.NonlinearHBProblem(c,1e9,0;source_spectra=Dict("iinput"=>[-1e-7]))
        r = CD.solve_hb(p;backend=:josephson,operating_point=:auto,continuation=:none)
        @test real(CD.model_state(r,"xjj1.phase")[1]) ≈ asin(0.1) atol=1e-8
        @test CD.node_voltage(r,"a")[1] == 0
        biased = junction_circuit("Iinput 0 a DC 1e-7\nR1 a 0 50\nC1 a b 1e-12";
            pins=[("b","0")],phi_bar=1.03*SD.REDUCED_FLUX_QUANTUM)
        _,biased_result,_ = compare_backends(biased,
            Dict("iinput"=>ComplexF64[1e-7,1e-8im,0,0]))
        @test real(CD.node_voltage(biased_result,"a")[1]) ≈ 5e-6 atol=1e-14
    end
    @testset "Unloaded differential current source" begin
        c = junction_circuit("Iinput b a DC 1e-7";pins=[("a","0"),("b","0")])
        _,r,_ = compare_backends(c,Dict("iinput"=>ComplexF64[1e-7,1e-8im,0,0]))
        @test real(CD.model_state(r,"xjj1.phase")[1]) > 0
        @test real(CD.model_state(r,"xjj2.phase")[1]) < 0
    end
    @testset "Series ladder and floating inductive gauge" begin
        text = """
        Iinput 0 a DC 0
        Rleft a 0 50
        Rright n4 0 50
        Ccouple a n1 1e-12
        C1 n1 0 50e-15
        C2 n2 0 50e-15
        C3 n3 0 50e-15
        C4 n4 0 50e-15
        """
        c = junction_circuit(text;pins=[("n1","n2"),("n2","n3"),("n3","n4")],
            critical_current=2e-6,capacitance=100e-15)
        compare_backends(c,Dict("iinput"=>ComplexF64[0,2.5e-8,0,0]);f0=2e9)
    end
    @testset "Primitive inductor currents and mutual inductance" begin
        c = junction_circuit("""
            Iinput 0 a DC 1e-8
            L1 a b 1e-9
            L2 d c 1.2e-9
            K1 L1 L2 0.2
            R1 c 0 80
            R2 d 0 60
            """;pins=[("b","0")])
        p,r,native = compare_backends(c,Dict("iinput"=>ComplexF64[1e-8,1e-8im,0,0]))
        @test CD.branch_current(r,"l1") ≈ CD.branch_current(native,"l1") atol=1e-15
        @test CD.branch_current(r,"l2") ≈ CD.branch_current(native,"l2") atol=1e-15
    end
    @testset "Unsupported inputs and unverified convergence are errors" begin
        c = junction_circuit("Iinput 0 a DC 1e-7")
        p = CD.NonlinearHBProblem(c,1e9,3;
            source_spectra=Dict("iinput"=>ComplexF64[1e-7,2e-8,0,0]))
        for kwargs in ((solver=:direct,), (threads=false,), (harmonic_steps=:auto,),
                (continuation=:always,), (direct_limit=10,), (backend_options=(dc=false,),),
                (backend_options=(method=JC.QuasiNewton(),),),
                (backend_options=(method=JC.Newton(),),max_backtracks=3))
            @test_throws ArgumentError CD.solve_hb(p;backend=:josephson,operating_point=:auto,kwargs...)
        end
        @test_throws CD.NonlinearConvergenceError CD.solve_hb(p;backend=:josephson,
            initial=zeros(ComplexF64,size(p.source)),maxiter=0,continuation=:none)
        @test_throws CD.NonlinearConvergenceError CD.solve_hb(p;backend=:josephson,
            operating_point=:auto,continuation=:none,backend_options=(atol=1.0,))
        aliased = CD.NonlinearHBProblem(c,1e9,1;
            source_spectra=Dict("iinput"=>ComplexF64[1e-7,2e-7]))
        for jc_atol in (1e-12,1e-14)
            alias_error = try
                CD.solve_hb(aliased;backend=:josephson,operating_point=:auto,
                    continuation=:none,backend_options=(atol=jc_atol,))
            catch exception
                exception
            end
            @test alias_error isa CD.NonlinearConvergenceError
            @test alias_error.reason === :residual
            @test occursin("odd sample count",sprint(showerror,alias_error))
        end
        bad_initial = zeros(ComplexF64,size(p.source))
        bad_initial[end,2] = 0.1
        @test_throws ArgumentError CD.solve_hb(p;backend=:josephson,initial=bad_initial)
        voltage = junction_circuit("Vinput a 0 DC 0")
        pv = CD.NonlinearHBProblem(voltage,1e9,1)
        @test_throws ArgumentError CD.solve_hb(pv;backend=:josephson,operating_point=:auto)
        registry = CD.load_nonlinear_catalog()
        diode = CD.instantiate_model(registry,"nonlinear.diode","xd";
            ports=Dict("branch"=>("a","0")))
        unsupported = CD.compile_models(CD.ModelAssembly(registry,
            CD.parse_netlist("Iinput 0 a DC 0");instances=[diode]))
        @test_throws ArgumentError CD.solve_hb(CD.NonlinearHBProblem(unsupported,1e9,1);
            backend=:josephson,operating_point=:auto)
        loop = junction_circuit("Iinput 0 a DC 1e-7\nL1 a 0 1e-9")
        @test_throws ArgumentError CD.solve_hb(CD.NonlinearHBProblem(loop,1e9,1);
            backend=:josephson,operating_point=:auto)
        floating = junction_circuit("Iinput 0 a DC 0\nC1 a 0 1e-12\nC2 b 0 1e-12";
            pins=[("a","b")])
        fp = CD.NonlinearHBProblem(floating,1e9,1)
        @test_throws ArgumentError CD.solve_hb(fp;backend=:josephson,
            initial=zeros(ComplexF64,size(fp.source)))
    end
    include("catalog_example.jl")
    include("primitive_dc.jl")
    include("singular_mna.jl")
    include("constitutive_lowering.jl")
    @testset "Extension import orders" begin
        include("import_orders.jl")
    end
end
