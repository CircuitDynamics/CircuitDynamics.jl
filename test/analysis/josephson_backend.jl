using Test
using CircuitDynamics
using SuperconductingDevices

@testset "Optional HB backend selection" begin
    registry = ModelRegistry()
    model = JosephsonJunction()
    CircuitDynamics.register_model!(registry,
        ModelDefinition("test.backend_jj",1,_->model;
            description="Built-in JJ backend selection fixture",
            ports=[ModelPort("branch","p","n")],capabilities=[:dc,:ac,:td,:hb],
            energy=:passive,validity="Librating zero-well Josephson phase"))
    instance = instantiate_model(registry,"test.backend_jj","xjj";
        ports=Dict("branch"=>("a","0")))
    c = compile_models(ModelAssembly(registry,parse_netlist("I1 0 a DC 1e-7");
        instances=[instance]))
    p = NonlinearHBProblem(c,1e9,1;source_spectra=Dict("i1"=>[1e-7,1e-8]))
    @test CircuitDynamics.hb_backend_descriptor(model) ==
        (;kind=:rcsj,critical_current=1e-6,resistance=1000.0,capacitance=1e-12,
            phi_bar=REDUCED_FLUX_QUANTUM)
    @test CircuitDynamics.hb_backend_descriptor(only(c.blocks).instance.implementation) ==
        CircuitDynamics.hb_backend_descriptor(model)
    @testset "Trusted descriptor preserves the exact RCSJ law" begin
        ic,r,cap,phi = 2.3e-6,730.0,8e-13,1.05*REDUCED_FLUX_QUANTUM
        junction = JosephsonJunction(;critical_current=ic,
            resistance=r,capacitance=cap,phi_bar=phi)
        @test CircuitDynamics.hb_backend_descriptor(junction) ==
            (;kind=:rcsj,critical_current=ic,resistance=r,capacitance=cap,phi_bar=phi)
        for (v,i,delta) in ((0.0,0.0,0.0),(2e-6,-1e-7,0.3),(-4e-6,3e-7,-0.6))
            values = CircuitDynamics.constitutive_values(junction,[v,i,delta])
            @test values.q ≈ [cap*v,phi*delta]
            @test values.f ≈ [ic*sin(delta)+v/r-i,-v]
            @test values.dq == [cap 0.0 0.0;0.0 0.0 phi]
            @test values.df ≈ [1/r -1.0 ic*cos(delta);-1.0 0.0 0.0]
        end
        opaque = BranchConstitutive(junction.coordinates,junction.rows,junction.storage_rows,
            junction.storage_indices,y->junction.kernel(y);validity=junction.validity)
        @test CircuitDynamics.hb_backend_descriptor(opaque) === nothing
        @test CircuitDynamics.constitutive_values(opaque,[2e-6,-1e-7,0.3]).f ==
            CircuitDynamics.constitutive_values(junction,[2e-6,-1e-7,0.3]).f
    end
    @test solve_hb(p;operating_point=:auto,backend=:native).state ≈
        solve_hb(p;operating_point=:auto).state
    unknown = try
        solve_hb(p;operating_point=:auto,backend=:unknown)
    catch exception
        exception
    end
    @test unknown isa ArgumentError
    @test occursin("unknown HB backend",sprint(showerror,unknown))
    @test_throws ArgumentError solve_hb(p;operating_point=:auto,
        backend_options=(method=:unrecognized,))
    if Base.get_extension(CircuitDynamics,:CircuitDynamicsJosephsonCircuitsExt) === nothing
        err = try
            solve_hb(p;operating_point=:auto,backend=:josephson)
        catch exception
            exception
        end
        @test err isa ArgumentError
        @test occursin("using JosephsonCircuits",sprint(showerror,err))
    end
end
