@testset "Model realization validation, physical constraints and capability errors" begin
    z = zeros(0, 0)
    @test_throws ArgumentError RealMultiport(z, z, zeros(0, 1), zeros(1, 0), ones(1, 1), [-1])
    @test_throws ArgumentError RealMultiport(z, z, zeros(0, 1), zeros(1, 0), ones(1, 1), [50im])
    @test_throws ArgumentError RealMultiport(z, z, zeros(0, 1), zeros(1, 0), fill(NaN, 1, 1), [50])
    @test_throws DimensionMismatch RealMultiport(ones(2, 2), ones(1, 1), ones(1, 1), ones(1, 1), ones(1, 1), [50])
    @test_throws CircuitSolveError RealMultiport(zeros(1, 1), fill(-1.0, 1, 1), ones(1, 1), ones(1, 1), zeros(1, 1), [50])
    @test_throws ArgumentError RealMultiport(ones(1, 1), ones(1, 1), ones(1, 1), ones(1, 1), zeros(1, 1), [50])
    @test_throws ArgumentError RealMultiport(z, z, zeros(0, 1), zeros(1, 0), fill(2.0, 1, 1), [50]; energy=:passive)
    @test_throws ArgumentError RealMultiport(z, z, zeros(0, 1), zeros(1, 0), fill(0.5, 1, 1), [50]; energy=:lossless)
    @test_throws ArgumentError RealMultiport(ones(1, 1), fill(-1.0, 1, 1), ones(1, 1), zeros(1, 1), zeros(1, 1), [50];
        energy=:passive, storage=fill(-1.0, 1, 1))
    @test_throws ArgumentError RealMultiport(ones(1, 1), fill(-1.0, 1, 1), ones(1, 1), zeros(1, 1), zeros(1, 1), [50];
        energy=:passive)
    @test_throws ArgumentError ModelPort("p", "a", "a")
    @test_throws ArgumentError ModelPort("p", "a", "0"; reference=0)
    @test_throws ArgumentError ModelParameter("r", :ohm, 50; lower=100)
    @test_throws ArgumentError ModelParameter("r", :ohm, 50; lower=true)
    @test_throws ArgumentError ModelParameter("r", :unknown, 50)
    @test_throws ArgumentError SIValue(Inf, :ohm)

    registry = load_model_catalog()
    hidden_source = ModelDefinition("invalid.hidden_source", 1,
        p -> MetaComponent("hidden_source", ["p","n"], "V1 p n 1");
        description="invalid hidden excitation", ports=[ModelPort("branch","p","n")],
        validity="test", energy=:lumped_passive)
    @test_throws ArgumentError register_model!(registry, hidden_source)
    @test_throws ArgumentError register_model!(registry, registry.definitions[("rf.circulator",1)])
    @test_throws ArgumentError ModelDefinition("invalid.capability",1,p->1;
        description="test",ports=[ModelPort("p","a","b")],validity="test",capabilities=[:noise])
    @test_throws ArgumentError ModelDefinition("invalid.noise",1,p->1;
        description="test",ports=[ModelPort("p","a","b")],validity="test",noise=:inferred)

    # The full state block can be nonsymmetric, provided its E is invertible.
    pole = 2pi*1e6
    E = [1.0 0.2; 0.0 2.0]
    P = [0.0 1.0; 1.0 0.0]
    model = RealMultiport(E, -pole.*E, pole.*E, 0.5.*P, zeros(2,2), [25.0,75.0];
        energy=:passive, storage=(0.5/pole).*Matrix{Float64}(I,2,2),
        state_units=fill(:sqrt_watt,2))
    definition = ModelDefinition("custom.nonsymmetric",1,p->CircuitDynamics._copy_multiport(model);
        description="checked nonsymmetric E",ports=[
            ModelPort("p1","p1p","p1n";reference=25),
            ModelPort("p2","p2p","p2n";reference=75)],
        validity="real finite stable illustrative realization",energy=:passive)
    register_model!(registry, definition)
    custom = instantiate_model(registry,"custom.nonsymmetric","xcustom";
        ports=Dict("p1"=>("p1","0"),"p2"=>("p2","0")))
    base = parse_netlist("V1 d1 0 DC 1 AC 2\nR1 d1 p1 25\nR2 p2 0 75")
    c = compile_models(ModelAssembly(registry,base;instances=[custom]))
    @test c.E != transpose(c.E)
    ac = solve_ac(c,Frequency([1e6]))
    @test model_fd_residual(ac) < 1e-9
    waves1, waves2 = model_waves(ac,"xcustom","p1"), model_waves(ac,"xcustom","p2")
    @test waves2.outgoing[1]/waves1.incoming[1] ≈ 0.5/(1+im)
    @test node_voltage(ac,"p2")[1] ≈ sqrt(75/25)*0.5/(1+im)
    td = solve_transient(c,collect(range(0,1e-6;length=201));initial=Dict())
    @test model_td_residual(td) < 1e-8
    @test maximum(abs,td.energy_balance) < 1e-15
    @test all(isfinite,model_state(td,"xcustom"))
    @test_throws ArgumentError model_waves(ac,"missing","p1")
    @test_throws ArgumentError model_waves(ac,"xcustom","missing")
    @test_throws ArgumentError symbolic_circuit(c)
    @test_throws ArgumentError sciml_circuit(c,(0,1))
    @test_throws ArgumentError HBProblem(1e6,3,c)
    @test_throws ArgumentError netlist_network(c,Frequency([1e6]))

    amp = instantiate_model(registry,"rf.amplifier.lowpass","xamp";
        ports=Dict("input"=>("in","0"),"output"=>("out","0")),reservoir="supply")
    normal = parse_netlist("V1 drive 0 DC 1 AC 2\nRsrc drive in 50\nRload out 0 50")
    circuit = compile_models(ModelAssembly(registry,normal;instances=[amp]))
    @test_throws ArgumentError ModelAssembly(registry,normal;instances=[amp,amp])
    duplicate = parse_netlist("V1 drive 0 1\nV2 drive 0 1\nRsrc drive in 50\nRload out 0 50")
    @test_throws CircuitSolveError compile_models(ModelAssembly(registry,duplicate;instances=[amp]))
    floating_amp = instantiate_model(registry,"rf.amplifier.lowpass","xfloating";
        ports=Dict("input"=>("in","g"),"output"=>("out","g")),reservoir="supply")
    floating = parse_netlist("V1 drive g 1\nRsrc drive in 50\nRload out g 50")
    @test_throws CircuitSolveError compile_models(ModelAssembly(registry,floating;instances=[floating_amp]))
    cap = instantiate_model(registry,"electrical.capacitor","xc";ports=Dict("branch"=>("a","0")))
    @test_throws CircuitSolveError compile_models(ModelAssembly(registry,parse_netlist("V1 a 0 1");instances=[cap]))
    feedback = instantiate_model(registry,"rf.amplifier.lowpass","xfeedback";
        ports=Dict("input"=>("p","0"),"output"=>("p","0")),
        parameters=Dict("gain"=>3.0),reservoir="supply")
    loop = compile_models(ModelAssembly(registry,parse_netlist("V1 d 0 1\nR1 d p 50\nR2 p 0 50");instances=[feedback]))
    @test loop.stationarity == :unstable
    @test_throws ArgumentError solve_ac(loop,Frequency([1e6]))
    @test_throws ArgumentError solve_dc(loop)
    @test_throws ArgumentError solve_harmonics(loop,1e6,3)
    @test all(isfinite,solve_transient(loop,[0,1e-9];initial=Dict()).state)

    for laws in (Dict("v1"=>NaN), Dict("v1"=>true),
                 Dict("unknown"=>1), Dict("V1"=>1,"v1"=>2))
        @test_throws ArgumentError solve_transient(circuit,[0,1e-6];waveforms=laws)
    end
    # Model-circuit TD runs on the unified engine: callable waveforms,
    # breakpoints and PULSE sources are supported (formerly rejected).
    tgrid = collect(range(0,1e-6;length=201))
    constant_td = solve_transient(circuit,tgrid)
    callable_td = solve_transient(circuit,tgrid;waveforms=Dict("v1"=>t->1.0))
    @test isapprox(node_voltage(callable_td,"out"),node_voltage(constant_td,"out");rtol=1e-12)
    @test isapprox(node_voltage(constant_td,"out")[end],node_voltage(solve_dc(circuit),"out")[1];rtol=1e-3)
    split_td = solve_transient(circuit,[0,5e-7,1e-6])
    break_td = solve_transient(circuit,[0,1e-6];breakpoints=[5e-7])
    @test break_td.time == [0,1e-6]
    @test isapprox(node_voltage(break_td,"out")[end],node_voltage(split_td,"out")[end];rtol=1e-12)
    @test_throws ArgumentError solve_transient(circuit,[0,1e-6];nanowires=Dict())
    @test_throws ArgumentError solve_transient(circuit,[0,1e-6];initial=Dict("unknown"=>0))
    @test_throws ArgumentError solve_transient(circuit,[0,1e-6];maxstep=0)
    @test_throws ArgumentError SinusoidalSource(1,-1)
    @test_throws ArgumentError SinusoidalSource(Inf,1)
    @test_throws ArgumentError SinusoidalSource(1,Inf)
    @test_throws ArgumentError SinusoidalSource(1,1;phase=Inf)
    pulse = parse_netlist("V1 drive 0 PULSE(0 1 0 1n 1n 1n 4n)\nRsrc drive in 50\nRload out 0 50")
    pulse_circuit = compile_models(ModelAssembly(registry,pulse;instances=[amp]))
    # Independent PULSE(0 1 0 1n 1n 1n 4n) reference as a callable law.
    pulse_law(t) = (τ = t-4e-9*floor(t/4e-9); τ < 1e-9 ? τ/1e-9 : τ < 2e-9 ? 1.0 :
                    τ < 3e-9 ? 1-(τ-2e-9)/1e-9 : 0.0)
    pgrid = collect(range(0,40e-9;length=401))
    pulse_td = solve_transient(pulse_circuit,pgrid)
    pulse_ref = solve_transient(circuit,pgrid;waveforms=Dict("v1"=>pulse_law))
    @test isapprox(node_voltage(pulse_td,"out"),node_voltage(pulse_ref,"out");atol=1e-9)
    @test maximum(abs,node_voltage(pulse_td,"out")) > 1e-3
    override_td = solve_transient(pulse_circuit,tgrid;waveforms=Dict("v1"=>1))
    @test isapprox(node_voltage(override_td,"out"),node_voltage(constant_td,"out");rtol=1e-12)

    # A positive current source removes current from its positive node.
    current_base = parse_netlist("I1 in 0 DC 20m AC 20m\nRload out 0 50")
    current = compile_models(ModelAssembly(registry,current_base;instances=[amp]))
    dc = solve_dc(current)
    @test node_voltage(dc,"in")[1] ≈ -1
    @test node_voltage(dc,"out")[1] ≈ -2
    @test model_waves(dc,"xamp","input").current[1] ≈ -0.02
    @test branch_current(dc,"i1")[1] == 0.02
    @test model_power(dc,"xamp").supply[1] ≈ 0.06
    current_td = solve_transient(current,[0,1e-6])
    @test model_td_residual(current_td) < 1e-8
    @test node_voltage(current_td,"out") ≈ [-2,-2]
end
