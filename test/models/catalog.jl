using TOML

@testset "V1 declarative catalog, SI contracts and meta realizations" begin
    registry = load_model_catalog()
    @test registry.schema_version == 1
    @test length(model_ids(registry)) == 13+8   # + SPICE N-terminal devices
    @test ("rf.amplifier.lowpass", 1) in model_ids(registry)
    @test all(d -> d.capabilities == (startswith(d.id,"nonlinear.") || startswith(d.id,"spice.") ||
            d.id == "electrical.lossy_capacitor" ?
        [:dc,:ac,:td,:hb] : [:td,:ac,:linear_hb]), values(registry.definitions))
    @test all(d -> d.noise == :unsupported, values(registry.definitions))
    @test all(d -> !isempty(d.validity), values(registry.definitions))
    @test_throws ArgumentError instantiate_model(registry, "unknown", "x1"; ports=Dict())
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "x1"; version=2, ports=Dict())
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "x1"; version=true, ports=Dict())
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "not_x"; ports=Dict("branch"=>("a","0")))
    resistor = instantiate_model(registry, "electrical.resistor", "xr";
        ports=Dict("branch"=>("a","0")), parameters=Dict("r"=>SIValue(25, :ohm)))
    @test resistor.parameters["r"] == 25
    @test resistor.implementation isa MetaComponent
    @test resistor.ports[1].positive == "a"
    @test resistor.ports[1].negative == "0"
    @test_throws ArgumentError model_noise(resistor)
    for bad in (0, -1, Inf, NaN, true, 1im, SIValue(25, :volt))
        @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "xr";
            ports=Dict("branch"=>("a","0")), parameters=Dict("r"=>bad))
    end
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "xr";
        ports=Dict("branch"=>("a","0")), parameters=Dict("unknown"=>25))
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "xr";
        ports=Dict("branch"=>("a","0")), parameters=Dict("r"=>25, "R"=>50))
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "xr";
        ports=Dict("branch"=>("a","a")))
    @test_throws ArgumentError instantiate_model(registry, "electrical.resistor", "xr";
        ports=Dict("other"=>("a","0")))
    inductor = instantiate_model(registry, "electrical.inductor", "xl";
        ports=Dict("branch"=>("a","0")), parameters=Dict("l"=>"2*1m"))
    @test inductor.parameters["l"] ≈ 2e-3

    data = TOML.parsefile(joinpath(@__DIR__, "..", "..", "models", "catalog.toml"))
    bad = deepcopy(data); bad["schema_version"] = 2
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["schema_version"] = true
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["extra"] = "ignored?"
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["models"][1]["definition"] = "../../untrusted.jl"
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["models"][1]["parameters"][1]["unit"] = "invalid_unit"
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["models"][1]["parameters"][1]["default"] = 0
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["models"][1]["capabilities"] = ["nonlinear_hb"]
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); push!(bad["models"], deepcopy(bad["models"][1]))
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["models"][1]["ports"][1]["negative"] = "p"
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)
    bad = deepcopy(data); bad["models"][1]["noise"] = "inferred_thermal"
    @test_throws ArgumentError CircuitDynamics._load_model_catalog(bad)

    parameters = Dict("r"=>20.0, "l"=>1e-3, "c"=>1e-6)
    rlc = instantiate_model(registry, "electrical.series_rlc", "xres";
        ports=Dict("branch"=>("drive","0")), parameters)
    source = NetlistElement("v1", :V, "drive", "0"; dc=1, ac=2cis(0.3))
    assembly = ModelAssembly(registry, Netlist([source]); instances=[rlc])
    compiled = compile_models(assembly)
    component = registry.components.components["catalog_series_rlc"]
    hierarchy = HierarchicalNetlist([source, ComponentInstance("xres", component,
        ["drive","0"]; parameters)]; components=registry.components)
    native = compile_netlist(hierarchy)
    @test compiled.K == native.K
    @test compiled.E == native.E
    @test compiled.nodes == native.nodes
    @test compiled.branches == native.branches
    @test compiled.source_stamps == native.source_stamps
    @test isempty(compiled.blocks)
    @test compiled.stationarity == :stable
    @test length(compiled.storage_names) == 2
    frequency = Frequency([0, 1000, 5000, 10000])
    @test solve_ac(compiled, frequency).state ≈ solve_ac(native, frequency).state
    @test solve_dc(compiled).state ≈ solve_dc(native).state
    @test solve_harmonics(compiled, 1000, 3).state ≈ solve_harmonics(native, 1000, 3).state
    @test solve_harmonics(compiled, 1000, 3).convention == :fourier
    times = collect(range(0, 1e-3; length=501))
    initial = Dict(name=>0.0 for name in compiled.storage_names)
    model_td = solve_transient(compiled, times; initial)
    native_td = solve_transient(native, times; initial)
    @test model_td.state ≈ native_td.state
    @test model_td.stored_energy ≈ native_td.stored_energy
    for e in native.netlist.elements
        @test branch_current(model_td, e.name) ≈ branch_current(native_td, e.name)
    end
    assembly.base.elements[1] = NetlistElement("v1", :V, "drive", "0"; dc=99, ac=99)
    assembly.instances[1].parameters["r"] = 999
    empty!(registry.components.components)
    @test solve_dc(compiled).state == solve_dc(native).state
    @test compiled.netlist.elements[1].dc == 1
end
