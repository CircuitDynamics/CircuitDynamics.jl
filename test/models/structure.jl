using TOML

@testset "Explicit model and analysis structure" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    catalog = joinpath(root, "models", "catalog.toml")
    expected = sort!([(id, 1) for id in (
        "electrical.resistor", "electrical.inductor", "electrical.capacitor", "electrical.lossy_capacitor",
        "electrical.series_rlc", "rf.attenuator", "rf.amplifier.lowpass",
        "rf.circulator", "rf.circulator.lowpass", "nonlinear.diode",
        "nonlinear.capacitor")])
    nonlinear = filter(key -> startswith(first(key), "nonlinear."), expected)
    # SuperconductingDevices (loaded by the test suite) registers its package
    # catalog, lib/SuperconductingDevices/models/catalog.toml.
    package_catalog = joinpath(root, "lib", "SuperconductingDevices", "models", "catalog.toml")
    package = [("nonlinear.josephson_rcsj", 1), ("nonlinear.kinetic_inductor", 1)]
    registered = sort!(vcat(expected, package))
    registered_nonlinear = sort!(vcat(nonlinear, package))
    # The default catalog also loads the SPICE N-terminal devices
    # of models/semiconductor/catalog.toml; explicit paths load only that file.
    devices = sort!([(id, 1) for id in ("spice.diode", "spice.npn", "spice.pnp", "spice.nmos",
        "spice.pmos", "spice.njf", "spice.pjf", "spice.vswitch")])
    @test model_ids(load_model_catalog()) == sort!(vcat(registered, devices))
    @test model_ids(load_nonlinear_catalog()) == registered_nonlinear
    @test model_ids(load_model_catalog(catalog)) == expected
    @test model_ids(load_nonlinear_catalog(catalog)) == nonlinear
    @test model_ids(load_model_catalog(package_catalog)) == package
    cd(joinpath(root, "models", "data")) do
        @test model_ids(load_model_catalog()) == sort!(vcat(registered, devices))
        @test model_ids(load_nonlinear_catalog()) == registered_nonlinear
    end

    data = TOML.parsefile(catalog)
    whitelist = Dict("resistor" => CircuitDynamics.BUILTIN_MODEL_FACTORIES["resistor"])
    @test_throws ArgumentError load_model_catalog(catalog; definitions=whitelist)
    resistor = deepcopy(data)
    filter!(entry -> entry["definition"] == "resistor", resistor["models"])
    @test model_ids(CircuitDynamics._load_model_catalog(resistor; definitions=whitelist)) ==
        [("electrical.resistor", 1)]
    custom_path = joinpath(root, "test", "fixtures", "catalog-$(getpid()).toml")
    ispath(custom_path) && error("refusing to overwrite an existing catalog fixture")
    try
        open(io -> TOML.print(io, resistor), custom_path, "w")
        @test model_ids(load_model_catalog(custom_path; definitions=whitelist)) ==
            [("electrical.resistor", 1)]
        @test_throws ArgumentError load_nonlinear_catalog(custom_path)
        nonlinear_data = deepcopy(data)
        filter!(entry -> haskey(CircuitDynamics.BUILTIN_NONLINEAR_FACTORIES, entry["definition"]),
            nonlinear_data["models"])
        open(io -> TOML.print(io, nonlinear_data), custom_path, "w")
        @test model_ids(load_nonlinear_catalog(custom_path)) == nonlinear
        nonlinear_data["models"][1]["definition"] = "../../untrusted.jl"
        open(io -> TOML.print(io, nonlinear_data), custom_path, "w")
        @test_throws ArgumentError load_nonlinear_catalog(custom_path)
    finally
        rm(custom_path)
    end
    @test length(data["models"]) == 11
    # The checked-in TOML catalogs are generated from the models' declarations,
    # and loading either gives the same definitions.
    semiconductor = joinpath(root, "models", "semiconductor", "catalog.toml")
    for (kind, path) in ((:main, catalog), (:semiconductor, semiconductor))
        @test read(path, String) == sprint(io -> write_model_catalog(io, kind))
    end
    declared = load_model_catalog()
    from_files = load_model_catalog(catalog)
    merge!(from_files.definitions, load_model_catalog(semiconductor).definitions)
    merge!(from_files.definitions, load_model_catalog(package_catalog).definitions)
    @test model_ids(declared) == model_ids(from_files)
    for key in model_ids(declared), field in fieldnames(ModelDefinition)
        @test getfield(declared.definitions[key], field) == getfield(from_files.definitions[key], field)
    end
    @test filter(name -> endswith(name, ".toml"), readdir(joinpath(root, "models"))) ==
        ["catalog.toml"]

    public_names = (:ModelDefinition, :ModelInstance, :ModelRegistry, :ModelAssembly,
        :ModelPort, :ModelParameter, :SIValue, :RealMultiport, :BranchConstitutive,
        :MetaComponent, :ComponentInstance, :HierarchicalNetlist, :parse_netlist,
        :read_netlist, :flatten_netlist, :compile_netlist, :compile_models,
        :solve_dc, :solve_ac, :solve_transient, :solve_harmonics,
        :constitutive_values, :constitutive_energy, :constitutive_dissipation,
        :NonlinearHBProblem, :NonlinearOperatingPoint, :nonlinear_values, :nonlinear_residual,
        :solve_hb, :hb_small_signal, :hb_covariance, :symbolic_circuit,
        :sciml_circuit, :sciml_problem, :sciml_state)
    @test all(name -> name in names(CircuitDynamics), public_names)
    @test Set(filter(name -> endswith(name, ".jl"), readdir(joinpath(root, "src")))) ==
        Set(["CircuitDynamics.jl", "reduction.jl"])
    # The network layer (formerly src/network.jl and src/connections.jl) is lib/RFNetworks.
    @test Set(filter(name -> endswith(name, ".jl"), readdir(joinpath(root, "lib", "RFNetworks", "src")))) ==
        Set(["RFNetworks.jl", "validation.jl", "network.jl", "connections.jl", "media.jl",
             "touchstone.jl", "noise.jl", "vector_fitting.jl"])
    implementations = (
        "models/primitives/resistor.jl" => "function _catalog_resistor",
        "models/primitives/inductor.jl" => "function _catalog_inductor",
        "models/primitives/capacitor.jl" => "function _catalog_capacitor",
        "models/primitives/series_rlc.jl" => "function _catalog_series_rlc",
        "models/primitives/sources.jl" => "struct SinusoidalSource",
        "models/rf/state_space.jl" => "struct RealMultiport",
        "models/rf/attenuator.jl" => "function _catalog_attenuator",
        "models/rf/amplifier.jl" => "function _catalog_amplifier",
        "models/rf/circulator.jl" => "function _catalog_circulator",
        "lib/RFNetworks/src/network.jl" => "struct Network",
        "lib/RFNetworks/src/media.jl" => "function attenuator",
        "models/nonlinear/diode.jl" => "function DiodeModel",
        "models/nonlinear/charge.jl" => "function NonlinearCapacitor",
        "lib/SuperconductingDevices/src/kinetic_inductor.jl" => "function KineticInductor",
        "lib/SuperconductingDevices/src/josephson.jl" => "function JosephsonJunction",
        "lib/SuperconductingDevices/src/compact_nanowire.jl" => "struct Nanowire",
        "lib/SuperconductingDevices/src/moving_boundary.jl" => "struct MovingBoundaryNanowire",
        "src/modeling/compilation/hierarchy.jl" => "function flatten_netlist",
        "lib/SuperconductingDevices/src/nanowire_simulation.jl" => "function _nw_simulate",
        "src/analysis/harmonic_balance/commensurate_small_signal.jl" => "function hb_small_signal",
        "src/modeling/ir/optional_linear.jl" => "struct SciMLCircuit",
        "src/io/catalog.jl" => "const BUILTIN_MODEL_FACTORIES")
    for (path, implementation) in implementations
        @test occursin(implementation, read(joinpath(root, path), String))
    end
    module_source = read(joinpath(root, "src", "CircuitDynamics.jl"), String)
    @test !occursin(r"\b(?:glob|walkdir|readdir)\(", module_source)
    @test all(match -> isfile(normpath(joinpath(root, "src", match.captures[1]))),
        eachmatch(r"include\(\"([^\"]+)\"\)", module_source))
end
