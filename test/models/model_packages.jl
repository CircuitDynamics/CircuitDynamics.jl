module ModelPackageTests

# Public model-package API: catalog registration, extension-point defaults and
# the messages that name the package providing a model. SuperconductingDevices
# is loaded by the test suite; its own tests cover its implementations.
using Test, CircuitDynamics, SuperconductingDevices
const CD = CircuitDynamics

@testset "Model package API" begin
    @testset "Package catalog registration" begin
        ids = model_ids(load_model_catalog())
        @test ("nonlinear.josephson_rcsj", 1) in ids && ("nonlinear.kinetic_inductor", 1) in ids
        @test CD.BUILTIN_MODEL_FACTORIES["rcsj"] === SuperconductingDevices._catalog_rcsj
        @test haskey(CD.BUILTIN_NONLINEAR_FACTORIES, "kinetic_inductor")
        factory = p -> CD.BUILTIN_MODEL_FACTORIES["resistor"](p)
        base = only(d for d in CD._CATALOG_DECLARATIONS if d.definition == "resistor")
        fields = [Symbol(k) => (k == "id" ? "test.package_resistor" : v) for (k, v) in base.fields
            if k != "definition"]
        @test_throws ArgumentError register_catalog_model!(factory, "test_resistor"; catalog=:main, fields...)
        @test_throws ArgumentError register_catalog_model!(factory, "test_resistor"; catalog=:semiconductor, fields...)
        @test_throws ArgumentError register_catalog_model!(factory, "resistor"; catalog=:test_package, fields...)
        @test_throws ArgumentError register_catalog_model!(factory, "test_resistor"; catalog=:test_package,
            version=1, id="test.package_resistor", description="wrong field order")
        count = length(CD._CATALOG_DECLARATIONS)
        try
            register_catalog_model!(factory, "test_resistor"; catalog=:test_package, fields...)
            register_catalog_model!(factory, "test_resistor"; catalog=:test_package, fields...)
            @test length(CD._CATALOG_DECLARATIONS) == count + 1
            @test ("test.package_resistor", 1) in model_ids(load_model_catalog())
            @test ("test.package_resistor", 1) in model_ids(CD._default_model_catalog())
            toml = sprint(io -> write_model_catalog(io, :test_package))
            @test occursin("id = \"test.package_resistor\"", toml) &&
                occursin("write_model_catalog(path, :test_package)", toml)
            @test !occursin("test.package_resistor", sprint(io -> write_model_catalog(io, :main)))
        finally
            filter!(d -> d.catalog != :test_package, CD._CATALOG_DECLARATIONS)
            delete!(CD.BUILTIN_MODEL_FACTORIES, "test_resistor")
        end
        @test !(("test.package_resistor", 1) in model_ids(CD._default_model_catalog()))
        @test_throws ArgumentError write_model_catalog(IOBuffer(), :test_package)
    end

    @testset "Extension-point defaults" begin
        diode = instantiate_model(load_model_catalog(), "nonlinear.diode", "xd";
            ports=Dict("branch" => ("a", "0"))).implementation
        @test CD.hb_backend_descriptor(diode) === nothing
        @test CD.lc_section_descriptor(diode) === nothing
        @test TransientEvent <: AbstractTransientEvent
        @test fieldtype(TransientResult{LinearCircuit}, :events) == Vector{AbstractTransientEvent}
        @test CD.check_real(2, "x"; minimum=0, strict=true) === 2.0
        @test_throws ArgumentError CD.check_real(true, "x")
        @test CD.check_integer(3, "n"; minimum=1) === 3
        @test_throws ArgumentError CD.check_integer(0, "n"; minimum=1)
        specs = (resistance=(unit="ohm", default=50.0, lower=0, strict_lower=true),)
        @test CD.declared_values(specs, (resistance=10,)) == (resistance=10.0,)
        @test_throws ArgumentError CD.declared_values(specs, (capacitance=1,))
        @test CD.parameter_table(specs) == [(name="resistance", unit="ohm", default=50.0, lower=0, strict_lower=true)]
        @test CD.primal_value(CD.ForwardDiff.Dual(1.5, 2.0)) === 1.5
    end

    @testset "Missing-package messages" begin
        hint = "using SuperconductingDevices"
        message(f) = try
            f(); ""
        catch e
            e isa ArgumentError || rethrow()
            sprint(showerror, e)
        end
        @test occursin(hint, message(() -> instantiate_model(ModelRegistry(), "nonlinear.josephson_rcsj", "xjj")))
        @test occursin(hint, message(() -> instantiate_model(ModelRegistry(), "nonlinear.kinetic_inductor", "xk")))
        @test !occursin(hint, message(() -> instantiate_model(ModelRegistry(), "nonlinear.unknown", "xu")))
        deck = parse_spice("jj\nI1 0 a DC 0.3u\nX1 a 0 nonlinear.josephson_rcsj critical_current=1u\n.op\n.end\n")
        @test occursin(hint, message(() -> spice_compile(spice_circuit(deck); registry=ModelRegistry())))
        circuit = compile_netlist(parse_netlist("I1 0 a DC 1u\nL1 a 0 1n"))
        @test occursin(hint, message(() -> solve_transient(circuit, [0, 1e-9]; nanowires=Dict("l1" => 1))))
        data = Dict{String,Any}("schema_version" => 1, "models" => Any[Dict{String,Any}(
            only(d.fields for d in CD._CATALOG_DECLARATIONS if d.definition == "rcsj"))])
        definitions = filter(p -> first(p) != "rcsj", CD.BUILTIN_MODEL_FACTORIES)
        @test occursin(hint, message(() -> CD._load_model_catalog(data; definitions)))
    end
end

end
