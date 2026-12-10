module PackageTests

using Test, CircuitDynamics, SuperconductingDevices
const CD = CircuitDynamics
const SD = SuperconductingDevices

@testset "Package catalog and extension points" begin
    @testset "Catalog registration and the checked-in TOML" begin
        path = joinpath(@__DIR__, "..", "models", "catalog.toml")
        package = [("nonlinear.josephson_rcsj", 1), ("nonlinear.kinetic_inductor", 1)]
        @test read(path, String) == sprint(io -> write_model_catalog(io, :superconducting))
        @test model_ids(load_model_catalog(path)) == package
        @test all(key -> key in model_ids(load_model_catalog()), package)
        @test all(key -> key in model_ids(load_nonlinear_catalog()), package)
        declared, from_file = load_model_catalog(), load_model_catalog(path)
        for key in package, field in fieldnames(ModelDefinition)
            @test getfield(declared.definitions[key], field) == getfield(from_file.definitions[key], field)
        end
        # `__init__` may run again (e.g. under Revise): entries are replaced, not duplicated.
        count = length(CD._CATALOG_DECLARATIONS)
        SD._register_catalog!()
        @test length(CD._CATALOG_DECLARATIONS) == count
        @test model_ids(load_model_catalog(path)) == package
        @test CD.BUILTIN_MODEL_FACTORIES["kinetic_inductor"] === SD._catalog_kinetic_inductor
    end

    @testset "Extension points" begin
        jj = JosephsonJunction(critical_current=2e-6, resistance=500, capacitance=0)
        @test CD.hb_backend_descriptor(jj) ==
            (; kind=:rcsj, critical_current=2e-6, resistance=500.0, capacitance=0.0, phi_bar=REDUCED_FLUX_QUANTUM)
        @test CD.lc_section_descriptor(jj) === nothing
        ki = KineticInductor(geometric_inductance=1e-9, kinetic_inductance=2e-9, current_scale=1e-3)
        @test CD.lc_section_descriptor(ki) ==
            (; geometric_inductance=1e-9, kinetic_inductance=2e-9, current_scale=1e-3)
        @test CD.hb_backend_descriptor(ki) === nothing
        @test HotspotEvent <: AbstractTransientEvent
        @test which(CD.solve_inductor_attachments,
            (HotspotModel, LinearCircuit, Vector{Float64})).module === SD
    end

    @testset "Usage example of the README" begin
        registry = load_model_catalog()
        jj = instantiate_model(registry, "nonlinear.josephson_rcsj", "xjj";
            parameters=Dict("critical_current" => 2e-6), ports=Dict("branch" => ("a", "0")))
        circuit = compile_models(ModelAssembly(registry, parse_netlist("I1 0 a DC 1u"); instances=[jj]))
        op = solve_dc(circuit)
        @test model_state(op, "xjj.phase") ≈ asin(0.5) rtol=1e-9
        wire = Nanowire(; inductance=80e-9, heat_capacity=2e-18, thermal_conductance=2e-9,
            bath_temperature=2, critical_temperature=8, critical_current=25e-6, normal_resistance=1000)
        trace = simulate_snspd(SNSPD(wire; bias_current=22.6e-6), range(0, 30e-9; length=301);
            photons=[EnergyPulse(2e-9, 5e-12, 1.28e-19)])
        @test maximum(trace.output_voltage) > 1e-3
    end

    @testset "SPICE decks with and without the package" begin
        deck = "jj\nI1 0 a DC 0.3u\nX1 a 0 nonlinear.josephson_rcsj critical_current=1u\n.op\n.end\n"
        op = only(run_netlist(deck).results)
        @test op.kind == :op
        # A fresh process that loads only CircuitDynamics: the catalog lacks the
        # package models and the deck fails with a message naming the package.
        script = """
            using CircuitDynamics
            print(("nonlinear.josephson_rcsj", 1) in model_ids(load_model_catalog()), ' ')
            try
                run_netlist($(repr(deck)))
            catch e
                print(occursin("using SuperconductingDevices", sprint(showerror, e)))
            end
            """
        command = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script`
        @test readchomp(command) == "false true"
    end
end

end
