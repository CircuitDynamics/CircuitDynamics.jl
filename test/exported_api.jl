using Test
using CircuitDynamics

import SuperconductingDevices

# `fixtures/exported_names.txt` lists the names `using CircuitDynamics` exported before
# the repository was split. The RF network layer moved to lib/RFNetworks and is
# re-exported binding for binding; the superconducting models moved to
# lib/SuperconductingDevices, which exports them instead, and CircuitDynamics gained
# the public extension points that package is written against.
const _NEW_PUBLIC_API = Set(["AbstractTransientEvent", "check_integer", "check_real",
    "declared_values", "hb_backend_descriptor", "lc_section_descriptor", "parameter_table",
    "primal_value", "register_catalog_model!", "solve_inductor_attachments"])

@testset "Exported API and the RFNetworks re-export" begin
    expected = Set(readlines(joinpath(@__DIR__, "fixtures", "exported_names.txt")))
    exported = Set(string.(names(CircuitDynamics)))
    SD = SuperconductingDevices
    moved = Set(string.(filter(!=(nameof(SD)), names(SD))))
    @test sort!(collect(setdiff(expected, exported))) == sort!(collect(intersect(expected, moved)))
    @test isempty(intersect(exported, moved))
    @test sort!(collect(setdiff(exported, expected))) == sort!(collect(_NEW_PUBLIC_API))
    RF = CircuitDynamics.RFNetworks
    rf_names = filter(!=(nameof(RF)), names(RF))
    @test !isempty(rf_names)
    @test all(name -> name in names(CircuitDynamics), rf_names)
    @test all(name -> getfield(CircuitDynamics, name) === getfield(RF, name), rf_names)
    # Shared internal helpers are the RFNetworks definitions, not copies.
    for helper in (:_check_real, :_hb_integer, :_impedances, :_vi_coeffs)
        @test getfield(CircuitDynamics, helper) === getfield(RF, helper)
    end
    @test parentmodule(Network) === RF
    @test parentmodule(LinearBlock) === CircuitDynamics
end
