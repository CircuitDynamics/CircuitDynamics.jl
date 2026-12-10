using Test
using CircuitDynamics

# `using CircuitDynamics` exposes the same names as before the RF network layer moved
# to lib/RFNetworks; that package's public API is re-exported binding for binding.
@testset "Exported API and the RFNetworks re-export" begin
    expected = Set(readlines(joinpath(@__DIR__, "fixtures", "exported_names.txt")))
    exported = Set(string.(names(CircuitDynamics)))
    @test sort!(collect(setdiff(expected, exported))) == String[]   # removed names
    @test sort!(collect(setdiff(exported, expected))) == String[]   # added names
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
