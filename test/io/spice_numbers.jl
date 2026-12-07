using Test, CircuitDynamics

@testset "SPICE numeric suffix diagnostics" begin
    @testset "Ordinary units and scales stay quiet" begin
        for parse_number in (spice_number, CircuitDynamics._spice_number)
            for (token, value) in (
                    ("5A", 5.0), ("1V", 1.0), ("10pF", 10e-12),
                    ("1kOhm", 1e3), ("1nH", 1e-9), ("5mA", 5e-3),
                    ("1ns", 1e-9), ("1kHz", 1e3), ("1pFarads", 1e-12),
                    ("1uHenries", 1e-6), ("1MEGOhms", 1e6),
                    ("1Ampere", 1.0), ("1Volts", 1.0), ("1M", 1e-3),
                    ("1MEG", 1e6), ("1MIL", 25.4e-6), ("1MILOhm", 25.4e-6), ("1F", 1e-15),
                    ("1T", 1e12), ("1G", 1e9), ("1µF", 1e-6),
                    ("1", 1.0), ("-2.5e-3", -2.5e-3), ("1e-18", 1e-18))
                @test_logs min_level=Test.Logging.Warn @test parse_number(token) ≈ value
                @test_logs min_level=Test.Logging.Warn @test parse_number(lowercase(token)) ≈ value
            end
        end
        @test_logs min_level=Test.Logging.Warn @test spice_number("1μF") == 1e-6
        @test_logs min_level=Test.Logging.Warn @test spice_number("1D-3A") == 1e-3
        # Retain the parsers' existing decimal-vs-multiplication rounding.
        @test spice_number("10u") === 1e-5
        @test CircuitDynamics._spice_number("10u") === 10.0*1e-6
        @test_throws ArgumentError CircuitDynamics._spice_number("1μF")
        @test_throws ArgumentError CircuitDynamics._spice_number("1D-3")
    end

    @testset "Unknown letters warn without changing the value" begin
        for parse_number in (spice_number, CircuitDynamics._spice_number)
            for (token, units, value) in (
                    ("1aF", "af", 1.0), ("1AF", "af", 1.0),
                    ("1foo", "oo", 1e-15), ("1nonsense", "onsense", 1e-9),
                    ("2kOops", "oops", 2e3), ("3MEGjunk", "junk", 3e6),
                    ("4MILjunk", "junk", 4*25.4e-6),
                    ("-2e3aF", "af", -2e3), ("1e-18aF", "af", 1e-18),
                    ("1µjunk", "junk", 1e-6))
                message = "SPICE number '$token' has unrecognized or ambiguous trailing unit letters '$units'; interpreted as $value. Use base-SI scientific notation (e.g. 1e-18) to avoid suffix ambiguity."
                @test_logs (:warn, message) @test parse_number(token) == value
            end
            @test_logs (:warn, r"SPICE number '1μjunk'.*'junk'.*interpreted as 1\.0e-6.*base-SI scientific notation") @test spice_number("1μjunk") == 1e-6
            @test_logs (:warn, r"SPICE number '1D-3aF'.*interpreted as 0\.001.*base-SI scientific notation") @test spice_number("1D-3aF") == 1e-3
        end
        for bad in ("", "k1", "1..2", "1 k", "1aF2")
            @test_throws ArgumentError spice_number(bad)
            @test_throws ArgumentError CircuitDynamics._spice_number(bad)
        end
        @test_throws ArgumentError spice_number("1e999aF")
    end

    @testset "Parser callers inherit diagnostics" begin
        warning = r"SPICE number '1aF'.*interpreted as 1\.0.*base-SI scientific notation"
        scope = CircuitDynamics._SpiceScope()
        @test_logs (:warn, warning) @test CircuitDynamics._spice_value("1aF", scope) == 1.0
        @test_logs (:warn, warning) @test CircuitDynamics._spice_parameter_value("{1aF + 2}", scope) == 3.0
        @test_logs min_level=Test.Logging.Warn @test CircuitDynamics._spice_parameter_value("{5A + 1V}", scope) == 6.0

        tree, _, _ = @test_logs (:warn, warning) CircuitDynamics._compile_behavioral("1aF + 2")
        @test tree(Float64[]) == 3.0
        tree, _, _ = @test_logs (:warn, warning) CircuitDynamics._compile_behavioral(
            "cap + 2"; parameters=Dict("cap"=>"1aF"))
        @test tree(Float64[]) == 3.0
        @test_logs min_level=Test.Logging.Warn CircuitDynamics._compile_behavioral(
            "5A + 1V + 10pF + 1kOhm + 1nH"; parameters=Dict("cap"=>"10pF"))

        circuit = @test_logs (:warn, warning) spice_circuit(parse_spice("title\nC1 a 0 1aF"))
        @test only(circuit.netlist.elements).value == 1.0
        source = @test_logs (:warn, warning) spice_circuit(parse_spice(
            "title\nV1 a 0 PWL(0 0 1 1aF)"))
        @test only(source.netlist.elements).waveform(1.0) == 1.0
        file = joinpath(@__DIR__, "..", "fixtures", "spice", "numeric_units.pwl")
        waveform = @test_logs (:warn, warning) CircuitDynamics._spice_waveform(
            "PWL", String[], Dict{String,Float64}(), file, scope, nothing)
        @test waveform(1.0) == 1.0
        condition = @test_logs (:warn, warning) CircuitDynamics._meas_condition(
            ["V(a)", "=", "0", "TD", "=", "1aF"]; when=true)
        @test condition.td == 1.0

        # The separate strict parser must continue rejecting all trailing units.
        for token in ("1aF", "1foo", "1nonsense", "5A", "10pF", "1kOhm")
            @test_throws ArgumentError parse_netlist("C1 a 0 $token")
        end
        @test CircuitDynamics._netlist_number("1M") == 1e-3
        @test CircuitDynamics._netlist_number("1MEG") == 1e6
    end
end
