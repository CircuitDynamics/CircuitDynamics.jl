module GoldenWaveformTests

using Test
using TOML
using CircuitDynamics

include("helpers.jl")
include("cases.jl")
using .GoldenHelpers
using .GoldenCases

const FIXTURE_DIRECTORY = joinpath(@__DIR__, "..", "fixtures", "golden")

@testset "Independent golden DC/AC/TD/HB circuits" begin
    @testset "Common-grid interpolation contract" begin
        @test common_grid([0.0, 1.0, 3.0], [0.0, 2.0, 6.0],
                          [0.0, 0.5, 2.0, 3.0]) == [0.0, 1.0, 4.0, 6.0]
        @test_throws ArgumentError common_grid([0.0, 1.0], [0.0, 1.0], [-0.1, 0.5])
        @test_throws ArgumentError common_grid([0.0, 0.0], [0.0, 1.0], [0.0])
    end
    files = sort(filter(f -> endswith(f, ".toml"), readdir(FIXTURE_DIRECTORY)))
    @test length(files) == 8
    for file in files
        reference = TOML.parsefile(joinpath(FIXTURE_DIRECTORY, file))
        @testset "$(reference["name"])" begin
            circuit = build_case(reference)
            nonlinear = haskey(reference, "model")
            op = nonlinear ? solve_dc(circuit; atol=1e-12, rtol=1e-10) : solve_dc(circuit)
            ac = nonlinear ?
                solve_ac(circuit, Frequency(reference["ac"]["frequency"]);
                         operating_point=op) :
                solve_ac(circuit, Frequency(reference["ac"]["frequency"]))
            hb_reference = reference["hb"]
            spectrum = read_complex(hb_reference, "source")
            harmonics = length(spectrum) - 1
            hb = if nonlinear
                problem = NonlinearHBProblem(circuit, hb_reference["f0"], harmonics;
                    source_spectra=Dict(reference["source"] => spectrum))
                solve_hb(problem; operating_point=op, atol=1e-12, rtol=1e-10)
            else
                solve_harmonics(circuit, hb_reference["f0"], harmonics;
                    source_spectra=Dict(reference["source"] => spectrum))
            end
            nonlinear && @test hb.converged
            td_reference = reference["td"]
            grid = td_reference["time"]
            @test length(grid) <= 200
            # Deliberately nonidentical save grids exercise interpolation. Solver
            # refinement/adaptivity is unconstrained; maxstep is an accuracy cap.
            save_times = collect(range(first(grid), last(grid); length=199))
            td = solve_transient(circuit, save_times; transient_options(reference)...)
            for probe in reference["probes"]
                @testset "$(probe["label"]) [$(probe["unit"])]" begin
                    label = probe["label"]
                    atol, rtol = probe["static_atol"], probe["static_rtol"]
                    check_physical(observable(op, probe), reference["dc"][label]; atol, rtol)
                    check_ac(observable(ac, probe), read_complex(reference["ac"], label);
                        atol, rtol, phase_atol=2e-5)
                    check_physical(observable(hb, probe), read_complex(hb_reference, label);
                        atol=probe["hb_atol"], rtol=probe["hb_rtol"])
                    sampled = common_grid(td.time, observable(td, probe), grid)
                    check_physical(sampled, td_reference[label];
                        atol=probe["td_atol"], rtol=probe["td_rtol"])
                end
            end
            if reference["name"] == "RC low-pass"
                # Exercise the nodal solve_hb adapter as well as solve_harmonics.
                result = solve_hb(HBProblem(hb_reference["f0"], harmonics, circuit;
                    nodes=["out"], source_spectra=Dict(reference["source"] => spectrum));
                    atol=1e-13, rtol=1e-11)
                @test result.converged
                check_physical(vec(result.voltage), read_complex(hb_reference, "output");
                    atol=1e-9, rtol=1e-7)
                wave_grid = collect(range(0, 1 / hb_reference["f0"]; length=121))
                expected = [real(spectrum[1]) + sum(2real(
                    spectrum[k + 1] / (1 + 2pi * im * k * hb_reference["f0"] * 1e-3) *
                    cis(2pi * k * hb_reference["f0"] * t)) for k in 1:harmonics)
                    for t in wave_grid]
                check_physical(vec(hb_waveform(result, wave_grid)), expected;
                    atol=1e-9, rtol=1e-7)
            end
        end
    end
end

end
