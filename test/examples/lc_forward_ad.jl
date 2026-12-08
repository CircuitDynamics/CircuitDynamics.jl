using Test
using CircuitDynamics
using ForwardDiff

include(joinpath(@__DIR__, "..", "..", "examples", "experiments", "lc_forward_ad.jl"))

@testset "Solver-backed ForwardDiff LC tuning" begin
    example = LCForwardADExample
    data = example.lc_tuning_demo(; points=181)
    @test data.inductance == 10e-9
    @test data.resistance == 1.0
    @test data.initial_capacitance == 3e-12
    @test data.capacitance > 0
    @test data.capacitance ≈ 7.03619330849568e-12 rtol=1e-9
    @test data.capacitance ≈ data.analytic_capacitance rtol=1e-10
    @test abs(imag(data.impedance)) < 1e-9
    @test real(data.impedance) ≈ 1.0 rtol=1e-10
    @test data.resonance ≈ 600e6 atol=1e-3 rtol=0
    @test data.initial_resonance > 900e6
    @test data.analytic_frequency ≈ data.resonance atol=1e-3 rtol=0
    @test all(h -> h.capacitance > 0, data.history)
    @test all(diff(abs.([h.reactance for h in data.history])) .< 0)
    @test 1 <= length(data.history) - 1 <= 10

    @testset "Public netlist and solved observables" begin
        circuit = example.lc_circuit(data.capacitance)
        @test length(circuit.netlist.elements) == 4
        @test Set(e.kind for e in circuit.netlist.elements) == Set((:V, :R, :L, :C))
        inductor = only(filter(e -> e.kind == :L, circuit.netlist.elements))
        @test inductor.value == 10e-9
        ac = solve_ac(circuit, Frequency([600e6]))
        @test only(node_voltage(ac, "in")) ≈ 1.0 rtol=1e-12
        @test real(only(branch_current(ac, "vdrive"))) < 0
        measured = only(node_voltage(ac, "in")) / -only(branch_current(ac, "vdrive"))
        @test measured ≈ data.impedance rtol=1e-12
        below, above = imag.(example.input_impedance(data.capacitance, Frequency([599e6, 601e6])))
        @test below < 0 < above
        @test argmin(abs.(data.tuned_response)) == argmin(abs.(data.frequency.hz .- 600e6))
    end

    @testset "Solver gradient agrees with central finite differences" begin
        for capacitance in (data.initial_capacitance, data.capacitance)
            theta = log(capacitance / example.CAPACITANCE_SCALE)
            derivative = ForwardDiff.derivative(example.input_reactance, theta)
            h = 1e-5
            finite_difference = (example.input_reactance(theta + h) -
                                 example.input_reactance(theta - h)) / (2h)
            @test isfinite(derivative)
            @test derivative != 0
            @test derivative ≈ finite_difference rtol=1e-7
            @test derivative > 0
        end
        @test data.gradient ≈ data.finite_difference_gradient rtol=1e-7
    end

    @testset "Dependency-free SVG plots" begin
        tuning_svg = example.tuning_plot(data)
        response_svg = example.response_plot(data)
        @test startswith(tuning_svg, "<svg")
        @test startswith(response_svg, "<svg")
        @test occursin("ForwardDiff", tuning_svg)
        @test occursin("600 MHz", response_svg)
        @test occursin("<polyline", tuning_svg)
        @test occursin("<polyline", response_svg)
        @test !occursin("NaN", tuning_svg * response_svg)
    end

    @testset "Executable documentation snippets" begin
        doc_path = joinpath(@__DIR__, "..", "..", "docs", "src", "examples", "lc-forward-ad.md")
        text = read(doc_path, String)
        blocks = [m.captures[1] for m in eachmatch(r"```@example lc_ad\n(.*?)```"s, text)]
        @test length(blocks) == 4
        guide = Module(:LCForwardADDocs)
        Core.eval(guide, :(include(path) = Base.include($guide, path)))
        for block in blocks
            # Plot contents are tested above; unit tests do not rewrite tracked assets.
            occursin("write_plots(", block) && continue
            @test (Base.include_string(guide, block, doc_path); true)
        end
        @test getfield(guide, :data).capacitance ≈ data.capacitance rtol=1e-12
        @test getfield(guide, :finite_difference) ≈ data.gradient rtol=1e-7
    end

    @testset "Invalid tuning and measurement options" begin
        @test_throws ArgumentError example.tune_lc(; initial_capacitance=0)
        @test_throws ArgumentError example.tune_lc(; initial_capacitance=Inf)
        @test_throws ArgumentError example.tune_lc(; reactance_tol=0)
        @test_throws ArgumentError example.tune_lc(; max_steps=0)
        @test_throws ArgumentError example.lc_tuning_demo(; points=2)
        @test_throws ArgumentError example.measured_resonance(data.capacitance; lower=-1)
        @test_throws ArgumentError example.measured_resonance(data.capacitance; lower=700e6, upper=800e6)
        @test_throws ArgumentError example.measured_resonance(data.capacitance; atol_hz=0)
    end
end
