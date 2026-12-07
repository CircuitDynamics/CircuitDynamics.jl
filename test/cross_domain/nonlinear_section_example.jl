module NonlinearSectionExampleTests

using CircuitDynamics
using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "..", "examples", "nonlinear_section_line.jl"))
const Example = NonlinearSectionLineExample
const Circuit = Example.Circuit

@testset "Reusable kinetic LC section example: short training, longer held-out line" begin
    fixture = Circuit.circuit(; cells=24)
    inductors = filter(e -> e.kind == :L, fixture.netlist.elements)
    capacitors = filter(e -> e.kind == :C, fixture.netlist.elements)
    @test length(inductors) == 24
    @test length(capacitors) == 25
    @test all(e -> e.kind in (:L, :C), fixture.netlist.elements)
    @test all(e -> e.value == fixture.inductance, inductors)
    @test capacitors[1].value == capacitors[end].value == fixture.capacitance / 2
    @test all(e -> e.value == fixture.capacitance, capacitors[2:end-1])
    @test sum(e.value for e in capacitors) ≈ 24fixture.capacitance
    @test fixture.characteristic_impedance ≈ 50
    @test all(e -> e.reducible, fixture.netlist.elements)
    @test_throws ArgumentError Circuit.circuit(; cells=1)
    @test_throws ArgumentError Circuit.circuit(; kinetic_fraction=1.1)

    options = SectionReductionOptions(pod_rtol=1e-4, sampling_rtol=1e-3,
        max_order=18, max_samples=20)
    data = Example.run_comparison(; cells=24, copies=4, repeats=1, dt=ldexp(1.0, -34),
        options, check_timestep=false, enforce=false)
    @test length(data.training_results) == 2
    @test all(r -> size(r.outputs, 1) == 2, data.training_results)
    @test all(r -> size(r.flux, 1) == 25, data.training_results)
    @test all(r -> size(r.voltage, 1) == 25, data.training_results)
    @test data.pod.source.C ≈ data.fixture.section.C
    @test data.ecsw.source.C ≈ data.fixture.section.C
    @test data.pod.basis ≈ data.ecsw.basis
    @test data.ecsw.metadata.full_coordinates == 25
    @test data.ecsw.metadata.reduced_coordinates < 25
    @test data.pod.metadata.sampled_nonlinear_branches == 24
    @test 0 < data.ecsw.metadata.sampled_nonlinear_branches < 24
    @test data.coordinate_counts[1] == 97
    @test data.coordinate_counts[2] == data.coordinate_counts[3] < 97
    @test data.heldout.amplitude < data.training_amplitude
    @test all(d -> any(t -> d.waveforms["left"](t) != data.heldout.waveforms["left"](t) ||
        d.waveforms["right"](t) != data.heldout.waveforms["right"](t), data.time), data.training_drives)
    @test all(m -> size(m.result.outputs) == (5, length(data.time)), data.measurements)
    @test all(m -> all(isfinite, m.result.outputs), data.measurements)
    @test all(m -> m.result.steps > 0 && m.result.nonlinear_evaluations > 0, data.measurements)
    @test all(m -> m.seconds > 0 && m.allocated_bytes > 0, data.measurements)
    @test maximum(abs, first(data.measurements).result.outputs[end, :]) > 1e-3
    @test all(report -> report.passed && report.relative_error < 0.0051, data.reports)
    @test all(control -> size(control.outputs) == (5, length(data.time)), data.pump_controls)
    @test all(report -> report.observable == :incremental_voltage, data.incremental_reports)
    @test all(report -> report.passed, data.incremental_reports)
    for (measurement, report) in zip(data.measurements[2:end], data.reports)
        reference = first(data.measurements).result.outputs
        difference = measurement.result.outputs - reference
        error = maximum(abs, difference)
        @test report.max_error ≈ error
        @test length(report.ratios) == 5
        peaks = vec(maximum(abs.(reference); dims=2))
        errors = vec(maximum(abs.(difference); dims=2))
        @test report.ratios ≈ errors ./ (data.atol .+ data.rtol .* peaks)
    end
    for (measurement, control, report) in zip(data.measurements[2:end],
            data.pump_controls[2:end], data.incremental_reports)
        reference = first(data.measurements).result.outputs - first(data.pump_controls).outputs
        candidate = measurement.result.outputs - control.outputs
        errors = vec(maximum(abs.(candidate - reference); dims=2))
        peaks = vec(maximum(abs.(reference); dims=2))
        @test report.max_error ≈ maximum(errors)
        @test report.ratios ≈ errors ./ (data.atol .+ data.rtol .* peaks)
    end

    mixed = assemble_section_chain([data.ecsw, data.fixture.section, data.pod, data.ecsw])
    mixed_result = solve_transient(mixed, data.time; waveforms=data.heldout.waveforms,
        resistances=data.heldout.resistances, maxstep=data.maxstep, save_state=false,
        atol=1e-12, rtol=1e-10)
    mixed_report = validate_section_reduction(first(data.measurements).result, mixed_result;
        rtol=0.005, atol=1e-6, throw_on_failure=false)
    @test mixed_report.passed
    @test size(mixed_result.outputs, 1) == 5

    restored = assemble_section_chain(fill(data.ecsw, 4); reduction=false)
    restored_result = solve_transient(restored, data.time; waveforms=data.heldout.waveforms,
        resistances=data.heldout.resistances, maxstep=data.maxstep, save_state=false,
        atol=1e-12, rtol=1e-10)
    @test restored_result.outputs ≈ first(data.measurements).result.outputs rtol=1e-10 atol=1e-12
    svg = Example.comparison_plot(data)
    @test occursin("<svg", svg)
    @test occursin("POD + ECSW", svg)
    @test occursin("Actual warmed solve time", svg)
end

end
