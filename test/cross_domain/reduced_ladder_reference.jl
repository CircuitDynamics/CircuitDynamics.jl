module ReducedLadderReferenceTests

using Test
using LinearAlgebra
using CircuitDynamics

include(joinpath(@__DIR__,"..","..","examples","circuits","reduced_transmission_line.jl"))
const Reference = ReducedTransmissionLineCircuit

@testset "Banded full-order LC ladder reference preserves netlist dynamics" begin
    pulse = Reference.Telegraph.RaisedCosinePulse()
    time = collect(0:ceil(Int,70e-9/ldexp(1.0,-36))) .* ldexp(1.0,-36)
    corners = [pulse.delay,pulse.delay+pulse.width]
    for sections in (20,100)
        fixture = Reference.circuit(; sections)
        @test fixture.reference.sections == sections
        @test size(fixture.reference.generator) == (2sections+1,2sections+1)
        @test fixture.reference.generator.d[2:end-1] == zeros(2sections-1)
        @test fixture.reference.generator.dl == -fixture.reference.generator.du
        full = solve_transient(fixture.netlist,time; initial=Dict(),
            waveforms=Dict("vdrive"=>pulse),breakpoints=corners)
        banded = Reference.solve_reference(fixture.reference,time,pulse; breakpoints=corners)
        for (k,node) in enumerate(("n0","n$(sections÷2)","n$sections"))
            @test banded.voltage[k,:] ≈ node_voltage(full,node) atol=1e-10 rtol=1e-9
        end
        @test banded.steps == full.steps
        @test banded.saved_voltage_bytes == 3length(time)*sizeof(Float64)
        @test banded.state_vector_bytes == (2sections+1)*sizeof(Float64)
        banded_fine = Reference.solve_reference(fixture.reference,time,pulse; breakpoints=corners,maxstep=ldexp(1.0,-37))
        @test banded_fine.steps > banded.steps
    end
    large = Reference.circuit()
    @test large.reference.sections == 1000
    @test length(large.reference.forcing) == 2001
    @test count(e -> e.kind == :L,large.netlist.elements) == 1000
    @test count(e -> e.kind == :C,large.netlist.elements) == 1001
    @test_throws ArgumentError Reference.compile_ladder_reference(parse_netlist("Vdrive source 0 AC 1\nRsource source n0 25\nL1 n0 n1 1n\nC0 n0 0 1p\nC1 n1 0 1p\nRload n1 0 100"))
    @test_throws ArgumentError Reference.solve_reference(large.reference,[0.0,0.0],pulse)
    @test_throws ArgumentError Reference.solve_reference(large.reference,[0.0,1e-9],pulse; breakpoints=[2e-9])
    @test_throws ArgumentError Reference.solve_reference(large.reference,[0.0,1e-9],pulse; maxstep=0)
    @test_throws ArgumentError Reference.solve_reference(large.reference,[6e-9,7e-9],pulse)
end

include(joinpath(@__DIR__,"..","..","examples","experiments","reduced_transmission_line.jl"))
const Experiment = ReducedTransmissionLineExample

@testset "TD reduction benchmark measures actual outputs and excludes compilation" begin
    baseline = Experiment.explicit_baseline(; sections=20,repeats=1)
    compile_control() = baseline.fixture.reference
    solve_control(model) = Experiment.Circuit.solve_reference(model,baseline.time,baseline.pulse;
        breakpoints=baseline.corners).voltage
    control = Experiment.compare_reduction(baseline,compile_control,solve_control;
        label="Full control",method="Full control",state_count=model -> length(model.forcing),repeats=1)
    @test control.relative_error == 0
    @test control.states == 41
    @test control.method == "Full control"
    @test control.seconds > 0
    @test control.compile_seconds >= 0
    @test control.allocated_bytes > 0
    @test Experiment.median_value([3,1,2]) == 2
    @test Experiment.median_value([1,2,3,4]) == 2.5
    @test_throws ArgumentError Experiment.measure_run(compile_control; repeats=0)
    @test_throws ArgumentError Experiment.compare_reduction(baseline,compile_control,solve_control;
        label="Missing method",method="",state_count=model -> 41,repeats=1)
    @test_throws DimensionMismatch Experiment.compare_reduction(baseline,compile_control,
        model -> zeros(2,length(baseline.time));label="Bad shape",state_count=model -> 41,repeats=1)
    @test_throws ErrorException Experiment.compare_reduction(baseline,compile_control,
        model -> baseline.full.result.voltage .+ 0.1;label="Bad waveform",state_count=model -> 41,repeats=1)
    data = (; baseline,candidates=[control])
    svg = Experiment.comparison_plot(data)
    @test occursin("banded full reference",svg)
    @test occursin("Measured per-run acceleration",svg)
    @test occursin("Full control: 41 states",svg)
    @test !occursin("Krylov",svg)
    @test !occursin(r"NaN|Inf",svg)
    mktempdir() do output
        path = Experiment.write_dashboard(data,output)
        @test isfile(path)
        html = read(path,String)
        @test occursin("Full control",html)
        @test occursin("<th>Method</th>",html)
        @test !occursin("sparse real rational Krylov",html)
        @test occursin("not peak resident memory",html)
        @test occursin("Compilation is timed separately",html)
    end
    tagged = merge(control,(;method="Krylov"))
    @test occursin("Krylov: 41 states",Experiment.comparison_plot((;baseline,candidates=[tagged])))
    mktempdir() do output
        html = read(Experiment.write_dashboard((;baseline,candidates=[tagged]),output),String)
        @test occursin("Krylov versus full TD",html)
        @test occursin("sparse real rational Krylov projection",html)
        @test occursin("not snapshot POD",html)
    end
end

end
