using Test
using CircuitDynamics

# Worked examples (examples/*.jl) at small sizes. Each example is included into
# its own module, so its top-level definitions (including `@device` templates)
# do not leak between files; `PROGRAM_FILE` differs, so no example prints.
const EXAMPLES_DIR = joinpath(@__DIR__, "..", "..", "examples")

function load_example(name)
    m = Module(Symbol("Example_", name))
    Core.eval(m, :(include(x) = Base.include($m, x)))
    Base.include(m, joinpath(EXAMPLES_DIR, name * ".jl"))
    return m
end

@testset "Worked examples" begin
    @testset "CMOS ring oscillator (run_netlist, .ic, .meas)" begin
        m = load_example("cmos_ring_oscillator")
        r = Base.invokelatest(m.cmos_ring_oscillator; stages=3, tstop=2e-9)
        @test r.period_meas ≈ r.period_waveform rtol=1e-2
        @test 1.6 < r.vpp < 2.3
        @test_throws ArgumentError Base.invokelatest(m.ring_deck; stages=4)
    end

    @testset "BJT amplifier (.op/.ac)" begin
        m = load_example("bjt_amplifier")
        r = Base.invokelatest(m.bjt_amplifier)
        @test r.ve / 1e3 ≈ r.ic * (1 + 1 / 100) rtol=0.05
        @test r.gain ≈ r.estimate rtol=0.05
        @test 1e6 < r.f3db < 1e9
        lower = Base.invokelatest(m.bjt_amplifier; parameters=Dict("rc" => 2.2e3))
        @test lower.gain < r.gain
        @test lower.gain ≈ lower.estimate rtol=0.05
    end

    @testset "Diode mixer HB with an S-parameter block" begin
        r = Base.invokelatest(load_example("diode_mixer_hb").diode_mixer_hb; order=3)
        @test r.block_error < 1e-8
        @test r.fit_error < 1e-5
        @test r.model.passive === true
        @test r.if_amplitude > 1e-4
    end

    @testset "PRIMA-reduced RC mesh" begin
        r = Base.invokelatest(load_example("prima_rc_mesh").prima_rc_mesh; side=14, steps=101, timing=false)
        @test r.passivity == :passive
        @test r.validation == :passed
        @test r.order < r.unknowns
        @test r.ac_error < 1e-2
        @test r.td_error < 5e-3
    end

    @testset "@device memristor with an internal state" begin
        r = Base.invokelatest(load_example("memristor_device").memristor_device; points=201)
        @test r.state_error < 1e-3
        @test r.pinch < 1e-3
        @test maximum(r.w) > 0.6
        @test r.resistance[1] < r.resistance[2]
    end

    @testset "Threaded sweep" begin
        r = Base.invokelatest(load_example("threaded_sweep").threaded_sweep; supplies=[1.4, 1.8, 2.2], tstop=2e-9)
        @test r.identical
        @test issorted(r.frequency)
    end

    @testset "Vector fitting a Touchstone file" begin
        r = Base.invokelatest(load_example("vector_fit_touchstone").vector_fit_touchstone)
        @test r.model.passive === true
        @test r.model.rms_error < 1e-6
        @test r.holdout_error < 1e-4
        @test r.sigma_max <= 1 + 1e-9
        @test r.states == 16
    end
end

# The PrecompileTools workload swallows errors so loading never breaks; run every
# workload unguarded here so an API change cannot silently drop its coverage.
@testset "Precompile workloads run unguarded" begin
    for workload in CircuitDynamics._PRECOMPILE_WORKLOADS
        @test workload() === nothing
    end
    @test CircuitDynamics._precompile_entry_points() === nothing
end

# Every ```julia block of the README runs as written (fresh module each).
@testset "README code blocks" begin
    text = read(joinpath(@__DIR__, "..", "..", "README.md"), String)
    blocks = [m.captures[1] for m in eachmatch(r"```julia\n(.*?)```"s, text)]
    @test length(blocks) >= 3
    modules = map(enumerate(blocks)) do (k, block)
        m = Module(Symbol("README_block_", k))
        Base.include_string(m, block, "README.md block $k")
        m
    end
    value(k, name) = Base.invokelatest(getfield, modules[k], name)
    @test 0 < measurement(value(1, :run), "tphl") < 1e-9
    @test node_voltage(value(2, :op), "out") ≈ 0.5 rtol=1e-9
    @test node_voltage(value(2, :step), "out")[end] ≈ 1 - exp(-4) rtol=1e-2
    @test value(3, :model).passive === true
end
