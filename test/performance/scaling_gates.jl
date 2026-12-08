using Test
using LinearAlgebra
using CircuitDynamics
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
end

# Scaling-exponent gates: p = log(t2/t1)/log(n2/n1) between two
# modest sizes about 8x apart, best of three warm runs each.
function gate_best(f; runs=3)
    f()
    return minimum(begin
        GC.gc(false)
        @elapsed f()
    end for _ in 1:runs)
end

function gate_linear(sc, analysis)
    c = compile_netlist(sc.netlist)
    n = size(c.K, 1)
    analysis == :ac && return n, () -> solve_ac(c, Frequency(collect(range(sc.fstart, sc.fstop; length=20))))
    times = range(0, sc.tstop; length=201)
    return n, () -> solve_transient(c, times; waveforms=ScalingCircuits.stimulus(sc))
end

function gate_nonlinear(sc, analysis)
    c = ScalingCircuits.compile_scaling(sc)
    n = length(c.unknown_names)
    analysis == :dc && return n, () -> solve_dc(c; sources=Dict(sc.source => sc.offset))
    times = range(0, sc.tstop; length=21)
    return n, () -> solve_transient(c, times; waveforms=ScalingCircuits.stimulus(sc))
end

function gate_exponent(builder, generator, small, large, analysis)
    n1, f1 = builder(generator(small), analysis)
    n2, f2 = builder(generator(large), analysis)
    t1, t2 = gate_best(f1), gate_best(f2)
    return log(t2 / t1) / log(n2 / n1), n1, n2, t1, t2
end

if timing_tests_enabled()
    @testset "Scaling-exponent gates (time ∝ unknowns^p)" begin
        S = ScalingCircuits
        # (label, builder, generator, small, large, analysis, bound). Direct sparse
        # LU on a 2-D grid has fill-dominated cost ∝ n^1.5 (nested-dissection lower
        # bound), so mesh AC (one complex factorization per frequency) is bounded
        # by 1.6; every other combination must stay at most 1.3.
        cases = (
            ("rc_ladder linear AC", gate_linear, S.rc_ladder, 2000, 16000, :ac, 1.3),
            ("rc_ladder linear TD", gate_linear, S.rc_ladder, 2000, 16000, :td, 1.3),
            ("rc_mesh linear AC", gate_linear, S.rc_mesh, 20, 56, :ac, 1.6),
            ("rc_mesh linear TD", gate_linear, S.rc_mesh, 20, 56, :td, 1.3),
            ("diode_ladder nonlinear DC", gate_nonlinear, S.diode_ladder, 500, 4000, :dc, 1.3),
            ("diode_ladder nonlinear TD", gate_nonlinear, S.diode_ladder, 500, 4000, :td, 1.3),
            ("diode_mesh nonlinear DC", gate_nonlinear, S.diode_mesh, 20, 56, :dc, 1.3),
            ("diode_mesh nonlinear TD", gate_nonlinear, S.diode_mesh, 20, 56, :td, 1.3))
        for (label, builder, generator, small, large, analysis, bound) in cases
            p, n1, n2, t1, t2 = gate_exponent(builder, generator, small, large, analysis)
            if p > bound
                # Timing noise on a shared machine: one re-measurement before failing.
                p, n1, n2, t1, t2 = gate_exponent(builder, generator, small, large, analysis)
            end
            println("SCALING_EXPONENT $label n=$n1->$n2 t=$(round(t1*1e3; digits=2))->$(round(t2*1e3; digits=2)) ms p=$(round(p; digits=2)) bound=$bound")
            @test p <= bound
        end
    end
end
