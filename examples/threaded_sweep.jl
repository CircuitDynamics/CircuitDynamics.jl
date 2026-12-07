# Threaded parameter sweep: ring-oscillator frequency versus supply voltage.
#
#   julia -t 4 --project=. examples/threaded_sweep.jl
#
# `sweep(f, values; threads=true)` runs `f` on parallel tasks; every point
# parses, compiles and simulates its own deck (own evaluator and caches), so
# results are ordered like `values` and identical to a serial sweep. The first
# failing point would raise `SweepError(index, value, error)`.
using CircuitDynamics
include(joinpath(@__DIR__, "cmos_ring_oscillator.jl"))

function ring_frequency(vdd; stages=3, tstop=3e-9)
    r = cmos_ring_oscillator(; stages, vdd, tstop)
    return r.frequency
end

function threaded_sweep(; supplies=range(1.2, 2.4; length=8), stages=3, tstop=3e-9)
    ring_frequency(first(supplies); stages, tstop)            # compile outside the timed runs
    serial_time = @elapsed serial = sweep(v -> ring_frequency(v; stages, tstop), supplies; threads=false)
    threaded_time = @elapsed threaded = sweep(v -> ring_frequency(v; stages, tstop), supplies; threads=true)
    return (; supplies=collect(supplies), frequency=threaded, identical=serial == threaded,
        serial_time, threaded_time, threads=Threads.nthreads())
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = threaded_sweep()
    for (v, f) in zip(r.supplies, r.frequency)
        println("VDD = $(round(v; digits=3)) V → f = $(round(f / 1e6; digits=1)) MHz")
    end
    println("serial $(round(r.serial_time; digits=2)) s, $(r.threads) thread(s) $(round(r.threaded_time; digits=2)) s ",
        "($(round(r.serial_time / r.threaded_time; digits=2))×); identical results: $(r.identical)")
end
