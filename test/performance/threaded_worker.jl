# Run by test/performance/threading.jl in a `julia -t 4` subprocess: threaded
# results must equal serial ones bit for bit.
using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics

LinearAlgebra.BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))

@testset "Threaded paths are deterministic (julia -t $(Threads.nthreads()))" begin
    @test Threads.nthreads() >= 2

    netlist(r, c) = parse_netlist("V1 in 0 PULSE(0 1 1n 1n 1n 20n 50n)\nR1 in out $r\nC1 out 0 $c\nR2 out 0 10k")
    point(p) = begin
        circuit = compile_netlist(netlist(p.r, p.c))
        result = solve_transient(circuit, range(0, 1e-7; length=101))
        (; dc=real(solve_dc(circuit).state), final=result.state[:, end])
    end
    grid = vec([(; r, c) for r in (100.0, 330.0, 1e3, 3.3e3), c in (1e-12, 4.7e-12, 1e-11)])
    serial = sweep(point, grid; threads=false)
    @test sweep(point, grid) == serial
    @test sweep(point, grid; ntasks=2) == serial
    @test sweep(point, grid; ntasks=7) == serial
    @test sweep((p, registry) -> point(p), grid; setup=load_model_catalog) == serial
    failing = try
        sweep(p -> p.r == 1e3 ? error("bad") : point(p), grid)
    catch e
        e
    end
    @test failing isa SweepError && failing.index == findfirst(p -> p.r == 1e3, grid)

    S = ScalingCircuits
    for sc in (S.diode_ladder(1200), S.diode_mesh(34))
        c = S.compile_scaling(sc)
        times = collect(range(0, sc.tstop; length=31))
        drive = S.stimulus(sc)
        serial_td = solve_transient(c, times; waveforms=drive, threaded=false)
        auto_td = solve_transient(c, times; waveforms=drive)
        forced = solve_transient(c, times; waveforms=drive, threaded=true)
        for r in (auto_td, forced)
            @test r.state == serial_td.state
            @test r.derivative == serial_td.derivative
            @test r.stored_energy == serial_td.stored_energy
            @test r.energy_balance == serial_td.energy_balance
            @test r.newton_iterations == serial_td.newton_iterations
        end
        ev, tev = NonlinearEvaluator(c), ThreadedEvaluator(c)
        x = serial_td.state[:, 10]
        evaluate!(ev, x); evaluate!(tev, x); evaluate!(tev, x)
        @test CircuitDynamics.threaded_active(tev) === true
        @test nonzeros(ev.dq) == nonzeros(tev.dq) && nonzeros(ev.df) == nonzeros(tev.df) && ev.f == tev.f
        # Speed is reported, not gated (shared CI machines).
        tser = minimum(@elapsed(evaluate!(ev, x)) for _ in 1:20)
        tthr = minimum(@elapsed(evaluate!(tev, x)) for _ in 1:20)
        println("THREADED_EVALUATE circuit=$(sc.name) devices=$(length(c.blocks)) serial_ms=$(1e3tser) threaded_ms=$(1e3tthr)")
    end
end
