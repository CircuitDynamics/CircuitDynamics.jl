using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
end

# Allocation gates: warm hot paths must not allocate. Every
# measurement runs behind a function barrier so globals are not boxed.
perf_allocated(f, args...) = (f(args...); @allocated f(args...))
perf_residual!(ev, x) = evaluate!(ev, x; jacobian=false)

perf_td(c, T; kwargs...) = solve_transient(c, range(0, T; length=11);
    waveforms=Dict("v1" => SinusoidalSource(0.2, 1e8; offset=0.5)), maxstep=1e-9, kwargs...)

@testset "Allocation gates" begin
    c = ScalingCircuits.compile_scaling(ScalingCircuits.diode_ladder(200))
    x = solve_dc(c; sources=Dict("v1" => 0.5)).state

    @testset "evaluate! and combine_jacobian! (402 unknowns)" begin
        ev = NonlinearEvaluator(c)
        J = jacobian_prototype(ev)
        @test perf_allocated(evaluate!, ev, x) == 0
        @test perf_allocated(perf_residual!, ev, x) == 0
        @test perf_allocated(combine_jacobian!, J, ev, 1e9, 1.0) == 0
    end

    @testset "LinearSolveCache refactor and solve" begin
        ev = NonlinearEvaluator(c)
        evaluate!(ev, x)
        J = combine_jacobian!(jacobian_prototype(ev), ev, 1e9, 1.0)
        cache = LinearSolveCache(; context="allocation gate")
        b, y = randn(length(x)), zeros(length(x))
        factorize!(cache, J)
        @test perf_allocated(factorize!, cache, J) == 0
        @test perf_allocated(solve!, y, cache, b) == 0
        @test cache.symbolic_factorizations == 1
        @test J * y ≈ b
        # Complex patterns refactor without allocating as well (AC/HB).
        Z = SparseMatrixCSC(size(J)..., copy(J.colptr), copy(J.rowval), complex.(J.nzval, 1e-3 .* J.nzval))
        zc, zb, zy = LinearSolveCache(), complex.(b), zeros(ComplexF64, length(b))
        factorize!(zc, Z)
        @test perf_allocated(factorize!, zc, Z) == 0
        @test perf_allocated(solve!, zy, zc, zb) == 0
    end

    @testset "Nonlinear TD step loop: no allocation per step" begin
        # Same 11 outputs, 4x the time span: every extra byte would be per step.
        for method in (:trapezoidal, :bdf2, :trbdf2, :backward_euler), reuse in (:never, :always)
            short, long = perf_td(c, 5e-8; method, jacobian_reuse=reuse), perf_td(c, 2e-7; method, jacobian_reuse=reuse)
            extra_steps = (long.steps + long.rejected_steps) - (short.steps + short.rejected_steps)
            @test extra_steps > 100
            # Minimum over repeats: one-off compilation/caching work is noise,
            # a per-step allocation would show up in every repeat.
            a_short = minimum(@allocated(perf_td(c, 5e-8; method, jacobian_reuse=reuse)) for _ in 1:3)
            a_long = minimum(@allocated(perf_td(c, 2e-7; method, jacobian_reuse=reuse)) for _ in 1:3)
            println("TD_STEP_ALLOCATION method=$method reuse=$reuse extra_steps=$extra_steps bytes=$(a_long - a_short)")
            # Allow bookkeeping noise (restart lists), far below one vector per step.
            @test a_long - a_short <= 4096
        end
    end

    @testset "HB matrix-free J*v (402 unknowns, H=7)" begin
        problem = NonlinearHBProblem(c, 1e8, 7; source_spectra=Dict("v1" => vcat([0.5, 0.1], zeros(6))))
        engine = CircuitDynamics._hb_engine(problem)
        n, d = length(c.unknown_names), 15
        coordinates = zeros(n * d)
        coordinates[1:n] .= x
        CircuitDynamics._hb_residual!(similar(coordinates), engine, coordinates; jacobian=true)
        v, y = randn(length(coordinates)), similar(coordinates)
        @test perf_allocated(CircuitDynamics._hb_jvp!, y, engine, v) == 0
    end
end
