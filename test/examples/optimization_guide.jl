using Test
using CircuitDynamics

# Every `@example` block of the optimization guide (docs/src/optimization.md)
# runs in order in one module, as Documenter executes them.
@testset "Optimization guide snippets" begin
    text = read(joinpath(@__DIR__, "..", "..", "docs", "src", "optimization.md"), String)
    blocks = [m.captures[1] for m in eachmatch(r"```@example opt\n(.*?)```"s, text)]
    @test length(blocks) >= 10
    guide = Module(:OptimizationGuide)
    for (k, block) in enumerate(blocks)
        @test (Base.include_string(guide, block, "optimization.md block $k"); true)
    end
    value(name) = Base.invokelatest(getfield, guide, name)
    @test value(:c) isa CircuitDAE
    @test [device_linearity(Base.invokelatest(d)) for d in
        (value(:LinearCap), value(:CubicCap), value(:JunctionCap), value(:HalfWave))] ==
        [:linear, :nonlinear, :charge, :nonlinear]
    @test value(:landed).accepted_steps >= length(value(:times)) - 1
    @test only(node_voltage(value(:recovered), "a")) ≈ only(node_voltage(solve_dc(compile_netlist(value(:net))), "a")) rtol=1e-12
    @test length(value(:simple).elements) < length(value(:net).elements)
    r = value(:r)
    @test r.metadata.order < length(value(:full_c).unknown_names)
    @test maximum(abs, node_voltage(value(:a), "a0") - node_voltage(value(:b), "a0")) <= 5e-4
    @test value(:op_partitioned).state ≈ solve_dc(value(:c)).state
    @test value(:stats).blocks == 2 && value(:stats).blocks_skipped == 1
    @test value(:singular) === true
    @test value(:diag_cache).condest > 1e10
    @test length(value(:peaks)) == 3 && issorted(value(:peaks); rev=true)
    @test Base.invokelatest(value(:evaluate_allocations), value(:c)) == 0
end
