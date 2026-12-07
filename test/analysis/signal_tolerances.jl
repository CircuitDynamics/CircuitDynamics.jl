using Test
using LinearAlgebra
using CircuitDynamics

@testset "Named signal and residual tolerances" begin
    netlist = parse_netlist("""
        V1 supply 0 DC 1
        R1 supply sense 1e9
        R2 sense 0 1e9
        C1 sense 0 1e-15
        V2 tiny_source 0 DC 1e-6
        R3 tiny_source tiny 1000
        C2 tiny 0 1e-9
        """)
    c = compile_dae(netlist)
    names, units = c.unknown_names, c.unknown_units
    index = Dict(name => i for (i,name) in enumerate(names))
    rows = Dict(name => i for (i,name) in enumerate(c.row_names))
    defaults = CircuitDynamics._dc_xtol_abs(c,1e-6,1e-12)
    resolve(overrides=nothing;kwargs...) = CircuitDynamics._nl_tolerance_vector(
        defaults,names,units,overrides,"xtol_abs";kwargs...)

    @testset "Precedence, unit checks and invalid inputs" begin
        @test resolve() == defaults
        @test resolve(Dict()) == defaults
        derived = resolve(;signal_magnitudes=Dict("V:TINY"=>SIValue(1e-6,:volt),
            "i:v1"=>1e-9),tolerance_fraction=1e-3)
        @test derived[index["v:tiny"]] ≈ 1e-9
        @test derived[index["i:v1"]] ≈ 1e-12
        @test derived[index["v:supply"]] == 1e-6
        explicit = resolve(Dict("v:tiny"=>SIValue(1e-10,:volt));
            signal_magnitudes=Dict("v:tiny"=>1e-6))
        @test explicit[index["v:tiny"]] == 1e-10
        @test resolve(fill(1e-11,length(names));signal_magnitudes=Dict("v:tiny"=>1e-6)) ==
            fill(1e-11,length(names))
        @test resolve(Dict("i:v1"=>0.0))[index["i:v1"]] == 0
        @test_throws ArgumentError resolve(Dict("v:typo"=>1e-9))
        @test_throws ArgumentError resolve(Dict("v:tiny"=>1e-9,"V:TINY"=>1e-10))
        @test_throws ArgumentError resolve(Dict("v:tiny"=>SIValue(1e-9,:ampere)))
        @test_throws ArgumentError resolve(Dict("v:tiny"=>-1))
        @test_throws ArgumentError resolve(Dict("v:tiny"=>NaN))
        @test_throws ArgumentError resolve(Dict("v:tiny"=>true))
        @test_throws ArgumentError resolve(1e-9)
        @test_throws DimensionMismatch resolve([1e-9])
        for magnitude in (0.0,-1.0,Inf,true)
            @test_throws ArgumentError resolve(;signal_magnitudes=Dict("v:tiny"=>magnitude))
        end
        @test_throws ArgumentError resolve(;signal_magnitudes=Dict("v:typo"=>1))
        @test_throws ArgumentError resolve(;signal_magnitudes=Dict("v:tiny"=>SIValue(1,:ampere)))
        @test_throws ArgumentError resolve(;signal_magnitudes=[1])
        for fraction in (0.0,-1.0,Inf,NaN,1.1,true)
            @test_throws ArgumentError resolve(;tolerance_fraction=fraction)
        end
        @test_throws ArgumentError resolve(;signal_magnitudes=Dict("v:tiny"=>1e-300),
            tolerance_fraction=1e-300)
    end

    @testset "DC and initialization accept named settings" begin
        op = solve_dc(c)
        settings = (;signal_magnitudes=Dict("v:tiny"=>1e-6,"i:v1"=>1e-9),
            tolerance_fraction=1e-4,xtol_abs=Dict("v:tiny"=>1e-11))
        tight = solve_dc(c;settings...)
        @test tight.state ≈ op.state rtol=1e-12
        @test node_voltage(tight,"sense") ≈ 0.5
        @test branch_current(tight,"v1") ≈ -5e-10
        init = initialize_nonlinear(c;xtol_abs=Dict("v:tiny"=>1e-11))
        @test init.state ≈ op.state rtol=1e-12
        @test_throws ArgumentError solve_dc(c;signal_magnitudes=Dict("v:bad"=>1))
        @test_throws ArgumentError initialize_nonlinear(c;xtol_abs=Dict("v:bad"=>1e-9))
        evaluate = x -> ([1e-12*(x[1]-1)],fill(1e-12,1,1))
        loose = CircuitDynamics._nl_init_newton(evaluate,[0.0],[1.0];
            atol=1e-10,rtol=0,maxiter=2)
        strict = CircuitDynamics._nl_init_newton(evaluate,[0.0],[1.0];
            atol=1e-10,rtol=0,maxiter=2,xtol_abs=[1e-6],xtol_rel=0)
        @test loose == [0.0]
        @test strict == [1.0]
        @test_throws NonlinearConvergenceError CircuitDynamics._nl_init_newton(
            evaluate,[0.0],[1.0];atol=1e-10,rtol=0,maxiter=0,
            xtol_abs=[1e-6],xtol_rel=0)
    end

    t = collect(range(0,5e-6;length=251))
    initial = Dict("c1"=>0.0,"c2"=>0.0)
    @testset "Adaptive error control preserves defaults and resolves tiny signals" begin
        baseline = solve_transient(c,t;initial)
        absolute = [u == :volt ? 1e-6 : 1e-12 for u in units]
        row_absolute = [u == :volt ? 1e-6 : 1e-12 for u in c.row_units]
        same = solve_transient(c,t;initial,xtol_abs=absolute,residual_abstol=row_absolute)
        @test same.state ≈ baseline.state rtol=1e-12 atol=1e-20
        @test same.steps == baseline.steps
        magnitude = Dict("v:tiny"=>1e-6)
        precise = solve_transient(c,t;initial,signal_magnitudes=magnitude,
            tolerance_fraction=1e-5,reltol=1e-5,trtol=1,
            residual_abstol=Dict("kcl:tiny"=>SIValue(1e-15,:ampere)))
        explicit = solve_transient(c,t;initial,xtol_abs=Dict("v:tiny"=>1e-11),
            reltol=1e-5,trtol=1,residual_abstol=Dict("kcl:tiny"=>1e-15))
        @test precise.state ≈ explicit.state rtol=1e-12 atol=1e-20
        @test precise.steps == explicit.steps
        exact = 1e-6 .* (1 .- exp.(-t/1e-6))
        error = maximum(abs,node_voltage(precise,"tiny") .- exact)
        @test error < 1e-9
        sensitive = compile_dae(parse_netlist(
            "V1 s 0 DC 1e-6\nR1 s tiny 1000\nC1 tiny 0 1e-9"))
        rest = Dict("c1"=>0.0)
        loose = solve_transient(sensitive,t;initial=rest,reltol=1e-5,trtol=1,maxstep=5e-7)
        fine = solve_transient(sensitive,t;initial=rest,reltol=1e-5,trtol=1,
            maxstep=5e-7,xtol_abs=Dict("v:tiny"=>1e-11))
        loose_error = maximum(abs,node_voltage(loose,"tiny") .- exact)
        fine_error = maximum(abs,node_voltage(fine,"tiny") .- exact)
        @test fine_error < 2e-10
        @test fine_error < loose_error/5
        @test fine.steps > loose.steps
        reused = solve_transient(sensitive,t;initial=rest,reltol=1e-5,trtol=1,
            maxstep=5e-7,xtol_abs=Dict("v:tiny"=>1e-11),jacobian_reuse=:always)
        @test maximum(abs,node_voltage(reused,"tiny") .- exact) < 2e-10
        held = solve_transient(c,t;initial=Dict("v(tiny)"=>0.0,"v(sense)"=>0.0),
            xtol_abs=Dict("v:tiny"=>1e-11),reltol=1e-5,trtol=1)
        @test maximum(abs,node_voltage(held,"tiny") .- exact) < 1e-9
        @test_throws ArgumentError solve_transient(c,t;xtol_abs=Dict("v:tiny"=>0))
        @test_throws ArgumentError solve_transient(c,t;xtol_abs=Dict("v:missing"=>1e-9))
        @test_throws ArgumentError solve_transient(c,t;residual_abstol=Dict("v:tiny"=>1e-9))
        @test_throws ArgumentError solve_transient(c,t;
            residual_abstol=Dict("kcl:tiny"=>SIValue(1e-9,:volt)))
        @test_throws DimensionMismatch solve_transient(c,t;residual_abstol=[1e-9])
        @test_throws ArgumentError solve_transient(c,t;signal_magnitudes=[1])
        @test_throws ArgumentError solve_transient(c,t;adaptive=false,xtol_abs=absolute)
        @test_throws ArgumentError solve_transient(c,t;adaptive=false,
            signal_magnitudes=magnitude)
        @test_throws ArgumentError solve_transient(c,t;adaptive=false,
            residual_abstol=row_absolute)
    end

    @testset "Equation tolerances use equation units, independently of unknowns" begin
        ev = NonlinearEvaluator(c)
        evaluate!(ev,zeros(length(names)))
        default_rows = [u == :volt ? 1e-6 : 1e-12 for u in c.row_units]
        strict_rows = CircuitDynamics._nl_tolerance_vector(default_rows,c.row_names,c.row_units,
            Dict("kcl:sense"=>1e-14),"residual_abstol";strict=true)
        corrector(rtols) = CircuitDynamics._TDCorrector(c,ev;xtol_abs=defaults,
            rtol_abs=rtols,xtol_rel=0,spice=true,maxiter=10,max_backtracks=8)
        loose, tight = corrector(default_rows), corrector(strict_rows)
        loose.r[rows["kcl:sense"]] = tight.r[rows["kcl:sense"]] = 5e-13
        zero_rhs = zeros(length(names))
        @test CircuitDynamics._td_rows_converged(loose,ev,0.0,zero_rhs,zero_rhs)
        @test !CircuitDynamics._td_rows_converged(tight,ev,0.0,zero_rhs,zero_rhs)
        @test strict_rows[rows["voltage:v1"]] == 1e-6
        @test defaults[index["v:sense"]] == 1e-6
    end

    @testset "Unified linear wrapper forwards configuration" begin
        linear = compile_netlist(netlist)
        r = solve_transient_unified(linear,t;initial,energy=false,
            signal_magnitudes=Dict("v:tiny"=>1e-6),tolerance_fraction=1e-5,
            reltol=1e-5,trtol=1)
        exact = 1e-6 .* (1 .- exp.(-t/1e-6))
        @test maximum(abs,node_voltage(r,"tiny") .- exact) < 1e-9
    end

    @testset "Delay history propagates unknown tolerances in voltage units" begin
        line = CircuitDynamics._TLine("t1",50.0,1e-9,1,0,2,0,3,4)
        atols = [1e-9,2e-9,1e-12,2e-12]
        default = CircuitDynamics._TDDelays([line],1e-8)
        configured = CircuitDynamics._TDDelays([line],1e-8;unknown_atols=atols)
        @test default.wave_atols == [1e-6,1e-6]
        @test configured.wave_atols ≈ [1.05e-9,2.1e-9]
        unchanged = CircuitDynamics._TDDelays([line],1e-8;
            unknown_atols=atols,default_atols=atols)
        @test unchanged.wave_atols == default.wave_atols
        partial = CircuitDynamics._TDDelays([line],1e-8;
            unknown_atols=atols,default_atols=[1e-6,atols[2:4]...])
        @test partial.wave_atols == [configured.wave_atols[1],default.wave_atols[2]]
        for D in (default,configured), k in 0:2
            CircuitDynamics._td_delay_record!(D,k*1e-10,[k^3*1e-12,0,0,0],k==0)
        end
        x = [27e-12,0,0,0]
        loose = CircuitDynamics._td_delay_ratio(default,x,3e-10,0.0,1.0)
        strict = CircuitDynamics._td_delay_ratio(configured,x,3e-10,0.0,1.0)
        @test strict ≈ loose*1e-6/1.05e-9
        @test strict > loose
    end

    @testset "SPICE auto dispatch selects the tolerance-capable engine" begin
        deck = """
            Mixed magnitudes
            V1 s 0 DC 1e-6
            R1 s tiny 1000
            C1 tiny 0 1e-9
            .op
            .tran 2e-8 5e-6
            .end
            """
        dc = run_netlist(deck;dc=(;xtol_abs=Dict("v:tiny"=>1e-11)))
        @test dc.compiled isa CompiledNonlinearCircuit
        @test dc["op"].solution isa NonlinearOperatingPoint
        @test only(dc["op"]["v(tiny)"]) ≈ 1e-6
        td = run_netlist(deck;tran=(;signal_magnitudes=Dict("v:tiny"=>1e-6),
            tolerance_fraction=1e-5))
        @test td.compiled isa CompiledNonlinearCircuit
        @test td["tran"].solution.adaptive
        @test maximum(abs,td["tran"]["v(tiny)"] .- 1e-6) < 1e-10
        residual = run_netlist(deck;tran=(;residual_abstol=Dict("kcl:tiny"=>1e-15)))
        @test residual.compiled isa CompiledNonlinearCircuit
    end
end
