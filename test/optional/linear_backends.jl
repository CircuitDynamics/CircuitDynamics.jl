using Test, LinearAlgebra, CircuitDynamics

for package in (:Symbolics, :SciMLBase, :OrdinaryDiffEqRosenbrock, :OrdinaryDiffEqBDF)
    elapsed = @elapsed Core.eval(Main, Expr(:using, Expr(:., package)))
    println("OPTIONAL_IMPORT_SECONDS ", package, " ", elapsed)
    flush(stdout)
end

@test Base.get_extension(CircuitDynamics, :CircuitDynamicsSymbolicsExt) !== nothing
@test Base.get_extension(CircuitDynamics, :CircuitDynamicsSciMLBaseExt) !== nothing

const OPTIONAL_RLC = "V1 input 0 DC 1 AC 1\nR1 input middle 20\nL1 middle cap 1m\nC1 cap 0 1u"

function excitation_netlist(netlist, input; parameters=Dict())
    elements = [NetlistElement(e.name, e.kind, e.positive, e.negative;
        value=e.kind in (:R, :L, :C) ? get(parameters, e.name, e.value) : 0,
        dc=0, ac=e.kind in (:V, :I) && e.name == input ? 1 : 0) for e in netlist.elements]
    return Netlist(elements; ports=netlist.ports, title=netlist.title)
end

function test_physics(result; atol=1e-10)
    circuit = result.circuit
    source = zeros(size(circuit.K, 1), length(result.time))
    for (name, stamp) in circuit.source_stamps
        source .+= stamp * transpose(result.sources[name])
    end

    residual = circuit.E * result.derivative + circuit.K * result.state - source
    @test maximum(abs, residual; init=0.0) < atol
    @test all(isfinite, result.state)
    @test all(isfinite, result.derivative)
    @test all(isfinite, result.stored_energy)
    for e in circuit.netlist.elements
        v = node_voltage(result, e.positive, e.negative)
        i = branch_current(result, e.name)
        if e.kind == :R
            @test i ≈ v ./ e.value atol=atol
        elseif e.kind == :C
            a = CircuitDynamics._incidence(circuit.nodes, e.positive, e.negative, size(circuit.K, 1))
            @test i ≈ e.value .* vec(transpose(a) * result.derivative) atol=atol
        elseif e.kind == :I
            @test i == result.sources[e.name]
        elseif e.kind == :V
            @test v ≈ result.sources[e.name] atol=atol
        end
    end
end

function warmed_rhs_allocated(problem::P, model::M) where {P,M}
    du = zeros(length(model.initial))
    problem.f(du, model.initial, model, 0.0)
    return @allocated problem.f(du, model.initial, model, 0.0)
end

@testset "Optional linear backends" begin
    @testset "Symbolic descriptor and generic selected transfer columns" begin
        @variables resistance inductance capacitance laplace
        circuits = [
            OPTIONAL_RLC,
            "V1 input 0 DC 1 AC 1\nR1 input out 1k\nC1 out 0 1u\nI2 out 0 DC 2m AC 1",
            "V1 input 0 1\nR1 input out 10\nL1 out 0 1m",
            "I1 out 0 DC 1 AC 1\nR1 out 0 25\nC1 out 0 1u",
            "V1 input 0 1\nVshort input out 0\nR1 out 0 25",
        ]
        frequency = Frequency([0, 100, 1000, 5000, 10000])
        for (case, text) in enumerate(circuits)
            netlist = parse_netlist(text)
            mapping = Dict{String,Num}()
            for e in netlist.elements
                e.kind == :R && (mapping[e.name] = resistance)
                e.kind == :L && (mapping[e.name] = inductance)
                e.kind == :C && (mapping[e.name] = capacitance)
            end
            descriptor_seconds = @elapsed model = symbolic_circuit(netlist; parameters=mapping)
            substitutions = Dict(symbol => model.defaults[name] for (name, symbol) in model.parameters)
            numeric(x) = Float64(Symbolics.unwrap_const(Symbolics.unwrap(Symbolics.substitute(x, substitutions))))
            native = compile_netlist(netlist)
            @test numeric.(model.K) ≈ native.K
            @test numeric.(model.E) ≈ native.E
            @test numeric.(model.B) == hcat([native.source_stamps[name] for name in model.source_names]...)
            specs = Tuple[(:voltage, node) for node in native.nodes]
            append!(specs, [(:current, e.name) for e in netlist.elements])
            response_seconds = @elapsed response = symbolic_response(model; outputs=specs, s=laplace)
            println("OPTIONAL_SYMBOLIC_BUILD_SECONDS case=", case,
                " descriptor=", descriptor_seconds, " response=", response_seconds)
            evaluated = evaluate_symbolic(response, frequency)
            @test size(evaluated) == (length(specs), length(model.source_names), length(frequency))
            for (column, input) in enumerate(model.source_names)
                result = solve_ac(excitation_netlist(netlist, input), frequency)
                for (row, spec) in enumerate(specs)
                    expected = spec[1] == :voltage ?
                        node_voltage(result, spec[2]) : branch_current(result, spec[2])
                    @test evaluated[row, column, :] ≈ expected rtol=1e-9 atol=1e-10
                end
            end
            changed = Dict(name => 1.25value for (name, value) in model.defaults)
            evaluated = evaluate_symbolic(response, frequency; parameters=changed)
            for (column, input) in enumerate(model.source_names)
                result = solve_ac(excitation_netlist(netlist, input; parameters=changed), frequency)
                for (row, spec) in enumerate(specs)
                    expected = spec[1] == :voltage ?
                        node_voltage(result, spec[2]) : branch_current(result, spec[2])
                    @test evaluated[row, column, :] ≈ expected rtol=1e-9 atol=1e-10
                end
            end
        end
        bare = symbolic_circuit(parse_netlist("V1 a 0 1\nR1 a 0 10"))
        @test evaluate_symbolic(symbolic_response(bare; outputs=[(:current, "r1")]), 0)[1] ≈ 0.1
        @test evaluate_symbolic(symbolic_response(bare; outputs=[(:voltage, "a", "gnd")]), 0)[1] ≈ 1
    end

    @testset "Symbolic errors, budgets and ownership" begin
        @variables R L C
        circuit = compile_netlist(parse_netlist(OPTIONAL_RLC))
        model = symbolic_circuit(circuit; parameters=Dict("R1" => R, "L1" => L, "C1" => C))
        @test model.circuit.K !== circuit.K
        @test model.circuit.E !== circuit.E
        @test model.circuit.source_stamps["v1"] !== circuit.source_stamps["v1"]
        circuit.K .= 0
        circuit.E .= 0
        circuit.source_stamps["v1"] .= 0
        response = symbolic_response(model; outputs=[(:voltage, "cap"), (:current, "l1")])
        @test evaluate_symbolic(response, 0)[1] ≈ 1
        for value in (0, -1, Inf, NaN, 1im, true)
            @test_throws ArgumentError evaluate_symbolic(response, 0; parameters=Dict("r1" => value))
        end
        @test_throws ArgumentError evaluate_symbolic(response, Inf)
        @test_throws ArgumentError evaluate_symbolic(response, 0; parameters=Dict("unknown" => 2))
        @test_throws ArgumentError evaluate_symbolic(response, 0; parameters=Dict("R1" => 1, "r1" => 2))
        @test_throws ArgumentError symbolic_circuit(model.circuit; parameters=Dict("v1" => R))
        @test_throws ArgumentError symbolic_circuit(model.circuit; parameters=Dict("r1" => 1))
        @test_throws ArgumentError symbolic_circuit(model.circuit; parameters=Dict("r1" => R+L))
        @test_throws ArgumentError symbolic_circuit(model.circuit; parameters=Dict("r1" => R, "l1" => R))
        for keywords in ((; max_unknowns=1), (; max_operations=1),
                         (; max_expression_chars=1), (; max_unknowns=true))
            @test_throws ArgumentError symbolic_response(model; outputs=[(:voltage, "cap")], keywords...)
        end
        @test_throws ArgumentError symbolic_response(model; outputs=[])
        @test_throws ArgumentError symbolic_response(model; outputs=[(:voltage, "missing")])
        @test_throws ArgumentError symbolic_response(model; outputs=[(:current, "missing")])
        @test_throws ArgumentError symbolic_response(model; outputs=[(:unsupported, "cap")])
        @test_throws ArgumentError symbolic_response(model; outputs=[(:voltage, "cap")], inputs=["V1", "v1"])
        @test_throws ArgumentError symbolic_response(model; outputs=[(:voltage, "cap")], inputs=["missing"])
        @test_throws ArgumentError symbolic_response(model; outputs=[(:voltage, "cap")], s=R)
        for text in ("I1 a b 1\nR1 a b 10", "V1 a 0 1\nV2 a 0 1")
            invalid = symbolic_circuit(parse_netlist(text))
            @test_throws CircuitSolveError symbolic_response(invalid; outputs=[(:voltage, "a")])
        end
        rc = symbolic_circuit(parse_netlist("I1 a 0 1\nR1 a 0 1k\nC1 a 0 1u"))
        pole = symbolic_response(rc; outputs=[(:voltage, "a")])
        @test_throws CircuitSolveError evaluate_symbolic(pole, -1000.0)
        capacitor = symbolic_circuit(parse_netlist("I1 a 0 1\nC1 a 0 1u"))
        open_dc = symbolic_response(capacitor; outputs=[(:voltage, "a")])
        @test_throws CircuitSolveError evaluate_symbolic(open_dc, 0)
    end

    @testset "SciML reused RLC reduction, ODE/DAE and original physics" begin
        netlist = parse_netlist(OPTIONAL_RLC)
        times = collect(range(0, 1e-3; length=201))
        circuit = compile_netlist(netlist)
        model_seconds = @elapsed model = sciml_circuit(circuit, (first(times), last(times));
            initial=Dict("C1" => 0.0, "L1" => 0.0))
        println("OPTIONAL_FIRST_SCIML_MODEL_SECONDS ", model_seconds)
        @test size(model.A) == (2, 2)
        @test model.circuit.K !== circuit.K
        @test model.circuit.E !== circuit.E
        @test model.circuit.source_stamps["v1"] !== circuit.source_stamps["v1"]
        circuit.K .= 0
        circuit.E .= 0
        circuit.source_stamps["v1"] .= 0
        equilibrium = sciml_circuit(netlist, (0, 1e-3))
        @test maximum(abs, equilibrium.A * equilibrium.initial + equilibrium.b) < 1e-10
        @test node_voltage(sciml_state(equilibrium, equilibrium.initial), "cap")[1] ≈ 1
        @test node_voltage(sciml_state(model, model.initial), "cap")[1] ≈ 0 atol=1e-14
        @test branch_current(sciml_state(model, model.initial), "l1")[1] ≈ 0 atol=1e-14
        problem_seconds = @elapsed problem = sciml_problem(model)
        println("OPTIONAL_FIRST_SCIML_PROBLEM_SECONDS ", problem_seconds)
        first_solve = @elapsed solution = SciMLBase.solve(problem, Rodas5P();
            saveat=times, reltol=1e-10, abstol=1e-12)
        println("OPTIONAL_FIRST_RLC_SOLVE_SECONDS ", first_solve)
        @test SciMLBase.successful_retcode(solution)
        result = sciml_state(model, solution)
        alpha, omega = 10000.0, 30000.0
        analytic_v = 1 .- exp.(-alpha .* times) .* (cos.(omega .* times) .+ alpha/omega .* sin.(omega .* times))
        analytic_i = exp.(-alpha .* times) .* sin.(omega .* times) ./ (1e-3omega)
        @test maximum(abs, node_voltage(result, "cap") - analytic_v) < 1e-8
        @test maximum(abs, branch_current(result, "l1") - analytic_i) < 1e-9
        native = solve_transient(netlist, times; initial=Dict("c1" => 0, "l1" => 0), maxstep=2.5e-7)
        @test maximum(abs, result.state - native.state) < 2e-5
        @test result.stored_energy ≈ native.stored_energy rtol=5e-5 atol=1e-12
        test_physics(result)
        @test branch_current(result, "v1") ≈ -branch_current(result, "l1") atol=1e-11
        @test branch_current(result, "c1") ≈ branch_current(result, "l1") atol=1e-11
        warm = minimum([@elapsed SciMLBase.solve(problem, Rodas5P();
            saveat=times, reltol=1e-10, abstol=1e-12) for _ in 1:3])
        println("OPTIONAL_WARM_RLC_SOLVE_SECONDS ", warm, " (no cross-solver speed claim)")
        du = zeros(2)
        problem.f(du, model.initial, model, 0.0)
        @test du ≈ model.A * model.initial + model.b
        @test warmed_rhs_allocated(problem, model) == 0
        dae = sciml_problem(model; form=:dae)
        @test count(dae.differential_vars) == 2
        residual = zeros(length(dae.u0))
        dae.f(residual, dae.du0, dae.u0, model, 0.0)
        @test maximum(abs, residual) < 1e-10
        dae_solution = SciMLBase.solve(dae, DFBDF(); saveat=times, reltol=1e-10, abstol=1e-12)
        @test SciMLBase.successful_retcode(dae_solution)
        dae_result = sciml_state(model, dae_solution)
        @test maximum(abs, dae_result.state - result.state) < 1e-6
        test_physics(dae_result; atol=1e-8)
        @test_throws ArgumentError sciml_state(equilibrium, solution)
        @test_throws ArgumentError sciml_state(model, solution; form=:dae)
        @test_throws DimensionMismatch sciml_state(model, [0])
        @test_throws ArgumentError sciml_state(model, [NaN, 0])
        @test_throws CircuitSolveError sciml_state(model, dae.u0 .+ 1; form=:dae)
        @test_throws ArgumentError sciml_problem(model; form=:invalid)
        @test_throws ArgumentError sciml_problem(model; callback=identity)
    end

    @testset "SciML source signs, initial storage, pure algebraic and errors" begin
        current = sciml_circuit(parse_netlist("I1 a 0 DC 2 AC 7\nR1 a 0 10"), (0, 1))
        initial = sciml_state(current, current.initial)
        @test node_voltage(initial, "a")[1] ≈ -20
        @test branch_current(initial, "i1")[1] == 2
        @test branch_current(initial, "r1")[1] ≈ -2
        test_physics(initial)
        @test_throws ArgumentError sciml_problem(current)
        dae = sciml_problem(current; form=:dae)
        test_physics(sciml_state(current, dae.u0; form=:dae))
        pure_solution = SciMLBase.solve(dae, DFBDF(); saveat=[0, 1], reltol=1e-9, abstol=1e-11)
        @test SciMLBase.successful_retcode(pure_solution)
        test_physics(sciml_state(current, pure_solution))
        overridden = sciml_circuit(parse_netlist("V1 a 0 DC 1 AC 3\nR1 a 0 10"), (2, 3);
            sources=Dict("V1" => 2))
        @test node_voltage(sciml_state(overridden, overridden.initial), "a")[1] ≈ 2
        ac_only = sciml_circuit(parse_netlist("V1 a 0 AC 4\nR1 a 0 10"), (0, 1))
        @test node_voltage(sciml_state(ac_only, ac_only.initial), "a")[1] ≈ 0
        capacitor = parse_netlist("C1 a 0 1p")
        @test_throws CircuitSolveError sciml_circuit(capacitor, (0, 1))
        retained = sciml_circuit(capacitor, (0, 1); initial=Dict("c1" => 3))
        @test node_voltage(sciml_state(retained, retained.initial), "a")[1] ≈ 3
        loop = parse_netlist("C1 a 0 1p\nC2 b 0 1u\nC3 a b 1f\nR1 a 0 1k\nR2 b 0 1k")
        compatible = sciml_circuit(loop, (0, 1e-9); initial=Dict("c1" => 3, "c2" => 1, "c3" => 2))
        physical = sciml_state(compatible, compatible.initial)
        @test node_voltage(physical, "a")[1] ≈ 3
        @test node_voltage(physical, "b")[1] ≈ 1
        test_physics(physical)
        @test_throws CircuitSolveError sciml_circuit(loop, (0, 1); initial=Dict("c1" => 3, "c2" => 1, "c3" => 1))
        disparate = sciml_circuit(parse_netlist("L1 a 0 1\nC1 a 0 1e-24"), (0, 1e-14);
            initial=Dict("c1" => 1))
        @test node_voltage(sciml_state(disparate, disparate.initial), "a")[1] ≈ 1
        test_physics(sciml_state(disparate, disparate.initial))
        for text in ("V1 a 0 1\nC1 a 0 1u", "I1 a 0 1\nL1 a 0 1u",
                     "R1 a b 1k\nC1 a b 1u", "V1 a 0 1\nV2 a 0 1")
            @test_throws CircuitSolveError sciml_circuit(parse_netlist(text), (0, 1); initial=Dict())
        end
        netlist = parse_netlist(OPTIONAL_RLC)
        for sources in (Dict("missing" => 1), Dict("v1" => t -> 1),
                        Dict("v1" => 1im), Dict("v1" => NaN), Dict("v1" => true),
                        Dict("V1" => 1, "v1" => 2))
            @test_throws ArgumentError sciml_circuit(netlist, (0, 1); sources)
        end
        pulse = parse_netlist("V1 a 0 PULSE(0 1 0 1n 1n 1n 4n)\nR1 a 0 10")
        @test_throws ArgumentError sciml_circuit(pulse, (0, 1))
        @test_throws ArgumentError sciml_circuit(pulse, (0, 1); sources=Dict("v1" => 1))
        @test_throws ArgumentError sciml_circuit(netlist, (0, 1); waveforms=Dict("v1" => t -> 1))
        @test_throws ArgumentError sciml_circuit(netlist, (0, 1); callbacks=[])
        for tspan in ((0, 0), (-1, 1), (0, Inf), (0, 1, 2))
            @test_throws ArgumentError sciml_circuit(netlist, tspan)
        end
        @test_throws ArgumentError sciml_circuit(netlist, (0, 1); initial=Dict("r1" => 1))
        @test_throws ArgumentError sciml_circuit(netlist, (0, 1); initial_atol=-1)
        @test_throws ArgumentError sciml_circuit(netlist, (0, 1); initial_rtol=NaN)
    end
end
