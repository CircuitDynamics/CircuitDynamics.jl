function poly_same(left, right)
    @test typeof(left) === typeof(right)
    @test left.quantity === right.quantity
    @test left.coefficients === right.coefficients
    @test left.voltage_scale === right.voltage_scale
end

@testset "Canonical capacitor macro authoring preserves explicit laws" begin
    include(joinpath(@__DIR__, "..", "..", "examples", "circuits", "current_law_capacitors.jl"))
    C, G = 1e-6, 0.002
    for alpha in (0.0, 2e-5)
        macro_law = CurrentLawCapacitorCircuits.authored_capacitor(
            capacitance=C, conductance=G, cubic=alpha)
        explicit_law = CurrentChargeLaw(current=VoltagePolynomial(:current, (0, G)),
            charge=VoltagePolynomial(:charge, (0, C, 0, alpha/3)))
        poly_same(macro_law.current, explicit_law.current)
        poly_same(macro_law.charge, explicit_law.charge)
        macro_circuit = compile_models(CurrentLawCapacitorCircuits.current_law_assembly(macro_law))
        explicit_circuit = compile_models(CurrentLawCapacitorCircuits.current_law_assembly(explicit_law))
        @test macro_circuit.K == explicit_circuit.K
        @test macro_circuit.E == explicit_circuit.E
        for v in (-0.3, 0.0, 0.3)
            macro_model = only(macro_circuit.blocks).instance.implementation
            explicit_model = only(explicit_circuit.blocks).instance.implementation
            @test current_charge_values(macro_model, v) === current_charge_values(explicit_model, v)
        end
    end
end

poly_macro_construct(C, a) = @poly(:voltage => :charge, v, C*v + a*v^3)
poly_tuple_construct(C, a) = VoltagePolynomial(:charge, (0, C, 0, a))

@testset "Polynomial syntax frontend" begin
    @testset "Constructor equivalence and caller scope" begin
        C, alpha, G, Vs = 1e-6, 2e-5, 0.002, 0.2
        reference = VoltagePolynomial(:charge, (0, C, 0, alpha/3))
        poly_same((@poly (:voltage => :charge, v) C*v + (alpha/3)*v^3), reference)
        poly_same((@poly(:voltage => :charge, v, C*v + alpha*v^3/3)), reference)
        poly_same((@poly (:voltage => :charge) v C*v + v^3*(alpha/3)), reference)
        poly_same((@poly (:voltage => :charge, v) +C*v - (-alpha/3)*v^3), reference)
        poly_same((@poly (:voltage => :charge, v) (C/2)*v + (C/2)*v + alpha*v^3/3), reference)
        poly_same((@poly (:voltage => :current, v) 2v + 3v^3), VoltagePolynomial(:current, (0, 2, 0, 3)))
        poly_same((@poly (:voltage => :current, v) 0), VoltagePolynomial(:current, (0,)))
        poly_same((@poly (:voltage => :charge, v) C*v^1 + 0*v^0 + 0*v^2 + 0*v^15),
            VoltagePolynomial(:charge, (0, C)))
        poly_same((@poly (:voltage => :charge, v) C*v + alpha*v^15),
            VoltagePolynomial(:charge, (0, C, ntuple(_ -> 0, 13)..., alpha)))
        poly_same((@poly (:voltage => :charge, v, input_scale=SIValue(Vs, :volt)) (C*Vs)*v + (alpha*Vs^3/3)*v^3),
            VoltagePolynomial(:charge, (0, C*Vs, 0, alpha*Vs^3/3); voltage_scale=Vs))
        poly_same((@poly(:voltage => :current, v, (G*Vs)*v, input_scale=Vs)),
            VoltagePolynomial(:current, (0, G*Vs); voltage_scale=Vs))
        poly_same((@poly (:voltage => :charge, v) SIValue(C, :coulomb)*v +
            SIValue(alpha/3, :coulomb)*v^3), reference)
        poly_same((@poly (:voltage => :current, v) SIValue(G, :ampere)*v),
            VoltagePolynomial(:current, (0, G)))
        poly_same(let v = :not_a_voltage, voltage = :not_an_input, charge = :not_an_output,
                params = (; C, alpha)
                (@poly (:voltage => :charge, v) params.C*v + (params.alpha/3)*v^3)
            end, reference)
        poly_same(let VoltagePolynomial = :shadowed_constructor
                (@poly (:voltage => :charge, v) C*v + (alpha/3)*v^3)
            end, reference)
        @test let v = 7
            @poly (:voltage => :charge, v) C*v
            v == 7
        end
        calls = Ref(0)
        coefficient() = (calls[] += 1; C)
        poly_same((@poly (:voltage => :charge, v) coefficient()*v), VoltagePolynomial(:charge, (0, C)))
        @test calls[] == 1
        poly_same((@poly (:voltage => :charge, v) (C + alpha/3)*v),
            VoltagePolynomial(:charge, (0, C+alpha/3)))
        scale_calls = Ref(0)
        scale() = (scale_calls[] += 1; SIValue(Vs, :volt))
        poly_same((@poly (:voltage => :current, v, input_scale=scale()) (G*Vs)*v),
            VoltagePolynomial(:current, (0, G*Vs); voltage_scale=Vs))
        @test scale_calls[] == 1
    end

    @testset "Expansion is just the existing constructor" begin
        expansion = macroexpand(@__MODULE__, :(@poly (:voltage => :charge, v) C*v + a*v^3))
        @test expansion == Expr(:call, GlobalRef(CircuitDynamics, :VoltagePolynomial),
            QuoteNode(:charge), Expr(:tuple, 0, :C, 0, :a))
        normalized_expansion = macroexpand(@__MODULE__,
            :(@poly (:voltage => :charge, v, input_scale=Vs) C*v))
        @test normalized_expansion == Expr(:call, GlobalRef(CircuitDynamics, :VoltagePolynomial),
            Expr(:parameters, Expr(:kw, :voltage_scale, :Vs)),
            QuoteNode(:charge), Expr(:tuple, 0, :C))
        current_expansion = macroexpand(@__MODULE__, :(@poly (:voltage => :current, v) G*v))
        @test current_expansion == Expr(:call, GlobalRef(CircuitDynamics, :VoltagePolynomial),
            QuoteNode(:current), Expr(:tuple, 0, :G))
        C, a = 1e-6, 2e-5/3
        poly_same(poly_macro_construct(C, a), poly_tuple_construct(C, a))
        poly_macro_construct(C, a)
        poly_tuple_construct(C, a)
        @test (@allocated poly_macro_construct(C, a)) ==
            (@allocated poly_tuple_construct(C, a))
    end

    @testset "Conventional placeholders warn, not reject" begin
        @test CircuitDynamics._POLY_INPUT_VARIABLES == (voltage=:v, current=:i)
        @test_logs macroexpand(@__MODULE__, :(@poly (:voltage => :charge, v) v))
        @test_logs macroexpand(@__MODULE__, :(@poly (:voltage => :current, v) v))
        for variable in (:x, :u, :i)
            expression = :(@poly (:voltage => :charge, $variable) $variable + 2*$variable^3)
            expansion = @test_logs (:warn, r"conventional placeholder for voltage is v") macroexpand(@__MODULE__, expression)
            @test expansion == Expr(:call, GlobalRef(CircuitDynamics, :VoltagePolynomial),
                QuoteNode(:charge), Expr(:tuple, 0, 1, 0, 2))
            polynomial = @test_logs Core.eval(@__MODULE__, expansion)
            poly_same(polynomial, VoltagePolynomial(:charge, (0, 1, 0, 2)))
            expression = :(@poly (:voltage => :current, $variable) 2*$variable)
            expansion = @test_logs (:warn, r"conventional placeholder for voltage is v") macroexpand(@__MODULE__, expression)
            polynomial = @test_logs Core.eval(@__MODULE__, expansion)
            poly_same(polynomial, VoltagePolynomial(:current, (0, 2)))
        end
    end

    @testset "Syntax and physical contracts remain explicit" begin
        for expression in (
                :(@poly (:voltage => :charge,) v), :(@poly (:voltage => :charge, v, 1, 2) v),
                :(@poly (:voltage => :charge, v[1]) v), :(@poly (:voltage => :charge, v)),
                :(@poly (:voltage => :charge, v, scale=2) v), :(@poly (:voltage => :charge, v, 2) v),
                :(@poly (:voltage => :charge, v, voltage_scale=2) v),
                :(@poly (:voltage => :charge, v) v^16), :(@poly (:voltage => :charge, v) v^-1),
                :(@poly (:voltage => :charge, v) v^1.5), :(@poly (:voltage => :charge, v) v^true),
                :(@poly (:voltage => :charge, v) v^n), :(@poly (:voltage => :charge, v) sin(v)),
                :(@poly (:voltage => :charge, v) v/(1+v)), :(@poly (:voltage => :charge, v) v*v),
                :(@poly (:voltage => :charge, v) (1+v)^3), :(@poly (:voltage => :charge, v) 2*(v+v^3)),
                :(@poly (:voltage => :charge, v) v[1]), :(@poly (:voltage => :charge, v) v.field),
                :(@poly (:charge, v) v), :(@poly (:current, v) v),
                :(@poly (mapping, v) v), :(@poly (input => :charge, v) v),
                :(@poly (:voltage => output, v) v), :(@poly ("voltage" => :charge, v) v),
                :(@poly ((:voltage, :charge), v) v),
                :(@poly (:current => :flux, i) i), :(@poly (:current => :voltage, i) i),
                :(@poly (:voltage => :flux, v) v), :(@poly (:charge => :voltage, q) q),
                :(@poly (:phase => :current, phi) phi))
            @test_throws ArgumentError macroexpand(@__MODULE__, expression)
        end
        @test_throws ArgumentError (@poly (:voltage => :charge, v) v^2 + v + 1)
        @test_throws ArgumentError (@poly (:voltage => :current, v) -v)
        @test_throws ArgumentError (@poly (:voltage => :charge, v) v^3)
        @test_throws ArgumentError (@poly (:voltage => :charge, v) 0)
        @test_throws ArgumentError (@poly (:voltage => :charge, v) Inf*v)
        @test_throws ArgumentError (@poly (:voltage => :charge, v) NaN*v)
        @test_throws ArgumentError (@poly (:voltage => :charge, v) true*v)
        @test_throws ArgumentError (@poly (:voltage => :charge, v) SIValue(1, :ampere)*v)
        @test_throws ArgumentError (@poly (:voltage => :charge, v, input_scale=0) v)
        @test_throws ArgumentError (@poly (:voltage => :charge, v, input_scale=SIValue(1, :ampere)) v)
    end

    @testset "Identical numerical kernels and local physics" begin
        C, a, G, Vs = 1e-6, 2e-5/3, 0.002, 0.2
        authored = CurrentChargeLaw(
            current=(@poly (:voltage => :current, v) G*v),
            charge=(@poly (:voltage => :charge, v) C*v + a*v^3))
        explicit = CurrentChargeLaw(current=VoltagePolynomial(:current, (0, G)),
            charge=VoltagePolynomial(:charge, (0, C, 0, a)))
        macro_model, tuple_model = compile_current_charge(authored), compile_current_charge(explicit)
        @test typeof(macro_model.kernel) === typeof(tuple_model.kernel)
        @test macro_model.kernel.dcharge === tuple_model.kernel.dcharge
        @test macro_model.kernel.energy === tuple_model.kernel.energy
        normalized = compile_current_charge(CurrentChargeLaw(
            current=(@poly (:voltage => :current, v, input_scale=Vs) (G*Vs)*v),
            charge=(@poly (:voltage => :charge, v, input_scale=Vs) (C*Vs)*v + (a*Vs^3)*v^3)))
        for v in (-0.3, 0.0, 0.3)
            @test current_charge_values(macro_model, v) === current_charge_values(tuple_model, v)
            @test collect(Tuple(current_charge_values(normalized, v))) ≈
                collect(Tuple(current_charge_values(tuple_model, v)))
            m, t = constitutive_values(macro_model, [v, G*v]),
                constitutive_values(tuple_model, [v, G*v])
            @test m.q == t.q && m.f == t.f && m.dq == t.dq && m.df == t.df
            @test constitutive_energy(macro_model, [v, 0]) ==
                constitutive_energy(tuple_model, [v, 0])
        end
        current_charge_values(macro_model, 0.3)
        current_charge_values(tuple_model, 0.3)
        @test (@allocated current_charge_values(macro_model, 0.3)) ==
            (@allocated current_charge_values(tuple_model, 0.3))
    end
end
