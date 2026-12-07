using Test
using ForwardDiff
using LinearAlgebra
using SparseArrays
using StaticArrays
using CircuitDynamics

function generic_eval_kernel(y, p)
    v = y[1]-y[2]
    q, f = p.c*(v+v^3), p.g*(v+v^3)
    return SVector(q, -q), SVector(f, -f)
end

function generic_eval_jacobian(y, p)
    q, f = generic_eval_kernel(y, p)
    v = y[1]-y[2]
    a, b = p.c*(1+3v^2), p.g*(1+3v^2)
    return q, f, SMatrix{2,2}(a, -a, -a, a), SMatrix{2,2}(b, -b, -b, b)
end

generic_eval_device(; g=2.0, c=0.1, analytic=false, kwargs...) =
    TerminalDevice("generic_eval", ("p", "n"), generic_eval_kernel;
        parameters=(; g, c), jacobian=analytic ? generic_eval_jacobian : nothing,
        energy=:passive, kwargs...)

function generic_eval_circuit(m)
    base = parse_netlist("R1 a 0 2\nC1 a 0 0.2")
    instance = device_instance(m, "xgeneric"; terminals=["a", "0"])
    return compile_nonlinear(ModelAssembly(load_model_catalog(), base; instances=[instance]))
end

generic_eval_residual!(ev, x) = evaluate!(ev, x; jacobian=false)
generic_eval_allocated(f, args...) = (f(args...); @allocated f(args...))

@testset "Scalar-generic constitutive evaluator" begin
    for analytic in (false, true)
        m = generic_eval_device(; analytic)
        c = generic_eval_circuit(m)
        x = [0.3]
        ev = @inferred NonlinearEvaluator(c)
        evaluate!(ev, x)
        @test (@inferred nonlinear_values(c, x)).f == ev.f
        @test (@inferred nonlinear_values(c, view(x, :))).f == ev.f
        @test ev.q ≈ [0.2x[1]+0.1*(x[1]+x[1]^3)]
        @test ev.f ≈ [0.5x[1]+2*(x[1]+x[1]^3)]
        @test eltype(ev.q) == Float64
        @test ev.groups isa Vector{Any}
        @test generic_eval_allocated(evaluate!, ev, x) == 0
        @test generic_eval_allocated(generic_eval_residual!, ev, x) == 0
        J = jacobian_prototype(ev)
        @test generic_eval_allocated(combine_jacobian!, J, ev, 0.7, 1.2) == 0

        expected = Matrix(ev.df)
        @test ForwardDiff.jacobian(z -> nonlinear_values(c, z).f, x) ≈ expected
        @test ForwardDiff.derivative(v -> device_values(m, [v, 0.0]).f[1], x[1]) ≈ expected[1]-0.5
        @test ForwardDiff.derivative(v -> device_values(m, [v, 0.0]).df[1,1], x[1]) ≈ 12x[1]
        @test ForwardDiff.hessian(z -> nonlinear_values(c, z).f[1], x) ≈ reshape([12x[1]], 1, 1)
        @test ForwardDiff.derivative(v ->
            nonlinear_residual(c, [v], [0.4], [0.7])[1], x[1]) ≈
            expected[1]+0.4*0.6x[1]

        ForwardDiff.derivative(x[1]) do v
            z = [v]
            dual = NonlinearEvaluator(c, z)
            typed = @inferred NonlinearEvaluator{typeof(v)}(c)
            explicit = @inferred NonlinearEvaluator(c, eltype(z))
            evaluate!(dual, z)
            evaluate!(typed, z; jacobian=false)
            evaluate!(explicit, z)
            @test eltype(dual.q) == typeof(v)
            @test typed.f == dual.f
            @test explicit.f == dual.f
            @test generic_eval_allocated(evaluate!, dual, z) == 0
            @test_throws ArgumentError evaluate!(ev, z)
            @test_throws ArgumentError evaluate!(ThreadedEvaluator(ev; tasks=1), z)
            @test_throws ArgumentError NonlinearEvaluator(c, z; bypass=true)
            D = jacobian_prototype(dual)
            @test eltype(D) == typeof(v)
            combine_jacobian!(D, dual, v, 1.0)
            dense = zeros(typeof(v), size(D))
            combine_jacobian!(dense, dual, v, 1.0)
            @test Matrix(D) == dense
            @test_throws ArgumentError combine_jacobian!(J, dual, 1.0, 1.0)
            @test_throws ArgumentError ThreadedEvaluator(dual; tasks=1)
            @test_throws r"NonlinearEvaluator\(circuit, state\)" ThreadedEvaluator(dual; tasks=2)
            return D[1,1]
        end
        manual = device_values(m, [ForwardDiff.Dual(0.3, 1.0), ForwardDiff.Dual(0.0, 0.0)])
        @test ForwardDiff.partials(manual.f[1], 1) ≈ 2*(1+3*0.3^2)
    end

    @testset "Parameter duals retain values and Jacobian tangents" begin
        for analytic in (false, true)
            @test ForwardDiff.derivative(2.0) do g
                m = generic_eval_device(; g, analytic)
                @test device_linearity(m) == :nonlinear
                return (@inferred device_values(m, [0.3, 0.0])).f[1]
            end ≈ 0.3+0.3^3
            @test ForwardDiff.derivative(2.0) do g
                m = generic_eval_device(; g, analytic)
                return ForwardDiff.derivative(v ->
                    device_values(m, [v, zero(v)]).f[1], 0.3)
            end ≈ 1+3*0.3^2
            @test ForwardDiff.hessian([2.0, 0.3]) do gv
                c = generic_eval_circuit(generic_eval_device(; g=gv[1], analytic))
                return nonlinear_values(c, [gv[2]]).f[1]
            end ≈ [0.0 1+3*0.3^2; 1+3*0.3^2 12*0.3]
            @test ForwardDiff.derivative(2.0) do g
                m = generic_eval_device(; g, analytic)
                c = generic_eval_circuit(m)
                ev = @inferred NonlinearEvaluator(c, typeof(g))
                @test eltype(ev.q) == typeof(g)
                @test_throws ArgumentError ThreadedEvaluator(ev)
                @test_throws ArgumentError NonlinearEvaluator(c)
                @test_throws ArgumentError NonlinearEvaluator(c, Float64)
                evaluate!(ev, [0.3])
                return ev.df[1,1]
            end ≈ 1+3*0.3^2
            @test ForwardDiff.derivative(0.1) do capacity
                c = generic_eval_circuit(generic_eval_device(; c=capacity, analytic))
                ev = evaluate!(NonlinearEvaluator(c, [0.3]), [0.3])
                @test_throws ArgumentError nonlinear_values(c, [0.3])
                return ev.q[1]
            end ≈ 0.3+0.3^3
        end
        @test ForwardDiff.derivative(2.0) do g
            m = TerminalDevice("linear_generic", ("a",), (y, p) ->
                (zero(y), p.g*y); parameters=(; g), energy=:passive)
            @test device_linearity(m) == :nonlinear
            c = compile_nonlinear(ModelAssembly(load_model_catalog();
                instances=[device_instance(m, "xlinear")]))
            return evaluate!(NonlinearEvaluator(c, [0.3]), [0.3]).f[1]
        end ≈ 0.3
        ForwardDiff.derivative(0.0) do capacity
            @test_throws ArgumentError generic_eval_device(; c=capacity)
            return capacity
        end
    end

    @testset "Nonfinite tangents are rejected" begin
        m = generic_eval_device()
        c = generic_eval_circuit(m)
        for tangent in (NaN, Inf)
            bad = ForwardDiff.Dual(0.3, tangent)
            nested = ForwardDiff.Dual(bad, one(bad))
            @test_throws DomainError device_values(m, [bad, zero(bad)])
            @test_throws DomainError device_values(m, [nested, zero(nested)])
            @test_throws DomainError nonlinear_values(c, [bad])
            @test_throws DomainError nonlinear_values(c, [nested])
            @test_throws DomainError nonlinear_residual(c, [0.3], [bad])
            @test_throws DomainError evaluate!(NonlinearEvaluator(c, typeof(bad)), [bad])
            @test_throws DomainError TerminalDevice("bad_parameter", ("a",),
                (y, p) -> (zero(y), p.g*y); parameters=(g=bad,), energy=:passive)

            invalid = Ref(false)
            kernel = (y, p) -> (zero(y), SVector(invalid[] ? bad : one(y[1])))
            toggled = TerminalDevice("bad_output", ("a",), kernel; energy=:passive, linear=false)
            compiled = compile_nonlinear(ModelAssembly(load_model_catalog();
                instances=[device_instance(toggled, "xoutput")]))
            ev = NonlinearEvaluator(compiled, typeof(bad))
            invalid[] = true
            @test_throws DomainError device_values(toggled, [0.3])
            @test_throws DomainError evaluate!(ev, [0.3])
            @test_throws DomainError evaluate!(ev, [0.3]; jacobian=false)
        end
    end

    @testset "Branch analytic kernels and energy preserve duals" begin
        kernel = y -> begin
            v, i = y
            z = zero(v)
            return SVector(v+v^3), SVector(i-2v^3),
                SMatrix{1,2}(1+3v^2, z), SMatrix{1,2}(-6v^2, one(v))
        end
        m = BranchConstitutive(
            [ConstitutiveQuantity("voltage", :voltage, :volt), ConstitutiveQuantity("current", :current, :ampere)],
            [ConstitutiveQuantity("current", :current, :ampere)],
            [ConstitutiveQuantity("charge", :charge, :coulomb)], [1], kernel;
            energy_kernel=y -> y[1]^4/4, loss_kernel=y -> 2y[1]^4,
            energy=:passive, validity=:smooth)
        @test ForwardDiff.derivative(v -> constitutive_values(m, [v, 0.0]).q[1], 0.3) ≈ 1+3*0.3^2
        @test ForwardDiff.derivative(v -> constitutive_energy(m, [v, 0.0]), 0.3) ≈ 0.3^3
        @test ForwardDiff.derivative(v -> constitutive_dissipation(m, [v, 0.0]), 0.3) ≈ 8*0.3^3
        bad = ForwardDiff.Dual(0.3, NaN)
        @test_throws DomainError constitutive_values(m, [bad, zero(bad)])
        invalid_energy = BranchConstitutive(m.coordinates, m.rows, m.storage_rows,
            m.storage_indices, kernel; energy_kernel=y -> bad, loss_kernel=y -> bad)
        @test_throws DomainError constitutive_energy(invalid_energy, [0.3, 0.0])
        @test_throws DomainError constitutive_dissipation(invalid_energy, [0.3, 0.0])
        adapter = CircuitDynamics._constitutive_device(m)
        @test ForwardDiff.derivative(v -> device_values(adapter, [v, 0.0, 0.0]).f[3], 0.3) ≈ -6*0.3^2
        definition = ModelDefinition("test.generic_branch_eval", 1, p -> m;
            description="Scalar-generic constitutive branch",
            ports=[ModelPort("dipole", "p", "n")], capabilities=[:dc, :ac, :td, :hb],
            validity="Generic branch evaluator", energy=:passive, noise=:unsupported)
        registry = load_model_catalog()
        register_model!(registry, definition)
        instance = instantiate_model(registry, "test.generic_branch_eval", "xbranch";
            ports=Dict("dipole" => ("a", "0")))
        circuit = compile_nonlinear(ModelAssembly(registry, parse_netlist("R1 a 0 2");
            instances=[instance]))
        @test ForwardDiff.jacobian(z -> nonlinear_values(circuit, z).f, [0.3, 0.0]) ≈
            [0.5 1.0; -6*0.3^2 1.0]
    end
end
