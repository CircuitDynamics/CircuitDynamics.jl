using Test
using LinearAlgebra
using Random
using SparseArrays
using CircuitDynamics
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

# Independent dense reference: the pre-sparse assembly and evaluation formula
# (dense K/E from compile_netlist, dense incidence maps, constitutive_values).
function sparse_core_dense_reference(c, x)
    n, nn, nb = length(c.unknown_names), length(c.nodes), length(c.branches)
    K, E = zeros(n, n), zeros(n, n)
    if !isempty(c.netlist.elements)
        primitive = compile_netlist(Netlist(c.netlist.elements; ports=c.netlist.ports))
        ix = vcat(1:length(primitive.nodes), nn .+ (1:nb))
        K[ix, ix] .= primitive.K
        E[ix, ix] .= primitive.E
    end
    maps = Matrix{Float64}[]
    for b in c.blocks
        m, p = b.instance.implementation, only(b.instance.ports)
        map = zeros(length(m.coordinates), n)
        a = CircuitDynamics._incidence(c.nodes, p.positive, p.negative, n)
        map[1, :] .= a
        map[2, b.current] = 1
        for j in 3:length(m.coordinates)
            map[j, b.rows[j-1]] = 1
        end
        K[:, b.current] .+= a
        push!(maps, map)
        if CircuitDynamics._is_affine_current_charge(m)
            local_dq, local_df = CircuitDynamics._current_charge_affine_matrices(m)
            E[b.rows, :] .+= local_dq*map
            K[b.rows, :] .+= local_df*map
        end
    end
    q, f, dq, df = E*x, K*x, copy(E), copy(K)
    for (b, map) in zip(c.blocks, maps)
        CircuitDynamics._is_affine_current_charge(b.instance.implementation) && continue
        v = constitutive_values(b.instance.implementation, map*x)
        q[b.rows] .+= v.q
        f[b.rows] .+= v.f
        dq[b.rows, :] .+= v.dq*map
        df[b.rows, :] .+= v.df*map
    end
    return (; q, f, dq, df, K, E, maps)
end

function sparse_core_ladder_assembly(N; capacitance=1e-12, transit_time=0.0)
    lines = ["V1 n0 0 DC 0.5"]
    for k in 1:N
        push!(lines, "R$k n$(k-1) n$k 10")
        push!(lines, "C$k n$k 0 1e-9")
    end
    registry = load_model_catalog()
    instances = [instantiate_model(registry, "nonlinear.diode", "xd$k";
        parameters=Dict("capacitance"=>capacitance, "transit_time"=>transit_time),
        ports=Dict("branch"=>("n$k", "0"))) for k in 1:N]
    return ModelAssembly(registry, parse_netlist(join(lines, "\n")); instances)
end
sparse_core_ladder(N; kwargs...) = compile_models(sparse_core_ladder_assembly(N; kwargs...))

sparse_core_evaluate_allocations(ev, x) = @allocated evaluate!(ev, x)
sparse_core_residual_allocations(ev, x) = @allocated evaluate!(ev, x; jacobian=false)
sparse_core_combine_allocations(J, ev) = @allocated combine_jacobian!(J, ev, 1.0, 2.0)
sparse_core_limit_allocations(ev, xt, x) = @allocated limit_step!(ev, xt, x)

function sparse_core_fixture(id, text; parameters=Dict(), ports=("a", "0"), extra=ModelInstance[])
    registry = load_nonlinear_catalog()
    model = instantiate_model(registry, id, "xmodel"; parameters, ports=Dict("branch"=>ports))
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances=[model; extra]))
end

function sparse_core_custom_circuit()
    registry = load_model_catalog()
    # Generic (allocating) user closure with an internal state coordinate.
    coordinates = [ConstitutiveQuantity("v", :voltage, :volt), ConstitutiveQuantity("i", :current, :ampere),
        ConstitutiveQuantity("w", :current, :ampere)]
    rows = [ConstitutiveQuantity("kcl", :current, :ampere), ConstitutiveQuantity("inner", :current, :ampere)]
    storage_rows = [ConstitutiveQuantity("q", :charge, :coulomb), ConstitutiveQuantity("qw", :charge, :coulomb)]
    custom = BranchConstitutive(coordinates, rows, storage_rows, [1],
        y -> ([2e-9*y[1]+1e-9*y[1]^3, 0.0], [1e-3*y[1]^3+y[3]-y[2], 1e-3*y[1]-y[3]],
              [2e-9+3e-9*y[1]^2 0.0 0.0; 0.0 0.0 0.0], [3e-3*y[1]^2 -1.0 1.0; 1e-3 0.0 -1.0]);
        energy=:passive)
    register_model!(registry, ModelDefinition("test.sparse_custom", 1, p -> custom;
        description="internal-state authored branch", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb], validity="smooth", energy=:passive))
    rlc = instantiate_model(registry, "electrical.series_rlc", "xrlc"; ports=Dict("branch"=>("b", "0")))
    instances = [instantiate_model(registry, "test.sparse_custom", "xc"; ports=Dict("branch"=>("a", "b"))),
        instantiate_model(registry, "nonlinear.capacitor", "xcap";
            parameters=Dict("capacitance"=>1e-9, "cubic"=>3e-10), ports=Dict("branch"=>("b", "c"))),
        instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch"=>("c", "d"))), rlc]
    text = "V1 s 0 DC 0.3\nR1 s a 50\nL1 a d 1e-6\nR2 d 0 100\nC1 c 0 1e-9\nI1 0 c DC 1e-4\nR3 c 0 1e3"
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances))
end

function sparse_core_circuits()
    law = CurrentChargeLaw(current=VoltagePolynomial(:current, (0.0, 0.002, 0.0, 0.001)),
        charge=VoltagePolynomial(:charge, (0.0, 1e-6, 0.0, 2e-5/3, 0.0, 1e-6)))
    registry = load_model_catalog()
    quintic = compile_current_charge(law)
    register_model!(registry, ModelDefinition("test.sparse_quintic", 1, p -> quintic;
        description="quintic", ports=[ModelPort("dipole", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb], validity="smooth", energy=:passive))
    affine = compile_current_charge(CurrentChargeLaw(current=VoltagePolynomial(:current, (0.0, 1e-3)),
        charge=VoltagePolynomial(:charge, (0.0, 2e-6))))
    register_model!(registry, ModelDefinition("test.sparse_affine", 1, p -> affine;
        description="affine", ports=[ModelPort("dipole", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb], validity="smooth", energy=:passive))
    laws = compile_models(ModelAssembly(registry, parse_netlist("V1 s 0 DC 0.1\nR1 s a 100\nR2 a b 10\nR3 c 0 20");
        instances=[instantiate_model(registry, "test.sparse_quintic", "xq"; ports=Dict("dipole"=>("a", "0"))),
                   instantiate_model(registry, "test.sparse_affine", "xa"; ports=Dict("dipole"=>("a", "b"))),
                   instantiate_model(registry, "test.sparse_quintic", "xr"; ports=Dict("dipole"=>("c", "b")))]))
    return [
        "diode ladder" => sparse_core_ladder(12),
        "diode with diffusion charge" => sparse_core_fixture("nonlinear.diode", "V1 s 0 DC 0.2\nR1 s a 100";
            parameters=Dict("saturation_current"=>1e-6, "thermal_voltage"=>0.1,
                "capacitance"=>1e-6, "transit_time"=>1e-4)),
        "nonlinear capacitor" => sparse_core_fixture("nonlinear.capacitor", "V1 s 0 DC 0.2\nR1 s a 100";
            parameters=Dict("capacitance"=>1e-6, "cubic"=>2e-6)),
        "Josephson RCSJ" => sparse_core_fixture("nonlinear.josephson_rcsj", "I1 0 a DC 2e-7\nR1 a 0 1e4";
            parameters=Dict("critical_current"=>1e-6, "capacitance"=>1e-12, "resistance"=>1000.0)),
        "Josephson RCSJ without capacitance" => sparse_core_fixture("nonlinear.josephson_rcsj",
            "I1 0 a DC 2e-7\nR1 a 0 1e4\nC1 a 0 1e-12";
            parameters=Dict("critical_current"=>1e-6, "capacitance"=>0.0, "resistance"=>1000.0)),
        "kinetic inductor" => sparse_core_fixture("nonlinear.kinetic_inductor", "V1 s 0 DC 0.01\nR1 s a 10\nC1 a 0 1e-12"),
        "current-charge laws" => laws,
        "mixed R/L/C/V/I and authored kernel" => sparse_core_custom_circuit(),
    ]
end

sparse_core_state(c, rng) = [q == :voltage ? 0.4*(rand(rng)-0.3) : q == :phase ? rand(rng)-0.5 :
    1e-4*(rand(rng)-0.5) for q in c.unknown_quantities]

@testset "Sparse assembly core and typed device kernels" begin
    rng = MersenneTwister(20261206)

    @testset "Sparse evaluator equals the dense reference: $name" for (name, c) in sparse_core_circuits()
        n = length(c.unknown_names)
        @test c.K isa SparseMatrixCSC && c.E isa SparseMatrixCSC
        @test all(b -> parent(b.map) isa SparseMatrixCSC && size(b.map, 2) == n, c.blocks)
        ref0 = sparse_core_dense_reference(c, zeros(n))
        @test Matrix(c.K) == ref0.K
        @test Matrix(c.E) == ref0.E
        @test all(Matrix(b.map) == m for (b, m) in zip(c.blocks, ref0.maps))
        ev = NonlinearEvaluator(c)
        J = jacobian_prototype(ev)
        for trial in 1:4
            x = sparse_core_state(c, rng)
            ref = sparse_core_dense_reference(c, x)
            evaluate!(ev, x)
            scale = max(1.0, maximum(abs, ref.dq), maximum(abs, ref.df))
            @test ev.q ≈ ref.q rtol=1e-14 atol=1e-14*maximum(abs, ref.q; init=1.0)
            @test ev.f ≈ ref.f rtol=1e-14 atol=1e-14*maximum(abs, ref.f; init=1.0)
            @test norm(Matrix(ev.dq)-ref.dq, Inf) <= 1e-14*max(norm(ref.dq, Inf), 1e-300)
            @test norm(Matrix(ev.df)-ref.df, Inf) <= 1e-14*max(norm(ref.df, Inf), 1e-300)
            # The fixed pattern contains every reference nonzero.
            rows, cols = findnz(J)
            structural = Set(zip(rows, cols))
            @test all((i, j) in structural for i in 1:n, j in 1:n if ref.dq[i, j] != 0 || ref.df[i, j] != 0)
            # Public API returns the same values.
            values = nonlinear_values(c, x)
            @test values.q == ev.q && values.f == ev.f
            @test values.dq == Matrix(ev.dq) && values.df == Matrix(ev.df)
            @test nonlinear_values(c, x; check_index=true).dq == values.dq
            combine_jacobian!(J, ev, 2.5, -0.75)
            @test Matrix(J) ≈ 2.5*ref.dq-0.75*ref.df rtol=1e-13 atol=1e-13*scale
            dense = zeros(n, n)
            @test combine_jacobian!(dense, ev, 2.5, -0.75) ≈ Matrix(J)
            # Residual-only evaluation leaves the Jacobian untouched.
            before = copy(nonzeros(ev.df))
            y = sparse_core_state(c, rng)
            evaluate!(ev, y; jacobian=false)
            @test nonzeros(ev.df) == before
            @test ev.f ≈ sparse_core_dense_reference(c, y).f rtol=1e-14 atol=1e-20
        end
        @test ev.evaluations == 8
        @test J.colptr == ev.dq.colptr && rowvals(J) == rowvals(ev.dq)
        @test_throws DimensionMismatch combine_jacobian!(spzeros(n, n), ev, 1, 1)
    end

    @testset "Dynamic/algebraic split keeps its mathematical meaning: $name" for (name, c) in sparse_core_circuits()
        n = length(c.unknown_names)
        Q, D, A = Matrix(c.dynamic), Matrix(c.differential), Matrix(c.algebraic)
        S = Matrix(c.storage)
        r = rank(S)
        @test size(Q) == (n, r) && size(D) == (r, n) && size(A) == (n-r, n)
        @test Q'*Q ≈ I atol=1e-12
        @test norm(S-S*Q*Q') <= 1e-12*max(1, norm(S))
        dq0 = sparse_core_dense_reference(c, zeros(n)).dq
        @test norm(A*dq0) <= 1e-10*norm(abs.(A)*abs.(dq0))
        rownormalized(M) = M ./ max.(maximum(abs, M; dims=2), floatmin())
        @test rank(rownormalized(vcat(D, A))) == n
        @test rank(rownormalized(D*dq0)) == r
        # Same spaces as the former global SVD.
        if r > 0
            sv = svd(S; full=true)
            @test Q*Q' ≈ sv.V[:, 1:r]*sv.V[:, 1:r]' atol=1e-10
        end
    end

    @testset "Large-component sparse QR split matches dense SVD" begin
        text = "V1 s 0 DC 1\nR1 s a 10\nC1 a b 1e-9\nC2 b c 2e-9\nC3 c 0 3e-9\nC4 a c 1e-9\nR2 b 0 50\nL1 c d 1e-6\nR3 d 0 5"
        c = sparse_core_fixture("nonlinear.capacitor", text; parameters=Dict("capacitance"=>1e-9, "cubic"=>1e-9),
            ports=("b", "c"))
        n = length(c.unknown_names)
        dq0 = sparse(sparse_core_dense_reference(c, zeros(n)).dq)
        Qd, Dd, Ad = CircuitDynamics._nl_spaces(c.storage, dq0)
        Qs, Ds, As = CircuitDynamics._nl_spaces(c.storage, dq0; dense_limit=1)
        @test size(Qs) == size(Qd) && size(Ds) == size(Dd) && size(As) == size(Ad)
        @test Matrix(Qs*Qs') ≈ Matrix(Qd*Qd') atol=1e-10
        @test norm(Matrix(As)*Matrix(dq0)) <= 1e-10*norm(abs.(Matrix(As))*abs.(Matrix(dq0)))
        @test rank(Matrix(vcat(Ds, As))) == n
        @test Matrix(c.dynamic*c.dynamic') ≈ Matrix(Qd*Qd') atol=1e-12
    end

    @testset "Finite-difference Jacobian of the sparse evaluator" begin
        for (name, c) in sparse_core_circuits()
            ev = NonlinearEvaluator(c)
            x = sparse_core_state(c, rng)
            evaluate!(ev, x)
            dq, df = Matrix(ev.dq), Matrix(ev.df)
            for j in eachindex(x)
                h = 1e-6*max(abs(x[j]), c.state_scales[j])
                xp, xm = copy(x), copy(x)
                xp[j] += h; xm[j] -= h
                evaluate!(ev, xp; jacobian=false); qp, fp = copy(ev.q), copy(ev.f)
                evaluate!(ev, xm; jacobian=false); qm, fm = copy(ev.q), copy(ev.f)
                @test (qp-qm)/(2h) ≈ dq[:, j] rtol=1e-5 atol=1e-7*max(1e-12, norm(dq, Inf))
                @test (fp-fm)/(2h) ≈ df[:, j] rtol=1e-5 atol=1e-7*max(1e-12, norm(df, Inf))
            end
        end
    end

    @testset "Zero allocations after warm-up" begin
        for (name, c) in sparse_core_circuits()
            name == "mixed R/L/C/V/I and authored kernel" && continue
            ev = NonlinearEvaluator(c)
            x = sparse_core_state(c, rng)
            evaluate!(ev, x); evaluate!(ev, x; jacobian=false)
            J = jacobian_prototype(ev)
            combine_jacobian!(J, ev, 1.0, 2.0)
            xt = copy(x)
            limit_step!(ev, xt, x)
            sparse_core_evaluate_allocations(ev, x); sparse_core_residual_allocations(ev, x)
            sparse_core_combine_allocations(J, ev); sparse_core_limit_allocations(ev, xt, x)
            @test sparse_core_evaluate_allocations(ev, x) == 0
            @test sparse_core_residual_allocations(ev, x) == 0
            @test sparse_core_combine_allocations(J, ev) == 0
            @test sparse_core_limit_allocations(ev, xt, x) == 0
        end
    end

    @testset "Typed kernels and the generic kernel protocol" begin
        diode = DiodeModel(Diode(); capacitance=1e-12)
        @test diode isa BranchConstitutive{CircuitDynamics._DiodeKernel}
        @test diode.limit_kernel isa CircuitDynamics._DiodeLimiter
        @test CircuitDynamics._copy_constitutive(diode).limit_kernel === diode.limit_kernel
        out = diode.kernel(CircuitDynamics.SVector(0.3, 1e-3))
        @test out[1] isa CircuitDynamics.SVector{1,Float64} && out[3] isa CircuitDynamics.SMatrix{1,2,Float64}
        @test constitutive_values(diode, [0.3, 1e-3]).df ≈ [device_conductance(Diode(), 0.3) -1.0]
        jj = JosephsonJunction()
        @test jj.kernel([0.1, 0.0, 0.2])[4] isa CircuitDynamics.SMatrix{2,3,Float64}
        @test KineticInductor().kernel([0.0, 1e-3])[3] isa CircuitDynamics.SMatrix{1,2,Float64}
        @test NonlinearCapacitor(capacitance=1e-9, cubic=1e-9).kernel([0.2, 0.0])[1] isa CircuitDynamics.SVector{1,Float64}
        # Kernels violating the protocol are rejected in the hot path too.
        c = sparse_core_ladder(2)
        ev = NonlinearEvaluator(c)
        @test_throws DomainError evaluate!(ev, fill(1e5, length(c.unknown_names)))
        @test_throws DomainError nonlinear_values(c, fill(1e5, length(c.unknown_names)))
        bad = BranchConstitutive([ConstitutiveQuantity("v", :voltage, :volt), ConstitutiveQuantity("i", :current, :ampere)],
            [ConstitutiveQuantity("kcl", :current, :ampere)], [ConstitutiveQuantity("q", :charge, :coulomb)], Int[],
            y -> abs(y[1]) > 1 ? ([0.0, 1.0], [0.0], zeros(1, 2), zeros(1, 2)) :
                ([0.0], [y[1]-y[2]], zeros(1, 2), [1.0 -1.0]); energy=:passive)
        registry = load_model_catalog()
        register_model!(registry, ModelDefinition("test.sparse_bad", 1, p -> bad;
            description="bad shapes", ports=[ModelPort("branch", "p", "n")],
            capabilities=[:dc], validity="smooth", energy=:passive))
        cb = compile_models(ModelAssembly(registry, parse_netlist("V1 a 0 DC 0.1\nR1 a b 10");
            instances=[instantiate_model(registry, "test.sparse_bad", "xb"; ports=Dict("branch"=>("b", "0")))]))
        evb = NonlinearEvaluator(cb)
        evaluate!(evb, zeros(length(cb.unknown_names)))
        @test_throws DimensionMismatch evaluate!(evb, [2.0, 2.0, 0.0, 0.0])
    end

    @testset "SPICE pnjlim junction limiting" begin
        vt = 0.02585
        vcrit = vt*log(vt/(sqrt(2)*1e-12))
        @test CircuitDynamics._diode_vcrit(Diode()) ≈ vcrit
        @test DiodeModel(Diode()).limit_kernel.vcrit ≈ vcrit
        lim(vnew, vold) = CircuitDynamics._pnjlim(vnew, vold, vt, vcrit)
        @test lim(5.0, 0.6) ≈ 0.6+vt*log(1+(5.0-0.6)/vt)
        @test lim(5.0, 0.6) < 0.8
        @test DiodeModel().limit_kernel([5.0, 1e-3], [0.6, 0.0]) == [lim(5.0, 0.6), 1e-3]
        @test lim(0.62, 0.6) == 0.62
        @test lim(0.3, -2.0) == 0.3
        @test lim(-3.0, 0.7) == -3.0
        @test lim(2.0, -0.1) ≈ vt*log(2.0/vt)
        @test lim(1.0, 0.65) ≈ 0.65+vt*log(1+0.35/vt)
        @test lim(vcrit+1, vcrit+0.5) > vcrit
        # Global limiting: grounded diode.
        c = sparse_core_ladder(2)
        ev = NonlinearEvaluator(c)
        n = length(c.unknown_names)
        a = findfirst(==("v:n1"), c.unknown_names)
        xo = zeros(n); xo[a] = 0.6
        xt = copy(xo); xt[a] = 5.0
        @test limit_step!(ev, xt, xo)
        @test xt[a] ≈ lim(5.0, 0.6)
        xt = copy(xo); xt[a] = 0.61
        @test !limit_step!(ev, xt, xo)
        @test xt[a] == 0.61
        # Floating diode: correction is split ±δ/2 between both terminals.
        cf = sparse_core_custom_circuit()
        evf = NonlinearEvaluator(cf)
        p, m = findfirst(==("v:c"), cf.unknown_names), findfirst(==("v:d"), cf.unknown_names)
        xo = zeros(length(cf.unknown_names)); xo[p], xo[m] = 0.7, 0.1
        xt = copy(xo); xt[p], xt[m] = 4.0, -1.0
        @test limit_step!(evf, xt, xo)
        @test xt[p]-xt[m] ≈ lim(5.0, 0.6)
        @test xt[p]-4.0 ≈ -(xt[m]+1.0)
        # Circuits without limiters never report limiting.
        cc = sparse_core_fixture("nonlinear.capacitor", "V1 s 0 DC 0.2\nR1 s a 100")
        x = ones(length(cc.unknown_names))
        @test !limit_step!(NonlinearEvaluator(cc), x, zeros(length(x)))
        @test x == ones(length(x))
    end

    @testset "Ladder performance and near-linear scaling" begin
        c = sparse_core_ladder(200)
        @test length(c.unknown_names) == 402
        ev = NonlinearEvaluator(c)
        x = 0.3 .* rand(rng, 402)
        evaluate!(ev, x)
        sparse_core_evaluate_allocations(ev, x)
        @test sparse_core_evaluate_allocations(ev, x) == 0
        if timing_tests_enabled()
            @test minimum(@elapsed(evaluate!(ev, x)) for _ in 1:50) < 200e-6
            function work(assembly)
                compile = @elapsed circuit = compile_models(assembly)
                e = NonlinearEvaluator(circuit)
                y = 0.3 .* rand(rng, length(circuit.unknown_names))
                evaluate!(e, y)
                return compile+@elapsed(for _ in 1:100; evaluate!(e, y); end)
            end
            small_assembly, large_assembly = sparse_core_ladder_assembly(200), sparse_core_ladder_assembly(2000)
            work(small_assembly); work(large_assembly)
            small = minimum(work(small_assembly) for _ in 1:3)
            large = minimum(work(large_assembly) for _ in 1:3)
            @test large/small < 20
        end
    end
end
