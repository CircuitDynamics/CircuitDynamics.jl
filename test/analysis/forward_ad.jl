using Test, ForwardDiff, SparseArrays, LinearAlgebra, CircuitDynamics

function ad_transfer(parameters; dc=false)
    r, l, c, amplitude = parameters
    netlist = Netlist([
        NetlistElement("v1", :V, "in", "0"; dc=amplitude, ac=amplitude),
        NetlistElement("r1", :R, "in", "mid"; value=r),
        NetlistElement("l1", :L, "mid", "out"; value=l),
        NetlistElement("c1", :C, "out", "0"; value=c),
        NetlistElement("rload", :R, "out", "0"; value=50),
    ])
    result = dc ? solve_dc(netlist) : solve_ac(netlist, Frequency([400e6, 600e6]))
    v, i = node_voltage(result, "out"), branch_current(result, "v1")
    return vcat(real.(v), imag.(v), real.(i), imag.(i))
end

function scaled_transfer(p; kwargs...)
    ad_transfer(p .* [10.0, 10e-9, 7e-12, 1.0]; kwargs...)
end

function central_jacobian(f, p; h=1e-5)
    hcat([(f(p + h .* (1:length(p) .== k)) -
        f(p - h .* (1:length(p) .== k))) ./ (2h) for k in eachindex(p)]...)
end

@testset "Scalar-generic linear circuit AD" begin
    p = ones(4)
    old = CircuitDynamics._CHAIN_AC[]
    try
        CircuitDynamics._CHAIN_AC[] = true
        chain = ForwardDiff.jacobian(scaled_transfer, p)
        @test chain ≈ central_jacobian(scaled_transfer, p) rtol=1e-7 atol=1e-9
        CircuitDynamics._CHAIN_AC[] = false
        sparse = ForwardDiff.jacobian(scaled_transfer, p)
        @test sparse ≈ chain rtol=1e-12 atol=1e-12
        @test ForwardDiff.hessian(q -> sum(abs2, scaled_transfer(q)), p) ≈
            central_jacobian(q -> ForwardDiff.gradient(x -> sum(abs2, scaled_transfer(x)), q), p) rtol=1e-6
        dc(q) = scaled_transfer(q; dc=true)
        @test ForwardDiff.jacobian(dc, p) ≈ central_jacobian(dc, p) atol=1e-9
        @test all(iszero, ForwardDiff.jacobian(dc, p)[:, 2:3])
    finally
        CircuitDynamics._CHAIN_AC[] = old
    end

    @testset "Concrete scalar storage and source tangents" begin
        for T in (Float32, Float64, BigFloat)
            netlist = Netlist([
                NetlistElement("v1", :V, "in", "0"; dc=T(2), ac=T(2)),
                NetlistElement("r1", :R, "in", "out"; value=T(10)),
                NetlistElement("r2", :R, "out", "0"; value=T(10)),
            ])
            circuit = compile_netlist(netlist)
            @test circuit isa LinearCircuit{T}
            @test isconcretetype(eltype(circuit.netlist.elements))
            @test eltype(circuit.K) === T
            @test eltype(solve_dc(circuit).state) === Complex{T}
            @test node_voltage(solve_dc(circuit), "out")[1] ≈ 1
            @test node_voltage(solve_ac(circuit, Frequency([1e8])), "out")[1] ≈ 1
        end
        source(a) = real(node_voltage(solve_dc(Netlist([
            NetlistElement("i1", :I, "0", "out"; dc=a),
            NetlistElement("r1", :R, "out", "0"; value=10),
        ])), "out")[1])
        @test ForwardDiff.derivative(source, 2.0) ≈ 10
        imaginary_source(a) = imag(node_voltage(solve_ac(Netlist([
            NetlistElement("v1", :V, "out", "0"; ac=complex(1, a)),
            NetlistElement("r1", :R, "out", "0"; value=10),
        ]), Frequency([1e8])), "out")[1])
        @test ForwardDiff.derivative(imaginary_source, 2.0) ≈ 1
    end

    @testset "Warm chain buffers remain concretely inferred" begin
        elements = NetlistElement[
            NetlistElement("v1", :V, "in", "0"; ac=1),
            NetlistElement("rs", :R, "in", "n1"; value=50),
            NetlistElement("rl", :R, "n501", "0"; value=50),
        ]
        for k in 1:500
            push!(elements, NetlistElement("l$k", :L, "n$k", "n$(k+1)"; value=1e-9))
            push!(elements, NetlistElement("c$k", :C, "n$(k+1)", "0"; value=1e-12))
        end
        circuit = compile_netlist(Netlist(elements))
        frequency = Frequency(collect(range(1e7, 1e9; length=64)))
        @test (@inferred solve_ac(circuit, frequency)) isa CircuitResult
        function chain_bytes(c, f)
            plan = CircuitDynamics._chain_plan(c)
            state = zeros(ComplexF64, size(c.K, 1), length(f))
            sources = Dict("v1" => ones(ComplexF64, length(f)))
            run() = CircuitDynamics._chain_frequency_solve!(state, plan, c, f.hz, sources)
            run()
            return @allocated run()
        end
        chain_bytes(circuit, frequency)
        chunks = length(CircuitDynamics._frequency_chunks(length(frequency)))
        # Four complex workspace vectors per chunk, with room for chunk/view bookkeeping.
        @test chain_bytes(circuit, frequency) <= 128length(circuit.nodes)*chunks + 4096length(frequency)
    end

    @testset "Controlled and coupled stamps" begin
        controlled(gain) = real(node_voltage(solve_dc(Netlist([
            NetlistElement("v1", :V, "in", "0"; dc=1),
            NetlistElement("e1", :E, "out", "0"; value=gain,
                control_positive="in", control_negative="0"),
            NetlistElement("r1", :R, "out", "0"; value=10),
        ])), "out")[1])
        @test ForwardDiff.derivative(controlled, 2.0) ≈ 1
        transformer(k) = real(node_voltage(solve_ac(Netlist([
            NetlistElement("v1", :V, "s", "0"; ac=1),
            NetlistElement("rs", :R, "s", "p"; value=10),
            NetlistElement("l1", :L, "p", "0"; value=1e-9),
            NetlistElement("l2", :L, "q", "0"; value=4e-9),
            NetlistElement("k1", :K, "0", "0"; value=k, coupled=("l1", "l2")),
            NetlistElement("rl", :R, "q", "0"; value=50),
        ]), Frequency([1e8])), "q")[1])
        @test ForwardDiff.derivative(transformer, 0.9) ≈
            (transformer(0.9+1e-5)-transformer(0.9-1e-5))/2e-5 rtol=1e-7
        function line(p)
            z0, delay = p[1]*50, p[2]*1e-9
            result = solve_ac(Netlist([
                NetlistElement("v1", :V, "s", "0"; ac=1),
                NetlistElement("rs", :R, "s", "in"; value=50),
                NetlistElement("t1", :T, "in", "0"; value=z0, delay,
                    control_positive="out", control_negative="0"),
                NetlistElement("rl", :R, "out", "0"; value=50),
            ]), Frequency([1e8]))
            v = node_voltage(result, "out")[1]
            return [real(v), imag(v)]
        end
        @test ForwardDiff.jacobian(line, ones(2)) ≈ central_jacobian(line, ones(2)) rtol=1e-7
    end

    @testset "Implicit forward linear solve" begin
        function response(p; sparse=true, partition=false)
            A = Matrix{eltype(p)}(I, 80, 80)
            for i in 1:80
                A[i, i] = 2+p[1]
                i == 80 || (A[i, i+1] = p[2])
            end
            cache = LinearSolveCache(eltype(p); partition, domain_size=16)
            factorize!(cache, sparse ? SparseArrays.sparse(A) : A)
            b = fill(p[3], 80)
            x = solve!(cache, b)
            alias = copy(b)
            @test solve!(alias, cache, alias) ≈ x
            return x
        end
        q = [1.0, 0.1, 2.0]
        expected = central_jacobian(response, q)
        for sparse in (false, true), partition in (false, :domains)
            f(q) = response(q; sparse, partition)
            @test ForwardDiff.jacobian(f, q) ≈ expected rtol=1e-7 atol=1e-10
        end
        @test_throws ArgumentError LinearSolveCache(Rational{Int})
        D = typeof(ForwardDiff.Dual(1.0, 1.0))
        dual(v, d) = ForwardDiff.Dual(Float64(v), Float64(d))
        cache = LinearSolveCache(D)
        @test_throws ArgumentError solve!(cache, [dual(1, 1)])
        @test_throws CircuitSolveError factorize!(cache, reshape([dual(0, 1)], 1, 1))
        @test_throws ArgumentError solve!(cache, [dual(1, 1)])
        @test_throws CircuitSolveError factorize!(cache, reshape([dual(1, Inf)], 1, 1))
        factorize!(cache, reshape([dual(1, 0)], 1, 1))
        @test_throws DimensionMismatch solve!(cache, D[])
        @test solve!(cache, [complex(dual(2, 1), dual(3, 2))])[1] ==
            complex(dual(2, 1), dual(3, 2))
        D0 = ForwardDiff.Dual{Nothing,Float64,0}
        empty_tangent = LinearSolveCache(D0)
        factorize!(empty_tangent, reshape([D0(2)], 1, 1))
        @test ForwardDiff.value(solve!(empty_tangent, [D0(4)])[1]) == 2
        @test_throws ArgumentError factorize!(LinearSolveCache(), reshape([dual(1, 0)], 1, 1))
        bad_netlist = () -> NetlistElement("r1", :R, "a", "0"; value=dual(0, 1))
        @test_throws ArgumentError bad_netlist()
        @test_throws ArgumentError NetlistElement("r1", :R, "a", "0"; value=dual(1, Inf))
        c = compile_netlist(Netlist([NetlistElement("v1", :V, "a", "0"; dc=dual(1, 1)),
            NetlistElement("r1", :R, "a", "0"; value=10)]))
        @test_throws ArgumentError solve_transient(c, [0.0, 1e-9])
    end
end
