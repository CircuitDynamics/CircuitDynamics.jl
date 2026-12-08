using Test
using LinearAlgebra
using SparseArrays
using CircuitDynamics
isdefined(@__MODULE__, :timing_tests_enabled) || include(joinpath(@__DIR__, "..", "testhelpers.jl"))

if !isdefined(@__MODULE__, :ScalingCircuits)
    include(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))
end

# Dense reference stamps: the pre-sparse `compile_netlist` formulas (outer products).
function dense_reference_stamps(circuit::LinearCircuit)
    nodes, branches = circuit.nodes, circuit.branches
    n, m = length(nodes), length(nodes) + length(branches)
    k, e = zeros(m, m), zeros(m, m)
    sources = Dict{String,Vector{Float64}}()
    for element in circuit.netlist.elements
        a = CircuitDynamics._incidence(nodes, element.positive, element.negative, m)
        if element.kind == :R
            k .+= (a * a') ./ element.value
        elseif element.kind == :C
            e .+= element.value .* (a * a')
        elseif element.kind in (:L, :V)
            index = n + findfirst(==(element.name), branches)
            k[:, index] .+= a
            k[index, :] .+= a
            if element.kind == :L
                e[index, index] = -element.value
            else
                stamp = zeros(m)
                stamp[index] = 1
                sources[element.name] = stamp
            end
        else
            sources[element.name] = -a
        end
    end
    return k, e, sources
end

relative_error(a, b) = maximum(abs, a - b; init=0.0) / max(maximum(abs, b; init=0.0), floatmin())

function dense_reference_ac(circuit, hz, values)
    K, E = dense_reference_stamps(circuit)[1:2]
    return hcat([lu(K .+ (2pi * im * f) .* E) \ sum(circuit.source_stamps[name] .* values[name]
        for name in keys(circuit.source_stamps); init=zeros(ComplexF64, size(K, 1))) for f in hz]...)
end

# Plain dense trapezoidal / backward-Euler recursion from the DC state.
function dense_reference_td(circuit, times, overrides; theta=0.5)
    K, E = dense_reference_stamps(circuit)[1:2]
    laws = Dict(e.name => get(overrides, e.name, t -> e.dc)
        for e in circuit.netlist.elements if e.kind in (:V, :I))
    rhs(t) = sum(circuit.source_stamps[name] .* law(t) for (name, law) in laws; init=zeros(size(K, 1)))
    states = zeros(size(K, 1), length(times))
    states[:, 1] .= K \ rhs(times[1])
    for k in 2:length(times)
        h = times[k] - times[k-1]
        states[:, k] .= (E / h + theta * K) \
            ((E / h - (1 - theta) * K) * states[:, k-1] + (1 - theta) * rhs(times[k-1]) + theta * rhs(times[k]))
    end
    return states
end

const SPARSE_FIXTURE_TEXTS = [
    "V1 in 0 DC 1 AC 1\nR1 in out 50\nC1 out 0 1n",
    "V1 input 0 DC 1 AC 1\nR1 input middle 20\nL1 middle cap 1m\nC1 cap 0 1u",
    "I1 0 a DC 1m AC 1\nR1 a 0 1k\nC1 a b 1p\nC2 b 0 2p\nR2 b 0 10k",
    "V1 a 0 DC 1 AC 1\nC1 a b 1n\nC2 b c 2n\nC3 c 0 3n\nR1 b 0 1k\nR2 c 0 2k",
    "V1 s 0 DC 0.2 AC 0.5\nR1 s a 10\nC1 a 0 1n\nC2 a b 2n\nC3 b 0 3n\nR2 b 0 1k\nL1 b c 1u\nR3 c 0 5",
    "V1 a 0 DC 1 AC 1\nL1 a b 1u\nL2 b 0 2u\nR1 b 0 50\nC1 a 0 1p",
    "V1 source 0 AC 1\nL1 source out 1u\nR1 out 0 50",
    "I1 0 x DC 1 AC 2\nR1 x 0 1\nL1 x y 1n\nC1 y 0 1n\nR2 y 0 1e3\nV2 z 0 DC 0.1\nR3 z y 7",
]

function sparse_fixtures()
    fixtures = [parse_netlist(text) for text in SPARSE_FIXTURE_TEXTS]
    for file in readdir(joinpath(@__DIR__, "..", "..", "examples", "netlists"); join=true)
        endswith(file, ".cir") && push!(fixtures, read_netlist(file))
    end
    for generator in values(ScalingCircuits.scaling_generators()), size in (3, 12)
        push!(fixtures, generator(size).netlist)
    end
    return fixtures
end

@testset "Sparse LinearCircuit stamps equal the dense reference" begin
    for netlist in sparse_fixtures()
        circuit = compile_netlist(netlist)
        @test circuit.K isa SparseMatrixCSC{Float64,Int}
        @test circuit.E isa SparseMatrixCSC{Float64,Int}
        k, e, sources = dense_reference_stamps(circuit)
        @test Matrix(circuit.K) == k
        @test Matrix(circuit.E) == e
        @test circuit.source_stamps == sources
        lookup = CircuitDynamics._node_lookup(circuit.nodes)
        for element in netlist.elements
            dense = CircuitDynamics._incidence(circuit.nodes, element.positive, element.negative, size(k, 1))
            @test CircuitDynamics._incidence(lookup, element.positive, element.negative, size(k, 1)) == dense
            @test Vector(CircuitDynamics._sparse_incidence(lookup, element.positive, element.negative, size(k, 1))) == dense
        end
    end
    @test_throws ArgumentError CircuitDynamics._incidence(Dict("a" => 1), "missing", "0", 1)
    # Dense matrices passed to the constructor are converted, not rejected.
    circuit = compile_netlist(parse_netlist("V1 a 0 DC 1\nR1 a 0 2"))
    copy_circuit = LinearCircuit(circuit.netlist, circuit.nodes, circuit.branches,
        Matrix(circuit.K), Matrix(circuit.E), circuit.source_stamps)
    @test copy_circuit.K isa SparseMatrixCSC && copy_circuit.K == circuit.K
    @test only(real(node_voltage(solve_dc(copy_circuit), "a"))) ≈ 1
end

@testset "Sparse AC/DC match dense reference solves" begin
    hz = [0.0, 1.0, 1e3, 1e6, 3.3e7, 1e9]
    for netlist in sparse_fixtures()
        circuit = compile_netlist(netlist)
        any(e -> e.kind in (:V, :I), netlist.elements) || continue
        frequency = Frequency(hz)
        result = try
            solve_ac(circuit, frequency)
        catch error
            @test error isa CircuitSolveError
            continue
        end
        values = Dict(e.name => e.ac for e in netlist.elements if e.kind in (:V, :I))
        @test relative_error(result.state, dense_reference_ac(circuit, hz, values)) <= 1e-12
        dc = try
            solve_dc(circuit)
        catch error
            error isa CircuitSolveError || rethrow()
            nothing
        end
        if dc !== nothing
            reference = dense_reference_ac(circuit, [0.0],
                Dict(e.name => e.dc for e in netlist.elements if e.kind in (:V, :I)))
            @test relative_error(dc.state, reference) <= 1e-12
        end
    end
end

@testset "Threaded AC is identical to serial AC" begin
    circuit = compile_netlist(ScalingCircuits.rlc_line(300).netlist)
    frequency = Frequency(collect(range(1e6, 5e9; length=101)))
    threaded = solve_ac(circuit, frequency).state
    CircuitDynamics._PARALLEL_FREQUENCIES[] = false
    serial = try
        solve_ac(circuit, frequency).state
    finally
        CircuitDynamics._PARALLEL_FREQUENCIES[] = true
    end
    @test threaded == serial
    @test CircuitDynamics._frequency_chunks(33, 16) == [1:16, 17:32, 33:33]
    if Threads.nthreads() == 1 && get(ENV, "SKRF_SKIP_THREADED_SUBPROCESS", "") != "1"
        # Exercise the Threads.@threads path in a 4-thread child process.
        script = """
        using CircuitDynamics
        include($(repr(joinpath(@__DIR__, "..", "..", "benchmark", "scaling_circuits.jl"))))
        c = compile_netlist(ScalingCircuits.rlc_line(300).netlist)
        f = Frequency(collect(range(1e6, 5e9; length=101)))
        a = solve_ac(c, f).state
        CircuitDynamics._PARALLEL_FREQUENCIES[] = false
        b = solve_ac(c, f).state
        print(Threads.nthreads(), " ", a == b)
        """
        command = addenv(`$(Base.julia_cmd()) --startup-file=no -t 4 --project=$(Base.active_project()) -e $script`,
            "OPENBLAS_NUM_THREADS" => "1")
        @test read(command, String) == "4 true"
    end
end

@testset "Linear TD matches the dense reference recursion" begin
    h = 2.0^-30
    times = collect(0:200) .* h
    for (netlist, laws) in (
            (ScalingCircuits.rc_ladder(30).netlist, Dict("v1" => t -> 1 + sin(2pi * 2e7 * t))),
            (ScalingCircuits.rc_ladder(90).netlist, Dict("v1" => t -> 1 + sin(2pi * 2e7 * t))),
            (ScalingCircuits.rlc_line(40).netlist, Dict("v1" => t -> sin(2pi * 5e8 * t))),
            (ScalingCircuits.resonator_chain(30).netlist, Dict("v1" => t -> sin(2pi * 5e9 * t))),
            (ScalingCircuits.rc_mesh(9).netlist, Dict("v1" => t -> 1 + 0.1sin(2pi * 1e8 * t))))
        circuit = compile_netlist(netlist)
        for (method, theta) in ((:trapezoidal, 0.5), (:backward_euler, 1.0))
            result = solve_transient(circuit, times; waveforms=laws, method)
            reference = dense_reference_td(circuit, times, laws; theta)
            @test relative_error(result.state, reference) <= 1e-12
        end
        # Typed per-step power/energy sums equal the branch-tuple sums exactly.
        branches = CircuitDynamics._transient_branches(circuit)
        terms = CircuitDynamics._branch_terms(branches)
        x = collect(range(-1.0, 2.0; length=size(circuit.K, 1)))
        sources = collect(1.0:count(b -> b.source > 0, branches))
        @test CircuitDynamics._transient_energy(terms, x) == CircuitDynamics._transient_energy(branches, x)
        @test CircuitDynamics._transient_power(terms, x, sources) == CircuitDynamics._transient_power(branches, x, sources)
    end
end

@testset "Structural descriptor split spans the SVD split" begin
    for netlist in sparse_fixtures()
        circuit = compile_netlist(netlist)
        branches = CircuitDynamics._transient_branches(circuit)
        storage_rows = [b.element.kind == :C ? Vector(b.incidence) :
            Float64.(1:size(circuit.K, 1) .== b.row) for b in branches if b.element.kind in (:C, :L)]
        isempty(storage_rows) && continue
        storage = reduce(vcat, transpose.(storage_rows))
        dense = try
            CircuitDynamics._descriptor_split(circuit, storage)
        catch error
            error isa CircuitSolveError || rethrow()
            @test_throws CircuitSolveError CircuitDynamics._structural_descriptor(circuit, branches)
            continue
        end
        structural = CircuitDynamics._structural_descriptor(circuit, branches)
        Q, N = Matrix(structural.dynamic), Matrix(structural.algebraic)
        @test size(Q, 2) == size(dense.dynamic, 2)
        @test Q' * Q ≈ I atol = 1e-12
        @test N' * N ≈ I atol = 1e-12
        @test norm(Q' * N) <= 1e-12
        @test Q * Q' ≈ dense.dynamic * dense.dynamic' atol = 1e-12
        values = collect(1.0:size(storage, 1))
        @test Q * (structural.initialize * values) ≈ dense.dynamic * (dense.initialize * values) rtol = 1e-10
    end
end

@testset "Large-n factor path avoids SVD and keeps singular errors" begin
    A = spdiagm(-1 => fill(-1.0, 99), 0 => fill(2.0, 100), 1 => fill(-1.0, 99))
    factor = CircuitDynamics._transient_factor(A, "test matrix"; check_rank=true)
    @test factor isa LinearSolveCache
    b = rand(100)
    @test CircuitDynamics._transient_solve(factor, b) ≈ A \ b
    @test CircuitDynamics._transient_solve(factor, [b 2b]) ≈ A \ [b 2b]
    singular = copy(A)
    singular[:, 100] .= 0
    @test_throws CircuitSolveError CircuitDynamics._transient_factor(dropzeros(singular), "test matrix")
    @test_throws CircuitSolveError CircuitDynamics._transient_factor(Matrix(singular), "test matrix"; check_rank=true)
    @test CircuitDynamics._transient_factor(Matrix(A)[1:10, 1:10], "small"; check_rank=true) isa NamedTuple
end

@testset "Nonlinear AC uses the sparse frequency path" begin
    sc = ScalingCircuits.diode_ladder(20)
    circuit = ScalingCircuits.compile_scaling(sc)
    op = solve_dc(circuit; sources=Dict("v1" => 0.45))
    frequency = Frequency([0.0, 1e3, 1e6, 1e8])
    result = solve_ac(circuit, frequency; operating_point=op)
    v = nonlinear_values(circuit, op.state)
    reference = hcat([Matrix(v.df + 2pi * im * f * v.dq) \ CircuitDynamics._circuit_rhs(circuit, result.sources, k)
        for (k, f) in enumerate(frequency.hz)]...)
    @test relative_error(result.state, reference) <= 1e-10
    CircuitDynamics._PARALLEL_FREQUENCIES[] = false
    serial = try
        solve_ac(circuit, frequency; operating_point=op).state
    finally
        CircuitDynamics._PARALLEL_FREQUENCIES[] = true
    end
    @test serial == result.state
end

@testset "Large RC ladder AC and TD smoke" begin
    circuit = compile_netlist(ScalingCircuits.rc_ladder(10_000).netlist)
    @test size(circuit.K, 1) == 10_002
    @test nnz(circuit.K) < 10 * size(circuit.K, 1)
    frequency = Frequency(collect(range(1e3, 1e8; length=100)))
    elapsed_ac = @elapsed ac = solve_ac(circuit, frequency)
    @test all(isfinite, ac.state)
    rhs = circuit.source_stamps["v1"]
    for k in (1, 50, 100)
        direct = (circuit.K + 2pi * im * frequency.hz[k] * circuit.E) \ complex(rhs)
        @test relative_error(ac.state[:, k], direct) <= 1e-10
    end
    # Distributed RC line (R_total*C_total = 1 s): strong attenuation at the far end.
    @test abs(node_voltage(ac, "n1")[1]) > 0.9
    @test maximum(abs, node_voltage(ac, "n10000")) < 1e-6
    @test all(≈(1), real(node_voltage(solve_dc(circuit), "n10000")))
    times = range(0, 1e-6; length=1001)
    elapsed_td = @elapsed td = solve_transient(circuit, times;
        waveforms=Dict("v1" => SinusoidalSource(0.5, 1e7; offset=0.5)))
    @test td.steps == 1000
    @test all(isfinite, td.state)
    @test node_voltage(td, "n10000")[1] ≈ 1
    # Generous wall-clock bounds include first-call compilation.
    if timing_tests_enabled()
        @test elapsed_ac < 20
        @test elapsed_td < 20
    end
end

@testset "Scaling generators emit LTspice-compatible decks" begin
    deck = ScalingCircuits.ltspice_netlist(ScalingCircuits.rc_ladder(3); analysis=:ac)
    @test occursin("\nR1 n0 n1 10\n", deck)
    @test occursin("\nC3 n3 0 1e-09\n", deck)
    @test occursin("\nV1 n0 0 DC 1 AC 1 0\n", deck)
    @test occursin("\n.ac lin 100 1000 100000000\n", deck)
    @test endswith(deck, ".end\n")
    tran = ScalingCircuits.ltspice_netlist(ScalingCircuits.diode_ladder(2))
    @test occursin("V1 n0 0 SIN(0.5 0.2 10000000 0 0 90)", tran)
    @test occursin(r"\nDXD1 n1 0 (D\d+)\n", tran)
    @test occursin(r"\.model D\d+ D\(IS=1e-14 N=1 CJO=1e-12 M=0 TT=0\)", tran)
    @test occursin("\n.tran 0 1e-07 0 1e-09\n", tran)
    charge = ScalingCircuits.ltspice_netlist(ScalingCircuits.nonlinear_capacitor_ladder(1); analysis=:op)
    @test occursin("CXC1 n1 0 Q=1e-09*x+2e-10*x**3/3", charge)
    @test occursin("\n.op\n", charge)
    # Every generator compiles and its deck names every element.
    for (name, generator) in ScalingCircuits.scaling_generators()
        sc = generator(4)
        deck = ScalingCircuits.ltspice_netlist(sc)
        @test all(e -> occursin("\n$(uppercase(e.name)) ", deck), sc.netlist.elements)
        @test ScalingCircuits.compile_scaling(sc) isa (isempty(sc.devices) ? LinearCircuit : CompiledNonlinearCircuit)
    end
end
