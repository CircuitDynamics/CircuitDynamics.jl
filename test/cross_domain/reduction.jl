@testset "Exact multiport boundary compilation" begin
    frequency = Frequency([0, 1e6, 10e6])
    s = repeat(reshape(ComplexF64[0.1 0.3; 0.4 0.2], 2, 2, 1), 1, 1, 3)
    original = Network(frequency, s; z0=[50, 75], name="feedback fixture")
    @testset "Analytic matched/open/short and load shapes" begin
        @test reduce_ports(original, [1]).s[1, 1, :] == fill(0.1, 3)
        for (gamma, impedance) in ((1, :open), (-1, :short), (0, :matched), (0.5, 225))
            expected = 0.1 + 0.3 * gamma * 0.4 / (1 - 0.2 * gamma)
            reflected = reduce_ports(original, [1]; reflection=gamma)
            loaded = reduce_ports(original, [1]; impedance)
            @test reflected.s[1, 1, :] ≈ fill(expected, 3)
            @test loaded.s ≈ reflected.s
            @test reduce_ports(original, [1]; reflection=f -> gamma).s ≈ reflected.s
            @test reduce_ports(original, [1]; reflection=[gamma]).s ≈ reflected.s
            @test reduce_ports(original, [1]; reflection=fill(gamma, 1, 3)).s ≈ reflected.s
            @test terminate(original, 2, gamma).s ≈ reflected.s
        end
        varying = reshape([0, 0.5, -1], 1, :)
        result = reduce_ports(original, [1]; reflection=varying)
        @test result.s[1, 1, :] ≈ [0.1 + 0.12g / (1 - 0.2g) for g in vec(varying)]
        @test_throws DimensionMismatch reduce_ports(original, [1]; reflection=[0, 0])
        @test_throws DimensionMismatch reduce_ports(original, [1]; reflection=zeros(3, 1))
        @test_throws DimensionMismatch reduce_ports(original, [1]; reflection=f -> [0, 0])
        @test_throws ArgumentError reduce_ports(original, [1]; reflection=NaN)
        @test_throws ArgumentError reduce_ports(original, [1]; reflection=f -> NaN)
        @test_throws ArgumentError reduce_ports(original, [1]; impedance=missing)
        @test_throws ArgumentError reduce_ports(original, [1]; impedance=Inf)
        @test_throws ArgumentError reduce_ports(original, [1]; reflection=0, impedance=50)
        @test_throws ArgumentError reduce_ports(original, [1]; impedance=-75)
        @test_throws ArgumentError reduce_ports(original, [1]; load_temperature=300)
        @test_throws ArgumentError reduce_ports(original, Int[])
        @test_throws ArgumentError reduce_ports(original, [1, 1])
        @test_throws ArgumentError reduce_ports(original, [0])
        @test_throws ArgumentError reduce_ports(original, [true])
        @test_throws ArgumentError reduce_ports(original, ["input"])
        singular = Network(Frequency([0]), reshape(ComplexF64[0 1; 1 1], 2, 2, 1))
        @test_throws CircuitSolveError reduce_ports(singular, [1]; reflection=1)
        active = reduce_ports(original, [1]; reflection=4)
        @test !ispassive(active)
    end
    @testset "Complex references use physical wave boundaries" begin
        for definition in (:power, :pseudo, :traveling)
            references = ComplexF64[50 + 8im, 75 + 20im]
            network = Network(frequency, s; z0=references, s_def=definition)
            z = 30 + 13im
            va, vb, ia, ib = CircuitDynamics._vi_coeffs(references[2], definition)
            gamma = -(vb + z * ib) / (va + z * ia)
            @test reduce_ports(network, [1]; impedance=z).s ≈
                  reduce_ports(network, [1]; reflection=gamma).s
            @test reduce_ports(network, [1]; impedance=:short).s ≈
                  reduce_ports(network, [1]; reflection=-vb / va).s
            @test reduce_ports(network, [1]; impedance=:open).s ≈
                  reduce_ports(network, [1]; reflection=-ib / ia).s
            @test reduce_ports(network, [1]).s_def == definition
        end
    end
    @testset "64 ports to two: actual shape, ordering, owned metadata" begin
        n = 64
        data = zeros(ComplexF64, n, n, length(frequency))
        for k in 1:length(frequency), j in 1:n, i in 1:n
            data[i, j, k] = 0.003 * cis((i + j) / n) / (1 + im * frequency[k] / 2e6)
        end
        network = Network(frequency, data; z0=collect(50:113), name="64-port")
        reduced = compile_network(network, [64, 2])
        @test size(reduced.s) == (2, 2, 3)
        @test reduced.s == network.s[[64, 2], [64, 2], :]
        @test reduced.z0 == network.z0[[64, 2], :]
        @test reduced.name == network.name
        @test Base.summarysize(reduced) < Base.summarysize(network) / 100
        @test port_response(reduced, [1, 0]) ≈ reshape(reduced.s[:, 1, :], 2, :)
        @test port_response(reduced, ones(2, 3)) ≈
              hcat((reduced.s[:, :, k] * ones(2) for k in 1:3)...)
        @test_throws DimensionMismatch port_response(reduced, [1])
        @test_throws ArgumentError port_response(reduced, [NaN, 0])
        permutation = reduce_ports(network, [64; collect(1:63)])
        @test permutation.s == network.s[[64; collect(1:63)], [64; collect(1:63)], :]
        old = copy(reduced.s)
        network.s .= 0
        network.z0 .= 1
        frequency.hz[2] = 2e6
        @test reduced.s == old
        @test reduced.frequency.hz == [0, 1e6, 10e6]
        @test reduced.z0[:, 1] == [113, 51]
    end
end

@testset "Correlated noise reduction and thermal equilibrium" begin
    frequency = Frequency([1e6, 10e6])
    s = repeat(reshape(ComplexF64[0.1 0.3 0.05; 0.3 0.2 0.1; 0.05 0.1 0.25], 3, 3, 1), 1, 1, 2)
    network = Network(frequency, s)
    covariance = 1e-21 .* ComplexF64[2 im 0.2; -im 3 0.3; 0.2 0.3 1]
    noisy = NoiseNetwork(network, covariance)
    kept, hidden, gamma = [3, 1], [2], 0.6
    reduced = reduce_ports(noisy, kept; reflection=gamma)
    w = s[kept, hidden, 1] .* (gamma / (1 - gamma * s[2, 2, 1]))
    l = zeros(ComplexF64, 2, 3)
    l[:, kept] .= Matrix{ComplexF64}(I, 2, 2)
    l[:, hidden] .= w
    @test reduced.covariance[:, :, 1] ≈ l * covariance * l' rtol=1e-12 atol=1e-34
    @test reduce_ports(noisy, kept).covariance[:, :, 1] ≈ covariance[kept, kept] atol=1e-34
    @test port_response(reduced, [1, 0]) == port_response(reduced.network, [1, 0])
    temperature = 300.0
    thermal = NoiseNetwork(network, ThermalNoise(temperature))
    for load in (0, 0.6, -1, 1)
        result = reduce_ports(thermal, kept; reflection=load, load_temperature=temperature)
        expected = noise_covariance(ThermalNoise(temperature), result.network)
        @test result.covariance ≈ expected rtol=1e-11 atol=1e-34
        @test minimum(eigvals(Hermitian(result.covariance[:, :, 1]))) >= -1e-34
        @test maximum(abs, result.covariance) > 1e-22
    end
    @test_throws ArgumentError reduce_ports(thermal, kept; reflection=2, load_temperature=300)
    @test_throws ArgumentError reduce_ports(thermal, kept; load_temperature=-1)
    @test_throws DimensionMismatch reduce_ports(thermal, kept; load_temperature=[300, 300])
    @test_throws ArgumentError reduce_ports(
        NoiseNetwork(Network(frequency, s; z0=50 + im), covariance), kept)
end

@testset "Compiled RF circuit boundaries preserve physical dynamics" begin
    netlist = parse_netlist("""
    .title coupled resonator boundary fixture
    R1 a 0 500
    C1 a 0 2p
    L1 a 0 12n
    R2 b 0 600
    C2 b 0 3p
    L2 b 0 15n
    Cc a b 0.4p
    Rtap b tap 25
    Rtap2 a tap2 35
    .port input a 0 50
    .port output b 0 75
    .port tap tap 0 60
    .port tap2 tap2 0 80
    .end
    """)
    frequency = Frequency(1e8, 2e9, 41)
    circuit = compile_netlist(netlist)
    full = netlist_network(circuit, frequency)
    for loads in (nothing, [30, 90], [:open, :short], [:short, :open])
        kwargs = loads === nothing ? (; reflection=0) : (; impedance=loads)
        model = compile_network(circuit, ["output", :input]; kwargs...)
        actual = evaluate_network(model, frequency)
        expected = reduce_ports(full, [2, 1]; kwargs...)
        @test actual.s ≈ expected.s rtol=1e-10 atol=1e-12
        @test model.port_names == ("output", "input")
        @test model.terminated_names == ("tap", "tap2")
        @test size(model.forcing) == (size(circuit.K, 1), 2)
        @test size(model.K) == size(circuit.K)
        @test size(actual.s) == (2, 2, 41)
        @test actual.z0 == expected.z0
        @test actual.name == netlist.title
        @test port_response(model, frequency, [1, 0]) ≈ port_response(expected, [1, 0])
    end
    model = compile_network(netlist, [2, 1]; reflection=f -> [0.1cis(f / 1e9), -0.2])
    @test evaluate_network(model, frequency).s ≈ reduce_ports(full, [2, 1];
        reflection=f -> [0.1cis(f / 1e9), -0.2]).s rtol=1e-10 atol=1e-12
    switched = f -> f < 1e9 ? [:short, :open] : [:open, :short]
    @test evaluate_network(compile_network(netlist, [2, 1]; impedance=switched), frequency).s ≈
          reduce_ports(full, [2, 1]; impedance=switched).s rtol=1e-10 atol=1e-12
    positive_only = f -> (f > 0 ? [50, 60] : error("zero frequency is not supported"))
    @test evaluate_network(compile_network(netlist, [2, 1]; impedance=positive_only), frequency).s ≈
          reduce_ports(full, [2, 1]; impedance=[50, 60]).s rtol=1e-10 atol=1e-12
    loads = [30, 90]
    owned_loads = compile_network(netlist, [2, 1]; impedance=loads)
    loads .= 1
    @test evaluate_network(owned_loads, frequency).s ≈
          reduce_ports(full, [2, 1]; impedance=[30, 90]).s rtol=1e-10 atol=1e-12
    # Feedback changes the resonant curve; eliminating a port is not truncating a state.
    matched = reduce_ports(full, [1]; reflection=0)
    opened = reduce_ports(full, [1]; impedance=:open)
    @test maximum(abs, matched.s - opened.s) > 0.01
    snapshot = compile_network(circuit, [1, 2])
    before = evaluate_network(snapshot, frequency).s
    circuit.K .= 0
    circuit.E .= 0
    empty!(circuit.netlist.ports)
    @test evaluate_network(snapshot, frequency).s == before
    @test_throws ArgumentError compile_network(netlist, ["missing"])
    @test_throws ArgumentError compile_network(netlist, [1]; impedance=zeros(3, 41))
    @test_throws DimensionMismatch compile_network(netlist, [1]; reflection=[0])
    unforced = parse_netlist(".title fixture\nR1 a 0 50\nV1 a 0 AC 1\n.port p a 0 50\n.end")
    @test_throws ArgumentError compile_network(unforced, [1])
    pulse = parse_netlist(".title pulse fixture\nR1 a 0 50\nI1 a 0 PULSE(0 1u 0 1n 1n 1n 10n)\n.port p a 0 50\n.end")
    @test_throws ArgumentError compile_network(pulse, [1])
    zero_pulse = parse_netlist(".title zero pulse fixture\nR1 a 0 50\nI1 a 0 PULSE(0 0 0 1n 1n 1n 10n)\n.port p a 0 50\n.end")
    @test evaluate_network(compile_network(zero_pulse, [1]), frequency).s ≈
          netlist_network(zero_pulse, frequency).s
    floating = parse_netlist(".title fixture\nR1 a b 50\n.port p a b 50\n.end")
    @test_throws CircuitSolveError evaluate_network(compile_network(floating, [1]), Frequency([0]))
    malformed = compile_network(netlist, [1]; reflection=f -> [0])
    @test_throws DimensionMismatch evaluate_network(malformed, frequency)
end
