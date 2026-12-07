module ResonatorExamplesTests

using CircuitDynamics
using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "..", "examples", "parallel_rlc.jl"))
include(joinpath(@__DIR__, "..", "..", "examples", "coupled_resonators.jl"))

const NETLISTS = joinpath(@__DIR__, "..", "..", "examples", "netlists")
const R = 100e3
const L = 1e-6
const C = 1e-12
const CC = 0.1e-12
const DRIVE = 10e-6
const IDENTITY = Matrix{ComplexF64}(I, 2, 2)
const CMATRIX = [C + CC -CC; -CC C + CC]
const MODES = [1 1; 1 -1] / sqrt(2)
const F_SYMMETRIC = inv(2pi * sqrt(L * C))
const F_ANTISYMMETRIC = inv(2pi * sqrt(L * (C + 2CC)))

physical_elements(n) = [(e.name, e.kind, e.positive, e.negative, e.value)
                       for e in n.elements if e.kind in (:R, :L, :C)]
parallel_z(f; resistance=R) =
    f == 0 ? 0im : inv(inv(resistance) + im * (2pi * f * C - inv(2pi * f * L)))

# Independent KCL oracle: a capacitance matrix and two shunt inductor admittances.
coupled_y(f; resistance=R, capacitance_matrix=CMATRIX) =
    IDENTITY / resistance + im * (2pi * f * capacitance_matrix - IDENTITY / (2pi * f * L))

@testset "Parallel RLC netlist, current-drive impedance, Q and bandwidth" begin
    passive = read_netlist(joinpath(NETLISTS, "parallel_rlc.cir"))
    driven_netlist = read_netlist(joinpath(NETLISTS, "parallel_rlc_driven.cir"))
    driven = compile_netlist(driven_netlist)
    @test physical_elements(passive) == physical_elements(driven_netlist)
    @test [(e.kind, e.positive, e.negative) for e in passive.elements] ==
          [(:R, "tank", "0"), (:L, "tank", "0"), (:C, "tank", "0")]
    @test [e.value for e in passive.elements] == [R, L, C]
    @test only(passive.ports).z0 == 50
    source = only(e for e in driven_netlist.elements if e.kind == :I)
    @test (source.positive, source.negative, source.dc) == ("0", "tank", 1e-6)
    @test source.ac ≈ DRIVE

    f0 = F_SYMMETRIC
    sweep = Frequency(0.9 * f0, 1.1 * f0, 10001)
    result = solve_ac(driven, sweep)
    impedance = node_voltage(result, "tank") ./ DRIVE
    oracle = parallel_z.(sweep.hz)
    @test maximum(abs, impedance - oracle) / R < 1e-11
    @test abs(sweep[argmax(abs2.(impedance))] - f0) <= (sweep[2] - sweep[1])
    @test maximum(abs, branch_current(result, "rloss") + branch_current(result, "lres") +
                       branch_current(result, "cres") - branch_current(result, "idrive")) < 1e-15

    bandwidth = inv(2pi * R * C)
    upper = (sqrt((1 / (R * C))^2 + 4 / (L * C)) + 1 / (R * C)) / (4pi)
    lower = (sqrt((1 / (R * C))^2 + 4 / (L * C)) - 1 / (R * C)) / (4pi)
    exact = solve_ac(driven, Frequency([lower, f0, upper]))
    z_exact = node_voltage(exact, "tank") ./ DRIVE
    @test z_exact ≈ [R / (1 - im), R, R / (1 + im)] rtol=1e-11
    @test abs2.(z_exact) ./ R^2 ≈ [0.5, 1, 0.5] atol=1e-12
    @test upper - lower ≈ bandwidth rtol=1e-12
    @test lower * upper ≈ f0^2
    measured = ParallelRLCExample.half_power_bandwidth(sweep.hz, abs2.(impedance))
    @test measured.lower ≈ lower rtol=1e-7
    @test measured.upper ≈ upper rtol=1e-7
    @test measured.bandwidth ≈ bandwidth rtol=2e-5
    @test f0 / measured.bandwidth ≈ R * sqrt(C / L) rtol=2e-5
    prediction = ParallelRLCExample.characteristics(R, L, C)
    @test prediction.f0 ≈ f0
    @test prediction.q ≈ 100
    @test prediction.bandwidth ≈ bandwidth
    @test prediction.lower ≈ lower
    @test prediction.upper ≈ upper
    @test ParallelRLCExample.analytic_impedance(f0, R, L, C) ≈ R
    @test ParallelRLCExample.analytic_impedance(0, R, L, C) == 0
    @test_throws ArgumentError ParallelRLCExample.half_power_bandwidth([1, 2, 3], [1, 2, 1.5])

    voltage = node_voltage(exact, "tank")[2]
    il = branch_current(exact, "lres")[2]
    ic = branch_current(exact, "cres")[2]
    loss = abs2(voltage) / (2R)
    average_energy = (L * abs2(il) + C * abs2(voltage)) / 4
    @test il + ic ≈ 0 atol=1e-15
    @test loss ≈ real(conj(voltage) * DRIVE) / 2
    @test 2pi * f0 * average_energy / loss ≈ 100
end

@testset "Parallel RLC exact DC, Fourier normalization and explicit port loading" begin
    passive = read_netlist(joinpath(NETLISTS, "parallel_rlc.cir"))
    driven_netlist = read_netlist(joinpath(NETLISTS, "parallel_rlc_driven.cir"))
    driven = compile_netlist(driven_netlist)
    dc = solve_dc(driven)
    @test node_voltage(dc, "tank") == [0]
    @test branch_current(dc, "rloss") == [0]
    @test branch_current(dc, "cres") == [0]
    @test branch_current(dc, "lres") == [1e-6]
    @test branch_current(dc, "idrive") == [1e-6]
    ac_dc = solve_ac(driven, Frequency([0]))
    @test node_voltage(ac_dc, "tank") == [0]
    @test branch_current(ac_dc, "lres") ≈ [DRIVE]

    harmonic = solve_harmonics(driven, F_SYMMETRIC, 4)
    @test node_voltage(harmonic, "tank")[2] ≈ DRIVE * R / 2
    @test node_voltage(harmonic, "tank")[[1, 3, 4, 5]] == zeros(4)
    @test branch_current(harmonic, "lres")[1] == 1e-6
    @test branch_current(harmonic, "idrive")[2] ≈ DRIVE / 2
    override = ComplexF64[1e-6, DRIVE / 2, 1e-6im, 0, 0]
    tones = solve_harmonics(driven, F_SYMMETRIC, 4;
                           source_spectra=Dict("Idrive" => override))
    @test node_voltage(tones, "tank") ≈ override .* parallel_z.(tones.frequency.hz) atol=1e-12
    @test branch_current(tones, "idrive") == override
    @test_throws CircuitSolveError HBProblem(F_SYMMETRIC, 4, driven; nodes=["tank"])

    f = Frequency([0, F_SYMMETRIC, 1.4F_SYMMETRIC])
    network = netlist_network(passive, f)
    oracle_s = (parallel_z.(f.hz) .- 50) ./ (parallel_z.(f.hz) .+ 50)
    @test vec(network.s) ≈ oracle_s atol=1e-12
    @test network.s[1, 1, 1] ≈ -1
    @test ispassive(network) && isreciprocal(network)
    @test_throws ArgumentError netlist_network(driven, f)
    other_reference = Netlist(driven_netlist.elements; ports=[NetlistPort("probe", "tank"; z0=100e3)])
    @test node_voltage(solve_ac(other_reference, f), "tank") ==
          node_voltage(solve_ac(driven, f), "tank")

    terminated = compile_netlist(Netlist(vcat(driven_netlist.elements,
                                 [NetlistElement("Rtermination", :R, "tank", "0"; value=50)])))
    loaded_r = inv(inv(R) + inv(50))
    loaded_q = loaded_r * sqrt(C / L)
    loaded = solve_ac(terminated, f)
    @test node_voltage(loaded, "tank") ≈ DRIVE .* parallel_z.(f.hz; resistance=loaded_r) atol=1e-12
    @test node_voltage(loaded, "tank")[2] ≈ DRIVE * loaded_r
    @test loaded_q < 0.5
    @test node_voltage(loaded, "tank") ≈ DRIVE * sqrt(50) / 2 .* (vec(network.s) .+ 1) .* sqrt(50) atol=1e-12
    # A current-drive impedance maximum remains at susceptance cancellation,
    # even when the source-free circuit has overdamped (real) poles.
    loaded_characteristics = ParallelRLCExample.characteristics(loaded_r, L, C)
    edges = solve_ac(terminated, Frequency([loaded_characteristics.lower,
                                         F_SYMMETRIC, loaded_characteristics.upper]))
    @test abs2.(node_voltage(edges, "tank")) ./ (DRIVE * loaded_r)^2 ≈ [0.5, 1, 0.5] atol=1e-12
end

@testset "Coupled tanks: physical capacitance matrix and isolated eigenmodes" begin
    passive = read_netlist(joinpath(NETLISTS, "coupled_resonators.cir"))
    driven_netlist = read_netlist(joinpath(NETLISTS, "coupled_resonators_driven.cir"))
    @test physical_elements(passive) == physical_elements(driven_netlist)
    coupling = only(e for e in passive.elements if e.name == "ccouple")
    @test (coupling.kind, coupling.positive, coupling.negative, coupling.value) ==
          (:C, "left", "right", CC)
    @test [p.z0 for p in passive.ports] == [100e3, 100e3]
    @test CoupledResonatorsExample.parameters(passive) == (resistance=R, inductance=L, capacitance=C, coupling=CC)
    @test eigvals(Symmetric(CMATRIX)) ≈ [C, C + 2CC]
    @test all(>(0), eigvals(Symmetric(CMATRIX)))
    @test MODES' * CMATRIX * MODES ≈ Diagonal([C, C + 2CC]) atol=1e-27
    from_eigenvalues = inv.(2pi .* sqrt.(L .* eigvals(Symmetric(CMATRIX))))
    @test from_eigenvalues ≈ [F_SYMMETRIC, F_ANTISYMMETRIC]
    predicted = CoupledResonatorsExample.modal_frequencies(L, C, CC)
    @test predicted.symmetric ≈ F_SYMMETRIC
    @test predicted.antisymmetric ≈ F_ANTISYMMETRIC
    @test predicted.uncoupled == predicted.symmetric
    @test predicted.antisymmetric < predicted.symmetric
    @test_throws ArgumentError CoupledResonatorsExample.modal_drive(driven_netlist, :invalid)

    for (mode, f0, sign, effective_c) in ((:symmetric, F_SYMMETRIC, 1, C),
                                         (:antisymmetric, F_ANTISYMMETRIC, -1, C + 2CC))
        circuit = CoupledResonatorsExample.modal_drive(driven_netlist, mode)
        exact = solve_ac(circuit, Frequency([f0]))
        v = [only(node_voltage(exact, node)) for node in ("left", "right")]
        injection = DRIVE .* [1, sign]
        @test v ≈ coupled_y(f0) \ injection atol=1e-12
        @test v ≈ DRIVE * R .* [1, sign] atol=1e-12
        @test only(branch_current(exact, "ccouple")) ≈ 2pi * im * f0 * CC * (v[1] - v[2]) atol=1e-15
        @test only(branch_current(exact, "idriveright")) ≈ sign * DRIVE
        @test coupled_y(f0) ≈ CoupledResonatorsExample.analytic_admittance(f0, R, L, C, CC) atol=1e-18

        sweep = Frequency(0.97 * f0, 1.03 * f0, 2001)
        ac = solve_ac(circuit, sweep)
        vl, vr = node_voltage(ac, "left"), node_voltage(ac, "right")
        @test maximum(abs, vr - sign .* vl) < 1e-12
        @test abs(sweep[argmax(abs2.(vl))] - f0) <= sweep[2] - sweep[1]
        @test maximum(abs, vl - DRIVE ./ (inv(R) .+
                            im .* (2pi .* sweep.hz .* effective_c -
                                   inv.(2pi .* sweep.hz .* L)))) < 1e-11
        @test maximum(abs, vl .- vr) < 1e-12 || mode == :antisymmetric

        il = [only(branch_current(exact, name)) for name in ("lleft", "lright")]
        energy = (L * sum(abs2, il) + C * sum(abs2, v) + CC * abs2(v[1] - v[2])) / 4
        dissipated = sum(abs2, v) / (2R)
        injected = real(dot(v, injection)) / 2
        @test energy > 0 && dissipated > 0
        @test injected ≈ dissipated rtol=1e-12
        @test 2pi * f0 * energy / dissipated ≈ R * sqrt(effective_c / L) rtol=1e-12
    end
end

@testset "Single-drive coupled response, two measured peaks and decoupled limit" begin
    driven_netlist = read_netlist(joinpath(NETLISTS, "coupled_resonators_driven.cir"))
    circuit = compile_netlist(driven_netlist)
    frequency = Frequency(0.85F_ANTISYMMETRIC, 1.1F_SYMMETRIC, 12001)
    ac = solve_ac(circuit, frequency)
    voltage = vcat(permutedims(node_voltage(ac, "left")),
                   permutedims(node_voltage(ac, "right")))
    oracle = hcat((coupled_y(f) \ [DRIVE, 0] for f in frequency.hz)...)
    @test maximum(abs, voltage - oracle) < 1e-11
    symmetric_z = parallel_z.(frequency.hz)
    antisymmetric_z = inv.(inv(R) .+ im .* (2pi .* frequency.hz .* (C + 2CC) -
                                          inv.(2pi .* frequency.hz .* L)))
    @test voltage[1, :] ≈ DRIVE / 2 .* (symmetric_z + antisymmetric_z) atol=1e-11
    @test voltage[2, :] ≈ DRIVE / 2 .* (symmetric_z - antisymmetric_z) atol=1e-11
    power = abs2.(voltage[1, :])
    maxima = [k for k in 2:length(power)-1 if power[k] > power[k-1] && power[k] > power[k+1]]
    @test length(maxima) == 2
    @test frequency.hz[maxima] ≈ [F_ANTISYMMETRIC, F_SYMMETRIC] rtol=5e-4
    @test all(>(0.49), abs.(voltage[1, maxima]))
    @test all(<(0.51), abs.(voltage[1, maxima]))
    for (target, k) in zip((F_ANTISYMMETRIC, F_SYMMETRIC), maxima)
        measured = CoupledResonatorsExample.local_peak(frequency, voltage[1, :], target)
        @test measured.frequency == frequency[k]
        @test measured.voltage ≈ abs(voltage[1, k])
    end

    for f0 in (F_ANTISYMMETRIC, F_SYMMETRIC)
        exact = solve_ac(circuit, Frequency([f0]))
        @test [only(node_voltage(exact, n)) for n in ("left", "right")] ≈
              coupled_y(f0) \ [DRIVE, 0] atol=1e-12
    end
    @test maximum(abs, branch_current(ac, "rleft") + branch_current(ac, "lleft") +
                       branch_current(ac, "cleft") + branch_current(ac, "ccouple") -
                       branch_current(ac, "idriveleft")) < 1e-15
    @test maximum(abs, branch_current(ac, "rright") + branch_current(ac, "lright") +
                       branch_current(ac, "cright") - branch_current(ac, "ccouple") -
                       branch_current(ac, "idriveright")) < 1e-15
    input_power = real.(conj.(voltage[1, :]) .* DRIVE) ./ 2
    loss_power = vec(sum(abs2.(voltage); dims=1)) ./ (2R)
    @test minimum(input_power) > 0
    @test input_power ≈ loss_power rtol=1e-11

    decoupled_netlist = CoupledResonatorsExample.without_coupling(driven_netlist)
    @test !any(e -> e.name == "ccouple", decoupled_netlist.elements)
    @test all(e -> e.value > 0, filter(e -> e.kind in (:R, :L, :C), decoupled_netlist.elements))
    decoupled = solve_ac(decoupled_netlist, frequency)
    @test node_voltage(decoupled, "left") ≈ DRIVE .* parallel_z.(frequency.hz) atol=1e-11
    @test node_voltage(decoupled, "right") == zeros(length(frequency))
    degenerate = CoupledResonatorsExample.modal_frequencies(L, C, 0)
    @test degenerate.symmetric == degenerate.antisymmetric == degenerate.uncoupled
    near_zero = CMATRIX - CC * [1 -1; -1 1] + 1e-18 * [1 -1; -1 1]
    near_elements = [e.name == "ccouple" ?
                     NetlistElement(e.name, :C, e.positive, e.negative; value=1e-18) : e
                     for e in driven_netlist.elements]
    near_result = solve_ac(Netlist(near_elements), Frequency([F_SYMMETRIC]))
    near_voltage = [only(node_voltage(near_result, n)) for n in ("left", "right")]
    @test near_voltage ≈ coupled_y(F_SYMMETRIC; capacitance_matrix=near_zero) \ [DRIVE, 0] atol=1e-12
    @test maximum(abs, near_voltage - [DRIVE * R, 0]) < 1.01e-4
end

@testset "Coupled tank networks, physical matched loads, DC and harmonics" begin
    passive = read_netlist(joinpath(NETLISTS, "coupled_resonators.cir"))
    driven_netlist = read_netlist(joinpath(NETLISTS, "coupled_resonators_driven.cir"))
    circuit = compile_netlist(driven_netlist)
    frequency = Frequency([0, 0.9F_ANTISYMMETRIC, F_ANTISYMMETRIC,
                           F_SYMMETRIC, 1.1F_SYMMETRIC])
    network = netlist_network(passive, frequency)
    @test network.s[:, :, 1] ≈ -IDENTITY atol=1e-12
    for (k, f) in enumerate(frequency.hz[2:end])
        y = coupled_y(f)
        expected = (IDENTITY - R * y) / (IDENTITY + R * y)
        @test network.s[:, :, k + 1] ≈ expected atol=1e-12
        @test maximum(eigvals(Hermitian(network.s[:, :, k + 1]' * network.s[:, :, k + 1]))) <= 1 + 1e-12
    end
    @test ispassive(network) && isreciprocal(network)
    @test network.s[1, 2, :] ≈ network.s[2, 1, :] atol=1e-12
    decoupled = netlist_network(CoupledResonatorsExample.without_coupling(passive), frequency)
    @test decoupled.s[1, 2, :] == zeros(length(frequency))
    @test decoupled.s[1, 1, :] ≈ decoupled.s[2, 2, :] atol=1e-12
    @test_throws ArgumentError netlist_network(circuit, frequency)

    terminations = [NetlistElement("Rterminationleft", :R, "left", "0"; value=R),
                    NetlistElement("Rterminationright", :R, "right", "0"; value=R)]
    loaded = compile_netlist(Netlist(vcat(driven_netlist.elements, terminations)))
    loaded_ac = solve_ac(loaded, frequency)
    for (row, node) in enumerate(("left", "right"))
        expected_wave = network.s[row, 1, :] .+ (row == 1 ? 1 : 0)
        @test node_voltage(loaded_ac, node) ≈ DRIVE * R / 2 .* expected_wave atol=1e-12
    end
    for f0 in (F_ANTISYMMETRIC, F_SYMMETRIC)
        exact = solve_ac(loaded, Frequency([f0]))
        @test [only(node_voltage(exact, node)) for node in ("left", "right")] ≈
              coupled_y(f0; resistance=R / 2) \ [DRIVE, 0] atol=1e-12
    end
    sweep = Frequency(0.85F_ANTISYMMETRIC, 1.1F_SYMMETRIC, 12001)
    loaded_voltage = node_voltage(solve_ac(loaded, sweep), "left")
    loaded_power = abs2.(loaded_voltage)
    maxima = [k for k in 2:length(loaded_power)-1 if loaded_power[k] > loaded_power[k-1] &&
                                                    loaded_power[k] > loaded_power[k+1]]
    @test length(maxima) == 2
    @test sweep.hz[maxima] ≈ [F_ANTISYMMETRIC, F_SYMMETRIC] rtol=2e-3
    # With shunt losses, source-free modal pole frequencies differ from the
    # exact real-frequency maxima of isolated modal impedance.
    for effective_c in (C, C + 2CC)
        omega0 = inv(sqrt(L * effective_c))
        omega_damped = sqrt(omega0^2 - (1 / (R * effective_c))^2)
        @test 0 < omega_damped < omega0
        matched_50_r = inv(inv(R) + inv(50))
        @test matched_50_r * sqrt(effective_c / L) < 0.5
    end

    dc = solve_dc(circuit)
    @test node_voltage(dc, "left") == node_voltage(dc, "right") == [0]
    @test branch_current(dc, "lleft") == [1e-6]
    @test branch_current(dc, "lright") == [-1e-6]
    @test branch_current(dc, "ccouple") == [0]
    harmonic = solve_harmonics(circuit, F_SYMMETRIC, 4)
    fundamental = solve_ac(circuit, Frequency([F_SYMMETRIC]))
    for node in ("left", "right")
        @test 2node_voltage(harmonic, node)[2] ≈ only(node_voltage(fundamental, node)) atol=1e-12
        @test node_voltage(harmonic, node)[[1, 3, 4, 5]] == zeros(4)
    end
    @test branch_current(harmonic, "lleft")[1] == 1e-6
    @test branch_current(harmonic, "lright")[1] == -1e-6
    spectra = Dict("Idriveleft" => ComplexF64[1e-6, DRIVE / 2, 0, 0, 0],
                   "Idriveright" => ComplexF64[-1e-6, -DRIVE / 2, 0, 0, 0])
    odd = solve_harmonics(circuit, F_ANTISYMMETRIC, 4; source_spectra=spectra)
    @test node_voltage(odd, "left")[2] ≈ DRIVE * R / 2
    @test node_voltage(odd, "right")[2] ≈ -DRIVE * R / 2
    @test_throws CircuitSolveError HBProblem(F_SYMMETRIC, 4, circuit; nodes=["left", "right"])
end

end
