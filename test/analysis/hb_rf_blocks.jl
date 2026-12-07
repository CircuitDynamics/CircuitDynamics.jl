using Test
using LinearAlgebra
using Random
using SparseArrays
using CircuitDynamics

function rfb_diode(text; node="a", id="nonlinear.diode",
        parameters=Dict("saturation_current" => 1e-6, "thermal_voltage" => 0.1,
            "capacitance" => 1e-6, "transit_time" => 1e-4))
    registry = load_nonlinear_catalog()
    model = instantiate_model(registry, id, "xmodel"; parameters, ports=Dict("branch" => (node, "0")))
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances=[model]))
end

rfb_spectrum(h, dc, amplitude) = vcat([dc, amplitude / 2], zeros(max(h - 1, 0)))[1:(h + 1)]

# Reference nodal Newton on the pre-unification direct-DFT evaluation.
function rfb_reference_solve(problem; samples=8problem.harmonics + 1, atol=1e-13, rtol=1e-11)
    n, h = size(problem.source, 1), problem.harmonics
    x = zeros(n * (2h + 1))
    tolerance = atol + rtol * norm(hb_coordinates(problem.source), Inf)
    for _ in 1:100
        r, J = CircuitDynamics._hb_reference_evaluate(problem, x; samples)
        norm(r, Inf) <= tolerance && return hb_coefficients(x, n, h)
        step = -(J \ r)
        alpha = 1.0
        while alpha > 1e-8
            trial = x + alpha * step
            rt = try
                first(CircuitDynamics._hb_reference_evaluate(problem, trial; samples, jacobian=false))
            catch err
                err isa DomainError || rethrow()
                fill(Inf, length(x))
            end
            if norm(rt, Inf) < (1 - 1e-4alpha) * norm(r, Inf)
                x = trial
                break
            end
            alpha /= 2
        end
    end
    error("reference nodal Newton did not converge")
end

struct RFBTanh <: AbstractNonlinearDevice
    gain::Float64
    capacitance::Float64
end
CircuitDynamics.device_current(d::RFBTanh, v::Real) = d.gain * tanh(v)
CircuitDynamics.device_conductance(d::RFBTanh, v::Real) = d.gain / cosh(v)^2
CircuitDynamics.device_charge(d::RFBTanh, v::Real) = d.capacitance * tanh(v)
CircuitDynamics.device_capacitance(d::RFBTanh, v::Real) = d.capacitance / cosh(v)^2

function rfb_nodal_problem(rng, n, h; f0=1e6)
    y = zeros(ComplexF64, n, n, h + 1)
    for k in 0:h
        base = 0.02I + 0.003 .* randn(rng, n, n)
        base = (base + transpose(base)) ./ 2
        y[:, :, k + 1] = k == 0 ? base : base .+ im * k * 0.004 .* Matrix(I, n, n) .+
            im * 0.001 .* (randn(rng, n, n) |> m -> (m + transpose(m)) / 2)
    end
    source = 1e-3 .* complex.(randn(rng, n, h + 1), randn(rng, n, h + 1))
    source[:, 1] .= real.(source[:, 1])
    devices = [HBBranch(PolynomialDevice([0.0, 0.002, 0.01, 0.05];
                   charge_coefficients=[0.0, 2e-10, 0.0, 5e-11]), 1),
               HBBranch(Diode(; saturation_current=1e-9, thermal_voltage=0.05), n, 0)]
    n > 1 && push!(devices, HBBranch(RFBTanh(0.01, 1e-10), 1, 2))
    return HBProblem(f0, h, y, source; devices)
end

@testset "HB unification and RF linear blocks" begin
    rng = MersenneTwister(9090)

    @testset "Nodal HBProblem on the FFT engine: parity with the direct-DFT reference" begin
        for n in (1, 2, 4), h in (0, 1, 3, 6)
            problem = rfb_nodal_problem(rng, n, h)
            d = 2h + 1
            for samples in unique([8h + 1, 4h + 1, 2h + 1, 4h + 4, 31])
                samples >= 2h + 1 || continue
                ws = HBWorkspace(problem; samples)
                x = 0.05 .* randn(rng, n * d)
                for k in 1:h
                    x[(2k - 1) * n .+ (1:n)] .*= 1 / k
                end
                voltage = hb_coefficients(x, n, h)
                reference, matrix = CircuitDynamics._hb_reference_evaluate(problem, x; samples)
                residual = hb_coordinates(hb_residual(problem, voltage; workspace=ws))
                scale = max(norm(reference, Inf), 1e-6)
                @test norm(residual - reference, Inf) <= 1e-12 * scale
                jacobian = hb_jacobian(problem, voltage; workspace=ws)
                @test jacobian isa Matrix{Float64}
                @test norm(jacobian - matrix, Inf) <= 1e-11 * max(norm(matrix, Inf), 1)
            end
            reference = rfb_reference_solve(problem)
            unified = solve_hb(problem; atol=1e-13, rtol=1e-11)
            @test maximum(abs, unified.voltage - reference) <= 1e-9 * max(maximum(abs, reference), 1e-6)
            @test unified.samples == 8h + 1
            @test unified.jacobian ≈ last(CircuitDynamics._hb_reference_evaluate(problem, hb_coordinates(unified.voltage))) rtol=1e-10
            krylov = solve_hb(problem; solver=:krylov, atol=1e-13, rtol=1e-11)
            @test maximum(abs, krylov.voltage - reference) <= 1e-8 * max(maximum(abs, reference), 1e-6)
            threaded = solve_hb(problem; threads=3, atol=1e-13, rtol=1e-11)
            @test threaded.voltage == unified.voltage
            @test threaded.jacobian == unified.jacobian
        end
        # Nodal continuation is opt-in and returns the same branch.
        problem = rfb_nodal_problem(rng, 2, 4)
        @test solve_hb(problem; continuation=:always).voltage ≈ solve_hb(problem).voltage rtol=1e-8
        @test_throws ArgumentError solve_hb(problem; threads=0)
        @test_throws ArgumentError solve_hb(problem; solver=:dense)
    end

    # Series L to a parallel R2‖C1 to ground, as an exact 1-port callable block.
    L, C, R2 = 1e-2, 1e-6, 50.0
    rlc(f) = fill(1 / (2π * im * f * L + 1 / (1 / R2 + 2π * im * f * C)), 1, 1)
    full = rfb_diode("V1 s 0 DC 0.3 AC 1\nR1 s a 100\nL1 a b 1e-2\nC1 b 0 1e-6\nR2 b 0 50")
    reduced = rfb_diode("V1 s 0 DC 0.3 AC 1\nR1 s a 100")
    block = LinearBlock(rlc, ["a"]; name="rlc")

    @testset "LinearBlock equal to an RLC subnetwork: DC, AC and HB parity" begin
        @test block_admittance(block, 0.0) == fill(1 / R2 + 0im, 1, 1)
        op_full, op_block = solve_dc(full), solve_dc(reduced, [block])
        @test op_block.state[findfirst(==("v:a"), reduced.unknown_names)] ≈
            op_full.state[findfirst(==("v:a"), full.unknown_names)] rtol=1e-12
        fr = Frequency(collect(range(0, 5000; length=9)))
        a_full = solve_ac(full, fr; operating_point=op_full)
        a_block = solve_ac(reduced, fr; operating_point=op_block, linear_blocks=[block])
        @test maximum(abs, node_voltage(a_full, "a") - node_voltage(a_block, "a")) <= 1e-12
        @test maximum(abs, node_voltage(a_block, "a")) > 0.1
        @test node_voltage(solve_ac(reduced, fr; operating_point=:auto, linear_blocks=[block]), "a") ≈
            node_voltage(a_block, "a")
        @test_throws ArgumentError solve_ac(reduced, fr; operating_point=solve_dc(reduced), linear_blocks=[block])
        for h in (1, 5), drive in (0.05, 0.3)
            spectra(dc) = Dict("v1" => rfb_spectrum(h, dc, drive))
            p_full = NonlinearHBProblem(full, 1000.0, h; source_spectra=spectra(0.3))
            p_block = NonlinearHBProblem(reduced, 1000.0, h; source_spectra=spectra(0.3), linear_blocks=[block])
            r_full = solve_hb(p_full; operating_point=:auto, atol=1e-13, rtol=1e-11)
            for solver in (:direct, :krylov)
                r_block = solve_hb(p_block; operating_point=:auto, solver, atol=1e-13, rtol=1e-11)
                @test maximum(abs, node_voltage(r_full, "a") - node_voltage(r_block, "a")) <= 1e-9
            end
            # Engine with blocks vs the dense reference path (which adds the block terms).
            x = hb_coordinates(solve_hb(p_block; operating_point=:auto).state)
            x .+= 1e-3 .* randn(rng, length(x))
            R, J = CircuitDynamics._nl_hb_evaluate(p_block, x)
            e = CircuitDynamics._hb_engine(p_block)
            r = similar(x)
            CircuitDynamics._hb_residual!(r, e, x; jacobian=true)
            @test norm(r - R, Inf) <= 1e-12 * max(norm(R, Inf), 1)
            v, y = randn(rng, length(x)), similar(x)
            CircuitDynamics._hb_jvp!(y, e, v)
            @test norm(y - J * v, Inf) <= 1e-10 * norm(J, Inf) * norm(v, Inf)
            @test norm(CircuitDynamics._hb_assemble(e) - J, Inf) <= 1e-10 * norm(J, Inf)
            @test (@allocated CircuitDynamics._hb_jvp!(y, e, v)) == 0
            CircuitDynamics._hb_precondition_factor!(e)
            @test all(cache -> cache.factorizations == 1, e.pre_caches)
        end
        # Multi-tone with the same block.
        mt(c, blocks) = MultiToneHBProblem(c, [1000.0, 1300.0], BoxTruncation(3, 3); linear_blocks=blocks,
            source_spectra=Dict("v1" => Dict((0, 0) => 0.3, (1, 0) => 0.02, (0, 1) => 0.015)))
        m_full = solve_hb(mt(full, []); operating_point=:auto)
        m_block = solve_hb(mt(reduced, [block]); operating_point=:auto)
        @test maximum(abs, node_voltage(m_full, "a") - node_voltage(m_block, "a")) <= 1e-9
    end

    @testset "Two-port S-parameter Network and RealMultiport blocks" begin
        # LC low-pass between a and out, characterized by .port S-parameters.
        filter_text = ".port 1 a 0 50\n.port 2 out 0 50\nL1 a f1 1e-2\nR4 f1 f2 2\nC1 f2 0 2e-6\nL2 f2 f3 5e-3\nR5 f3 out 1\nR3 f2 0 200"
        f0, h = 1000.0, 7
        grid = Frequency(collect(0:h) .* f0)
        network = netlist_network(parse_netlist(filter_text), grid)
        @test nports(network) == 2
        circuit_text = "V1 s 0 DC 0.4 AC 1\nR1 s a 50\nRL out 0 80"
        netlist_full = rfb_diode(circuit_text * "\nL1 a f1 1e-2\nR4 f1 f2 2\nC1 f2 0 2e-6\nL2 f2 f3 5e-3\nR5 f3 out 1\nR3 f2 0 200")
        netlist_reduced = rfb_diode(circuit_text)
        s_block = LinearBlock(network, ["a", "out"]; name="lowpass")
        spectra = Dict("v1" => rfb_spectrum(h, 0.4, 0.6))
        r_full = solve_hb(NonlinearHBProblem(netlist_full, f0, h; source_spectra=spectra);
            operating_point=:auto, atol=1e-13, rtol=1e-11)
        r_block = solve_hb(NonlinearHBProblem(netlist_reduced, f0, h; source_spectra=spectra,
            linear_blocks=[s_block]); operating_point=:auto, atol=1e-13, rtol=1e-11)
        for node in ("a", "out")
            @test maximum(abs, node_voltage(r_full, node) - node_voltage(r_block, node)) <= 1e-8
        end
        @test abs(node_voltage(r_block, "out")[3]) > 1e-4   # rectifier harmonics pass the filter
        @test real(node_voltage(r_block, "out")[1]) > 0.05  # DC output through the inductors
        # Out-of-band harmonics and missing DC are explicit errors.
        @test_throws ArgumentError NonlinearHBProblem(netlist_reduced, f0, h + 1; linear_blocks=[s_block])
        banded = netlist_network(parse_netlist(filter_text), Frequency(collect(1:h) .* f0))
        @test_throws ArgumentError NonlinearHBProblem(netlist_reduced, f0, h;
            linear_blocks=[LinearBlock(banded, ["a", "out"])])
        held = LinearBlock(banded, ["a", "out"]; dc=:constant)
        @test block_admittance(held, 0.0) ≈ real.(block_admittance(held, f0)) rtol=1e-12
        @test_throws ArgumentError block_admittance(held, 0.5f0)
        exact_dc = LinearBlock(banded, ["a", "out"]; dc=real.(block_admittance(s_block, 0.0)))
        r_dc = solve_hb(NonlinearHBProblem(netlist_reduced, f0, h; source_spectra=spectra,
            linear_blocks=[exact_dc]); operating_point=:auto, atol=1e-13, rtol=1e-11)
        @test maximum(abs, r_dc.state - r_block.state) <= 1e-8
        @test_throws ArgumentError LinearBlock(rlc, ["a"]; dc=:constant)
        @test_throws DimensionMismatch LinearBlock(network, ["a"])
        @test_throws ArgumentError LinearBlock(network, ["a", "a"=>"a"])
        @test_throws ArgumentError LinearBlock(42, ["a"])
        @test_throws ArgumentError NonlinearHBProblem(netlist_reduced, f0, h; linear_blocks=[network])
        @test_throws ArgumentError block_admittance(LinearBlock(f -> fill(1.0im + f, 1, 1), ["a"]), 0.0)
        @test_throws ArgumentError block_admittance(LinearBlock(f -> fill(NaN, 1, 1), ["a"]), 1.0)
        @test_throws ArgumentError solve_dc(netlist_reduced, [LinearBlock(load(grid, -1), ["out"])])

        # Shunt R‖C to ground as a power-wave RealMultiport (z0 = 50).
        G, Cs, z0 = 1 / 75, 2e-6, 50.0
        a = -(1 + z0 * G) / (z0 * Cs)
        multiport = RealMultiport(ones(1, 1), fill(a, 1, 1), ones(1, 1), fill(2 / (z0 * Cs), 1, 1),
            fill(-1.0, 1, 1), [z0])
        mp_block = LinearBlock(multiport, ["out"])
        @test block_admittance(mp_block, 0.0) ≈ fill(G, 1, 1) rtol=1e-12
        @test block_admittance(mp_block, 3e3) ≈ fill(G + 2π * im * 3e3 * Cs, 1, 1) rtol=1e-12
        shunt_full = rfb_diode(circuit_text * "\nR9 out 0 75\nC9 out 0 2e-6\nL1 a f1 1e-2\nR4 f1 f2 2\nC1 f2 0 2e-6\nL2 f2 f3 5e-3\nR5 f3 out 1\nR3 f2 0 200")
        r1 = solve_hb(NonlinearHBProblem(shunt_full, f0, h; source_spectra=spectra); operating_point=:auto,
            atol=1e-13, rtol=1e-11)
        r2 = solve_hb(NonlinearHBProblem(netlist_reduced, f0, h; source_spectra=spectra,
            linear_blocks=[s_block, mp_block]); operating_point=:auto, atol=1e-13, rtol=1e-11)
        @test maximum(abs, node_voltage(r1, "out") - node_voltage(r2, "out")) <= 1e-8
    end

    @testset "Diode mixer into a vector-fitted S-parameter filter" begin
        filter_text = ".port 1 a 0 50\n.port 2 out 0 50\nL1 a f1 1e-2\nR4 f1 f2 2\nC1 f2 0 2e-6\nL2 f2 f3 5e-3\nR5 f3 out 1\nR3 f2 0 200"
        sweep = Frequency(collect(range(0, 20e3; length=397)))   # mixing products fall between samples
        measured = netlist_network(parse_netlist(filter_text), sweep)
        model = vector_fit(measured; poles=6)
        @test model.passive === true
        @test model.rms_error < 1e-6
        @test isreal(block_admittance(LinearBlock(model, ["a", "out"]), 0.0))
        circuit_text = "V1 s m DC 0.4\nV2 m 0 DC 0\nR1 s a 50\nRL out 0 80"
        full = rfb_diode(circuit_text * "\nL1 a f1 1e-2\nR4 f1 f2 2\nC1 f2 0 2e-6\nL2 f2 f3 5e-3\nR5 f3 out 1\nR3 f2 0 200")
        reduced = rfb_diode(circuit_text)
        tones = [1000.0, 1150.0]
        spectra = Dict("v1" => Dict((0, 0) => 0.4, (1, 0) => 0.2), "v2" => Dict((0, 1) => 0.05))
        mixer(c, blocks) = solve_hb(MultiToneHBProblem(c, tones, DiamondTruncation(4); source_spectra=spectra,
            linear_blocks=blocks); operating_point=:auto, atol=1e-13, rtol=1e-11)
        r_full = mixer(full, [])
        r_table = mixer(reduced, [LinearBlock(measured, ["a", "out"])])
        r_fit = mixer(reduced, [LinearBlock(model, ["a", "out"])])
        p = r_full.problem
        out_full = node_voltage(r_full, "out")
        @test abs(out_full[mixing_index(p, (-1, 1))]) > 1e-4   # IF at f2 - f1
        scale = maximum(abs, out_full)
        # The interpolated table is first-order accurate between samples; the fit is causal and exact-form.
        @test maximum(abs, node_voltage(r_table, "out") - out_full) <= 1e-3 * scale
        @test maximum(abs, node_voltage(r_fit, "out") - out_full) <= 2e-6 * scale
    end

    @testset "Harmonic-count continuation, warm starts and the Krylov singularity check" begin
        c = rfb_diode("V1 s 0 DC 0 AC 1\nR1 s a 1"; parameters=Dict("saturation_current" => 1e-6,
            "thermal_voltage" => 0.1, "capacitance" => 1e-9, "transit_time" => 1e-7))
        h = 12
        problem = NonlinearHBProblem(c, 1e6, h; source_spectra=Dict("v1" => rfb_spectrum(h, 0.0, 4.0)))
        op = solve_dc(c)
        direct = solve_hb(problem; operating_point=op, atol=1e-12, rtol=1e-10)
        staged = solve_hb(problem; operating_point=op, harmonic_steps=:auto, atol=1e-12, rtol=1e-10)
        @test staged.state ≈ direct.state rtol=1e-8 atol=1e-12
        explicit = solve_hb(problem; operating_point=op, harmonic_steps=[2, 6], atol=1e-12, rtol=1e-10)
        @test explicit.state ≈ direct.state rtol=1e-8 atol=1e-12
        small = solve_hb(NonlinearHBProblem(c, 1e6, 4; source_spectra=Dict("v1" => rfb_spectrum(4, 0.0, 4.0)));
            operating_point=op)
        warm = solve_hb(problem; initial=small, atol=1e-12, rtol=1e-10)
        @test warm.state ≈ direct.state rtol=1e-8 atol=1e-12
        @test_throws ArgumentError solve_hb(problem; operating_point=op, harmonic_steps=[6, 2])
        @test_throws ArgumentError solve_hb(problem; operating_point=op, harmonic_steps=[h])
        @test_throws ArgumentError solve_hb(problem; initial=small, harmonic_steps=:auto)
        @test_throws DimensionMismatch solve_hb(problem; initial=zeros(ComplexF64, 2, h + 2))
        # Krylov-sized check path (direct_limit=1 forces it) accepts a regular Jacobian.
        krylov = solve_hb(problem; operating_point=op, solver=:krylov, direct_limit=1, atol=1e-12, rtol=1e-10)
        @test krylov.state ≈ direct.state rtol=1e-7 atol=1e-10
        # A Jacobian singular at harmonic 2 is rejected by the cheap check.
        y = zeros(ComplexF64, 2, 2, 4)
        for k in (0, 1, 3)
            y[:, :, k + 1] = [0.02 -0.01; -0.01 0.02] + im * k * 0.01I
        end
        singular = HBProblem(1e3, 3, y, zeros(ComplexF64, 2, 4); devices=[HBBranch(PolynomialDevice([0.0, 0.0, 1.0]), 1)])
        ws = CircuitDynamics._hb_workspace(singular, nothing)
        x = zeros(2 * 7)
        CircuitDynamics._hb_residual!(similar(x), ws.engine, x; jacobian=true)
        run = (; iterations=0, residual_norm=0.0, linear=CircuitDynamics._HBLinearSolver(:krylov))
        error = try
            CircuitDynamics._hb_krylov_singularity_check!(ws.engine, run)
            nothing
        catch err
            err
        end
        @test error isa NonlinearConvergenceError && error.reason == :singular
        regular = HBProblem(1e3, 3, fill(0.02 + 0.0im, 1, 1, 4), zeros(ComplexF64, 1, 4))
        ws = CircuitDynamics._hb_workspace(regular, nothing)
        CircuitDynamics._hb_residual!(zeros(7), ws.engine, zeros(7); jacobian=true)
        @test CircuitDynamics._hb_krylov_singularity_check!(ws.engine, run) === nothing
    end

    @testset "Threaded per-sample evaluation is deterministic" begin
        c = rfb_diode("V1 s 0 DC 0.2\nR1 s a 100")
        h = 9
        problem = NonlinearHBProblem(c, 1000.0, h; source_spectra=Dict("v1" => rfb_spectrum(h, 0.2, 0.1)))
        serial = solve_hb(problem; operating_point=:auto, threads=false)
        for threads in (2, 5, true)
            e = CircuitDynamics._hb_engine(problem; threads)
            @test e.nthreads == min(threads === true ? Threads.nthreads() : threads, problem.samples)
            threaded = solve_hb(problem; operating_point=:auto, threads, solver=:krylov)
            reference = solve_hb(problem; operating_point=:auto, threads=false, solver=:krylov)
            @test threaded.state == reference.state
            @test solve_hb(problem; operating_point=:auto, threads).state == serial.state
        end
        e1, e4 = CircuitDynamics._hb_engine(problem; threads=false), CircuitDynamics._hb_engine(problem; threads=4)
        x = hb_coordinates(serial.state) .+ 1e-3 .* randn(rng, length(hb_coordinates(serial.state)))
        r1, r4 = similar(x), similar(x)
        CircuitDynamics._hb_residual!(r1, e1, x; jacobian=true)
        CircuitDynamics._hb_residual!(r4, e4, x; jacobian=true)
        @test r1 == r4 && e1.DQ == e4.DQ && e1.DF == e4.DF
        CircuitDynamics._hb_precondition_factor!(e4)
        @test all(cache -> cache.factorizations == 1, e4.pre_caches)
        # Device errors inside worker chunks surface unwrapped (Newton relies on DomainError).
        @test_throws DomainError CircuitDynamics._hb_residual!(r4, e4, fill(1e3, length(x)))
        @test CircuitDynamics._hb_thread_count(:auto, 10, 10) == 1
        @test_throws ArgumentError CircuitDynamics._hb_thread_count(:sometimes, 10, 10)
    end
end
