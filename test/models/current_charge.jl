function cc_assembly(model; reversed=false, text="V1 s 0 DC 0.2 AC 0.01\nR1 s a 100")
    registry = ModelRegistry()
    register_model!(registry, ModelDefinition("test.current_charge", 1, p->model;
        description="Authored current and charge law", ports=[ModelPort("branch", "p", "n")],
        capabilities=[:dc, :ac, :td, :hb], validity="Positive odd polynomial charge",
        energy=model.energy))
    instance = instantiate_model(registry, "test.current_charge", "xcap";
        ports=Dict("branch" => (reversed ? ("0", "a") : ("a", "0"))))
    return ModelAssembly(registry, parse_netlist(text); instances=[instance])
end

function cc_fd(model, v)
    y = [v, 0.003]
    exact = constitutive_values(model, y)
    for j in 1:2
        h = 1e-6*max(abs(y[j]), 0.1)
        yp, ym = copy(y), copy(y)
        yp[j] += h; ym[j] -= h
        p, m = constitutive_values(model, yp), constitutive_values(model, ym)
        @test (p.q-m.q)/(2h) ≈ exact.dq[:, j] rtol=1e-8 atol=1e-15
        @test (p.f-m.f)/(2h) ≈ exact.df[:, j] rtol=1e-8 atol=1e-10
    end

    h = 1e-6
    @test (constitutive_energy(model, [v+h, 0])-constitutive_energy(model, [v-h, 0]))/(2h) ≈
        v*exact.dq[1, 1] rtol=1e-8 atol=1e-15
end

function cc_global_fd(circuit, state)
    exact = nonlinear_values(circuit, state)
    for j in eachindex(state)
        h = 1e-6*max(abs(state[j]), circuit.state_scales[j])
        xp, xm = copy(state), copy(state)
        xp[j] += h; xm[j] -= h
        p, m = nonlinear_values(circuit, xp), nonlinear_values(circuit, xm)
        @test (p.q-m.q)/(2h) ≈ exact.dq[:, j] rtol=2e-8 atol=1e-13
        @test (p.f-m.f)/(2h) ≈ exact.df[:, j] rtol=2e-8 atol=1e-10
    end
end

@testset "Compiled higher-level current and charge laws" begin
    @testset "Supported subset, units, coefficients, derivatives" begin
        C, alpha, G = 1e-6, 2e-5, 0.002
        charge_coefficients = [0.0, C, 0.0, alpha/3]
        law = CurrentChargeLaw(current=VoltagePolynomial(:current, [0, SIValue(G, :ampere)]),
            charge=VoltagePolynomial(:charge, charge_coefficients))
        model = compile_current_charge(law)
        charge_coefficients[2] = 9.0
        @test law.charge.coefficients[2] == C
        @test model.kernel.law === law
        @test model.energy == :passive
        for v in (-0.3, 0.0, 0.3)
            values = current_charge_values(model, v)
            @test values.charge ≈ C*v+alpha*v^3/3
            @test values.capacitance ≈ C+alpha*v^2
            @test values.current ≈ G*v
            @test values.conductance == G
            @test values.energy ≈ C*v^2/2+alpha*v^4/4
            @test values.dissipation ≈ G*v^2
            @test constitutive_values(model, [v, G*v]).f == [0.0]
            cc_fd(model, v)
        end
        normalized = compile_current_charge(CurrentChargeLaw(
            current=VoltagePolynomial(:current, [0, G*0.2]; voltage_scale=SIValue(0.2, :volt)),
            charge=VoltagePolynomial(:charge, [0, C*0.2, 0, alpha*0.2^3/3];
                voltage_scale=SIValue(0.2, :volt))))
        @test collect(Tuple(current_charge_values(normalized, 0.3))) ≈ collect(Tuple(current_charge_values(model, 0.3)))
        @test CircuitDynamics._is_affine_current_charge(LossyCapacitor(capacitance=C, conductance=G))
        @test !CircuitDynamics._is_affine_current_charge(model)
        @test NonlinearCapacitor(capacitance=C, cubic=alpha).kernel isa CircuitDynamics._CurrentChargeKernel
        @test current_charge_values(NonlinearCapacitor(capacitance=C, cubic=alpha), 0.3).charge ≈ C*0.3+alpha*0.3^3/3
        @test NonlinearCapacitor(capacitance=C, cubic=alpha).energy == :lossless
        @test current_charge_values(NonlinearCapacitor(capacitance=C, cubic=alpha, conductance=G), 0.3).dissipation ≈ G*0.3^2
        @test_throws ArgumentError VoltagePolynomial(:flux, [0, 1])
        @test_throws ArgumentError VoltagePolynomial(:charge, [0, SIValue(1, :farad)])
        @test_throws ArgumentError VoltagePolynomial(:charge, [0, 1]; voltage_scale=SIValue(1, :ampere))
        @test_throws ArgumentError VoltagePolynomial(:charge, [0, 1]; voltage_scale=0)
        @test_throws ArgumentError VoltagePolynomial(:charge, [0, 0])
        @test_throws ArgumentError VoltagePolynomial(:charge, [1, 1])
        @test_throws ArgumentError VoltagePolynomial(:charge, [0, 1, 1])
        @test_throws ArgumentError VoltagePolynomial(:current, [0, -1])
        @test_throws ArgumentError VoltagePolynomial(:current, (0, true))
        @test_throws ArgumentError VoltagePolynomial(:charge, zeros(18))
        @test_throws ArgumentError VoltagePolynomial(:charge, [0, Inf])
        @test_throws ArgumentError VoltagePolynomial(:charge, :(v+v^3))
        @test_throws ArgumentError CurrentChargeLaw(charge=v->v)
        @test_throws ArgumentError CurrentChargeLaw(charge=law.current)
        @test_throws ArgumentError compile_current_charge(CurrentChargeLaw(
            charge=VoltagePolynomial(:charge, [0, 1e308]; voltage_scale=1e-308)))
        @test_throws DomainError current_charge_values(model, 1e200)
        @test_throws ArgumentError current_charge_values(model, NaN)
        @test_throws ArgumentError LossyCapacitor(capacitance=0)
        @test_throws ArgumentError LossyCapacitor(conductance=-1)
    end

    @testset "Lossy parallel RC equivalence, original residual, orientation" begin
        C, G, R, bias, amplitude, f0 = 1e-6, 0.002, 100.0, 0.2, 0.01, 1000.0
        assembly = cc_assembly(LossyCapacitor(capacitance=C, conductance=G))
        circuit = compile_models(assembly)
        reference = compile_netlist(parse_netlist("V1 s 0 DC 0.2 AC 0.01\nR1 s a 100\nRleak a 0 500\nC1 a 0 1u"))
        op, rop = solve_dc(circuit), solve_dc(reference)
        cc_global_fd(circuit, op.state)
        expected = bias/(1+R*G)
        @test node_voltage(op, "a") ≈ expected
        @test branch_current(op, "xcap") ≈ G*expected
        frequencies = Frequency([0.0, 100.0, f0, 5000.0])
        ac = solve_ac(circuit, frequencies; operating_point=op)
        rac = solve_ac(reference, frequencies)
        @test node_voltage(ac, "a") ≈ node_voltage(rac, "a") rtol=2e-13
        @test branch_current(ac, "xcap") ≈ (G .+ 2pi*im.*frequencies.hz.*C).*node_voltage(ac, "a")
        @test node_voltage(ac, "a") ≈ amplitude./(1+R*G .+ 2pi*im.*frequencies.hz.*R*C)
        h = 3
        spectra = Dict("v1" => ComplexF64[bias, amplitude/2, 0.0, 0.0])
        hb = solve_hb(NonlinearHBProblem(circuit, f0, h; source_spectra=spectra); operating_point=op)
        rhb = solve_harmonics(reference, f0, h; source_spectra=spectra)
        @test node_voltage(hb, "a") ≈ node_voltage(rhb, "a") rtol=2e-12 atol=1e-15
        @test 2node_voltage(hb, "a")[2] ≈ node_voltage(ac, "a")[3]
        @test norm(nonlinear_residual(circuit, op.state, zeros(length(op.state)),
            circuit.source_stamps["v1"]*bias), Inf) < 1e-14
        init = initialize_nonlinear(circuit; initial=Dict("xcap.voltage"=>0.0))
        @test branch_current(solve_dc(compile_models(cc_assembly(
            LossyCapacitor(capacitance=C, conductance=G); reversed=true))), "xcap") ≈ -G*expected
        @test norm(nonlinear_residual(circuit, init.state, init.derivative,
            circuit.source_stamps["v1"]*bias), Inf) < 1e-12
        t = collect(range(0, 1e-3; length=81))
        td = solve_transient(circuit, t; initial=Dict("xcap.voltage"=>0.0), maxstep=1e-6, adaptive=false)
        rtd = solve_transient(reference, t; initial=Dict("c1"=>0.0), maxstep=1e-6)
        @test node_voltage(td, "a") ≈ node_voltage(rtd, "a") rtol=1e-10 atol=1e-12
        exact = expected.*(1 .- exp.(-(G+1/R).*t/C))
        @test norm(node_voltage(td, "a")-exact, Inf) < 1e-6
        @test td.stored_energy ≈ C .* node_voltage(td, "a").^2 ./ 2
        @test maximum(abs, td.energy_balance) < 2e-12
        assembly.instances[1].parameters["ignored_after_compile"] = 123.0
        assembly.instances[1].implementation.coordinates[1] =
            ConstitutiveQuantity("mutated_voltage", :voltage, :volt)
        empty!(assembly.registry.definitions)
        @test node_voltage(solve_dc(circuit), "a") ≈ expected
        @test circuit.instances[1].parameters == Dict{String,Float64}()
        @test circuit.instances[1].implementation.coordinates[1].name == "voltage"
        block = only(circuit.blocks)
        @test circuit.E[only(block.rows), :] ≈ C.*block.map[1, :]
        @test circuit.K[only(block.rows), :] ≈ G.*block.map[1, :] .- block.map[2, :]
    end

    @testset "Generic quintic authoring and nonlinear DC/AC/TD/HB" begin
        C, alpha, G, bias, f0 = 1e-6, 2e-5, 0.002, 0.1, 1000.0
        arbitrary = compile_current_charge(CurrentChargeLaw(
            charge=VoltagePolynomial(:charge, [0, C, 0, alpha/3, 0, 1e-6]),
            current=VoltagePolynomial(:current, [0, G, 0, 0.001])))
        cc_fd(arbitrary, 0.25)
        @test solve_dc(compile_models(cc_assembly(arbitrary))) isa NonlinearOperatingPoint
        model = NonlinearCapacitor(capacitance=C, cubic=alpha, conductance=G)
        circuit = compile_models(cc_assembly(model; text="V1 s 0 DC 0.1\nR1 s a 100"))
        old = BranchConstitutive(model.coordinates, model.rows, model.storage_rows, [1],
            y->([C*y[1]+alpha*y[1]^3/3], [G*y[1]-y[2]],
                reshape([C+alpha*y[1]^2, 0.0], 1, 2), reshape([G, -1.0], 1, 2));
            energy_kernel=y->C*y[1]^2/2+alpha*y[1]^4/4,
            loss_kernel=y->G*y[1]^2, energy=:passive)
        reference = compile_models(cc_assembly(old; text="V1 s 0 DC 0.1\nR1 s a 100"))
        op, rop = solve_dc(circuit), solve_dc(reference)
        cc_global_fd(circuit, op.state)
        @test op.state ≈ rop.state
        v0 = node_voltage(op, "a")
        ac = solve_ac(circuit, f0; operating_point=op, sources=Dict("v1"=>1.0))
        @test only(node_voltage(ac, "a")) ≈ 1/(1+100G+2pi*im*f0*100*(C+alpha*v0^2))
        @test node_voltage(ac, "a") ≈ node_voltage(solve_ac(reference, f0;
            operating_point=rop, sources=Dict("v1"=>1.0)), "a")
        amplitude, h = 0.3, 15
        spectra = Dict("v1"=>vcat([bias, amplitude/2], zeros(h-1)))
        hb = solve_hb(NonlinearHBProblem(circuit, f0, h; source_spectra=spectra); operating_point=op)
        rhb = solve_hb(NonlinearHBProblem(reference, f0, h; source_spectra=spectra); operating_point=rop)
        @test hb.state ≈ rhb.state rtol=2e-11 atol=1e-14
        hb_more = solve_hb(NonlinearHBProblem(circuit, f0, 19;
            source_spectra=Dict("v1"=>vcat([bias, amplitude/2], zeros(18)))); operating_point=op)
        t = collect(range(0, 8/f0; length=8*96+1))
        law = Dict("v1"=>SinusoidalSource(amplitude, f0; offset=bias))
        coarse = solve_transient(circuit, t; waveforms=law, maxstep=1/(192*f0))
        fine = solve_transient(circuit, t; waveforms=law, maxstep=1/(768*f0))
        final = length(t)-95:length(t)
        row = findfirst(==("v:a"), circuit.unknown_names)
        periodic = hb_waveform(hb_more, t[final])[row, :]
        coarse_error = norm(node_voltage(coarse, "a")[final]-periodic, Inf)
        fine_error = norm(node_voltage(fine, "a")[final]-periodic, Inf)
        @test fine_error < coarse_error/5
        @test fine_error < 2e-6
        @test norm(hb_waveform(hb, t[final])[row, :]-periodic, Inf) < 2e-6
        @test maximum(abs, fine.energy_balance) < 1e-10
    end

    @testset "Catalog parameter bounds and unit contracts" begin
        registry = load_model_catalog()
        @test ("electrical.lossy_capacitor", 1) in model_ids(registry)
        @test length(model_ids(registry)) == 13+8   # + SPICE N-terminal devices
        definition = registry.definitions[("electrical.lossy_capacitor", 1)]
        @test definition.capabilities == [:dc, :ac, :td, :hb]
        @test definition.noise == :unsupported
        @test definition.energy == :passive
        instance = instantiate_model(registry, "electrical.lossy_capacitor", "xloss";
            parameters=Dict("capacitance"=>SIValue(1e-6, :farad), "conductance"=>SIValue(0.002, :siemens)),
            ports=Dict("branch"=>("a", "0")))
        @test instance.implementation.kernel isa CircuitDynamics._CurrentChargeKernel
        @test_throws ArgumentError instantiate_model(registry, "electrical.lossy_capacitor", "xloss";
            parameters=Dict("conductance"=>SIValue(1, :ohm)), ports=Dict("branch"=>("a", "0")))
        @test_throws ArgumentError instantiate_model(registry, "electrical.lossy_capacitor", "xloss";
            parameters=Dict("conductance"=>-1), ports=Dict("branch"=>("a", "0")))
    end
end
