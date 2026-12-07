include(joinpath(@__DIR__, "..", "fixtures", "model_scenes.jl"))

@testset "Canonical model circuits: RF realization, energy and shared analyses" begin
    @testset "Unilateral low-pass amplifier, supply and explicit loads" begin
        gain, pole = 3.0, 2pi*2e6
        scene = catalog_rf_scene("rf.amplifier.lowpass"; parameters=Dict("gain"=>gain, "pole"=>pole),
            offsets=[2.0, 0.0])
        c, instance = scene.circuit, scene.instance
        frequency = Frequency([0, 1e6, 2e6, 4e6])
        scattering = model_scattering(instance, frequency)
        @test size(scattering) == (2, 2, 4)
        for (k, f) in enumerate(frequency.hz)
            @test scattering[2, 1, k] ≈ gain*pole/(pole+2pi*im*f)
            @test scattering[1, 1, k] == 0
            @test scattering[1, 2, k] == 0
            @test scattering[2, 2, k] == 0
        end
        ac = solve_ac(c, frequency)
        @test ac.convention == :peak
        @test node_voltage(ac, "p2") ≈ [gain*pole/(pole+2pi*im*f) for f in frequency.hz]
        @test model_fd_residual(ac) < 1e-9
        @test only(c.poles) ≈ -pole
        @test c.stationarity == :stable
        @test length(c.storage_names) == 1
        @test c.storage_names == ["xdevice.z1"]
        @test c.storage_units == [:sqrt_watt]
        @test c.unknown_kinds[end] == :model_state
        @test c.unknown_names[end] == "xdevice.z1"
        @test c.K != transpose(c.K)
        @test model_power(ac, "xdevice").average === nothing
        dc = solve_dc(c)
        @test node_voltage(dc, "p2")[1] ≈ gain
        power = model_power(dc, "xdevice")
        @test power.rf[1] < 0
        @test power.reservoir == "test_supply"
        @test power.supply[1] ≈ (gain^2-1)/50
        @test power.dissipation[1] ≈ 0 atol=1e-14
        @test power.rf[1] + power.supply[1] ≈ 0 atol=1e-14
        @test_throws ArgumentError model_noise(instance)
        @test_throws ArgumentError instantiate_model(scene.registry, "rf.amplifier.lowpass", "xamp";
            ports=Dict("input"=>("in","0"),"output"=>("out","0")))
        times = collect(range(0, 8/pole; length=401))
        trace = solve_transient(c, times; initial=Dict("xdevice.z1"=>0.0))
        @test node_voltage(trace, "p2") ≈ gain .* (1 .- exp.(-pole .* times)) rtol=2e-4 atol=1e-6
        @test model_td_residual(trace) < 1e-9
        @test maximum(abs, trace.energy_balance) < 1e-16
        @test all(>=(0), trace.stored_energy)
        td_power = model_power(trace, "xdevice")
        @test td_power.supply ≈ fill((gain^2-1)/50, length(times))
        @test minimum(td_power.dissipation) >= -1e-14
        @test branch_current(trace, "v1") ≈ -model_waves(trace, "xdevice", "input").current
        @test model_state(trace, "xdevice")[1, 1] ≈ 0
        equilibrium = solve_transient(c, [0, 1e-8])
        @test node_voltage(equilibrium, "p2") ≈ [gain, gain]
        loaded = catalog_rf_scene("rf.amplifier.lowpass"; parameters=Dict("gain"=>gain, "pole"=>pole),
            resistances=[50.0, 100.0], offsets=[2.0, 0.0])
        @test node_voltage(solve_dc(loaded.circuit), "p2")[1] ≈ 4gain/3
        @test loaded.circuit.netlist.elements[4].value == 100
        scene.instance.implementation.C .= 0
        scene.assembly.instances[1].implementation.A .= 0
        scene.assembly.base.elements[1] = NetlistElement("v1", :V, "d1", "0"; ac=99)
        @test node_voltage(solve_dc(c), "p2")[1] ≈ gain
        @test c.blocks[1].instance.implementation.C[2, 1] == gain
    end

    @testset "Real circulation directions and guaranteed passive power" begin
        P = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
        frequency = Frequency([0, 1e6, 3e6])
        for id in ("rf.circulator", "rf.circulator.lowpass")
            for input in 1:3
                amplitudes = zeros(3); amplitudes[input] = 2
                scene = catalog_rf_scene(id; amplitudes)
                c, model = scene.circuit, scene.instance.implementation
                scattering = model_scattering(scene.instance, frequency)
                result = solve_ac(c, frequency)
                for (k, f) in enumerate(frequency.hz)
                    factor = id == "rf.circulator" ? 1.0 :
                        scene.instance.parameters["amplitude"] * scene.instance.parameters["pole"] /
                            (scene.instance.parameters["pole"] + 2pi*im*f)
                    @test scattering[:, :, k] ≈ factor .* P
                    for output in 1:3
                        waves = model_waves(result, "xdevice", "p$output")
                        @test waves.outgoing[k] ≈ factor * P[output, input] / sqrt(50) atol=1e-12
                        @test waves.incoming[k] ≈ (output == input ? 1/sqrt(50) : 0) atol=1e-12
                    end
                end
                @test model_fd_residual(result) < 1e-9
                powers = model_power(result, "xdevice")
                @test minimum(powers.rf) >= -1e-14
                @test powers.supply == zeros(3)
                @test minimum(powers.dissipation) >= -1e-14
                if id == "rf.circulator"
                    @test isempty(c.poles)
                    @test count(==(:model_state), c.unknown_kinds) == 0
                    @test iszero(c.E)
                    @test powers.rf ≈ zeros(3) atol=1e-14
                    @test model.D != transpose(model.D)
                    @test det(Matrix{Float64}(I, 3, 3) - model.D) == 0
                else
                    @test length(c.poles) == 3
                    @test all(p -> p ≈ -scene.instance.parameters["pole"], c.poles)
                end
            end
        end
        terminated = catalog_rf_scene("rf.circulator"; resistances=[50.0, 100.0, 50.0])
        result = solve_ac(terminated.circuit, Frequency([1e6]))
        p1 = model_waves(result, "xdevice", "p1")
        p2 = model_waves(result, "xdevice", "p2")
        p3 = model_waves(result, "xdevice", "p3")
        @test p2.outgoing[1] ≈ p1.incoming[1]
        @test p2.incoming[1] ≈ p2.outgoing[1]/3
        @test p3.outgoing[1] ≈ p2.incoming[1]
        @test p1.outgoing[1] ≈ 0 atol=1e-14
        @test model_power(result, "xdevice").rf[1] ≈ 0 atol=1e-14
    end

    @testset "Attenuator, exact ideal thru and zero-state constraints" begin
        for amplitude in (0.0, 0.4, 1.0)
            scene = catalog_rf_scene("rf.attenuator"; parameters=Dict("amplitude"=>amplitude), offsets=[2.0, 0.0])
            c = scene.circuit
            @test node_voltage(solve_dc(c), "p2")[1] ≈ amplitude
            @test iszero(c.E)
            @test isempty(c.poles)
            @test isempty(c.blocks[1].states)
            @test length(c.netlist.elements) == 4
            @test [e.name for e in c.netlist.elements] == ["v1","r1","v2","r2"]
            trace = solve_transient(c, [0, 1e-8]; initial=Dict())
            @test node_voltage(trace, "p2") ≈ fill(amplitude, 2)
            @test model_td_residual(trace) < 1e-12
            @test maximum(abs, trace.energy_balance) < 1e-16
            if amplitude == 1
                D = scene.instance.implementation.D
                @test det(Matrix{Float64}(I, 2, 2)-D) == 0
                @test det(Matrix{Float64}(I, 2, 2)+D) == 0
                @test scene.instance.implementation.energy == :lossless
            end
        end
    end

    @testset "Settled TD Fourier coefficients from the same AC/HB model" begin
        f0, pole = 1e6, 2pi*3e6
        for id in ("rf.amplifier.lowpass", "rf.circulator.lowpass", "rf.circulator")
            p = id == "rf.amplifier.lowpass" ? 2 : 3
            amplitudes, phases, offsets = [2.0, 0.7, 1.1][1:p], [0.3, -0.8, 1.2][1:p], [0.1, -0.2, 0.3][1:p]
            parameters = id == "rf.circulator" ? Dict() : Dict("pole"=>pole)
            scene = catalog_rf_scene(id; parameters, amplitudes, phases, offsets)
            c = scene.circuit
            ac, hb, dc = solve_ac(c, Frequency([f0])), solve_harmonics(c, f0, 3), solve_dc(c)
            @test hb.state[:, 2] ≈ ac.state[:, 1]/2
            @test hb.state[:, 1] ≈ dc.state[:, 1]
            @test hb.state[:, 3:4] ≈ zeros(ComplexF64, size(c.K, 1), 2)
            @test model_fd_residual(hb) < 1e-9
            laws = Dict("v$j"=>SinusoidalSource(amplitudes[j], f0; phase=phases[j], offset=offsets[j]) for j in 1:p)
            errors = Float64[]
            for points in (64, 128)
                times = collect(0:(12points)) ./ (points*f0)
                td = solve_transient(c, times; waveforms=laws, initial=Dict())
                sample_indices = (4points+1):(12points)
                coefficients = td.state[:, sample_indices] *
                    exp.(-2pi*im*f0 .* td.time[sample_indices]) ./ length(sample_indices)
                mean_state = vec(sum(td.state[:, sample_indices]; dims=2)) ./ length(sample_indices)
                error = maximum(abs, coefficients - hb.state[:, 2])
                push!(errors, error)
                @test error < 1e-3
                @test mean_state ≈ real.(dc.state[:, 1]) atol=1e-9
                @test model_td_residual(td) < 1e-8
                @test maximum(abs, td.energy_balance) < 1e-15
                @test all(isfinite, td.derivative)
                @test model_power(hb, "xdevice").average ≈ sum(model_power(hb, "xdevice").rf)
            end
            id == "rf.circulator" || @test errors[2] < errors[1]/3.5
            println("MODEL_TD_HB_ERROR ", id, " coarse=", errors[1], " fine=", errors[2])
        end
    end
end
