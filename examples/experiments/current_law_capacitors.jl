using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "circuits", "current_law_capacitors.jl"))
using .CurrentLawCapacitorCircuits

function cc_benchmark(label, operation; repetitions=5)
    initial = @timed operation()
    operation()
    samples = NamedTuple[]
    for _ in 1:repetitions
        GC.gc()
        sample = @timed operation()
        push!(samples, (; seconds=sample.time, bytes=sample.bytes, gc_seconds=sample.gctime,
            jit_seconds=hasproperty(sample, :compile_time) ? sample.compile_time : NaN))
    end
    times, bytes = sort([s.seconds for s in samples]), sort([s.bytes for s in samples])
    middle = (repetitions+1)÷2
    result = (; label, first_seconds=initial.time, first_bytes=initial.bytes,
        first_jit_seconds=hasproperty(initial, :compile_time) ? initial.compile_time : NaN,
        first_recompile_seconds=hasproperty(initial, :recompile_time) ? initial.recompile_time : NaN,
        median_seconds=times[middle], best_seconds=first(times),
        median_bytes=bytes[middle], best_bytes=first(bytes), repetitions, samples)
    @printf("%-34s first %.6f s/%d B (JIT %.6f s); warm median %.6f s/%d B; best %.6f s/%d B (%d samples)\n",
        label, result.first_seconds, result.first_bytes, result.first_jit_seconds, result.median_seconds,
        result.median_bytes, result.best_seconds, result.best_bytes, repetitions)
    return result, initial.value
end

"""
Execute authored laws → reusable descriptor → DC/biased AC/independent TD/HB.
With an output directory, write CSV plot data and complete timing/allocation
samples. No optional packages are required. Linear and nonlinear references
have the same physical R/C/leakage/source values; native linear TD is optimized,
while current-law TD deliberately reuses the generic residual/Newton solver.
"""
function current_law_capacitors(output=nothing; topology=:rc, repetitions=5)
    isodd(repetitions) && repetitions >= 3 || throw(ArgumentError("use an odd number of repetitions >=3"))
    output === nothing || mkpath(output)
    C, alpha, G, bias, amplitude, f0 = 1e-6, 2e-5, 0.002, 0.1, 0.2, 1000.0
    ac_amplitude = 1.0
    h, cycles = 11, 8
    frequencies = Frequency(10.0 .^ collect(range(1, 5; length=81)))
    times = collect(range(0, cycles/f0; length=cycles*96+1))
    waveform = Dict("v1"=>SinusoidalSource(amplitude, f0; offset=bias))
    spectra = Dict("v1"=>vcat([bias, amplitude/2], zeros(h-1)))
    metrics = NamedTuple[]
    solver_statistics = NamedTuple[]
    results = Dict{String,Any}()
    println("i = I(v) + dQ(v)/dt; Q=C*v+alpha*v^3/3; I=G*v (parallel leakage).")
    println("Polynomial coefficients/derivatives compile once; affine descriptor specialization is checked below.")
    topology == :rlc && println("RLC topology: L*di_series/dt + R*i_series + v = vs; i_series = G*v + dQ(v)/dt.")
    println("First columns are first-in-process calls (include JIT), not guaranteed cold-package compilation.")
    println("Warm AC/HB reuse the compiled circuit and DC point; HB includes problem construction; TD includes initialization.")
    println("Both references use 1 V peak AC; TD/HB explicitly use 0.2 V peak, 0.1 V offset.")
    for (tag, cubic) in (("lossy", 0.0), ("nonlinear", alpha))
        assembly_make = ()->CurrentLawCapacitorCircuits.current_law_assembly(
            CurrentLawCapacitorCircuits.authored_capacitor(; capacitance=C, cubic, conductance=G);
            topology, bias, amplitude=ac_amplitude)
        reference_assembly_make = tag == "lossy" ?
            ()->CurrentLawCapacitorCircuits.primitive_leakage_reference(;
                topology, bias, amplitude=ac_amplitude, capacitance=C, conductance=G) :
            ()->CurrentLawCapacitorCircuits.nonlinear_catalog_reference(;
                topology, bias, amplitude=ac_amplitude, capacitance=C, cubic, conductance=G)
        make = ()->compile_models(assembly_make())
        reference_compile = tag == "lossy" ? compile_netlist : compile_models
        reference_make = ()->reference_compile(reference_assembly_make())
        metric, circuit = cc_benchmark("$tag author+compile", make; repetitions)
        push!(metrics, metric)
        block = only(circuit.blocks)
        affine = CircuitDynamics._is_affine_current_charge(block.instance.implementation)
        cached = false
        if affine
            dq, df = CircuitDynamics._current_charge_affine_matrices(block.instance.implementation)
            cached = circuit.E[block.rows, :] ≈ dq*block.map &&
                circuit.K[block.rows, :] ≈ df*block.map
            @assert cached "Affine current/charge coefficients were not cached in the circuit descriptor"
        end
        lowering = (; affine_law=affine, affine_cached=cached,
            kernel=string(typeof(block.instance.implementation.kernel)))
        println("$tag actual numerical lowering: $lowering")
        metric, reference = cc_benchmark("$tag reference build+compile", reference_make; repetitions)
        push!(metrics, metric)
        assembly, reference_assembly = assembly_make(), reference_assembly_make()
        metric, _ = cc_benchmark("$tag descriptor compile", ()->compile_models(assembly); repetitions)
        push!(metrics, metric)
        metric, _ = cc_benchmark("$tag reference descriptor compile",
            ()->reference_compile(reference_assembly); repetitions)
        push!(metrics, metric)
        op, rop = solve_dc(circuit), solve_dc(reference)
        ac_run = ()->solve_ac(circuit, frequencies; operating_point=op, sources=Dict("v1"=>1.0))
        rac_run = tag == "lossy" ? ()->solve_ac(reference, frequencies) :
            ()->solve_ac(reference, frequencies; operating_point=rop, sources=Dict("v1"=>1.0))
        hb_run = ()->solve_hb(NonlinearHBProblem(circuit, f0, h; source_spectra=spectra);
            operating_point=op, rtol=1e-10, atol=1e-12)
        rhb_run = tag == "lossy" ? ()->solve_harmonics(reference, f0, h; source_spectra=spectra) :
            ()->solve_hb(NonlinearHBProblem(reference, f0, h; source_spectra=spectra);
                operating_point=rop, rtol=1e-10, atol=1e-12)
        td_run = ()->solve_transient(circuit, times; waveforms=waveform,
            maxstep=1/(768*f0), rtol=1e-10, atol=1e-12)
        rtd_run = ()->solve_transient(reference, times; waveforms=waveform,
            maxstep=1/(768*f0), rtol=1e-10, atol=1e-12)
        responses = Dict{String,Any}()
        for (name, run) in (("AC", ac_run), ("reference AC", rac_run), ("TD", td_run),
                ("reference TD", rtd_run), ("HB", hb_run), ("reference HB", rhb_run))
            metric, result = cc_benchmark("$tag $name", run; repetitions)
            push!(metrics, metric)
            responses[name] = result
        end
        ac, rac, td, rtd, hb, rhb = (responses[name] for name in ("AC", "reference AC", "TD", "reference TD", "HB", "reference HB"))
        ac_error = norm(node_voltage(ac, "a")-node_voltage(rac, "a"), Inf)
        td_error = norm(node_voltage(td, "a")-node_voltage(rtd, "a"), Inf)
        hb_error = norm(node_voltage(hb, "a")-node_voltage(rhb, "a"), Inf)
        final = length(times)-95:length(times)
        row = findfirst(==("v:a"), circuit.unknown_names)
        periodic = hb_waveform(hb, times[final])
        settled_error = norm(node_voltage(td, "a")[final]-periodic[row, :], Inf)
        dims = (authored_unknowns=length(circuit.unknown_names), reference_unknowns=size(reference.K, 1),
            authored_storage_rank=size(circuit.dynamic, 2),
            reference_storage_rank=tag == "lossy" ? rank(reference.E) : size(reference.dynamic, 2),
            hb_coordinates=length(circuit.unknown_names)*(2h+1))
        statistics = (; tag, ac_points=length(frequencies.hz), harmonics=h,
            hb_samples=hb.samples, hb_iterations=hb.iterations, dc_iterations=op.iterations,
            td_samples=length(times), td_steps=td.steps, reference_td_steps=rtd.steps,
            td_refinements=td.refinements, maxstep=1/(768*f0), rtol=1e-10, atol=1e-12)
        push!(solver_statistics, statistics)
        @printf("%s equality: AC %.3e V/V, TD %.3e V, HB %.3e V; independent settled TD/HB %.3e V\n",
            tag, ac_error, td_error, hb_error, settled_error)
        println("$tag descriptor dimensions: $dims")
        println("$tag solver statistics: $statistics")
        @assert ac_error < 1e-11
        @assert td_error < 1e-9
        @assert hb_error < 1e-10
        @assert settled_error < 5e-6
        coarse = solve_transient(circuit, times; waveforms=waveform, maxstep=1/(192*f0),
            rtol=1e-10, atol=1e-12)
        more = solve_hb(NonlinearHBProblem(circuit, f0, h+4;
            source_spectra=Dict("v1"=>vcat([bias, amplitude/2], zeros(h+3))));
            operating_point=op, rtol=1e-10, atol=1e-12)
        refined_periodic = hb_waveform(more, times[final])[row, :]
        coarse_error = norm(node_voltage(coarse, "a")[final]-refined_periodic, Inf)
        fine_error = norm(node_voltage(td, "a")[final]-refined_periodic, Inf)
        harmonic_error = norm(periodic[row, :]-refined_periodic, Inf)
        @printf("%s refinement: TD maxstep 1/(192f) %.3e → 1/(768f) %.3e V; HB H=%d→%d %.3e V\n",
            tag, coarse_error, fine_error, h, h+4, harmonic_error)
        @assert fine_error < coarse_error/5
        if output !== nothing
            open(joinpath(output, tag*"_waveform.csv"), "w") do io
                println(io, "time_s,voltage_td_V,voltage_hb_V,current_td_A,current_hb_A,energy_J,energy_balance_J")
                current = branch_current(td, "xcap")
                currentrow = only(circuit.blocks).current
                for (j, k) in enumerate(final)
                    println(io, join((times[k], node_voltage(td, "a")[k], periodic[row, j],
                        current[k], periodic[currentrow, j], td.stored_energy[k], td.energy_balance[k]), ','))
                end
            end
            open(joinpath(output, tag*"_ac.csv"), "w") do io
                println(io, "frequency_Hz,voltage_real_V_per_source,voltage_imag_V_per_source")
                for (frequency, voltage) in zip(frequencies.hz, node_voltage(ac, "a"))
                    println(io, join((frequency, real(voltage), imag(voltage)), ','))
                end
            end
            open(joinpath(output, tag*"_harmonics.csv"), "w") do io
                println(io, "harmonic,frequency_Hz,voltage_real_V,voltage_imag_V")
                for (k, voltage) in enumerate(node_voltage(hb, "a"))
                    println(io, join((k-1, (k-1)*f0, real(voltage), imag(voltage)), ','))
                end
            end
            open(joinpath(output, tag*"_law.csv"), "w") do io
                println(io, "voltage_V,charge_C,differential_capacitance_F,static_current_A,energy_J,dissipation_W")
                model = only(circuit.blocks).instance.implementation
                for voltage in range(-0.4, 0.4; length=161)
                    law = current_charge_values(model, voltage)
                    println(io, join((voltage, law.charge, law.capacitance, law.current, law.energy, law.dissipation), ','))
                end
            end
        end
        results[tag] = (; circuit, reference, op, ac, td, hb, coarse, more, dims, statistics, lowering,
            ac_error, td_error, hb_error, settled_error, coarse_error, fine_error, harmonic_error)
    end
    if output !== nothing
        open(joinpath(output, "metrics.csv"), "w") do io
            fields = (:label, :first_seconds, :first_bytes, :first_jit_seconds, :first_recompile_seconds,
                :median_seconds, :best_seconds,
                :median_bytes, :best_bytes, :repetitions)
            println(io, join(fields, ','))
            for metric in metrics
                println(io, join((getproperty(metric, field) for field in fields), ','))
            end
        end
        open(joinpath(output, "metrics_samples.csv"), "w") do io
            println(io, "label,repetition,seconds,bytes,gc_seconds,jit_seconds")
            for metric in metrics, (repeat, sample) in enumerate(metric.samples)
                println(io, join((metric.label, repeat, sample.seconds, sample.bytes,
                    sample.gc_seconds, sample.jit_seconds), ','))
            end
        end
        open(joinpath(output, "solver_statistics.csv"), "w") do io
            println(io, join(keys(first(solver_statistics)), ','))
            for statistics in solver_statistics
                println(io, join(values(statistics), ','))
            end
        end
    end
    println("These are same-physics small-circuit measurements, not a global speedup claim.")
    println("Generic residual TD/HB retains extra branch-current unknowns/Newton work versus optimized native linear solves.")
    return (; results, metrics, parameters=(; C, alpha, G, bias, amplitude, ac_amplitude, f0, h, topology))
end

if abspath(PROGRAM_FILE) == @__FILE__
    current_law_capacitors(isempty(ARGS) ? nothing : only(ARGS))
end
