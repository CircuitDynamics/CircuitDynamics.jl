using CircuitDynamics
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "circuits", "nonlinear_integration.jl"))
using .NonlinearIntegrationCircuits: nonlinear_fixtures, nonlinear_fixture_circuit

"""
Run the shared constitutive TD/DC/AC/HB slice without optional dependencies.
With an output directory argument, write reusable CSV data for documentation
plots. TD is independently integrated, not an HB reconstruction.
"""
function nonlinear_integration(output=nothing)
    registry=load_nonlinear_catalog()
    analyses=[
        (amplitude=0.04,f0=1000.0,cycles=12,harmonics=9),
        (amplitude=0.3,f0=1000.0,cycles=10,harmonics=21),
        (amplitude=0.18e-6,f0=3e9,cycles=100,harmonics=15),
        (amplitude=0.002,f0=1e5,cycles=10,harmonics=13)]
    fixtures=[(;fixture...,analysis...) for (fixture,analysis) in zip(nonlinear_fixtures(),analyses)]
    output===nothing || mkpath(output)
    results=Dict{String,Any}()
    for spec in fixtures
        circuit=nonlinear_fixture_circuit(registry,spec)
        op=solve_dc(circuit;rtol=1e-11)
        ac=solve_ac(circuit,Frequency([spec.f0]);operating_point=op,
            sources=Dict(spec.source=>spec.amplitude))
        spectrum=vcat([spec.bias,spec.amplitude/2],zeros(spec.harmonics-1))
        problem=NonlinearHBProblem(circuit,spec.f0,spec.harmonics;
            source_spectra=Dict(spec.source=>spectrum))
        hb=solve_hb(problem;operating_point=op,rtol=1e-10,atol=1e-12)
        t=collect(range(0,spec.cycles/spec.f0;length=spec.cycles*160+1))
        td=solve_transient(circuit,t;waveforms=Dict(spec.source=>
            SinusoidalSource(spec.amplitude,spec.f0;offset=spec.bias)),
            maxstep=1/(1280*spec.f0),rtol=1e-10,atol=1e-12)
        final=(length(t)-159):length(t)
        periodic=hb_waveform(hb,t[final])
        voltage=node_voltage(td,"a")
        row=findfirst(==("v:a"),circuit.unknown_names)
        error=norm(voltage[final]-periodic[row,:],Inf)
        @printf("%-7s HB scaled residual %.3e; TD/HB voltage max error %.3e V; energy error %.3e J; steps %d\n",
            spec.tag,hb.residual_norm,error,maximum(abs,td.energy_balance),td.steps)
        @assert hb.converged
        @assert error/max(norm(periodic[row,:],Inf),1e-30)<1e-3
        if output!==nothing
            open(joinpath(output,spec.tag*"_waveform.csv"),"w") do io
                println(io,"time_s,voltage_td_V,voltage_hb_V,current_td_A,current_hb_A,energy_J,energy_balance_J")
                current=branch_current(td,"xmodel")
                currentrow=only(circuit.blocks).current
                for (j,k) in enumerate(final)
                    println(io,join((t[k],voltage[k],periodic[row,j],current[k],
                        periodic[currentrow,j],td.stored_energy[k],td.energy_balance[k]),','))
                end
            end
            open(joinpath(output,spec.tag*"_harmonics.csv"),"w") do io
                println(io,"harmonic,frequency_Hz,voltage_real_V,voltage_imag_V,current_real_A,current_imag_A")
                v,i=node_voltage(hb,"a"),branch_current(hb,"xmodel")
                for k in 0:spec.harmonics
                    println(io,join((k,k*spec.f0,real(v[k+1]),imag(v[k+1]),
                        real(i[k+1]),imag(i[k+1])),','))
                end
            end
            open(joinpath(output,spec.tag*"_ac.csv"),"w") do io
                sweep=Frequency(collect(range(spec.f0/5,2spec.f0;length=101)))
                response=solve_ac(circuit,sweep;operating_point=op,sources=Dict(spec.source=>1.0))
                println(io,"frequency_Hz,voltage_real_V_per_source,voltage_imag_V_per_source")
                for (f,v) in zip(sweep.hz,node_voltage(response,"a"))
                    println(io,join((f,real(v),imag(v)),','))
                end
            end
            if spec.tag=="jj"
                open(joinpath(output,"jj_phase.csv"),"w") do io
                    println(io,"time_s,phase_td_rad,phase_hb_rad")
                    phase=model_state(td,"xmodel.phase")
                    for (j,k) in enumerate(final)
                        println(io,join((t[k],phase[k],periodic[3,j]),','))
                    end
                end
            end
        end
        results[spec.tag]=(;spec,circuit,op,ac,hb,td,error)
    end
    return results
end

if abspath(PROGRAM_FILE)==@__FILE__
    nonlinear_integration(isempty(ARGS) ? nothing : only(ARGS))
end
