struct _JCPrepared
    case::CaseSpec
    circuit::Vector{Tuple{String,String,String,Float64}}
    sources::Vector{NamedTuple{(:mode,:port,:current),Tuple{Tuple{Int},Int,Float64}}}
end

function _prepare_josephson(c::CaseSpec)
    jc, p = _BACKEND_MODULE[], c.parameters
    circuit = Tuple{String,String,String,Float64}[]
    r = p["port_resistance_ohm"]
    push!(circuit,("P1","1","0",1.0),("Rport1","1","0",r))
    if c.analysis == :ac
        n = c.cells
        push!(circuit,("P2",string(n+1),"0",2.0),("Rport2",string(n+1),"0",r))
        for j in 1:n
            a,b = string(j),string(j+1)
            if p["series_resistance_ohm"] > 0
                # Numeric node labels allow JC's public sorting=:number.
                mid = string(n+1+j)
                push!(circuit,("R$j",a,mid,p["series_resistance_ohm"]))
                a = mid
            end
            push!(circuit,("L$j",a,b,p["series_inductance_h"]),
                          ("C$j",b,"0",p["shunt_capacitance_f"]))
        end
    elseif c.family == :single_jj
        push!(circuit,("Lj1","1","0",jc.IctoLj(p["critical_current_a"])))
        p["junction_capacitance_f"] > 0 &&
            push!(circuit,("Cj1","1","0",p["junction_capacitance_f"]))
    else
        n = c.cells
        push!(circuit,("P2",string(n+2),"0",2.0),("Rport2",string(n+2),"0",r),
                      ("Ccouple","1","2",p["coupling_capacitance_f"]))
        for j in 1:n
            a,b = string(j+1),string(j+2)
            push!(circuit,("Lj$j",a,b,jc.IctoLj(p["critical_current_a"])),
                          ("Rj$j",a,b,p["junction_resistance_ohm"]))
            p["junction_capacitance_f"] > 0 &&
                push!(circuit,("Cj$j",a,b,p["junction_capacitance_f"]))
        end
        for node in 2:n+2
            push!(circuit,("Cg$node",string(node),"0",p["ground_capacitance_f"]))
        end
    end
    sources = NamedTuple{(:mode,:port,:current),Tuple{Tuple{Int},Int,Float64}}[]
    if c.analysis != :ac
        c.analysis == :hb && push!(sources,(mode=(1,),port=1,current=p["peak_current_a"]/2))
        c.family == :single_jj && push!(sources,(mode=(0,),port=1,current=p["dc_current_a"]))
    end
    return _JCPrepared(c,circuit,sources)
end

function _jc_flux(result, node, modes)
    node == "0" && return zeros(ComplexF64,length(modes))
    return ComplexF64[only(result.nodeflux(outputmode=(h,),node=node)) for h in modes]
end

function _solve_josephson(prepared::_JCPrepared, tolerance)
    jc, c = _BACKEND_MODULE[], prepared.case
    p = c.parameters
    m = Dict{String,Any}("backend"=>"josephson","package_version"=>string(Base.pkgversion(jc)),
        "public_solve_includes_internal_parse"=>true, "requested_tolerance"=>tolerance,
        "analysis"=>String(c.analysis),
        "axis_units"=>c.analysis == :hb ? "harmonic number" : "Hz",
        "axis_frequency_hz"=>_axis_hz(c))
    if c.analysis == :ac
        result = jc.hblinsolve(2π.*c.frequencies_hz,prepared.circuit,Dict();
            nbatches=1,returnQE=false,returnCM=false,returnSnoise=false)
        reflection = result.S(outputmode=(0,),outputport=1,inputmode=(0,),inputport=1,freqindex=:)
        transmission = result.S(outputmode=(0,),outputport=2,inputmode=(0,),inputport=1,freqindex=:)
        reverse = result.S(outputmode=(0,),outputport=1,inputmode=(0,),inputport=2,freqindex=:)
        output_reflection = result.S(outputmode=(0,),outputport=2,inputmode=(0,),inputport=2,freqindex=:)
        values = permutedims(hcat(ComplexF64.(vec(reflection)),ComplexF64.(vec(transmission)),
            ComplexF64.(vec(reverse)),ComplexF64.(vec(output_reflection))))
        m["method"] = "hblinsolve; both input ports; full same-frequency two-port S; no noise/QE/CM"
        m["excited_input_ports"], m["output_ports"] = [1,2],[1,2]
        m["scattering_entries"] = _names(c)
        m["port_load_handling"] = "one explicit matched resistor across each port, used for both input waves"
        m["retained_modes"], m["fft_samples"] = [0],0
    else
        omega = c.analysis == :dc ? 0.0 : 2π*only(c.frequencies_hz)
        result = jc.hbnlsolve((omega,),(c.harmonics,),prepared.sources,prepared.circuit,Dict();
            dc=c.family != :jj_ladder,odd=c.analysis == :hb,even=c.analysis == :hb,ftol=tolerance)
        modes = Int[only(mode) for mode in result.modes]
        modes == _modes(c) || error("JC retained modes $modes do not match fixture $(_modes(c))")
        values = zeros(ComplexF64,length(_names(c)),length(modes))
        dc_column = findfirst(iszero,modes)
        raw_dc_imaginary = Float64[]
        for j in 1:c.cells
            a,b = c.family == :single_jj ? ("1","0") : (string(j+1),string(j+2))
            phi = _jc_flux(result,a,modes) - _jc_flux(result,b,modes)
            if dc_column !== nothing
                # A real RFFT's DC coefficient equals its own conjugate. JC stores
                # an unconstrained imaginary DC component that its irfft ignores.
                push!(raw_dc_imaginary,imag(phi[dc_column]))
                phi[dc_column] = real(phi[dc_column])
            end
            values[j,:] = phi
            values[c.cells+j,:] = im*omega.*modes.*jc.phi0.*phi
        end
        if c.family == :jj_ladder
            values[end-1,:] = im*omega.*modes.*jc.phi0.*_jc_flux(result,"1",modes)
            values[end,:] = im*omega.*modes.*jc.phi0.*_jc_flux(result,string(c.cells+2),modes)
        end
        m["method"] = "hbnlsolve; nonlinear $(c.analysis), no pump linearization"
        m["retained_modes"],m["fft_samples"] = modes,only(result.frequencies.Nt)
        m["fft_frequency_shape"] = collect(result.frequencies.Nw)
        m["dc"],m["odd"],m["even"] = c.family != :jj_ladder,c.analysis == :hb,c.analysis == :hb
        m["source_positive_coefficient_a"],m["source_dc_coefficient_a"] =
            p["peak_current_a"]/2,p["dc_current_a"]
        m["convergence_policy"] = "hbnlsolve warns and returns on failure; worker must reject solver warnings and physical-audit failures"
        if dc_column !== nothing
            m["raw_dc_imaginary_branch_phase_rad"] = raw_dc_imaginary
            m["dc_canonicalization"] = "physical real DC by conjugate symmetry; JC irfft ignores imaginary DC storage, recorded separately"
        end
    end
    return Solution(_axis(c),_names(c),values,_floors(c),m)
end
