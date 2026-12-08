function _linear_case(family, n)
    p = Dict("port_resistance_ohm"=>50.0, "series_inductance_h"=>0.5e-9,
             "shunt_capacitance_f"=>0.2e-12,
             "series_resistance_ohm"=>family == :rlc_ladder ? 0.5 : 0.0)
    return CaseSpec("$(family)_n$n", family, :ac, n, 0, p,
                    collect(range(1e9, 8e9; length=9)))
end

function _single_case(analysis, h=0)
    p = Dict("port_resistance_ohm"=>50.0, "critical_current_a"=>1e-6,
        "junction_resistance_ohm"=>50.0, "junction_capacitance_f"=>1e-12,
        "phi_bar_wb"=>PHI_BAR, "dc_current_a"=>0.1e-6,
        "peak_current_a"=>analysis == :dc ? 0.0 : 0.1e-6)
    name = analysis == :dc ? "single_jj_dc" : "single_jj_hb_h$h"
    return CaseSpec(name, :single_jj, analysis, 1, h, p,
                    analysis == :dc ? [0.0] : [5e9])
end

function _ladder_case(n, h)
    p = Dict("port_resistance_ohm"=>50.0, "critical_current_a"=>10e-6,
        "junction_resistance_ohm"=>100e6, "junction_capacitance_f"=>20e-15,
        "phi_bar_wb"=>PHI_BAR, "dc_current_a"=>0.0, "peak_current_a"=>1e-6,
        "coupling_capacitance_f"=>2e-12, "ground_capacitance_f"=>100e-15)
    return CaseSpec("jj_ladder_n$(n)_h$h", :jj_ladder, :hb, n, h, p, [5e9])
end

"""
Physical workload registry. Smoke uses the single-JJ H7 solution, since JC's
minimal H3 FFT fails the biased fixture's independent KCL audit. H3 remains in
the full registry as an explicitly rejectable under-resolved candidate.
"""
function case_registry(; smoke=false)::Vector{CaseSpec}
    smoke isa Bool || throw(ArgumentError("smoke must be boolean"))
    smoke && return [_linear_case(:lc_ladder, 1), _single_case(:dc), _single_case(:hb, 7)]
    cases = [_linear_case(family,n) for family in (:lc_ladder,:rlc_ladder)
                                    for n in (1,8,32,128)]
    push!(cases, _single_case(:dc))
    append!(cases, [_single_case(:hb,h) for h in (3,7,15)])
    append!(cases, [_ladder_case(n,h) for n in (4,16,64) for h in (3,7,15)])
    return cases
end

function case_by_name(name)::CaseSpec
    name isa AbstractString || throw(ArgumentError("case name must be a string"))
    cases = case_registry()
    index = findfirst(c->c.name == name, cases)
    index === nothing && throw(ArgumentError("unknown case $name"))
    return cases[index]
end

function with_harmonics(case::CaseSpec, H)::CaseSpec
    case.analysis == :hb || throw(ArgumentError("only HB cases support harmonic refinement"))
    h = _integer(H, "harmonics"; minimum=1, maximum=511)
    name = replace(case.name, r"_h[0-9]+$"=>"_h$h")
    return CaseSpec(name, case.family, case.analysis, case.cells, h,
                    copy(case.parameters), copy(case.frequencies_hz))
end

_modes(c) = c.analysis == :ac ? [0] : collect((c.family == :jj_ladder ? 1 : 0):c.harmonics)
_axis(c) = c.analysis == :ac ? copy(c.frequencies_hz) :
    Float64.(_modes(c))
_axis_hz(c) = c.analysis == :hb ? _axis(c).*only(c.frequencies_hz) : _axis(c)
function _names(c)
    c.analysis == :ac && return ["S11", "S21", "S12", "S22"]
    names = vcat(["phase:jj$j" for j in 1:c.cells], ["voltage:jj$j" for j in 1:c.cells])
    c.family == :jj_ladder && append!(names, ["voltage:port1","voltage:port2"])
    return names
end
_floors(c) = c.analysis == :ac ? fill(1e-9, 4) :
    vcat(fill(2e-9, c.cells), fill(2e-12, length(_names(c))-c.cells))

function case_metadata(c::CaseSpec)::Dict{String,Any}
    return Dict{String,Any}(
        "name"=>c.name, "family"=>String(c.family), "analysis"=>String(c.analysis),
        "cells"=>c.cells, "harmonics"=>c.harmonics, "physical_parameters"=>copy(c.parameters),
        "frequency_hz"=>copy(c.frequencies_hz), "axis"=>_axis(c), "axis_hz"=>_axis_hz(c),
        "probe_names"=>_names(c), "probe_atol"=>_floors(c),
        "retained_modes"=>_modes(c), "axis_units"=>c.analysis == :hb ? "harmonic number" : "Hz",
        "phase_units"=>"dimensionless radians", "voltage_units"=>"V",
        "source_convention"=>c.analysis == :ac ?
            "full same-frequency two-port S; both input ports; real matched reference resistances" :
            "real cosine peak; positive Fourier coefficient Ipeak/2; DC not halved",
        "excited_input_ports"=>c.analysis == :ac ? [1,2] : [1],
        "dc_retained"=>c.analysis != :ac && c.family != :jj_ladder,
        "odd_retained"=>c.analysis == :hb, "even_retained"=>c.analysis == :hb,
        "node_flux_dc_gauge"=>c.family == :jj_ladder ?
            "JC dc=false; compare branch phase, CD DC checked zero before projection" : "ground reference",
        "physical_dc_convention"=>"real by conjugate symmetry; JC imaginary DC RFFT storage is not a physical coefficient",
        "symmetry"=>c.family == :jj_ladder ?
            "unbiased cosine drive, zero-well branch: anti-periodic phase/voltage; zero DC/even by symmetry" :
            "biased single JJ retains DC, odd and even modes",
        "claims"=>"stationary/linear passive or librating pump solution only; no gain, noise or dynamic-stability claim")
end

function reference_solution(c::CaseSpec)::Union{Solution,Nothing}
    c.analysis == :hb && return nothing
    if c.analysis == :dc
        phase = asin(c.parameters["dc_current_a"]/c.parameters["critical_current_a"])
        return Solution(_axis(c), _names(c), reshape(ComplexF64[phase,0],2,1), _floors(c),
                        Dict("method"=>"independent stable-well RCSJ DC formula"))
    end
    p, values = c.parameters, zeros(ComplexF64,4,length(_axis(c)))
    z0 = p["port_resistance_ohm"]
    for (k,f) in enumerate(_axis(c))
        z = p["series_resistance_ohm"] + 2π*im*f*p["series_inductance_h"]
        y = 2π*im*f*p["shunt_capacitance_f"]
        cell = ComplexF64[1+z*y z; y 1]
        chain = cell^c.cells
        a,b,cc,d = chain[1,1],chain[1,2],chain[2,1],chain[2,2]
        denominator = a+b/z0+cc*z0+d
        values[:,k] = [(a+b/z0-cc*z0-d)/denominator, 2/denominator,
            2*(a*d-b*cc)/denominator, (-a+b/z0-cc*z0+d)/denominator]
    end
    return Solution(_axis(c), _names(c), values, _floors(c),
                    Dict("method"=>"independent cascaded ABCD series-RL/shunt-C full two-port S formula"))
end

function _waveform(coefficients, modes, angles)
    values = zeros(Float64,length(angles))
    for (a,h) in zip(coefficients,modes)
        values .+= h == 0 ? real(a) : 2real.(a .* exp.(im*h.*angles))
    end
    return values
end

function _coefficients(samples, modes, angles)
    return ComplexF64[sum(samples .* exp.(-im*h.*angles))/length(angles) for h in modes]
end

"""Independent physical equations on an over-resolved quadrature, not either solver's residual."""
function audit_solution(c::CaseSpec, solution::Solution)::Dict{String,Any}
    solution.names == _names(c) && solution.axis == _axis(c) ||
        throw(ArgumentError("audit requires the fixture's exact probe names and analysis grid"))
    all(isfinite,solution.values) ||
        return Dict{String,Any}("passed"=>false,"finite"=>false,
            "audit_method"=>"finite physical output check","failure"=>"nonfinite physical coefficients")
    if c.analysis in (:ac,:dc)
        reference = reference_solution(c)
        errors = maximum(abs.(solution.values-reference.values); dims=2)[:,1]
        scaled = maximum(errors ./ solution.atol)
        out = Dict{String,Any}("passed"=>scaled <= 10, "reference_error_scaled"=>scaled,
            "reference_error_limit_scaled"=>10.0, "reference_error_by_probe"=>errors,
            "reference_error_limits_by_probe"=>10solution.atol, "finite"=>true,
            "audit_method"=>reference.metadata["method"])
        if c.analysis == :ac
            power = vcat(permutedims(abs2.(solution.values[1,:]) + abs2.(solution.values[2,:])),
                permutedims(abs2.(solution.values[3,:]) + abs2.(solution.values[4,:])))
            excess = maximum(power .- 1; init=0.0)
            out["passive_power_excess"] = excess
            out["passive_power_excess_limit"] = 1e-8
            out["passed"] &= excess <= 1e-8
            matrices = [reshape(solution.values[:,k],2,2) for k in axes(solution.values,2)]
            operator_excess = maximum(opnorm(s)^2-1 for s in matrices; init=0.0)
            out["passive_operator_power_excess"] = operator_excess
            out["passive_operator_power_excess_limit"] = 1e-8
            out["reciprocity_error"] = maximum(abs.(solution.values[2,:]-solution.values[3,:]))
            out["reciprocity_error_limit"] = 1e-8
            out["excited_input_ports"] = [1,2]
            out["passed"] &= operator_excess <= 1e-8 && out["reciprocity_error"] <= 1e-8
            if c.family == :lc_ladder
                out["lossless_power_error"] = maximum(abs.(power .- 1))
                out["lossless_power_error_limit"] = 1e-8
                out["passed"] &= out["lossless_power_error"] <= 1e-8
                out["lossless_unitarity_error"] = maximum(opnorm(s'*s-I,Inf) for s in matrices)
                out["lossless_unitarity_error_limit"] = 1e-8
                out["passed"] &= out["lossless_unitarity_error"] <= 1e-8
            end
        else
            out["dc_junction_current_error_a"] = abs(c.parameters["critical_current_a"] *
                sin(real(solution.values[1,1])) +
                real(solution.values[2,1])/c.parameters["junction_resistance_ohm"] -
                c.parameters["dc_current_a"])
            out["dc_junction_current_limit_a"] = max(1e-15,
                c.parameters["critical_current_a"]*10solution.atol[1])
            out["dc_voltage_error_v"] = abs(solution.values[2,1])
            out["dc_voltage_limit_v"] = 10solution.atol[2]
            out["stable_zero_well"] = abs(real(solution.values[1,1])) < π/2
            out["stable_zero_well_phase_limit_rad"] = π/2
            out["passed"] &= out["stable_zero_well"] &&
                out["dc_junction_current_error_a"] <= out["dc_junction_current_limit_a"] &&
                out["dc_voltage_error_v"] <= out["dc_voltage_limit_v"]
        end
        return out
    end
    p, n, modes = c.parameters, c.cells, _modes(c)
    omega = 2π*only(c.frequencies_hz)
    ns = max(4093,64c.harmonics+1)
    angles = 2π .* collect(0:ns-1) ./ ns
    phases, volts = solution.values[1:n,:], solution.values[n+1:2n,:]
    currents = similar(volts)
    maxphase, phase_voltage_error = 0.0, 0.0
    for j in 1:n
        phi = _waveform(view(phases,j,:), modes, angles)
        maxphase = max(maxphase, maximum(abs,phi))
        sine = _coefficients(sin.(phi), modes, angles)
        currents[j,:] = p["critical_current_a"].*sine +
            volts[j,:]./p["junction_resistance_ohm"] +
            im*omega.*modes.*p["junction_capacitance_f"].*volts[j,:]
        expected = im*omega.*modes.*p["phi_bar_wb"].*phases[j,:]
        phase_voltage_error = max(phase_voltage_error, maximum(abs.(volts[j,:]-expected)))
    end
    source = ComplexF64[h == 0 ? p["dc_current_a"] : h == 1 ? p["peak_current_a"]/2 : 0
                        for h in modes]
    if c.family == :single_jj
        residual = currents - reshape(source,1,:)
    else
        left, right = solution.values[end-1,:], solution.values[end,:]
        # Junction voltages are oriented from left to right; reconstruct grounded node voltages.
        nodes = zeros(ComplexF64,n+1,length(modes))
        nodes[end,:] = right
        for j in n:-1:1
            nodes[j,:] = nodes[j+1,:] + volts[j,:]
        end
        coupling = im*omega.*modes.*p["coupling_capacitance_f"].*(left-nodes[1,:])
        residual = zeros(ComplexF64,n+2,length(modes))
        residual[1,:] = left./p["port_resistance_ohm"] + coupling - source
        for j in 1:n+1
            residual[j+1,:] = im*omega.*modes.*p["ground_capacitance_f"].*nodes[j,:]
            j <= n && (residual[j+1,:] .+= currents[j,:])
            j > 1 && (residual[j+1,:] .-= currents[j-1,:])
        end
        residual[2,:] .-= coupling
        residual[end,:] .+= right./p["port_resistance_ohm"]
    end
    current_error = maximum(abs,residual)
    current_limit = max(1e-13, 2e-7*p["critical_current_a"])
    voltage_limit = 10maximum(solution.atol[n+1:end])
    even_columns = findall(h->h > 0 && iseven(h),modes)
    even_phase = isempty(even_columns) ? 0.0 : maximum(abs,phases[:,even_columns])
    even_voltage = isempty(even_columns) ? 0.0 : maximum(abs,solution.values[n+1:end,even_columns])
    symmetry_passed = c.family != :jj_ladder || (even_phase <= 1e-9 && even_voltage <= voltage_limit)
    dc_column = findfirst(iszero,modes)
    dc_reality_scaled = dc_column === nothing ? 0.0 :
        maximum(abs.(imag.(solution.values[:,dc_column]))./solution.atol)
    return Dict{String,Any}("passed"=>current_error <= current_limit &&
        phase_voltage_error <= voltage_limit && maxphase < π/2 && symmetry_passed &&
        dc_reality_scaled <= 1,
        "finite"=>true, "quadrature_samples"=>ns, "kcl_error_a"=>current_error,
        "kcl_limit_a"=>current_limit, "phase_voltage_error_v"=>phase_voltage_error,
        "phase_voltage_limit_v"=>voltage_limit, "maximum_branch_phase_rad"=>maxphase,
        "stable_zero_well_phase_limit_rad"=>π/2,
        "zero_mean_symmetry_required"=>c.family == :jj_ladder,
        "even_phase_max_rad"=>even_phase,"even_voltage_max_v"=>even_voltage,
        "even_phase_limit_rad"=>1e-9,"even_voltage_limit_v"=>voltage_limit,
        "anti_periodic_symmetry_passed"=>symmetry_passed,
        "dc_reality_error_scaled"=>dc_reality_scaled,"dc_reality_limit_scaled"=>1.0,
        "dc_reality_limits_by_probe"=>copy(solution.atol),
        "stable_zero_well"=>maxphase < π/2,
        "audit_method"=>"independent dense Fourier projection of RCSJ and physical nodal KCL",
        "audit_scope"=>"retained equations and zero-well branch; truncation requires independent harmonic refinement")
end
