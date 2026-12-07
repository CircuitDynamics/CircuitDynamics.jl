module LTspiceScalarReferences

export scalar_rk4_trace, scalar_voltage_laws, scalar_voltage_rhs,
       converged_scalar_reference

function scalar_rk4_step(rhs, voltage, time, step)
    k1 = rhs(voltage,time)
    k2 = rhs(voltage+step*k1/2,time+step/2)
    k3 = rhs(voltage+step*k2/2,time+step/2)
    k4 = rhs(voltage+step*k3,time+step)
    next = voltage+step*(k1+2k2+2k3+k4)/6
    all(isfinite,(k1,k2,k3,k4,next)) ||
        throw(ArgumentError("scalar RK4 produced a nonfinite voltage or derivative"))
    return next
end

"""Classical explicit RK4 on scalar voltage, ending exactly at each requested time."""
function scalar_rk4_trace(rhs, times; initial=0.0, maxstep)
    grid = Float64.(collect(times))
    length(grid)>=2 && all(isfinite,grid) && first(grid)==0 &&
        all(>(0),diff(grid)) || throw(ArgumentError("RK4 grid must increase from zero"))
    initial isa Real && !(initial isa Bool) && isfinite(initial) ||
        throw(ArgumentError("initial voltage must be finite"))
    maxstep isa Real && !(maxstep isa Bool) && isfinite(maxstep) && maxstep>0 ||
        throw(ArgumentError("RK4 maxstep must be finite and positive"))
    voltage = Float64(initial)
    values = Float64[voltage]
    for k in 2:length(grid)
        start,stop = grid[k-1],grid[k]
        count = max(1,ceil(Int,(stop-start)/maxstep))
        count<=1_000_000 || throw(ArgumentError("RK4 interval exceeds the step budget"))
        step = (stop-start)/count
        for j in 0:count-1
            voltage = scalar_rk4_step(rhs,voltage,start+j*step,step)
        end
        push!(values,voltage)
    end
    return values
end

"""Independent physical I(v), Q(v), and dQ/dv; no simulator constitutive routines."""
function scalar_voltage_laws(name, p)
    if name=="nonlinear_capacitor"
        return (; current=v->0.0,
            charge=v->p.capacitance*v+p.cubic*v^3/3,
            differential_capacitance=v->p.capacitance+p.cubic*v^2)
    elseif name=="diode_diffusion"
        current = v->p.saturation_current*expm1(v/p.thermal_voltage)
        conductance = v->p.saturation_current/p.thermal_voltage*exp(v/p.thermal_voltage)
        return (; current,
            charge=v->p.capacitance*v+p.transit_time*current(v),
            differential_capacitance=v->p.capacitance+p.transit_time*conductance(v))
    end
    throw(ArgumentError("no independent scalar equation for $name"))
end

function scalar_voltage_rhs(name, p)
    laws = scalar_voltage_laws(name,p)
    drive = time->p.bias+p.amplitude*cos(2pi*p.f0*time)
    return (voltage,time)->((drive(time)-voltage)/p.resistance-laws.current(voltage))/
        laws.differential_capacitance(voltage)
end

"""
Return a genuinely distinct coarse/fine RK4 pair from zero voltage.
Refine T/2048 and T/4096 further if the pointwise empirical uncertainty
`4*abs(fine-coarse) + 16*eps*max(error_atol,abs(fine))`, normalized by
`error_atol + error_reltol*abs(fine)`, exceeds the requested gate.
This is a discretized independent reference, not an analytic/certified bound.
"""
function converged_scalar_reference(name, p, times; error_atol=1e-9,
        error_reltol=1e-6, gate=0.01, coarse_subdivisions=2048, max_pairs=6)
    all(value->value isa Real && !(value isa Bool) && isfinite(value) && value>0,
        (p.f0,error_atol,error_reltol,gate)) ||
        throw(ArgumentError("reference frequency, error scales and gate must be positive"))
    all(value->value isa Integer && !(value isa Bool) && value>0,
        (coarse_subdivisions,max_pairs)) ||
        throw(ArgumentError("reference subdivisions and pairs must be positive integers"))
    rhs = scalar_voltage_rhs(name,p)
    grid = Float64.(collect(times))
    length(grid)>=2 && all(isfinite,grid) && first(grid)==0 &&
        all(>(0),diff(grid)) || throw(ArgumentError("reference grid must increase from zero"))
    coarse_maxstep = min(1/(p.f0*coarse_subdivisions),minimum(diff(grid)))
    coarse = scalar_rk4_trace(rhs,grid;initial=0.0,maxstep=coarse_maxstep)
    for pair in 1:max_pairs
        fine_maxstep = coarse_maxstep/2
        fine = scalar_rk4_trace(rhs,grid;initial=0.0,maxstep=fine_maxstep)
        difference = abs.(fine-coarse)
        roundoff = 16eps(Float64) .* max.(error_atol,abs.(fine))
        uncertainty = maximum((4 .* difference .+ roundoff) ./
            (error_atol .+ error_reltol .* abs.(fine)))
        if uncertainty<=gate
            settings = Dict{String,Any}(
                "initial_voltage"=>0.0,
                "source"=>"bias + amplitude*cos(2*pi*frequency_hz*time_s)",
                "bias"=>p.bias,"amplitude"=>p.amplitude,"frequency_hz"=>p.f0,
                "resistance"=>p.resistance,"capacitance"=>p.capacitance,
                "cubic"=>p.cubic,"saturation_current"=>p.saturation_current,
                "thermal_voltage"=>p.thermal_voltage,"transit_time"=>p.transit_time,
                "initial_coarse_maxstep"=>1/(p.f0*coarse_subdivisions),
                "initial_fine_maxstep"=>1/(2p.f0*coarse_subdivisions),
                "pairs"=>pair,"order"=>4,"error_atol"=>error_atol,
                "error_reltol"=>error_reltol,"normalized_gate"=>gate,
                "difference_factor"=>4,"roundoff_factor"=>16,
                "max_absolute_difference"=>maximum(difference),
                "max_normalized_uncertainty"=>uncertainty,
                "convergence_kind"=>"empirical pointwise step refinement, not certified or analytic")
            return (; coarse=reshape(coarse,1,:),fine=reshape(fine,1,:),
                coarse_maxstep,fine_maxstep,method="independent_scalar_rk4",settings)
        end
        coarse,coarse_maxstep = fine,fine_maxstep
    end
    error("independent scalar RK4 reference did not meet its refinement gate")
end

end
