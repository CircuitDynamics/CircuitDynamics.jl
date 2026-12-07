module ReducedTransmissionLineCircuit

using CircuitDynamics
using LinearAlgebra

include(joinpath(@__DIR__, "..", "telegraph_ladder.jl"))
const Telegraph = TelegraphLadderExample

struct LadderReference
    netlist::Netlist
    sections::Int
    generator::Tridiagonal{Float64,Vector{Float64}}
    forcing::Vector{Float64}
    probe_indices::Vector{Int}
    probe_scales::Vector{Float64}
end

"""Exact full-order reference for this ladder topology, not order reduction.
Energy-scaled interleaved voltage/current coordinates give a tridiagonal system."""
function compile_ladder_reference(netlist::Netlist)
    inductors = filter(e -> e.kind == :L, netlist.elements)
    n = length(inductors)
    n >= 2 && iseven(n) || throw(ArgumentError("reference needs an even ladder with at least two inductors"))
    length(netlist.elements) == 2n+4 && isempty(netlist.ports) ||
        throw(ArgumentError("reference accepts only the specified terminated LC ladder"))
    elements = Dict(e.name=>e for e in netlist.elements)
    function element(name,kind,positive,negative)
        e = get(elements,name,nothing)
        e !== nothing && e.kind == kind && e.positive == positive && e.negative == negative ||
            throw(ArgumentError("ladder reference requires $name $positive $negative of kind $kind"))
        return e
    end
    source = element("vdrive",:V,"source","0")
    source.dc == 0 && source.ac == 1 && source.waveform === nothing ||
        throw(ArgumentError("reference requires zero DC, unit AC and an explicitly supplied transient waveform"))
    rs = element("rsource",:R,"source","n0").value
    rl = element("rload",:R,"n$n","0").value
    capacitance = [element("c$k",:C,"n$k","0").value for k in 0:n]
    inductance = [element("l$k",:L,"n$(k-1)","n$k").value for k in 1:n]
    size = 2n+1
    lower,upper,diagonal = zeros(size-1),zeros(size-1),zeros(size)
    for k in 1:n
        left = inv(sqrt(capacitance[k]*inductance[k]))
        right = inv(sqrt(capacitance[k+1]*inductance[k]))
        lower[2k-1],upper[2k-1] = left,-left
        lower[2k],upper[2k] = right,-right
    end
    diagonal[1] = -inv(rs*first(capacitance))
    diagonal[end] = -inv(rl*last(capacitance))
    forcing = zeros(size)
    forcing[1] = inv(rs*sqrt(first(capacitance)))
    indices = [1,n+1,size]
    scales = inv.(sqrt.(capacitance[[1,n÷2+1,n+1]]))
    return LadderReference(netlist,n,Tridiagonal(lower,diagonal,upper),forcing,indices,scales)
end

function circuit(; sections=1000, line=Telegraph.LineParameters())
    text = Telegraph.ladder_text(line; sections)
    netlist = parse_netlist(text)
    return (; text,netlist,line,reference=compile_ladder_reference(netlist))
end

function reference_step(generator,step)
    return lu(Tridiagonal(-step/2 .* generator.dl,
        1 .- step/2 .* generator.d,-step/2 .* generator.du))
end

"""Trapezoidal full-order solve with O(N) banded work; save only three probes.
No states or modes are removed. Pulse endpoints must be explicit breakpoints."""
function solve_reference(model::LadderReference,times,pulse; breakpoints=Float64[], maxstep=nothing)
    time = Float64.(collect(times))
    length(time) >= 2 && all(isfinite,time) && first(time) >= 0 && all(>(0),diff(time)) ||
        throw(ArgumentError("reference output times must be finite, nonnegative and strictly increasing"))
    maxstep === nothing || (maxstep isa Real && isfinite(maxstep) && maxstep > 0) ||
        throw(ArgumentError("reference maxstep must be finite and positive"))
    corners = Float64.(collect(breakpoints))
    all(t -> isfinite(t) && first(time) <= t <= last(time),corners) ||
        throw(ArgumentError("reference breakpoints must lie inside the output interval"))
    iszero(pulse(first(time))) ||
        throw(ArgumentError("this zero-energy reference requires a zero source at the initial time"))
    events = sort!(unique(vcat(time,corners)))
    dimension = length(model.forcing)
    state,rhs,flow = zeros(dimension),zeros(dimension),zeros(dimension)
    voltage = zeros(3,length(time))
    previous_step,factor = 0.0,nothing
    steps,output = 0,2
    for event in 2:length(events)
        start,stop = events[event-1],events[event]
        pieces = maxstep === nothing ? 1 : max(1,ceil(Int,(stop-start)/maxstep))
        left = start
        for piece in 1:pieces
            right = piece == pieces ? stop : start+(stop-start)*piece/pieces
            step = right-left
            step > 0 || throw(ArgumentError("reference step is not representable"))
            if step != previous_step
                factor = reference_step(model.generator,step)
                previous_step = step
            end
            mul!(flow,model.generator,state)
            source_average = (pulse(left)+pulse(right))/2
            @. rhs = state+step/2*flow+step*model.forcing*source_average
            ldiv!(state,factor,rhs)
            all(isfinite,state) || error("reference transient produced nonfinite states")
            steps += 1
            left = right
        end
        if stop == time[output]
            voltage[:,output] .= state[model.probe_indices] .* model.probe_scales
            output += 1
        end
    end
    return (; time,voltage,steps,state_count=dimension,final_state=copy(state),
        saved_voltage_bytes=sizeof(voltage),state_vector_bytes=sizeof(state))
end

end
