using CircuitDynamics
using SuperconductingDevices
using Printf

if !isdefined(@__MODULE__, :NanowireCircuits)
    include(joinpath(@__DIR__, "..", "circuits", "nanowires.jl"))
end
using .NanowireCircuits: snspd_readout_circuit

function snspd_figure_case(bias; times=range(0, 100e-9; length=2001),
                           maxstep=0.1e-9, kwargs...)
    circuit, model, nanowires = snspd_readout_circuit()
    trace = solve_transient(circuit, times; waveforms=Dict("ibias" => bias),
        nanowires,
        maxstep, kwargs...)
    return (; circuit, model, trace)
end

function write_snspd_svg(path, detection, oscillation, inductance)
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="960" height="600" viewBox="0 0 960 600">""")
        println(io, """<rect width="960" height="600" fill="white"/>""")
        println(io, """<g font-family="sans-serif" font-size="14" fill="#222">""")
        println(io, """<text x="80" y="28" font-size="20">Netlist SNSPD: source-equation moving-boundary reduction</text>""")
        @printf(io, "<text x=\"80\" y=\"51\">50 ohm readout; Isw = 21 uA; chosen constant L = %.0f nH</text>\n", 1e9*inductance)
        for (panel, trace, bias, ymax) in
            ((1, detection, 18, 16.0), (2, oscillation, 25, 24.0))
            left, top, width, height = 80.0, 90.0+(panel-1)*230, 840.0, 175.0
            @printf(io, "<text x=\"80\" y=\"%.1f\">Bias %d uA</text>\n", top-12, bias)
            for tick in 0:20:100
                x = left+width*tick/100
                @printf(io, "<path d=\"M %.2f %.2f v %.2f\" stroke=\"#ddd\"/>\n", x, top, height)
                @printf(io, "<text x=\"%.2f\" y=\"%.2f\" text-anchor=\"middle\">%d</text>\n", x, top+height+20, tick)
            end
            for tick in range(0, ymax; length=5)
                y = top+height*(1-tick/ymax)
                @printf(io, "<path d=\"M %.2f %.2f h %.2f\" stroke=\"#ddd\"/>\n", left, y, width)
                @printf(io, "<text x=\"68\" y=\"%.2f\" text-anchor=\"end\">%.0f</text>\n", y+5, tick)
            end
            @printf(io, "<path d=\"M %.2f %.2f v %.2f h %.2f\" fill=\"none\" stroke=\"#222\"/>\n", left, top, height, width)
            @printf(io, "<text x=\"24\" y=\"%.2f\" transform=\"rotate(-90 24 %.2f)\" text-anchor=\"middle\">Readout current / uA</text>\n", top+height/2, top+height/2)
            print(io, "<polyline fill=\"none\" stroke=\"#1559a0\" stroke-width=\"1.5\" points=\"")
            readout = branch_current(trace, "rreadoutshunt")
            for k in eachindex(trace.time)
                x = left+width*trace.time[k]/100e-9
                y = top+height*(1-1e6*readout[k]/ymax)
                @printf(io, "%.3f,%.3f ", x, y)
            end
            println(io, "\"/>")
        end
        println(io, """<text x="500" y="550" text-anchor="middle">Time / ns</text>""")
        println(io, """<text x="80" y="578" font-size="12">Original computed traces: qualitative thesis Figure 1-1 regimes, not a calibrated waveform match.</text>""")
        println(io, "</g></svg>")
    end
    return abspath(path)
end

"""
Compute an original two-panel illustration of the thesis Figure 1-1 operating
regimes. Bias/readout/trigger settings follow the supplied caption; 200 nH and
latest-root material parameters are disclosed choices, not recovered thesis fits.
"""
function snspd_netlist_demo(; output=normpath(joinpath(@__DIR__, "..", "plots", "snspd_operating_regimes.svg")))
    detection = snspd_figure_case(18e-6)
    oscillation = snspd_figure_case(25e-6)
    nswitch(trace) = count(e -> e.kind == :switching, trace.events)
    @assert nswitch(detection.trace) == 5
    @assert nswitch(oscillation.trace) > 10
    @assert maximum(abs, detection.trace.energy_balance) < 1e-18
    @assert maximum(abs, oscillation.trace.energy_balance) < 1e-18
    @assert all(e -> abs(e.current_after-e.current_before) < 1e-12,
                vcat(detection.trace.events, oscillation.trace.events))
    mkpath(dirname(output))
    path = write_snspd_svg(output, detection.trace, oscillation.trace,
                          detection.model.kinetic_inductance)
    parameters = hotspot_parameters(detection.model)
    println("Original netlist SNSPD illustration (not a calibrated thesis/SPICE reproduction)")
    @printf("Isw %.3f uA, Ihs %.3f uA; constant L %.1f nH\n",
            1e6*parameters.switching_current, 1e6*parameters.retrapping_current,
            1e9*detection.model.kinetic_inductance)
    for (bias, result) in ((18, detection), (25, oscillation))
        @printf("Bias %d uA: %d switches, peak readout %.4f uA, balance %.3g J\n",
                bias, nswitch(result.trace),
                1e6*maximum(branch_current(result.trace, "rreadoutshunt")),
                maximum(abs, result.trace.energy_balance))
    end
    println("SVG: ", path)
    return (; detection, oscillation, path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    snspd_netlist_demo()
end
