# CMOS ring oscillator from a SPICE deck (`run_netlist`).
#
#   julia --project=. examples/cmos_ring_oscillator.jl [stages]
#
# An odd number of level-1 MOS inverters (`spice.nmos`/`spice.pmos`) with
# Meyer gate charges and overlap capacitances, an ideal 1.8 V supply (device
# charges across an ideal source are handled by the TD initialization), a
# `.ic` kick and adaptive TD. The period is measured twice: by `.meas TRIG/TARG`
# in the deck and independently from the waveform's mid-supply crossings.
using CircuitDynamics

function ring_deck(; stages=5, vdd=1.8, tstop=4e-9, load=5e-15)
    isodd(stages) && stages >= 3 || throw(ArgumentError("a ring needs an odd number (≥ 3) of inverters"))
    inverters = map(1:stages) do k
        input, output = "n$k", "n$(mod1(k + 1, stages))"
        """
        M$(k)p $output $input vdd vdd pm W=2u L=0.18u
        M$(k)n $output $input 0 0 nm W=1u L=0.18u
        C$k $output 0 $load"""
    end
    half = vdd / 2
    return """$stages-stage CMOS ring oscillator
    .model nm NMOS(VTO=0.5 KP=200u LAMBDA=0.02 CGSO=1n CGDO=1n)
    .model pm PMOS(VTO=-0.5 KP=80u LAMBDA=0.02 CGSO=1n CGDO=1n)
    VDD vdd 0 $vdd
    $(join(inverters, "\n"))
    .ic V(n1)=$vdd V(n2)=0
    .tran 1p $tstop
    .meas tran vpp PP V(n1) FROM=$(tstop / 2) TO=$tstop
    .meas tran period TRIG V(n1) VAL=$half RISE=2 TARG V(n1) VAL=$half RISE=3
    .end"""
end

"Times at which `y` rises through `level` (linear interpolation)."
function rising_crossings(t, y, level)
    crossings = Float64[]
    for k in 1:(length(y) - 1)
        if y[k] < level <= y[k + 1]
            push!(crossings, t[k] + (level - y[k]) * (t[k + 1] - t[k]) / (y[k + 1] - y[k]))
        end
    end
    return crossings
end

function cmos_ring_oscillator(; stages=5, vdd=1.8, tstop=4e-9)
    run = run_netlist(ring_deck(; stages, vdd, tstop))
    tran = run["tran"]
    v1 = tran["V(n1)"]
    edges = rising_crossings(tran.scale, v1, vdd / 2)
    length(edges) >= 3 || error("the ring did not oscillate within tstop=$tstop")
    period_waveform = sum(diff(edges[2:end])) / (length(edges) - 2)
    period_meas = measurement(run, "period")
    return (; run, stages, period_meas, period_waveform, frequency=1 / period_waveform,
        vpp=measurement(run, "vpp"), accepted_steps=tran.solution.accepted_steps,
        stage_delay=period_waveform / (2stages))
end

if abspath(PROGRAM_FILE) == @__FILE__
    stages = isempty(ARGS) ? 5 : parse(Int, ARGS[1])
    elapsed = @elapsed r = cmos_ring_oscillator(; stages)
    println("$(r.stages)-stage ring: period $(round(r.period_meas * 1e12; digits=2)) ps (.meas), ",
        "$(round(r.period_waveform * 1e12; digits=2)) ps (mean of crossings), ",
        "f = $(round(r.frequency / 1e6; digits=1)) MHz")
    println("stage delay $(round(r.stage_delay * 1e12; digits=2)) ps, V(n1) swing $(round(r.vpp; digits=3)) V, ",
        "$(r.accepted_steps) accepted steps, $(round(elapsed; digits=2)) s (incl. compilation)")
end
