module MetaComponentsExample

using CircuitDynamics
using Printf

include(joinpath(@__DIR__, "netlist_resonator_plots.jl"))
include(joinpath(@__DIR__, "..", "circuits", "metacomponents.jl"))
using .MetaComponentCircuits: rc_pair, resonator_pair
const Plot = NetlistResonatorPlots

function comparison_data(; resonator_samples=400)
    rc = rc_pair()
    rf = Frequency(10.0 .^ range(1, 4; length=201))
    rc_ac = solve_ac(rc.hierarchy, rf)
    rc_ref_ac = solve_ac(rc.direct, rf)
    rc_times = collect(range(0, 10e-3; length=1001))
    rc_td = solve_transient(rc.hierarchy, rc_times)
    rc_ref_td = solve_transient(rc.direct, rc_times)
    tone = solve_harmonics(rc.hierarchy, 100, 3)
    hb = solve_hb(HBProblem(100, 3, rc.hierarchy; nodes=["fast", "slow"]))
    hb.converged || error("hierarchical RC harmonic balance did not converge")
    rc_ac_error = maximum(maximum(abs, node_voltage(rc_ac, node) - node_voltage(rc_ref_ac, node))
        for node in ("fast", "slow"))
    rc_td_error = maximum(maximum(abs, node_voltage(rc_td, node) - node_voltage(rc_ref_td, node))
        for node in ("fast", "slow"))
    hb_error = maximum(maximum(abs, hb.voltage[k, :] - node_voltage(tone, node))
        for (k, node) in enumerate(("fast", "slow")))
    rc_ac_error < 1e-12 && rc_td_error < 1e-12 && hb_error < 1e-12 ||
        error("hierarchical RC and flat reference do not agree")

    resonator = resonator_pair()
    f0 = 1/(2pi*sqrt(1e-6*1e-12))
    frequency = Frequency(range(135e6, 170e6; length=801))
    ac = solve_ac(resonator.hierarchy, frequency)
    ref_ac = solve_ac(resonator.direct, frequency)
    points = ceil(Int, 300e-9*f0*resonator_samples)
    times = collect(range(0, points/(f0*resonator_samples); length=points+1))
    td = solve_transient(resonator.hierarchy, times; initial=Dict())
    ref_td = solve_transient(resonator.direct, times; initial=Dict())
    ac_error = maximum(maximum(abs, node_voltage(ac, node) - node_voltage(ref_ac, node))
        for node in ("left", "right"))
    td_error = maximum(maximum(abs, node_voltage(td, node) - node_voltage(ref_td, node))
        for node in ("left", "right"))
    ac_error < 1e-9 && td_error < 1e-10 ||
        error("hierarchical resonators and flat reference do not agree")
    return (; rc, rc_ac, rc_ref_ac, rc_td, rc_ref_td, rc_ac_error, rc_td_error,
              hb_error, resonator, ac, ref_ac, td, ref_td, ac_error, td_error)
end

function comparison_plot(data)
    series, panel = Plot.series, Plot.panel
    panels = [
        panel(1, "Reusable RC cells: frequency response", "Same definition, different parameters; dashed curves are manually flat",
            [series(result.frequency.hz, abs.(node_voltage(result, node)), label, color; dashed)
             for (result, node, label, color, dashed) in [
                 (data.rc_ac, "fast", "Fast", "#2563eb", false),
                 (data.rc_ref_ac, "fast", "Flat fast", "#64748b", true),
                 (data.rc_ac, "slow", "Slow", "#d97706", false),
                 (data.rc_ref_ac, "slow", "Flat slow", "#a855f7", true)
             ]];
            position=(90,165,450,225), xlabel="Frequency (Hz)", ylabel="Output / drive",
            xlim=(10,10000), ylim=(0,1.05), xscale=:log, xticks=[10,100,1000,10000]),
        panel(2, "The same RC cells respond to a pulse", "1 V trapezoidal drive; RC time constants are 1 ms and 3 ms",
            [series(data.rc_td.time .* 1e3, node_voltage(result, node), label, color; dashed)
             for (result, node, label, color, dashed) in [
                 (data.rc_td, "drive", "Drive", "#64748b", true),
                 (data.rc_td, "fast", "Fast", "#2563eb", false),
                 (data.rc_td, "slow", "Slow", "#d97706", false)
             ]];
            position=(695,165,450,225), xlabel="Time (ms)", ylabel="Voltage (V)",
            xlim=(0,10), ylim=(0,1.05)),
        panel(3, "Nested resonators: self and cross response", "Unit left AC current; both meta-components use the same tank body",
            [series(data.ac.frequency.hz .* 1e-6, abs.(node_voltage(result,node)) ./ 1e3, label,color; dashed)
             for (result,node,label,color,dashed) in [
                 (data.ac,"left","Self","#2563eb",false), (data.ac,"right","Cross","#d97706",false),
                 (data.ref_ac,"right","Flat cross","#64748b",true)]];
            position=(90,645,450,225), xlabel="Frequency (MHz)", ylabel="Transimpedance (kOhm)",
            xlim=(135,170), ylim=(0,55)),
        panel(4, "Pulse one resonator, observe both", "Dashed right response is a separate manually flattened simulation",
            [series(data.td.time .* 1e9, node_voltage(result,node), label,color; dashed)
             for (result,node,label,color,dashed) in [
                 (data.td,"left","Left","#2563eb",false), (data.td,"right","Right","#d97706",false),
                 (data.ref_td,"right","Flat right","#64748b",true)]];
            position=(695,645,450,225), xlabel="Time (ns)", ylabel="Voltage (V)",
            xlim=(0,300), ylim=(-1.1,1.1))
    ]
    return Plot.document("Reusable meta-components: one model, all analyses",
        "Hierarchy is elaborated before MNA; no separate time-domain or frequency-domain circuit definition",
        panels, @sprintf("Flat-reference errors: RC AC %.2g V, TD %.2g V; resonator AC %.2g Ohm, TD %.2g V; RC HB %.2g V.",
            data.rc_ac_error,data.rc_td_error,data.ac_error,data.td_error,data.hb_error); height=1030)
end

function main(; output=normpath(joinpath(@__DIR__, "..", "plots")))
    data = comparison_data()
    mkpath(output)
    write(joinpath(output,"metacomponents_comparison.svg"), comparison_plot(data))
    html = """<!doctype html><html lang="en"><meta charset="utf-8">
    <title>Reusable meta-component comparison</title>
    <style>body{font:16px system-ui;max-width:1250px;margin:30px auto;padding:0 20px;color:#0f172a}
    img{width:100%;height:auto}pre{overflow:auto;padding:20px;background:#f1f5f9}
    p{line-height:1.6}code{background:#f1f5f9}</style>
    <h1>Reusable circuit models, not separate TD and FD definitions</h1>
    <p>Each component defines named pins, parameter defaults and an electrical body.
    The slow RC cell and right readout tank contain a nested X instance. The hierarchy
    expands into ordinary R/L/C and independent sources before every solver runs.
    Dashed reference curves are separate, manually flat circuits with identical physics.</p>
    <img src="metacomponents_comparison.svg" alt="RC and resonator hierarchy versus flat references in frequency and time">
    <h2>How these results are calculated</h2>
    <p>The RC AC gain is the output-voltage magnitude for a unit peak drive.
    Its analytic value is |1/(1+j*2*pi*f*R*C)|. Both pulsed RC responses integrate
    the same compiled E*dx/dt+K*x=b(t), with automatically scheduled PULSE corners.
    RC harmonic balance is also checked against the positive Fourier coefficients
    of the linear harmonic solve (one-half of the AC peak phasor).</p>
    <p>The tank AC curves are |Vleft/Ileft| and |Vright/Ileft|, with a unit left
    current phasor. The transient instead uses a single 1 mA trapezoidal pulse
    from zero stored energy, showing coupling and ringing. These are distinct
    excitations, not an AC phasor plotted as a pulse. The equality tested here is
    hierarchy versus its manually flattened counterpart, not a new TD/FD accuracy
    certificate. The existing hybridization dashboard supplies spectral convergence.</p>
    <p>Custom symbol identifiers are presentation metadata. The separate schematic
    integration will render custom geometry or a named pin-ordered box; those
    schematics are not generated by this example. An instance without an electrical
    definition fails simulation explicitly. The shunt-inductor tanks exercise
    AC and TD; they do not bypass the current HB reduction's DC elimination limit.</p>
    <h2>Reusable resonator netlist</h2>
    <pre>$(Plot.escape_xml(netlist_text(data.resonator.hierarchy)))</pre></html>"""
    write(joinpath(output,"metacomponents_comparison.html"),html)
    @printf("Hierarchy / flat errors: RC AC %.3g, RC TD %.3g, RC HB %.3g; tank AC %.3g, tank TD %.3g\n",
        data.rc_ac_error,data.rc_td_error,data.hb_error,data.ac_error,data.td_error)
    println("Comparison dashboard: ", joinpath(output,"metacomponents_comparison.html"))
    return data
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

end
