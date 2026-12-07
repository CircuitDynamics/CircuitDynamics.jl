# Diode mixer in multi-tone harmonic balance with an S-parameter filter block.
#
#   julia --project=. examples/diode_mixer_hb.jl
#
# A SPICE-model diode (`spice.diode`) is pumped by an LO at f1 and driven by a
# small RF tone at f2. Its output passes through a two-port L–C low-pass that is
# given only as S-parameters (a `Network`, as a Touchstone file would provide)
# and enters the nonlinear HB problem as an exact frequency-domain
# `LinearBlock`. The intermediate frequency f2 - f1 is read with `mixing_index`.
# The same filter written as circuit elements is solved as a reference, and a
# vector-fitted (causal, passive) model of the sampled S-parameters is shown as
# the alternative when the data are tabulated off the mixing grid.
using CircuitDynamics

const MIXER_FILTER = """
.port 1 a 0 50
.port 2 out 0 50
L1 a f1 1e-2
R4 f1 f2 2
C1 f2 0 2e-6
L2 f2 f3 5e-3
R5 f3 out 1
R3 f2 0 200
"""

mixer_deck(; filter_elements=false) = """diode mixer
VLO s m DC 0.4
VRF m 0 DC 0
R1 s a 50
D1 a 0 dmix
RL out 0 80
.model dmix D(IS=1e-6 N=3.87 CJO=1u TT=100u)
""" * (filter_elements ? join(filter(l -> !startswith(l, ".port"), split(strip(MIXER_FILTER), '\n')), "\n") : "") *
    "\n.end"

# `lo`/`rf` are half-peak coefficients (amplitudes 2lo, 2rf), the HB source convention.
function diode_mixer_hb(; f1=1000.0, f2=1150.0, order=4, lo=0.2, rf=0.05, fit_poles=6)
    full = spice_compile(spice_circuit(mixer_deck(; filter_elements=true)))
    bare = spice_compile(spice_circuit(mixer_deck()))
    # S-parameters of the filter on the exact mixing-product grid of the HB problem.
    spectra = Dict("vlo" => Dict((0, 0) => 0.4, (1, 0) => lo), "vrf" => Dict((0, 1) => rf))
    problem(c, blocks) = MultiToneHBProblem(c, [f1, f2], DiamondTruncation(order); source_spectra=spectra,
        linear_blocks=blocks)
    grid = Frequency(sort(unique(abs.(mixing_frequencies(problem(full, []))))))
    sparams = netlist_network(parse_netlist(MIXER_FILTER), grid)
    solve(p) = solve_hb(p; operating_point=:auto, atol=1e-13, rtol=1e-11)
    reference = solve(problem(full, []))
    with_block = solve(problem(bare, [LinearBlock(sparams, ["a", "out"]; name="lowpass")]))
    # Tabulated data off the mixing grid: vector fit to a causal rational model.
    sweep = Frequency(collect(range(0, 20e3; length=397)))
    model = vector_fit(netlist_network(parse_netlist(MIXER_FILTER), sweep); poles=fit_poles)
    fitted = solve(problem(bare, [LinearBlock(model, ["a", "out"])]))
    p = reference.problem
    if_index = mixing_index(p, (-1, 1))
    out = node_voltage(reference, "out")
    scale = maximum(abs, out)
    return (; reference, with_block, fitted, model, fit_poles, if_frequency=f2 - f1,
        if_amplitude=2abs(out[if_index]), dc_out=real(out[mixing_index(p, (0, 0))]),
        block_error=maximum(abs, node_voltage(with_block, "out") - out) / scale,
        fit_error=maximum(abs, node_voltage(fitted, "out") - out) / scale)
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = diode_mixer_hb()
    println("IF at $(r.if_frequency) Hz: amplitude $(round(r.if_amplitude * 1e3; digits=4)) mV; ",
        "DC output $(round(r.dc_out * 1e3; digits=3)) mV")
    println("S-parameter block vs filter elements: max relative difference $(round(r.block_error; sigdigits=2))")
    println("vector-fitted block ($(r.fit_poles) poles, passive=$(r.model.passive), RMS fit ",
        "$(round(r.model.rms_error; sigdigits=2))): max relative difference $(round(r.fit_error; sigdigits=2))")
end
