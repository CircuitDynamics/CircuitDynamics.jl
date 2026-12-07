# BJT common-emitter amplifier: `.op` and `.ac` from a SPICE deck.
#
#   julia --project=. examples/bjt_amplifier.jl
#
# A voltage-divider-biased NPN stage (Gummel–Poon subset, `spice.npn`) with a
# bypassed emitter resistor. The operating point gives the collector current;
# the mid-band AC gain is compared with the hand estimate -gm (RC ‖ ro).
using CircuitDynamics

function amplifier_deck(; rc=4.7e3, re=1e3, bf=100, vaf=50, vcc=12)
    return """common-emitter amplifier
    .param rc=$rc
    .model qn NPN(IS=1e-15 BF=$bf VAF=$vaf CJE=5p CJC=2p TF=0.3n)
    VCC vcc 0 $vcc
    VIN in 0 DC 0 AC 1
    CIN in b 10u
    RB1 vcc b 100k
    RB2 b 0 22k
    RC vcc c {rc}
    RE e 0 $re
    CE e 0 100u
    Q1 c b e qn
    .op
    .ac dec 20 10 100meg
    .meas ac gain MAX mag(V(c))
    .meas ac f3db WHEN mag(V(c))=gain/sqrt(2) FALL=1
    .end"""
end

function bjt_amplifier(; rc=4.7e3, bf=100, vaf=50, vcc=12, parameters=Dict())
    run = run_netlist(amplifier_deck(; rc, bf, vaf, vcc); parameters)
    rc = get(parameters, "rc", rc)
    op = run["op"]
    vc, vb, ve = op["V(c)"][1], op["V(b)"][1], op["V(e)"][1]
    ic = (vcc - vc) / rc
    vt = 0.025852                                  # kT/q at 27 °C
    gm = ic / vt
    ro = (vaf + vc - ve) / ic
    estimate = gm * rc * ro / (rc + ro)
    ac = run["ac"]
    return (; run, vb, vc, ve, ic, gm, ro, gain=measurement(run, "gain"), estimate,
        f3db=measurement(run, "f3db"), frequency=ac.scale, response=ac["V(c)"])
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = bjt_amplifier()
    println("operating point: V(b)=$(round(r.vb; digits=4)) V, V(c)=$(round(r.vc; digits=4)) V, ",
        "V(e)=$(round(r.ve; digits=4)) V, Ic=$(round(r.ic * 1e3; digits=4)) mA")
    println("mid-band gain $(round(r.gain; digits=2)) V/V ($(round(20log10(r.gain); digits=2)) dB); ",
        "hand estimate gm(RC‖ro) = $(round(r.estimate; digits=2)) V/V")
    println("upper -3 dB frequency ≈ $(round(r.f3db / 1e6; digits=3)) MHz")
end
