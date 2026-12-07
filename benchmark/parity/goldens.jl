# Device golden references: small decks whose committed
# reference values come from LTspice XVII (an independent simulator), so the
# test (test/regression/device_goldens.jl) needs no LTspice.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/goldens.jl
#
# For every case: LTspice runs the deck plus `lt_options` (tight); transient
# waveforms are linearly interpolated onto the deck's `.tran` output grid from
# an LTspice run whose TMAX is 1/50 of the deck's, so interpolation error is
# far below the tolerances. CircuitDynamics runs the
# deck as committed; per probe the measured discrepancy `d` sets the tolerance
# `max(margin*d, atol_floor + rtol_floor*max|ref|)`, recorded with `d`.
using CircuitDynamics
using TOML
using Dates

include(joinpath(@__DIR__, "ltspice.jl"))
using .ParityLTspice

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const FIXTURES = joinpath(ROOT, "test", "fixtures", "golden_devices")
const WORK = joinpath(ROOT, "benchmark", "results", "parity", "goldens")
const MARGIN = 4.0

Base.@kwdef struct Golden
    name::String
    description::String
    deck::String
    analysis::String
    probes::Vector{String}
    lt_options::String = ".options reltol=1e-9 abstol=1e-15 vntol=1e-12"
    atol_floor::Float64 = 1e-9      # absolute floor (V or A)
    rtol_floor::Float64 = 1e-6      # relative to max |reference| of the probe
end

const OUTPUT = ".options plotwinsize=0 numdgt=15\n"

const GOLDENS = [
    Golden(name="diode_dc", description="SPICE diode I–V with series resistance (1N4148-like)",
        deck="""* diode I-V
.model DR D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p M=0.4 tt=20n)
V1 a 0 0
R1 a b 10
D1 b 0 DR
.dc V1 -1 1.5 0.05
""", analysis="dc", probes=["I(V1)", "V(b)"], atol_floor=1e-12),
    Golden(name="diode_breakdown_dc", description="SPICE diode reverse breakdown (BV, IBV) and forward branch",
        deck="""* zener
.model DZ D(Is=1e-14 Rs=1 BV=5.1 IBV=1m)
V2 z 0 0
D2 z 0 DZ
.dc V2 -6 0.8 0.1
""", analysis="dc", probes=["I(V2)"], atol_floor=1e-12),
    Golden(name="bjt_dc", description="Gummel–Poon NPN output characteristics (IB family) with RB/RC/RE, VAF, IKF",
        deck="""* npn output characteristics
.model QN NPN(IS=1e-14 BF=300 VAF=100 IKF=0.4 BR=4 RB=20 RC=0.1 RE=0.1 ISE=1e-13 NE=1.6)
VCE c 0 0
IB 0 b 0
Q1 c b 0 QN
.dc VCE 0 5 0.1 IB 2u 10u 4u
""", analysis="dc", probes=["I(VCE)", "V(b)"], atol_floor=1e-12),
    Golden(name="pnp_gummel_dc", description="Gummel–Poon PNP Gummel plot (VEB sweep, low-current recombination)",
        deck="""* pnp gummel
.model QP PNP(IS=1e-14 BF=200 VAF=80 IKF=0.1 ISE=1e-13 NE=1.8 BR=3 VAR=20)
VEB e 0 0
VCB 0 c 2
Q1 c 0 e QP
.dc VEB 0.3 0.9 0.01
""", analysis="dc", probes=["I(VEB)", "I(VCB)"], atol_floor=1e-14),
    Golden(name="nmos_dc", description="Level-1 NMOS output family with body effect (VBS = -1 V) and CLM",
        deck="""* nmos family
.model nm NMOS(level=1 vto=0.7 kp=110u gamma=0.4 phi=0.7 lambda=0.04)
VDS d 0 0
VGS g 0 0
VB b 0 -1
M1 d g 0 b nm L=2u W=4u
.dc VDS 0 3.3 0.1 VGS 1 3 0.5
""", analysis="dc", probes=["I(VDS)"], atol_floor=1e-12),
    Golden(name="pmos_dc", description="Level-1 PMOS transfer curves, body bias, incl. source/drain swap (V(d) > V(s))",
        deck="""* pmos transfer
.model pm PMOS(level=1 vto=-0.7 kp=50u gamma=0.5 phi=0.7 lambda=0.05)
VS s 0 3.3
VBK b 0 5
VD d 0 0
VG g 0 0
M1 d g s b pm L=2u W=8u
.dc VG 0 3.3 0.1 VD 0 5 2.5
""", analysis="dc", probes=["I(VD)"], atol_floor=1e-12),
    Golden(name="jfet_dc", description="Shichman–Hodges NJF output family with CLM",
        deck="""* njf family
.model JN NJF(VTO=-2 BETA=1m LAMBDA=0.02)
VDS d 0 0
VGS g 0 0
J1 d g 0 JN
.dc VDS 0 5 0.1 VGS -1.5 0 0.5
""", analysis="dc", probes=["I(VDS)"], atol_floor=1e-12),
    Golden(name="behavioral_dc", description="B sources (V= and I=) with limit/tanh/exp of node voltages",
        deck="""* behavioral transfer
V1 a 0 0
R1 a 0 1k
B1 b 0 V=limit(3*V(a)-0.5*V(a)**3,-2,2)
RB b 0 1k
B2 0 c I=1m*tanh(2*V(a))+1u*exp(V(a))
RC c 0 1k
.dc V1 -2 2 0.05
""", analysis="dc", probes=["V(b)", "V(c)"], atol_floor=1e-12),
    Golden(name="bjt_ce_ac", description="Small-signal gain of a 2N3904-like CE amplifier about its operating point",
        deck="""* ce amplifier ac
.model QN NPN(IS=1e-14 BF=300 VAF=100 IKF=0.4 BR=4 RB=20 RC=0.1 RE=0.1 CJE=8p CJC=4p TF=350p TR=250n)
VCC vcc 0 12
VS src 0 0 AC 1
RS src in 50
CIN in b 10u
R1 vcc b 47k
R2 b 0 10k
RC vcc c 4.7k
Q1 c b e QN
RE e 0 1k
CE e 0 100u
COUT c out 10u
RL out 0 10k
.ac dec 10 10 100meg
""", analysis="ac", probes=["V(out)", "V(c)"], atol_floor=1e-9),
    Golden(name="diode_rectifier_tran", description="1N4148-like half-wave rectifier with RC load (adaptive TD)",
        deck="""* half-wave rectifier
.model DR D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p M=0.4 tt=20n)
V1 a 0 SIN(0 5 10k)
RS a b 10
D1 b out DR
CL out 0 1u
RL out 0 1k
.options reltol=1e-6
.tran 2u 200u 0 2u
""", analysis="tran", probes=["V(out)", "V(b)"], lt_options=".options reltol=1e-7 trtol=0.1",
        atol_floor=1e-5, rtol_floor=1e-5),
    Golden(name="bjt_ce_tran", description="CE amplifier transient from its operating point (charge storage, CLM)",
        deck="""* ce amplifier tran
.model QN NPN(IS=1e-14 BF=300 VAF=100 IKF=0.4 BR=4 RB=20 RC=0.1 RE=0.1 CJE=8p CJC=4p TF=350p TR=250n)
VCC vcc 0 12
VS src 0 SIN(0 20m 10k)
RS src in 50
CIN in b 10u
R1 vcc b 47k
R2 b 0 10k
RC vcc c 4.7k
Q1 c b e QN
RE e 0 1k
CE e 0 100u
.options reltol=1e-6
.tran 2u 200u 0 2u
""", analysis="tran", probes=["V(c)", "V(e)"], lt_options=".options reltol=1e-7 trtol=0.1",
        atol_floor=1e-5, rtol_floor=1e-5),
    Golden(name="cmos_inverter_tran", description="Level-1 CMOS inverter step response (overlap caps, load C)",
        deck="""* cmos inverter
.model nm NMOS(level=1 vto=0.7 kp=110u gamma=0.4 phi=0.7 lambda=0.04 cgso=0.3n cgdo=0.3n cgbo=0.1n)
.model pm PMOS(level=1 vto=-0.7 kp=50u gamma=0.5 phi=0.7 lambda=0.05 cgso=0.3n cgdo=0.3n cgbo=0.1n)
VDD vdd 0 3.3
VIN src 0 PULSE(0 3.3 1n 0.2n 0.2n 4n 8n)
RIN src in 100
M1 out in 0 0 nm L=2u W=4u
M2 out in vdd vdd pm L=2u W=8u
CL out 0 50f
.options reltol=1e-6
.tran 0.05n 10n 0 0.05n
""", analysis="tran", probes=["V(out)", "V(in)"], lt_options=".options reltol=1e-7 trtol=0.1",
        atol_floor=1e-4, rtol_floor=1e-5),
    Golden(name="switch_tran", description="Smooth voltage-controlled switch (Vh < 0) chopping an RC load",
        deck="""* smooth switch
.model SWM SW(Ron=1 Roff=1Meg Vt=2.5 Vh=-0.5)
VIN vin 0 5
VC c 0 PULSE(0 5 0 1u 1u 4u 10u)
S1 vin s c 0 SWM
RL s out 100
CL out 0 10n
RD out 0 1k
.options reltol=1e-6
.tran 0.2u 20u 0 0.2u
""", analysis="tran", probes=["V(out)", "V(s)"], lt_options=".options reltol=1e-7 trtol=0.1",
        atol_floor=1e-5, rtol_floor=1e-5),
]

function lt_reference(g::Golden, dir)
    path = joinpath(dir, g.name * ".cir")
    deck = g.deck
    if g.analysis == "tran"
        # LTspice's steps ≤ TMAX/50, so linear interpolation onto the output grid
        # stays far below the tolerances (a 2 µs step on a 5 V, 10 kHz sine
        # would already interpolate with ~10 mV error).
        deck = replace(deck, r"(?m)^\.tran[ \t]+(\S+)[ \t]+(\S+)[ \t]+(\S+)[ \t]+(\S+)[ \t]*$" =>
            m -> (t = split(m); ".tran $(t[2]) $(t[3]) $(t[4]) $(spice_number(t[5]) / 50)"))
    end
    write(path, deck * OUTPUT * g.lt_options * "\n.end\n")
    r = run_ltspice(path; timeout=120)
    r.status == :ok || error("LTspice failed on $(g.name): $(r.failure)")
    plot = first(read_raw(r.raw))
    return plot, decode_log(read(r.log))
end

function interpolate_linear(t, x, tq)
    i = clamp(searchsortedlast(t, tq), 1, length(t) - 1)
    t[i+1] == t[i] && return x[i+1]
    return x[i] + (tq - t[i]) / (t[i+1] - t[i]) * (x[i+1] - x[i])
end

function main()
    mkpath(FIXTURES); mkpath(WORK)
    for g in GOLDENS
        plot, log = lt_reference(g, WORK)
        run = run_netlist(g.deck * ".end\n")
        result = run[g.analysis]
        scale = result.scale
        lt_scale = abs.(real.(plot.data[:, 1]))
        entry = Dict{String,Any}("name" => g.name, "description" => g.description, "deck" => g.deck,
            "analysis" => g.analysis, "scale" => scale)
        probes = Any[]
        for p in g.probes
            ref = if g.analysis == "tran"
                # LTspice's own steps (tight) → the deck's output grid.
                x = real.(plot[p])
                [interpolate_linear(lt_scale, x, t) for t in scale]
            else
                length(lt_scale) == length(scale) && maximum(abs.(lt_scale .- abs.(scale))) <= 1e-9 * maximum(abs, scale) ||
                    error("$(g.name): LTspice and CircuitDynamics sweep points differ")
                plot[p]
            end
            ours = result[p]
            d = maximum(abs.(ours .- ref))
            peak = maximum(abs, ref)
            tol = max(MARGIN * d, g.atol_floor + g.rtol_floor * peak)
            probe = Dict{String,Any}("name" => p, "tolerance" => tol, "measured_discrepancy" => d)
            if eltype(ref) <: Complex
                probe["reference_re"] = real.(ref); probe["reference_im"] = imag.(ref)
            else
                probe["reference"] = Float64.(real.(ref))
            end
            push!(probes, probe)
            println(rpad(g.name, 22), rpad(p, 10), " discrepancy ", round(d; sigdigits=3), "  tolerance ",
                round(tol; sigdigits=3), "  (peak ", round(peak; sigdigits=3), ")")
        end
        entry["probe"] = probes
        entry["provenance"] = Dict{String,Any}(
            "reference" => "LTspice batch (-b) run of `deck` plus `$(g.lt_options)` and Float64 output " *
                           "(plotwinsize=0, numdgt=15)" * (g.analysis == "tran" ?
                           ", with .tran TMAX divided by 50; its time steps linearly interpolated onto the deck's .tran output grid" : ""),
            "simulator" => strip(plot.command), "generated" => string(Dates.today()),
            "generator" => "benchmark/parity/goldens.jl",
            "tolerance_rule" => "max($(MARGIN) × measured CircuitDynamics–LTspice discrepancy, atol_floor + rtol_floor·max|reference|)",
            "atol_floor" => g.atol_floor, "rtol_floor" => g.rtol_floor,
            "lt_log_method" => (m = match(r"(?m)^method\s*=\s*(.+)$", log); m === nothing ? "n/a" : strip(m[1])))
        open(io -> TOML.print(io, entry; sorted=true), joinpath(FIXTURES, g.name * ".toml"), "w")
    end
end

main()
