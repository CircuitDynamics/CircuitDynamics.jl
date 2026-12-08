# LTspice-parity deck suite. Every case is one SPICE deck that
# LTspice (`-b`) and `run_netlist` execute verbatim; the runner only appends an
# `.options` card (identical text for both simulators) for tolerance profiles.
module ParityDecks

export ParityCase, parity_cases, case_deck, select_cases, LT_BASE_OPTIONS, LT_TIGHT_OPTIONS, LT_SEMI_OPTIONS

"""
One benchmark deck. `analysis` is the deck's single analysis (LTspice batch
runs one). `metric`: `:waveform` (max |error| over the probes), `:period`
(relative oscillation period on `probes[1]`, crossing `threshold`), `:timing` (max shift of the `threshold` crossings on the probes,
in seconds), `:points` (DC/AC values, no tolerance sweep). `requires` lists engine features that may
be missing on this branch (`:b_time`, `:hard_switch`); the runner probes them
and reports the case as pending instead of failing.
"""
Base.@kwdef struct ParityCase
    name::String
    family::String
    size::Int                     # nominal node count (scaling axis)
    analysis::Symbol              # :tran, :ac, :op
    body::String                  # deck lines after the title, analysis card included
    probes::Vector{String}
    metric::Symbol = :waveform
    threshold::Float64 = 0.0
    requires::Vector{Symbol} = Symbol[]
    tier::Symbol = :default       # :default runs by default, :large needs --large
    note::String = ""
end

# Output options both simulators accept: no waveform compression and Float64
# data in LTspice's .raw (numdgt > 6); `run_netlist` ignores both.
const LT_BASE_OPTIONS = ".options plotwinsize=0 numdgt=15"
# Tight reference profile. Not the LTspice regression gate's (which adds abstol=1e-13 vntol=1e-10
# chgtol=1e-19): with chgtol ≤ 1e-18 LTspice returns a visibly different,
# non-converging waveform on the MOS inverter chain (docs/benchmarks/ltspice-parity.md).
const LT_TIGHT_OPTIONS = ".options reltol=1e-7 trtol=0.1"
const LT_SEMI_OPTIONS = ".options reltol=1e-6 trtol=0.1"

"""
Deck text: title, body, output options, optional extra `.options` card, `.end`.
`step_cap=true` (reference decks) adds `.tran` TMAX = TSTEP, so no step is
longer than the output spacing in either simulator.
"""
function case_deck(c::ParityCase; options::AbstractString="", step_cap::Bool=false)
    io = IOBuffer()
    println(io, "* parity: ", c.name)
    body = step_cap ? replace(c.body, r"(?m)^\.tran[ \t]+(\S+)[ \t]+(\S+)[ \t]*$" => s".tran \1 \2 0 \1") : c.body
    print(io, body)
    endswith(body, "\n") || println(io)
    println(io, LT_BASE_OPTIONS)
    isempty(options) || println(io, options)
    println(io, ".end")
    return String(take!(io))
end

save_card(probes) = ".save " * join(probes, " ") * "\n"

const D1N4148 = ".model D1N4148 D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p M=0.4 tt=20n)\n"
const NPN3904 = ".model Q2N3904 NPN(IS=1e-14 BF=300 VAF=100 IKF=0.4 BR=4 RB=20 RC=0.1 RE=0.1 " *
                "CJE=8p CJC=4p TF=350p TR=250n)\n"
# Level-1 MOS with overlap capacitances plus an explicit 20 fF load per stage
# (no CBD/CBS: LTspice uses depletion junction capacitances, CircuitDynamics constant
# ones). `tox` (intrinsic Meyer/charge-conserving gate charge) is a
# separate variant: the two simulators use different intrinsic charge models.
cmos_models(tox::Bool) = """
.model nm NMOS(level=1 vto=0.7 kp=110u gamma=0.4 phi=0.7 lambda=0.04$(tox ? " tox=20n" : "") cgso=0.3n cgdo=0.3n cgbo=0.1n)
.model pm PMOS(level=1 vto=-0.7 kp=50u gamma=0.5 phi=0.7 lambda=0.05$(tox ? " tox=20n" : "") cgso=0.3n cgdo=0.3n cgbo=0.1n)
"""

# --- linear interconnect ----------------------------------------------------

function rc_ladder(n::Int)
    io = IOBuffer()
    println(io, "V1 in 0 PULSE(0 1 0.1n 0.1n 0.1n 5n 10n)")
    println(io, "R0 in n1 10")
    for k in 1:n
        println(io, "C", k, " n", k, " 0 0.1p")
        k < n && println(io, "R", k, " n", k, " n", k + 1, " 10")
    end
    probes = unique(["V(n1)", "V(n$(min(10, n)))", "V(n$(min(100, n)))", "V(n$n)"])
    print(io, save_card(probes))
    println(io, ".tran 20p 20n")
    ParityCase(; name="rc_ladder_$n", family="RC ladder", size=n, analysis=:tran, body=String(take!(io)),
        probes, tier=n > 10_000 ? :large : :default,
        note="10 Ω / 0.1 pF sections, 1 V pulse train (0.1 ns edges), 20 ns")
end

function rlc_ladder(n::Int)
    io = IOBuffer()
    println(io, "V1 src 0 PULSE(0 1 0.1n 0.1n 0.1n 2n 4n)")
    println(io, "RS src n0 50")
    for k in 1:n
        println(io, "R", k, " n", k - 1, " m", k, " 0.5")
        println(io, "L", k, " m", k, " n", k, " 1n")
        println(io, "C", k, " n", k, " 0 0.4p")
    end
    println(io, "RL n", n, " 0 50")
    probes = unique(["V(n1)", "V(n$(min(50, n)))", "V(n$(min(200, n)))", "V(n$n)"])
    print(io, save_card(probes))
    println(io, ".tran 5p 5n")
    ParityCase(; name="rlc_ladder_$n", family="RLC ladder (lumped line)", size=2n, analysis=:tran,
        body=String(take!(io)), probes, tier=n > 10_000 ? :large : :default,
        note="0.5 Ω / 1 nH / 0.4 pF sections (Z0 = 50 Ω), matched source/load, 5 ns")
end

function rc_mesh(k::Int)
    io = IOBuffer()
    node(i, j) = "m$(i)_$(j)"
    println(io, "V1 in 0 PULSE(0 1 0.1n 0.1n 0.1n 5n 10n)")
    println(io, "R0 in ", node(1, 1), " 10")
    for i in 1:k, j in 1:k
        println(io, "C", i, "_", j, " ", node(i, j), " 0 0.1p")
        i < k && println(io, "RV", i, "_", j, " ", node(i, j), " ", node(i + 1, j), " 10")
        j < k && println(io, "RH", i, "_", j, " ", node(i, j), " ", node(i, j + 1), " 10")
    end
    c = cld(k, 2)
    probes = unique(["V($(node(1, 1)))", "V($(node(min(3, k), min(3, k))))", "V($(node(c, c)))", "V($(node(k, k)))"])
    print(io, save_card(probes))
    println(io, ".tran 10p 10n")
    ParityCase(; name="rc_mesh_$(k)x$(k)", family="2-D RC mesh", size=k * k, analysis=:tran,
        body=String(take!(io)), probes, tier=k * k > 10_000 ? :large : :default,
        note="10 Ω / 0.1 pF grid driven at a corner, 10 ns")
end

# --- device circuits -----------------------------------------------------------

function diode_bridge()
    body = D1N4148 * """
V1 a 0 SIN(0 10 1k)
RS a b 1
D1 b p D1N4148
D2 0 p D1N4148
D3 n b D1N4148
D4 n 0 D1N4148
RL p n 1k
CL p n 10u
.save V(b) V(p) V(n)
.tran 1u 5m
"""
    ParityCase(; name="diode_bridge", family="diode bridge rectifier", size=4, analysis=:tran, body,
        probes=["V(p)", "V(n)", "V(b)"], note="1N4148 full-wave bridge, 10 V / 1 kHz, 1 kΩ ∥ 10 µF, 5 ms")
end

const BJT_CE = NPN3904 * """
VCC vcc 0 12
VS src 0 SIN(0 10m 1k) AC 1
RS src in 50
CIN in b 10u
R1 vcc b 47k
R2 b 0 10k
RC vcc c 4.7k
Q1 c b e Q2N3904
RE e 0 1k
CE e 0 100u
COUT c out 10u
RL out 0 10k
"""

bjt_ce_op() = ParityCase(; name="bjt_ce_op", family="BJT CE amplifier", size=7, analysis=:op,
    body=BJT_CE * ".op\n", probes=["V(b)", "V(c)", "V(e)", "V(out)"], metric=:points,
    note="2N3904-like Gummel–Poon, divider bias, bypassed emitter")
bjt_ce_ac() = ParityCase(; name="bjt_ce_ac", family="BJT CE amplifier", size=7, analysis=:ac,
    body=BJT_CE * ".save V(out) V(c)\n.ac dec 50 10 100meg\n", probes=["V(out)", "V(c)"], metric=:points,
    note="small-signal gain, 10 Hz–100 MHz, 50 points/decade")
bjt_ce_tran() = ParityCase(; name="bjt_ce_tran", family="BJT CE amplifier", size=7, analysis=:tran,
    body=BJT_CE * ".save V(out) V(c) V(e)\n.tran 1u 3m\n", probes=["V(out)", "V(c)", "V(e)"],
    note="10 mV / 1 kHz input, 3 ms from the operating point")

function cmos_ring(n::Int; tox::Bool=false)
    isodd(n) || throw(ArgumentError("ring needs an odd stage count"))
    io = IOBuffer()
    print(io, cmos_models(tox))
    println(io, "VDD vdd 0 3.3")
    for k in 1:n
        out = k == n ? 1 : k + 1
        println(io, "MN", k, " r", out, " r", k, " 0 0 nm L=2u W=4u")
        println(io, "MP", k, " r", out, " r", k, " vdd vdd pm L=2u W=8u")
        tox || println(io, "CL", k, " r", out, " 0 20f")
    end
    println(io, ".ic V(r1)=0")
    probes = unique(["V(r1)", "V(r$(cld(n, 2)))"])
    print(io, save_card(probes))
    tstop = 6.5e-9 * n + 5e-9            # ≈ 10 periods (stage delay ≈ 0.3 ns)
    println(io, ".tran ", tstop / 2000, " ", tstop)
    ParityCase(; name=tox ? "cmos_ring_tox_$n" : "cmos_ring_$n", family="CMOS ring oscillator", size=n,
        analysis=:tran, body=String(take!(io)), probes, metric=:period, threshold=1.65,
        note=(tox ? "level-1 MOS with intrinsic gate charge (tox 20 nm)" : "level-1 MOS, overlap/junction caps + 20 fF load") *
             ", started by a held .ic; metric: mean period over ≈ 10 periods")
end

function cmos_chain(n::Int)
    io = IOBuffer()
    print(io, cmos_models(false))
    println(io, "VDD vdd 0 3.3")
    println(io, "VIN src 0 PULSE(0 3.3 1n 0.2n 0.2n 4n 8n)")
    println(io, "RIN src c0 100")
    for k in 1:n
        println(io, "MN", k, " c", k, " c", k - 1, " 0 0 nm L=2u W=4u")
        println(io, "MP", k, " c", k, " c", k - 1, " vdd vdd pm L=2u W=8u")
        println(io, "CL", k, " c", k, " 0 20f")
    end
    probes = unique(["V(c1)", "V(c$(cld(n, 2)))", "V(c$n)"])
    print(io, save_card(probes))
    tstop = 20e-9 + 0.4e-9 * n
    println(io, ".tran ", tstop / 2000, " ", tstop)
    ParityCase(; name="cmos_chain_$n", family="CMOS inverter chain", size=n, analysis=:tran,
        body=String(take!(io)), probes, metric=:timing, threshold=1.65, tier=n > 1000 ? :large : :default,
        note="level-1 MOS, overlap caps + 20 fF load, 8 ns pulse train through the chain; metric: edge times")
end

function opamp_filter()
    body = """
.subckt opamp inp inn out
G1 0 x inp inn 1m
RX x 0 100Meg
CX x 0 15.9p
B1 out 0 V=limit(V(x),-14,14)
.ends
VIN src 0 PULSE(-1 1 0 1u 1u 0.5m 1m)
R1 src a 10k
R2 a b 10k
C1 a o1 2.2n
C2 b 0 1.1n
X1 b o1 o1 opamp
R3 o1 c 10k
R4 c d 10k
C3 c out 2.2n
C4 d 0 1.1n
X2 d out out opamp
.save V(o1) V(out)
.tran 0.5u 3m
"""
    ParityCase(; name="opamp_filter", family="op-amp (behavioral) filter", size=10, analysis=:tran, body,
        probes=["V(o1)", "V(out)"],
        note="two unity-gain Sallen–Key stages (4th-order LP ≈ 10 kHz); op-amp = gm/RC pole + B-source rail limit")
end

transformer() = ParityCase(; name="transformer_rect", family="coupled-inductor transformer", size=5,
    analysis=:tran, body=D1N4148 * """
V1 src 0 SIN(0 5 10k)
R1 src p 1
L1 p 0 1m
L2 s 0 4m
K1 L1 L2 0.98
RSN s 0 3.3k
D1 s out D1N4148
CL out 0 10u
RL out 0 1k
.save V(p) V(s) V(out)
.tran 0.1u 2m
""", probes=["V(p)", "V(s)", "V(out)"],
    note="1:2 transformer (k = 0.98, 3.3 kΩ secondary damping), half-wave rectifier into 1 kΩ ∥ 10 µF, 10 kHz, 2 ms")

clipper() = ParityCase(; name="diode_clipper_b", family="diode clipper with B source", size=3, analysis=:tran,
    body=D1N4148 * """
V1 s 0 SIN(0 1 1k)
B1 in 0 V=2*V(s)+0.5*V(s)*V(s)*V(s)
R1 in out 1k
D1 out 0 D1N4148
D2 0 out D1N4148
.save V(in) V(out)
.tran 1u 3m
""", probes=["V(in)", "V(out)"], note="cubic B-source driver (V() only), antiparallel 1N4148 clamp")

clipper_time() = ParityCase(; name="diode_clipper_btime", family="diode clipper with B source", size=3,
    analysis=:tran, body=D1N4148 * """
B1 in 0 V=2*sin(2*pi*1k*time)+0.5*sin(2*pi*3k*time)
R1 in out 1k
D1 out 0 D1N4148
D2 0 out D1N4148
.save V(in) V(out)
.tran 1u 3m
""", probes=["V(in)", "V(out)"], requires=[:b_time],
    note="B source of `time` (sum of two sines), antiparallel 1N4148 clamp")

function buck(; hard::Bool=false)
    vh = hard ? "0" : "-0.5"
    body = """
.model SWMOD SW(Ron=10m Roff=1Meg Vt=2.5 Vh=$vh)
.model DSCH D(Is=1u Rs=0.05 N=1.05 Cjo=100p)
VIN vin 0 12
VG g 0 PULSE(0 5 0 10n 10n 4u 10u)
S1 vin sw g 0 SWMOD
D1 0 sw DSCH
L1 sw out 22u
C1 out 0 47u
RL out 0 5
.save V(sw) V(out)
.tran 10n 200u
"""
    ParityCase(; name=hard ? "buck_hard" : "buck_smooth", family="buck converter", size=4, analysis=:tran,
        body, probes=["V(out)"], requires=hard ? [:hard_switch] : Symbol[],
        note=hard ? "abrupt switch (Vh = 0, event-located in CircuitDynamics), 100 kHz, 200 µs start-up" :
             "smooth switch (Vh < 0, both simulators' smooth transition), 100 kHz, 200 µs start-up")
end

const CASES = ParityCase[]

"""All cases, default and large tiers (built once per process)."""
function parity_cases()
    isempty(CASES) || return CASES
    cases = CASES
    append!(cases, rc_ladder.([100, 1_000, 10_000, 100_000]))
    append!(cases, rlc_ladder.([100, 1_000, 10_000]))
    append!(cases, rc_mesh.([10, 32, 100, 316]))
    push!(cases, diode_bridge(), bjt_ce_op(), bjt_ce_ac(), bjt_ce_tran())
    append!(cases, cmos_ring.([5, 11, 21, 51, 101]))
    push!(cases, cmos_ring(21; tox=true))
    append!(cases, cmos_chain.([10, 100, 1_000, 10_000]))
    push!(cases, opamp_filter(), transformer(), clipper(), clipper_time(), buck(), buck(; hard=true))
    return cases
end

"""Cases by exact name or `prefix*`; without names, every case (`large=false` drops the large tier)."""
function select_cases(names=String[]; large::Bool=false)
    cases = copy(parity_cases())
    large || filter!(c -> c.tier != :large, cases)
    isempty(names) && return cases
    matches(c, n) = endswith(n, "*") ? startswith(c.name, chop(n)) : c.name == n
    chosen = filter(c -> any(n -> matches(c, n), names), parity_cases())
    isempty(chosen) && throw(ArgumentError("no parity case matches $(names)"))
    return chosen
end

end # module
