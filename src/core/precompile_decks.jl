# Representative SPICE decks for the PrecompileTools workload.
#
# Before these decks, the package workload (`precompile.jl`) covered the
# programmatic API but not the SPICE path: in a fresh process the first
# `run_netlist` of a deck with devices took 2–4.5 s per new device type
# (docs/benchmarks/ltspice-parity.md). These decks exercise every SPICE element and
# analysis kind that `run_netlist` dispatches on, with each device model in its
# common internal-node variants and ordered pairs, so that code is cached in
# the package image.
#
# Integration: `_precompile_extra_decks` in `precompile.jl` runs
# `precompile_workload_decks()` (deck texts) when this file is included before
# it; the block at the end adds result access and `.raw` I/O.

const _PRECOMPILE_DECKS = [
    "linear" => """
* linear: R/L/C/K, E/G/F/H, all source waveforms, .step/.meas
.param rload=1k
V1 in 0 PULSE(0 1 1n 1n 1n 20n 50n) AC 1
V2 s2 0 SIN(0 0.1 10meg)
V3 s3 0 PWL(0 0 10n 1 20n 0.5)
V4 s4 0 EXP(0 1 1n 5n 30n 5n)
I1 0 s5 SFFM(0 1m 10meg 2 1meg)
R1 in a 50
L1 a b 100n
C1 b 0 10p
L2 c 0 100n
K1 L1 L2 0.9
R2 c 0 {rload}
E1 e 0 b 0 2
G1 0 g b 0 1m
R3 e g 1k
R4 g 0 1k
VS h1 0 0
F1 0 f VS 2
R5 f 0 100
H1 hh 0 VS 10
R6 s2 h1 100
R7 hh 0 1k
R8 s3 0 1k
R9 s4 0 1k
R10 s5 0 1k
.step param rload list 1k 2k
.meas tran vmax MAX V(b)
.op
.ac dec 5 1meg 1g
.dc V1 0 1 0.5
.tran 1n 60n
.end
""",
    "linear_adaptive" => """
* linear deck on the adaptive engine (.options tolerances, gear)
V1 in 0 PULSE(0 1 0 1n 1n 10n 20n)
R1 in a 100
C1 a 0 10p
L1 a b 10n
R2 b 0 50
.options reltol=1e-4 method=gear
.tran 0.5n 40n
.end
""",
    # Device decks. The nonlinear engine is specialized on the ordered tuple of
    # device-model types in a deck (`NonlinearEvaluator{...,G<:Tuple}`), so each
    # deck holds one common model variant (or one common ordered pair); a deck
    # with another combination still compiles its engine code on first use.
    "diode_rs" => """
* diodes with series resistance (1N4148-like): bridge rectifier, all analyses, TMAX
.model DR D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p M=0.4 tt=20n)
.subckt bridge a b p n
D1 a p DR
D2 b p DR
D3 n a DR
D4 n b DR
.ends
V1 a 0 SIN(0 5 1meg) AC 1
RS a b 1
X1 b 0 p n bridge
RL p n 1k
CL p n 1n
.op
.ac dec 5 1k 100meg
.dc V1 -1 1 0.5
.tran 10n 2u 0 5n
.end
""",
    "diode_plain" => """
* diodes without series resistance, breakdown, .ic
.model DZ D(Is=1e-14 Cjo=1p BV=5.1 IBV=1m)
V1 a 0 PULSE(-8 8 0 10n 10n 100n 200n)
R1 a b 1k
D1 0 b DZ
C1 b 0 10p
.ic V(b)=0
.op
.tran 1n 400n
.end
""",
    "bjt_full" => """
* NPN Gummel-Poon with RB/RC/RE: common-emitter amplifier, .save and TMAX
.model QN NPN(IS=1e-14 BF=300 VAF=100 IKF=0.4 BR=4 RB=20 RC=0.1 RE=0.1 CJE=8p CJC=4p TF=350p TR=250n)
VCC vcc 0 12
VS src 0 SIN(0 10m 1k) AC 1
CIN src b 10u
R1 vcc b 47k
R2 b 0 10k
RC vcc c 4.7k
Q1 c b e QN
RE e 0 1k
CE e 0 100u
.save V(c) V(b)
.op
.ac dec 5 10 10meg
.dc VCC 10 12 1
.tran 20u 2m 0 20u
.end
""",
    "bjt_plain" => """
* BJTs without parasitic resistances: NPN/PNP pair, .ic
.model QN NPN(IS=1e-14 BF=200 VAF=80 CJE=8p CJC=4p TF=500p)
.model QP PNP(IS=1e-14 BF=200 VAF=80 CJE=8p CJC=4p TF=500p)
VCC vcc 0 5
VIN in 0 SIN(2.5 0.5 1meg) AC 1
R1 in b 1k
Q1 c b e QN
Q2 0 b e QP
RC vcc c 1k
RE e 0 1k
.ic V(c)=5
.op
.ac dec 5 1k 100meg
.tran 10n 2u
.end
""",
    "mos_plain" => """
* MOSFETs without RD/RS: CMOS ring oscillator (.ic start, .save) and transfer curve
.model nm NMOS(level=1 vto=0.7 kp=110u gamma=0.4 phi=0.7 lambda=0.04 cgso=0.3n cgdo=0.3n cgbo=0.1n)
.model pm PMOS(level=1 vto=-0.7 kp=50u gamma=0.5 phi=0.7 lambda=0.05 cgso=0.3n cgdo=0.3n cgbo=0.1n)
VDD vdd 0 3.3
M1 r2 r1 0 0 nm L=2u W=4u
M2 r2 r1 vdd vdd pm L=2u W=8u
M3 r3 r2 0 0 nm L=2u W=4u
M4 r3 r2 vdd vdd pm L=2u W=8u
M5 r1 r3 0 0 nm L=2u W=4u
M6 r1 r3 vdd vdd pm L=2u W=8u
C1 r1 0 20f
C2 r2 0 20f
C3 r3 0 20f
.ic V(r1)=0
.save V(r1) V(r2)
.op
.dc VDD 0 3.3 1.1
.tran 0.05n 10n
.end
""",
    "mos_rdrs" => """
* MOSFET with RD/RS, intrinsic gate charge and junction capacitances
.model nt NMOS(level=1 vto=0.7 kp=110u tox=20n rd=10 rs=10 cbd=5f cbs=5f cgso=0.3n cgdo=0.3n cgbo=0.1n)
VDD vdd 0 3.3
VIN src 0 PULSE(0 3.3 1n 0.2n 0.2n 4n 8n) AC 1
RIN src g 100
M1 d g 0 0 nt L=2u W=4u
R1 vdd d 10k
.op
.ac dec 5 1meg 10g
.tran 0.05n 10n
.end
""",
    "jfet" => """
* JFET common-source stage
.model JN NJF(VTO=-2 BETA=1m LAMBDA=0.01 CGS=2p CGD=2p)
V1 vdd 0 10
V2 g 0 SIN(-1 0.5 1meg) AC 1
RD vdd d 1k
J1 d g 0 JN
.op
.ac dec 5 1k 100meg
.tran 5n 1u
.end
""",
    "switch_diode" => """
* smooth switch + freewheeling diode (buck converter), current-controlled switch
.model SWM SW(Ron=10m Roff=1Meg Vt=2.5 Vh=-0.5)
.model CSWM CSW(It=1m Ih=-0.5m Ron=1 Roff=1meg)
.model DS D(Is=1u Rs=0.05 N=1.05 Cjo=100p)
VIN vin 0 12
VG g 0 PULSE(0 5 0 10n 10n 400n 1u)
S1 vin sw g 0 SWM
D1 0 sw DS
L1 sw out 2.2u
C1 out 0 4.7u
RL out 0 5
VI out wi DC 0
W1 wi 0 VI CSWM
.tran 10n 10u
.end
""",
    "bjt_diode" => """
* BJT with RB/RC/RE plus a diode with RS (clamped stage)
.model QN NPN(IS=1e-14 BF=300 VAF=100 RB=20 RC=0.1 RE=0.1 CJE=8p CJC=4p TF=350p)
.model DR D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p tt=20n)
VCC vcc 0 5
VIN in 0 PULSE(0 2 0 10n 10n 200n 400n)
RB in b 10k
Q1 c b 0 QN
RC vcc c 1k
D1 c vcc DR
.op
.tran 5n 1u
.end
""",
    "opamp_macro" => """
* behavioral op-amp macromodel (G/R/C pole + B-source rail limit), subcircuit
.subckt opamp inp inn out
G1 0 x inp inn 1m
RX x 0 100Meg
CX x 0 15.9p
B1 out 0 V=limit(V(x),-14,14)
.ends
VIN src 0 PULSE(-1 1 0 1u 1u 0.5m 1m) AC 1
R1 src a 10k
R2 a b 10k
C1 a o1 2.2n
C2 b 0 1.1n
X1 b o1 o1 opamp
.op
.ac dec 5 10 1meg
.tran 5u 1m
.end
""",
    "switch_events" => """
* hard (event-located, Vh = 0) and hysteretic voltage switches + freewheeling diode
.model SWH SW(Ron=10m Roff=1Meg Vt=2.5 Vh=0)
.model SWY SW(Ron=1 Roff=1Meg Vt=2.5 Vh=0.5)
.model DS D(Is=1u Rs=0.05 N=1.05 Cjo=100p)
VIN vin 0 12
VG g 0 PULSE(0 5 0 10n 10n 400n 1u)
S1 vin sw g 0 SWH
D1 0 sw DS
L1 sw out 2.2u
C1 out 0 4.7u
RL out 0 5
S2 out x g 0 SWY
RX x 0 100
.tran 10n 10u
.end
""",
    "b_time" => """
* B sources of time, node voltages and a source current, diode clamp
.model DR D(Is=2.52n Rs=0.568 N=1.752)
V1 s 0 SIN(0 1 3k)
B1 in 0 V=2*sin(2*pi*1k*time)+0.5*V(s)*V(s)
R1 in out 1k
D1 out 0 DR
D2 0 out DR
B2 0 y I=1m*tanh(V(out))+0.1*I(V1)
RY y 0 1k
.tran 1u 2m
.end
""",
]

# Larger decks: past the sparse-Jacobian (32), Jacobian-reuse (64) and sparse
# linear-initialization thresholds, whose code paths differ from the tiny decks.
function _precompile_ladder_deck(n)
    io = IOBuffer()
    println(io, "* RC ladder ($n sections), pulse source")
    println(io, "V1 in 0 PULSE(0 1 0.1n 0.1n 0.1n 5n 10n)\nR0 in n1 10")
    for k in 1:n
        println(io, "C$k n$k 0 0.1p")
        k < n && println(io, "R$k n$k n$(k+1) 10")
    end
    println(io, ".save V(n1) V(n$n)\n.tran 20p 2n\n.end")
    return String(take!(io))
end

function _precompile_chain_deck(n)
    io = IOBuffer()
    println(io, "* CMOS inverter chain ($n stages)")
    println(io, ".model nm NMOS(level=1 vto=0.7 kp=110u gamma=0.4 phi=0.7 lambda=0.04 cgso=0.3n cgdo=0.3n cgbo=0.1n)")
    println(io, ".model pm PMOS(level=1 vto=-0.7 kp=50u gamma=0.5 phi=0.7 lambda=0.05 cgso=0.3n cgdo=0.3n cgbo=0.1n)")
    println(io, "VDD vdd 0 3.3\nVIN src 0 PULSE(0 3.3 0.2n 0.2n 0.2n 4n 8n)\nRIN src c0 100")
    for k in 1:n
        println(io, "MN$k c$k c$(k-1) 0 0 nm L=2u W=4u\nMP$k c$k c$(k-1) vdd vdd pm L=2u W=8u\nCL$k c$k 0 20f")
    end
    println(io, ".save V(c1) V(c$n)\n.tran 10p 2n\n.end")
    return String(take!(io))
end

function _precompile_diode_ladder_deck(n)
    io = IOBuffer()
    println(io, "* RC ladder with a diode clamp at every node ($n sections)")
    println(io, ".model DR D(Is=2.52n Rs=0.568 N=1.752 Cjo=4p M=0.4 tt=20n)")
    println(io, "V1 in 0 SIN(0 2 100meg)\nR0 in n1 10")
    for k in 1:n
        println(io, "C$k n$k 0 1p\nD$k n$k 0 DR")
        k < n && println(io, "R$k n$k n$(k+1) 10")
    end
    println(io, ".save V(n1) V(n$n)\n.tran 0.1n 10n\n.end")
    return String(take!(io))
end

append!(_PRECOMPILE_DECKS, ["linear_large" => _precompile_ladder_deck(80),
    "mos_chain" => _precompile_chain_deck(40), "diode_ladder" => _precompile_diode_ladder_deck(40)])

# Set to `false` only to measure first-run latency without these decks
# (`app/latency_decks.jl`): the workload hook then receives no decks.
const _PRECOMPILE_DECKS_ENABLED = true

"""
    precompile_workload_decks() -> Vector{String}

Deck texts of the representative SPICE decks covering every element, device
model variant and analysis kind of `run_netlist`. The package's PrecompileTools
workload (`_precompile_extra_decks` in `precompile.jl`) runs each through
`run_netlist`. Names: [`precompile_workload_named_decks`](@ref).
"""
precompile_workload_decks() = _PRECOMPILE_DECKS_ENABLED ? String[last(d) for d in _PRECOMPILE_DECKS] : String[]

"""
    precompile_workload_named_decks() -> Vector{Pair{String,String}}

The decks of [`precompile_workload_decks`](@ref) as `name => deck text`.
"""
precompile_workload_named_decks() = copy(_PRECOMPILE_DECKS)

"""
    run_precompile_workload_decks(; decks=precompile_workload_named_decks())

Run every deck through `run_netlist`, read each result's vectors and write
and re-read a `.raw` file in memory, so the SPICE path (parse, elaborate,
compile, DC/AC/DC-sweep/adaptive TD, `.step`/`.meas`, results, `.raw` I/O) is
compiled.
"""
function run_precompile_workload_decks(; decks=precompile_workload_named_decks())
    for (_, text) in decks
        run = run_netlist(text)
        for r in run.results
            isempty(r.names) || r[first(r.names)]
        end
        for name in unique(r.name for r in run.results)
            io = IOBuffer()
            write_raw(io, run, name)
            read_raw(take!(io))
        end
    end
    return nothing
end

# The workload hook in `precompile.jl` runs the decks through `run_netlist`;
# this block adds result access and `.raw` I/O (the same for every deck, so
# one deck with every analysis kind suffices).
if _PRECOMPILE_DECKS_ENABLED
    @setup_workload begin
        @compile_workload begin
            # Never let a workload failure (an API change elsewhere) break loading;
            # test/regression/device_goldens.jl runs the decks unguarded.
            try
                run_precompile_workload_decks(; decks=_PRECOMPILE_DECKS[1:1])
            catch
            end
        end
    end
end
