# First-solve latency of the worked-example workloads in a fresh process:
# `using CircuitDynamics`, then the time to the first result of each analysis (all
# compilation not covered by the package image is included). Run as
#
#   julia --startup-file=no --project=. examples/first_solve_latency.jl
#
# `app/latency.jl` measures the basic linear/diode analyses; this script covers
# SPICE decks with MOS/BJT/diode devices, multi-tone HB, PRIMA and `sweep`.
# Results are recorded in docs/benchmarks/performance-record.md ("Start-up latency").
t_using = @elapsed using CircuitDynamics

const LATENCY_DECK = """devices
.model nm NMOS(VTO=0.5 KP=200u CGSO=1n CGDO=1n)
.model pm PMOS(VTO=-0.5 KP=80u CGSO=1n CGDO=1n)
.model qn NPN(IS=1e-15 BF=100 VAF=50 CJE=1p CJC=1p)
.model dm D(IS=1e-14 RS=1 CJO=1p)
VDD vdd 0 1.8
VIN in 0 DC 0.9 AC 1 PULSE(0 1.8 0.2n 50p 50p 1n 2n)
M1 out in 0 0 nm W=1u L=0.18u
M2 out in vdd vdd pm W=2u L=0.18u
CL out 0 5f
RB vdd b 100k
Q1 c b 0 qn
RC vdd c 10k
D1 c r dm
RR r 0 10k
.op
.ac dec 5 1meg 1g
.tran 10p 2n
.end"""

timings = Pair{String,Float64}[]
function first_result(label, f)
    t = try
        @elapsed f()
    catch e
        println(label, " failed: ", sprint(showerror, e))
        NaN
    end
    push!(timings, label => t)
    return nothing
end

first_result("run_netlist MOS/BJT/diode (.op/.ac/.tran)", () -> run_netlist(LATENCY_DECK))
registry = load_model_catalog()
mixer = compile_models(ModelAssembly(registry, parse_netlist("V1 s m DC 0.4\nV2 m 0 DC 0\nR1 s a 50\nRL a 0 1k");
    instances=[instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch" => ("a", "0")))]))
first_result("multi-tone HB (2 tones)", () -> solve_hb(MultiToneHBProblem(mixer, [1e3, 1.15e3], DiamondTruncation(3);
    source_spectra=Dict("v1" => Dict((0, 0) => 0.4, (1, 0) => 0.2), "v2" => Dict((0, 1) => 0.05)));
    operating_point=:auto))
mesh = join(["R$(i)_$j g$(i)_$j g$(i)_$(j+1) 1\nR$(i)_$(j)v g$(i)_$j g$(i+1)_$j 1\nC$(i)_$j g$(i)_$j 0 1e-13"
    for i in 1:8 for j in 1:8], "\n") * "\nV1 s 0 DC 1 AC 1\nRS s g1_1 10\nRL g8_8 0 100"
first_result("PRIMA reduce + AC/TD", () -> begin
    reduced = reduce_linear(compile_netlist(parse_netlist(mesh)); probes=[("voltage", "g5_5", "0")],
        options=ReductionOptions(rtol=1e-3, bandwidth=1e9, max_order=16, validation_points=4))
    solve_ac(reduced, Frequency([1e6, 1e8]))
    solve_transient(reduced, range(0, 1e-9; length=11))
end)
first_result("sweep (compile + DC per point)", () -> sweep(r -> solve_dc(compile_netlist(
    parse_netlist("V1 a 0 DC 1\nR1 a b $r\nR2 b 0 1k"))).state, [1e3, 2e3, 3e3]))

println("using CircuitDynamics: ", round(t_using; digits=3), " s")
for (label, t) in timings
    println(rpad(label, 44), round(t; digits=3), " s")
end
println("first-solve total: ", round(sum(last, timings); digits=3), " s")
