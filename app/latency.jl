# Cold-start latency: `using CircuitDynamics` and time to the first result of each
# analysis, in this (fresh) process. Run as
#   julia --startup-file=no --project=. app/latency.jl
# Every timing includes compilation not covered by precompiled code.
t_using = @elapsed using CircuitDynamics

const NETLIST = """
* RC low-pass driven by a pulse
V1 in 0 PULSE(0 1 1n 1n 1n 20n 50n)
R1 in out 1k
C1 out 0 1p
"""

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

first_result("parse_netlist", () -> parse_netlist(NETLIST))
nl = parse_netlist(NETLIST)
first_result("compile_netlist", () -> compile_netlist(nl))
lin = compile_netlist(nl)
first_result("linear DC", () -> solve_dc(lin))
first_result("linear AC", () -> solve_ac(lin, Frequency(collect(range(1e6, 1e9; length=11)))))
first_result("linear TD", () -> solve_transient(lin, range(0, 1e-7; length=101)))
registry = load_model_catalog()
first_result("diode compile_models", () -> compile_models(ModelAssembly(registry,
    parse_netlist("V1 in 0 DC 0.7\nR1 in a 100\nC1 a 0 1n");
    instances=[instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch"=>("a", "0")))])))
diode = compile_models(ModelAssembly(registry, parse_netlist("V1 in 0 DC 0.7\nR1 in a 100\nC1 a 0 1n");
    instances=[instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch"=>("a", "0")))]))
first_result("diode DC", () -> solve_dc(diode))
first_result("diode adaptive TD", () -> solve_transient(diode, range(0, 1e-6; length=51);
    waveforms=Dict("v1"=>SinusoidalSource(0.2, 1e7; offset=0.6))))
first_result("diode AC", () -> solve_ac(diode, Frequency([1e6, 1e7]); operating_point=solve_dc(diode)))
cap = compile_models(ModelAssembly(registry, parse_netlist("V1 s 0 DC 0.1\nR1 s a 100");
    instances=[instantiate_model(registry, "nonlinear.capacitor", "xc"; parameters=Dict("capacitance"=>1e-6,
        "cubic"=>2e-5), ports=Dict("branch"=>("a", "0")))]))
first_result("nonlinear-capacitor HB", () -> solve_hb(NonlinearHBProblem(cap, 1e3, 7;
    source_spectra=Dict("v1"=>vcat([0.1, 0.15], zeros(6)))); operating_point=solve_dc(cap)))

println("using CircuitDynamics: ", round(t_using; digits=3), " s")
for (label, t) in timings
    println(rpad(label, 26), round(t; digits=3), " s")
end
println("first-solve total: ", round(sum(last, timings); digits=3), " s")
