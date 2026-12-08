# PrecompileTools workload (included last): parse → compile → DC/AC/TD/HB on
# tiny linear, diode and nonlinear-capacitor circuits, SPICE decks with
# MOS/BJT/diode devices through `run_netlist`, multi-tone HB with a linear
# block, PRIMA and `sweep`, so the first analysis in a fresh session runs from
# cached native code. See docs/benchmarks/performance-record.md for the measured
# precompile/`using`/first-solve latencies and app/README.md for a sysimage.

const _PRECOMPILE_NETLIST = """
* RC low-pass driven by a pulse
V1 in 0 PULSE(0 1 1n 1n 1n 20n 50n)
R1 in out 1k
C1 out 0 1p
L1 out load 1n
R2 load 0 50
"""

function _precompile_workload()
    netlist = parse_netlist(_PRECOMPILE_NETLIST)
    linear = compile_netlist(netlist)
    solve_dc(linear)
    solve_ac(linear, Frequency(collect(range(1e6, 1e9; length=5))))
    solve_transient(linear, range(0, 1e-7; length=21))

    registry = load_model_catalog()
    diode = compile_models(ModelAssembly(registry, parse_netlist("V1 in 0 DC 0.7\nR1 in a 100\nC1 a 0 1n");
        instances=[instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch" => ("a", "0")))]))
    op = solve_dc(diode)
    solve_ac(diode, Frequency([1e6, 1e7]); operating_point=op)
    times = range(0, 1e-6; length=11)
    drive = Dict("v1" => SinusoidalSource(0.2, 1e7; offset=0.6))
    solve_transient(diode, times; waveforms=drive)
    solve_transient(diode, times; waveforms=drive, jacobian_reuse=:always)
    solve_transient(diode, times; waveforms=drive, method=:trbdf2)
    solve_transient(diode, times; waveforms=Dict("v1" => PulseSource(0.0, 0.8, 1e-7, 1e-8, 1e-8, 3e-7,
        1e-6)), adaptive=false)
    evaluate!(ThreadedEvaluator(diode; tasks=1), op.state)
    # Junction capacitance across an ideal source (history-rate TD path).
    clamp = compile_models(ModelAssembly(registry, parse_netlist("V1 a 0 PULSE(0 0.7 1n 1n 1n 5n 20n)\nR1 a b 1k\nC1 b 0 1p");
        instances=[instantiate_model(registry, "nonlinear.diode", "xj"; parameters=Dict("capacitance" => 1e-12),
            ports=Dict("branch" => ("a", "0")))]))
    solve_transient(clamp, range(0, 2e-8; length=11))

    capacitor = compile_models(ModelAssembly(registry, parse_netlist("V1 s 0 DC 0.1\nR1 s a 100");
        instances=[instantiate_model(registry, "nonlinear.capacitor", "xc";
            parameters=Dict("capacitance" => 1e-6, "cubic" => 2e-5), ports=Dict("branch" => ("a", "0")))]))
    cop = solve_dc(capacitor)
    solve_hb(NonlinearHBProblem(capacitor, 1e3, 3; source_spectra=Dict("v1" => [0.1, 0.15, 0.0, 0.0]));
        operating_point=cop)
    solve_transient(capacitor, range(0, 2e-3; length=11);
        waveforms=Dict("v1" => SinusoidalSource(0.3, 1e3; offset=0.1)))

    sweep(r -> solve_dc(compile_netlist(parse_netlist("V1 a 0 DC 1\nR1 a b $r\nR2 b 0 1k"))).state, [1e3, 2e3];
        threads=false)
    return nothing
end

# SPICE deck with level-1 MOS, Gummel–Poon BJT and junction diode: elaboration,
# device binding, nonlinear .op/.ac, adaptive .tran with .ic and .meas.
const _PRECOMPILE_DEVICE_DECK = """devices
.param rl=10k
.model nm NMOS(VTO=0.5 KP=200u LAMBDA=0.02 CGSO=1n CGDO=1n)
.model pm PMOS(VTO=-0.5 KP=80u LAMBDA=0.02 CGSO=1n CGDO=1n)
.model qn NPN(IS=1e-15 BF=100 VAF=50 CJE=1p CJC=1p TF=0.1n)
.model dm D(IS=1e-14 RS=1 CJO=1p)
VDD vdd 0 1.8
VIN in 0 DC 0.9 AC 1 PULSE(0 1.8 0.2n 50p 50p 1n 2n)
M1 out in 0 0 nm W=1u L=0.18u
M2 out in vdd vdd pm W=2u L=0.18u
CL out 0 5f
RB vdd b 100k
Q1 c b 0 qn
RC vdd c {rl}
D1 c r dm
RR r 0 10k
.ic V(out)=1.8
.op
.ac dec 3 1meg 1g
.tran 20p 1n
.meas tran vmin MIN V(out)
.end"""

function _precompile_devices()
    run = run_netlist(_PRECOMPILE_DEVICE_DECK)
    run["tran"]["V(out)"]
    measurement(run, "vmin")
    return nothing
end

function _precompile_multitone()
    # SPICE diode (terminal device) mixer; S-parameter and vector-fitted filter blocks.
    mixer = spice_compile(spice_circuit("mixer\nV1 s m DC 0.4\nV2 m 0 DC 0\nR1 s a 50\nD1 a 0 dm\nRL out 0 80\n" *
        ".model dm D(IS=1e-6 N=3.8 CJO=1u TT=100u)\n.end"))
    spectra = Dict("v1" => Dict((0, 0) => 0.4, (1, 0) => 0.2), "v2" => Dict((0, 1) => 0.05))
    shape(blocks) = MultiToneHBProblem(mixer, [1e3, 1.15e3], DiamondTruncation(2); source_spectra=spectra,
        linear_blocks=blocks)
    filter_text = ".port 1 a 0 50\n.port 2 out 0 50\nL1 a f 1e-2\nR2 f out 1\nC1 out 0 1e-6"
    filter = netlist_network(parse_netlist(filter_text), Frequency(mixing_frequencies(shape([]))))
    result = solve_hb(shape([LinearBlock(filter, ["a", "out"])]); operating_point=:auto)
    node_voltage(result, "out")
    model = vector_fit(netlist_network(parse_netlist(filter_text), Frequency(collect(range(0, 1e4; length=41))));
        poles=4)
    solve_hb(shape([LinearBlock(model, ["a", "out"])]); operating_point=:auto)
    state_space(model)
    # The same engine on a catalog (branch-constitutive) diode.
    registry = load_model_catalog()
    branch = compile_models(ModelAssembly(registry, parse_netlist("V1 s m DC 0.4\nV2 m 0 DC 0\nR1 s a 50\nRL a 0 1k");
        instances=[instantiate_model(registry, "nonlinear.diode", "xd"; ports=Dict("branch" => ("a", "0")))]))
    solve_hb(MultiToneHBProblem(branch, [1e3, 1.15e3], DiamondTruncation(2); source_spectra=spectra);
        operating_point=:auto)
    return nothing
end

function _precompile_prima()
    mesh = join(["R$(i)_$(j)h g$(i)_$j g$(i)_$(j+1) 1\nR$(i)_$(j)v g$(i)_$j g$(i+1)_$j 1\nC$(i)_$j g$(i)_$j 0 1e-13"
        for i in 1:5 for j in 1:5], "\n") * "\nV1 s 0 DC 1 AC 1 PULSE(0 1 0 1e-10 1e-10 1e-9 2e-9)\nRS s g1_1 10\nRL g5_5 0 100"
    circuit = compile_netlist(parse_netlist(mesh))
    reduced = reduce_linear(circuit; probes=[("voltage", "g3_3", "0")],
        options=ReductionOptions(rtol=1e-3, bandwidth=1e9, max_order=12, validation_points=4))
    solve_ac(reduced, Frequency([1e6, 1e8]))
    node_voltage(solve_transient(reduced, range(0, 1e-9; length=11)), "g3_3")
    return nothing
end

function _precompile_sweep()
    sweep(r -> run_netlist("sweep\nV1 a 0 DC 1\nR1 a b $r\nR2 b 0 1k\n.op\n.end")["op"]["V(b)"][1],
        [1e3, 2e3]; threads=true)
    return nothing
end

# Decks added elsewhere (e.g. `precompile_workload_decks()` in
# src/core/precompile_decks.jl) are run when that function exists.
function _precompile_extra_decks()
    isdefined(@__MODULE__, :precompile_workload_decks) || return nothing
    for deck in getfield(@__MODULE__, :precompile_workload_decks)()
        run_netlist(deck)
    end
    return nothing
end

const _PRECOMPILE_WORKLOADS = (_precompile_workload, _precompile_devices, _precompile_multitone,
    _precompile_prima, _precompile_sweep, _precompile_extra_decks)

# User code (scripts, the REPL, app/circuitdynamics-sim.jl) calls the public
# functions through run-time dispatch, but the workloads call them from inside
# functions, where small entry methods (keyword-argument wrappers, forwarding
# methods) are inlined and never compiled on their own; each then costs a JIT
# compilation in every fresh session. Compile the concrete public
# specializations the workloads used, and the file-path entry points, as
# standalone methods.
function _precompile_entry_points()
    isdefined(Base, :specializations) || return nothing
    for name in names(@__MODULE__)
        f = getfield(@__MODULE__, name)
        f isa Function || continue
        for m in methods(f)
            m.module === (@__MODULE__) || continue
            for mi in collect(Base.specializations(m))
                mi isa Core.MethodInstance && isconcretetype(mi.specTypes) && precompile(mi.specTypes)
            end
        end
    end
    for f in (run_netlist, read_netlist, read_spice, parse_netlist, parse_spice, spice_circuit)
        precompile(f, (String,))
    end
    return nothing
end

@setup_workload begin
    @compile_workload begin
        # Never let a workload failure (e.g. an API change elsewhere)
        # break loading; test/performance runs it unguarded.
        for workload in _PRECOMPILE_WORKLOADS
            try
                workload()
            catch
            end
        end
        try
            _precompile_entry_points()
        catch
        end
    end
end
