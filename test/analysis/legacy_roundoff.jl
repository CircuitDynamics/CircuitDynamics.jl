using Test
using CircuitDynamics

# Fixed-step (adaptive=false) TD at the round-off floor: with a large load
# capacitor and small steps, a*q and the history term are large and cancel,
# so the scaled residual cannot fall below its floating-point noise near the
# source zero crossings. Regression for minstep failures of a full-wave diode
# bridge (RL=1k, CL, junction C 5p, 0.5 Ω series resistance, 10 V 1 kHz).
@testset "Legacy TD convergence at the round-off floor (diode bridge)" begin
    registry = load_model_catalog()
    diode(name, p, n) = instantiate_model(registry, "nonlinear.diode", name;
        parameters=Dict("capacitance" => 5e-12, "saturation_current" => 1e-14), ports=Dict("branch" => (p, n)))
    bridge(cl) = compile_models(ModelAssembly(registry,
        parse_netlist("V1 s 0 DC 0\nRA s a1 0.5\nRB 0 b1 0.5\nRC m c1 0.5\nRD m d1 0.5\nRL p m 1k\nCL p m $cl");
        instances=[diode("xa", "a1", "p"), diode("xb", "b1", "p"), diode("xc", "c1", "s"), diode("xd", "d1", "0")]))
    drive = Dict("v1" => t -> 10sin(2pi * 1e3 * t))
    t = collect(range(0, 1e-3; length=201))
    for (cl, maxstep) in (("10u", 0.05e-6), ("100u", 0.25e-6))
        c = bridge(cl)
        r = solve_transient(c, t; waveforms=drive, adaptive=false, maxstep)
        @test r.refinements == 0
        reference = solve_transient(c, t; waveforms=drive, reltol=1e-6, method=:trbdf2)
        coarse = solve_transient(c, t; waveforms=drive, adaptive=false, maxstep=1e-6)
        vout(x) = node_voltage(x, "p") .- node_voltage(x, "m")
        err = maximum(abs, vout(r) .- vout(reference))
        println("LEGACY_ROUNDOFF CL=$cl maxstep=$maxstep steps=$(r.steps) err=$err")
        @test err <= 1e-3
        @test maximum(abs, vout(r) .- vout(coarse)) <= 1e-2
        @test all(isfinite, r.energy_balance)
    end
end
